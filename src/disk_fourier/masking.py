"""Source masking.

Segmentation on a lightly smoothed image finds every source; the target is
the segment containing the nucleus, and every other segment is masked after
dilation. Segmentation cannot separate a foreground star from the disk behind
it, so Gaia DR3 sources that are stars by parallax or proper-motion
significance are masked with a radius that grows with brightness. Masked
pixels are dropped from the fit, never interpolated (``docs/methods.md`` 3.3).

Known limitation: a projected companion that overlaps the disk without being
a Gaia star merges into the target segment and is not masked. Such galaxies
are caught by the nearest-neighbour control of H3, not here.
"""

from __future__ import annotations

import numpy as np
from astropy.convolution import Gaussian2DKernel, convolve
from photutils.segmentation import detect_sources
from scipy import ndimage

FWHM_TO_SIGMA = 1.0 / (2.0 * np.sqrt(2.0 * np.log(2.0)))


def segment(image: np.ndarray, sky_rms: float, *, smooth_fwhm_px: float,
            threshold_sigma: float, npixels: int):
    """Segmentation map (0 = sky) of the smoothed image; NaN pixels are treated as sky."""
    filled = np.where(np.isfinite(image), image, 0.0)
    kernel = Gaussian2DKernel(smooth_fwhm_px * FWHM_TO_SIGMA)
    kernel.normalize()
    smooth = convolve(filled, kernel, normalize_kernel=True, boundary="extend")
    segm = detect_sources(smooth, threshold_sigma * sky_rms, n_pixels=npixels)
    if segm is None:
        return np.zeros(image.shape, dtype=int), smooth
    return np.asarray(segm.data), smooth


def source_masks(segmap: np.ndarray, centre: tuple[float, float], n_dilate_px: int):
    """Return (target footprint, mask of all other sources dilated)."""
    xc, yc = int(round(centre[0])), int(round(centre[1]))
    label = int(segmap[yc, xc])
    if label == 0:
        target = np.zeros(segmap.shape, dtype=bool)
    else:
        target = segmap == label
    others = (segmap > 0) & ~target
    if n_dilate_px > 0 and others.any():
        structure = ndimage.generate_binary_structure(2, 1)
        others = ndimage.binary_dilation(others, structure, iterations=n_dilate_px)
    # never mask the target's own pixels because of a neighbour's dilation
    others &= ~target
    return target, others


def star_radius_px(g_mag, fwhm_px: float, *, k_fwhm: float, g_ref: float,
                   min_fwhm: float, max_px: float):
    """Mask radius in px: ``k * FWHM * 10^(0.2 (G_ref - G))``, floored and capped.

    A point source's wings extend further the brighter it is; the 10^(0.2 dm)
    scaling grows the radius by sqrt of the flux ratio, a common
    empirical choice for SDSS-depth images. The floor keeps faint stars masked
    out to two FWHM.
    """
    g_mag = np.asarray(g_mag, dtype=float)
    r = k_fwhm * fwhm_px * 10.0 ** (0.2 * (g_ref - g_mag))
    return np.clip(r, min_fwhm * fwhm_px, max_px)


def circle_mask(shape, xs, ys, radii) -> np.ndarray:
    ny, nx = shape
    y, x = np.mgrid[0:ny, 0:nx]
    mask = np.zeros(shape, dtype=bool)
    for x0, y0, r in zip(xs, ys, radii):
        mask |= (x - x0) ** 2 + (y - y0) ** 2 <= r * r
    return mask


def is_star(parallax_over_error, pm, pm_error, *, plx_min: float, pm_min: float):
    """Gaia source is a star if parallax or proper motion is significant."""
    plx = np.nan_to_num(np.asarray(parallax_over_error, dtype=float), nan=0.0)
    pm = np.asarray(pm, dtype=float)
    pm_err = np.asarray(pm_error, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        pm_sig = np.nan_to_num(pm / pm_err, nan=0.0)
    return (plx > plx_min) | (pm_sig > pm_min)


def disk_profile(smooth: np.ndarray, region: np.ndarray, rell: np.ndarray, width: float = 1.5):
    """Median smoothed brightness of ``region`` in elliptical-radius bins, as a callable of radius."""
    r = rell[region]
    v = smooth[region]
    if r.size < 10:
        return lambda x: np.full(np.shape(x), np.nan)
    edges = np.arange(0.0, r.max() + width, width)
    idx = np.digitize(r, edges) - 1
    centres, meds = [], []
    for k in range(len(edges) - 1):
        sel = idx == k
        if sel.sum() >= 10:
            centres.append(0.5 * (edges[k] + edges[k + 1]))
            meds.append(np.median(v[sel]))
    if len(centres) < 2:
        return lambda x: np.full(np.shape(x), np.nan)
    centres, meds = np.array(centres), np.array(meds)
    return lambda x: np.interp(x, centres, meds, left=meds[0], right=np.nan)


def companion_mask(smooth: np.ndarray, target: np.ndarray, centre, q: float, theta: float, *,
                   npixels: int, nlevels: int, contrast: float, contrast_min: float,
                   protect_px: float, n_dilate_px: int, core_contrast: float | None = None,
                   trim_within_px: float = np.inf):
    """Mask bright sources that segmentation merged into the target.

    The target footprint is deblended. A child is a companion, and masked, when
    its smoothed peak exceeds ``contrast_min`` times the median smoothed
    brightness of the target at the same elliptical radius. Spiral arms and
    HII regions are typically within a factor of two or three of that median,
    while the core of an overlapping galaxy or star is far above it, so this
    removes intruders without carving out the disk's own structure. The child
    holding the nucleus is never masked. Returns (mask, n_companions).
    """
    from photutils.segmentation import SegmentationImage, deblend_sources

    if not target.any():
        return np.zeros(target.shape, dtype=bool), 0
    seg = SegmentationImage(target.astype(int))
    try:
        children = deblend_sources(smooth, seg, npixels, n_levels=nlevels, contrast=contrast,
                                   progress_bar=False)
    except Exception:
        return np.zeros(target.shape, dtype=bool), 0
    data = np.asarray(children.data)
    ny, nx = smooth.shape
    y, x = np.mgrid[0:ny, 0:nx]
    dx, dy = x - centre[0], y - centre[1]
    rell = np.hypot(dx * np.cos(theta) + dy * np.sin(theta),
                    (-dx * np.sin(theta) + dy * np.cos(theta)) / q)
    mask = np.zeros(target.shape, dtype=bool)
    n = 0
    for label in np.unique(data):
        if label == 0:
            continue
        child = data == label
        vals = np.where(child, smooth, -np.inf)
        py, px = np.unravel_index(np.argmax(vals), vals.shape)
        if np.hypot(px - centre[0], py - centre[1]) < protect_px:
            continue
        ring = target & ~child & (np.abs(rell - rell[py, px]) < 1.5)
        if ring.sum() < 10:
            continue
        reference = np.median(smooth[ring])
        if reference > 0 and smooth[py, px] / reference > contrast_min:
            if core_contrast is not None and rell[py, px] <= trim_within_px:
                # keep only the intruder's own excess: child pixels that are themselves
                # core_contrast times brighter than the disk at their radius. Without this the
                # whole deblended child is masked, which can include a spiral arm (RD35).
                prof = disk_profile(smooth, target & ~child, rell)
                ref_pix = prof(rell[child])
                core = np.zeros(target.shape, dtype=bool)
                core[child] = ~(smooth[child] <= core_contrast * ref_pix)   # NaN reference (beyond disk) stays masked
                child = core
            mask |= child
            n += 1
    if n and n_dilate_px > 0:
        mask = ndimage.binary_dilation(mask, ndimage.generate_binary_structure(2, 1),
                                       iterations=n_dilate_px)
    return mask, n
