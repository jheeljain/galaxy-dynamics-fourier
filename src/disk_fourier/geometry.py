"""Disk geometry: position angle, axis ratio and inclination.

Primary: second moments of the pixels inside intensity bands (isophote
bands) about the nucleus, in the outer disk (between ``f_geo * R90`` and an
outer limit), where bars distort the isophotes least. The median axis ratio
and position angle of the bands are adopted and their scatter is the
uncertainty. photutils isophote fitting was tried first and abandoned: with
photutils 3.0.0 it returned the starting ellipse unchanged (stop code 2) on
noiseless mocks, so it could not be trusted. Cross-check and
fallback: the SDSS exponential-fit ``expAB_r``/``expPhi_r``, rotated into the
image frame with the WCS (SDSS PA is east of north; frames are not north-up).
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np


@dataclass
class Geometry:
    q: float
    theta: float          # major-axis angle, radians CCW from +x
    q_err: float
    theta_err: float
    source: str           # "band_moments" or "sdss"
    n_isophotes: int      # isophote bands used
    q_sdss: float
    theta_sdss: float


def inclination_deg(q, q0):
    """``cos^2 i = (q^2 - q0^2) / (1 - q0^2)``, clipped to [0, 90] deg."""
    q = np.asarray(q, dtype=float)
    cos2 = np.clip((q ** 2 - q0 ** 2) / (1.0 - q0 ** 2), 0.0, 1.0)
    return np.degrees(np.arccos(np.sqrt(cos2)))


def sky_pa_to_image_theta(wcs, x0: float, y0: float, pa_deg_east_of_north: float) -> float:
    """Convert a sky position angle (deg E of N) to an image-frame angle (rad CCW from +x)."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    centre = wcs.pixel_to_world(x0, y0)
    offset = centre.directional_offset_by(pa_deg_east_of_north * u.deg, 5 * u.arcsec)
    x1, y1 = wcs.world_to_pixel(offset)
    return float(np.mod(np.arctan2(float(y1) - y0, float(x1) - x0), np.pi))


def angle_difference(a: float, b: float) -> float:
    """Smallest difference between two axial angles (period pi), radians."""
    d = np.mod(a - b + np.pi / 2, np.pi) - np.pi / 2
    return float(abs(d))


def band_moment_geometry(image: np.ndarray, mask: np.ndarray, centre, sma_min: float, sma_max: float,
                         q_guess: float, theta_guess: float, *, smooth_fwhm_px: float = 2.0,
                         n_bands: int = 4, n_iter: int = 4, min_pixels: int = 30):
    """Isophote shape from second moments of the pixels inside intensity bands.

    For a disk whose isophotes are concentric ellipses, the pixels with
    intensity between two levels fill an elliptical annulus uniformly. At
    image angle psi the band spans radii proportional to the ellipse radius
    rho(psi), so the mean of ``1/r^2`` is proportional to ``1/rho(psi)^2``,
    which for an ellipse is exactly ``A - B cos 2(psi - theta)`` with
    ``B/A = (1 - q^2)/(1 + q^2)``. A linear least-squares fit of ``1/r^2``
    against ``cos 2 psi`` and ``sin 2 psi`` therefore gives q and theta, and,
    unlike plain second moments, is not biased by masked azimuthal sectors
    (the first version used second moments with point-symmetric masking and
    a test showed a masked major-axis sector biased q from 0.60 to 0.86). Levels are set from the azimuthal
    median at elliptical radii spaced between sma_min and sma_max, and the
    procedure is iterated from the guess. Returns (q, theta, q_err, theta_err,
    n_bands_used) or None.
    """
    from scipy import ndimage

    sigma_px = smooth_fwhm_px / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    filled = np.where(np.isfinite(image) & ~mask, image, 0.0)
    weight = ndimage.gaussian_filter((np.isfinite(image) & ~mask).astype(float), sigma_px)
    smooth = ndimage.gaussian_filter(filled, sigma_px) / np.where(weight > 0.2, weight, np.nan)
    ny, nx = image.shape
    y, x = np.mgrid[0:ny, 0:nx]
    dx, dy = x - centre[0], y - centre[1]
    pair_ok = np.isfinite(smooth) & ~mask
    r2 = dx ** 2 + dy ** 2
    psi = np.arctan2(dy, dx)

    q, theta = float(np.clip(q_guess, 0.2, 1.0)), float(theta_guess)
    results = []
    for _ in range(n_iter):
        rell = np.hypot(dx * np.cos(theta) + dy * np.sin(theta),
                        (-dx * np.sin(theta) + dy * np.cos(theta)) / q)
        radii = np.geomspace(sma_min, sma_max, n_bands + 1)
        levels = []
        for r in radii:
            ring = pair_ok & (np.abs(rell - r) < 1.0)
            levels.append(np.nanmedian(smooth[ring]) if ring.sum() > 10 else np.nan)
        results = []
        for hi, lo in zip(levels[:-1], levels[1:]):
            if not (np.isfinite(hi) and np.isfinite(lo) and hi > lo > 0):
                continue
            sel = pair_ok & (smooth <= hi) & (smooth > lo) & (rell < 2.0 * sma_max)
            if sel.sum() < min_pixels:
                continue
            sel &= r2 > 0
            design = np.column_stack([np.ones(sel.sum()), np.cos(2 * psi[sel]), np.sin(2 * psi[sel])])
            (c0, c1, s1), *_ = np.linalg.lstsq(design, 1.0 / r2[sel], rcond=None)
            if c0 <= 0:
                continue
            e = min(np.hypot(c1, s1) / c0, 0.999)
            q_band = float(np.sqrt((1 - e) / (1 + e)))
            theta_band = float(np.mod((np.arctan2(s1, c1) + np.pi) / 2.0, np.pi))
            results.append((q_band, theta_band))
        if not results:
            return None
        qs = np.array([r[0] for r in results])
        pas = np.array([r[1] for r in results])
        q = float(np.clip(np.median(qs), 0.05, 1.0))
        theta = float(np.mod(np.angle(np.mean(np.exp(2j * pas))) / 2.0, np.pi))
    q_err = float(np.std(qs)) if len(qs) > 1 else 0.05
    spread = np.array([angle_difference(p, theta) for p in pas])
    theta_err = float(np.sqrt(np.mean(spread ** 2))) if len(pas) > 1 else np.radians(5.0)
    return q, theta, q_err, theta_err, len(results)
