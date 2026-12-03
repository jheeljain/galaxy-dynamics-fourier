"""Residual background estimation.

A residual sky gradient across the galaxy is an m = 1 signal in the faint
outer disk, so it is modelled explicitly (``docs/methods.md`` section 3.2):
a sigma-clipped constant and a plane ``b0 + b1 x + b2 y``, both fitted on sky
pixels outside every detected source and outside an ellipse of
``f_bg * R90`` around the target.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from astropy.stats import sigma_clipped_stats


@dataclass
class Background:
    model: np.ndarray          # the adopted background surface, same shape as the image
    constant: float            # sigma-clipped constant level
    plane: tuple[float, float, float]   # b0 (at the stamp centre), b1, b2 per pixel
    rms: float                 # clipped rms of the sky pixels
    sector_scatter: float      # std of the clipped means of the sky sectors
    n_pixels: int
    kind: str


def elliptical_radius(shape, centre, q, theta):
    """Semi-major-axis radius of every pixel for an ellipse of axis ratio q."""
    ny, nx = shape
    y, x = np.mgrid[0:ny, 0:nx]
    dx, dy = x - centre[0], y - centre[1]
    xp = dx * np.cos(theta) + dy * np.sin(theta)
    yp = (-dx * np.sin(theta) + dy * np.cos(theta)) / q
    return np.hypot(xp, yp), np.arctan2(yp, xp)


def fit_background(image: np.ndarray, source_mask: np.ndarray, exclusion: np.ndarray, *,
                   clip_sigma: float, maxiters: int, min_pixels: int, n_sectors: int,
                   kind: str = "plane") -> Background:
    """Fit the residual background on pixels that are finite, not sources, not excluded.

    The plane is fitted by iteratively clipped least squares in coordinates
    centred on the stamp, so ``b0`` is the level at the stamp centre.
    """
    if kind not in ("plane", "constant"):
        raise ValueError("kind must be 'plane' or 'constant'")
    ny, nx = image.shape
    sky = np.isfinite(image) & ~source_mask & ~exclusion
    n = int(sky.sum())
    if n < min_pixels:
        raise ValueError(f"only {n} sky pixels, need {min_pixels}")
    mean, median, std = sigma_clipped_stats(image[sky], sigma=clip_sigma, maxiters=maxiters)

    y, x = np.mgrid[0:ny, 0:nx]
    xc, yc = x - (nx - 1) / 2.0, y - (ny - 1) / 2.0
    keep = sky.copy()
    coef = np.array([median, 0.0, 0.0])
    for _ in range(maxiters):
        design = np.column_stack([np.ones(keep.sum()), xc[keep], yc[keep]])
        coef, *_ = np.linalg.lstsq(design, image[keep], rcond=None)
        resid = image - (coef[0] + coef[1] * xc + coef[2] * yc)
        s = np.std(resid[keep])
        new_keep = sky & (np.abs(resid) < clip_sigma * s)
        if new_keep.sum() == keep.sum():
            break
        keep = new_keep
    plane = coef[0] + coef[1] * xc + coef[2] * yc
    model = plane if kind == "plane" else np.full(image.shape, median)

    # Sector scatter: large-scale sky structure that neither model captures.
    angle = np.arctan2(yc, xc)
    sector = ((angle + np.pi) / (2 * np.pi) * n_sectors).astype(int) % n_sectors
    resid = image - model
    means = []
    for s_index in range(n_sectors):
        sel = keep & (sector == s_index)
        if sel.sum() > 50:
            means.append(sigma_clipped_stats(resid[sel], sigma=clip_sigma, maxiters=maxiters)[1])
    scatter = float(np.std(means)) if len(means) >= 3 else float("nan")
    return Background(model=model, constant=float(median), plane=tuple(map(float, coef)),
                      rms=float(std), sector_scatter=scatter, n_pixels=int(keep.sum()), kind=kind)
