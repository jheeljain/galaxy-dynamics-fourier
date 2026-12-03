"""Nucleus centring (Reichard et al. 2008; ``docs/methods.md`` 3.4).

Smooth the inner region, take the brightest pixel within a search radius of
the catalogue position, then the flux-weighted first moment in a small box
around it on the unsmoothed image. The flux-weighted centroid of the whole
galaxy is never used: it forces the integrated m = 1 moment to zero.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import ndimage

FWHM_TO_SIGMA = 1.0 / (2.0 * np.sqrt(2.0 * np.log(2.0)))


@dataclass
class Centre:
    x: float
    y: float
    sigma: float            # adopted centring uncertainty, px
    sigma_stat: float       # statistical error of the first moment, px
    shift_alt: float        # shift when the smoothing is changed, px
    offset_from_catalogue: float   # px


def _peak_and_moment(image, sigma_map, guess, search_px, smooth_fwhm_px, box):
    filled = np.where(np.isfinite(image), image, 0.0)
    smooth = ndimage.gaussian_filter(filled, smooth_fwhm_px * FWHM_TO_SIGMA)
    ny, nx = image.shape
    y, x = np.mgrid[0:ny, 0:nx]
    window = (x - guess[0]) ** 2 + (y - guess[1]) ** 2 <= search_px ** 2
    masked = np.where(window, smooth, -np.inf)
    py, px = np.unravel_index(np.argmax(masked), masked.shape)
    # Gaussian-windowed first moment, iterated (as SExtractor's XWIN). A plain
    # 3x3 box moment is pulled toward the centre of its own box whenever the
    # peak is broader than the box; a test on a mock offset by (0.3, -0.4) px
    # showed a 0.7 px error from that alone. The circular Gaussian window is
    # symmetric about the current estimate, so iteration converges on the
    # centre of any symmetric peak.
    s_win = box / 2.0
    half = int(np.ceil(4 * s_win))
    cx, cy = float(px), float(py)
    for _ in range(30):
        x0, y0 = int(round(cx)), int(round(cy))
        ys = slice(max(y0 - half, 0), min(y0 + half + 1, ny))
        xs = slice(max(x0 - half, 0), min(x0 + half + 1, nx))
        yy, xx = np.mgrid[ys, xs]
        w = np.exp(-((xx - cx) ** 2 + (yy - cy) ** 2) / (2 * s_win ** 2)) * np.clip(filled[ys, xs], 0, None)
        total = w.sum()
        if total <= 0:
            return float(px), float(py), np.inf
        nx_c = float((w * xx).sum() / total)
        ny_c = float((w * yy).sum() / total)
        done = np.hypot(nx_c - cx, ny_c - cy) < 1e-4
        cx, cy = nx_c, ny_c
        if done:
            break
    # error propagation of a weighted first moment with independent pixel noise
    if sigma_map is not None:
        g = np.exp(-((xx - cx) ** 2 + (yy - cy) ** 2) / (2 * s_win ** 2))
        sm = np.where(np.isfinite(sigma_map[ys, xs]), sigma_map[ys, xs], 0.0)
        ex = np.sqrt(((g * (xx - cx) * sm) ** 2).sum()) / total
        ey = np.sqrt(((g * (yy - cy) * sm) ** 2).sum()) / total
        stat = float(np.hypot(ex, ey))
    else:
        stat = 0.0
    return cx, cy, stat


def find_nucleus(image: np.ndarray, sigma_map: np.ndarray | None, guess: tuple[float, float], *,
                 search_px: float, smooth_fwhm_px: float, smooth_fwhm_alt_px: float,
                 box: int, sigma_floor_px: float) -> Centre:
    cx, cy, stat = _peak_and_moment(image, sigma_map, guess, search_px, smooth_fwhm_px, box)
    ax, ay, _ = _peak_and_moment(image, sigma_map, guess, search_px, smooth_fwhm_alt_px, box)
    shift = float(np.hypot(cx - ax, cy - ay))
    sigma = max(float(np.hypot(stat, 0.5 * shift)), sigma_floor_px)
    return Centre(x=cx, y=cy, sigma=sigma, sigma_stat=stat, shift_alt=shift,
                  offset_from_catalogue=float(np.hypot(cx - guess[0], cy - guess[1])))
