"""Summary statistics computed from a Fourier profile (``docs/methods.md`` 6).

All functions take plain arrays so they are testable on synthetic input.
Radii must all be in the same unit (pixels in the pipeline).
"""

from __future__ import annotations

import numpy as np


def hybrid_edges(r_min: float, r_max: float, width_min: float, dlnr: float) -> np.ndarray:
    """Annulus edges with width ``max(width_min, dlnr * R)``.

    Constant width ``width_min`` in the inner, poorly sampled region and a
    constant step in ln R outside, where ``dlnr * R`` exceeds the floor.
    """
    if not 0 < r_min < r_max:
        raise ValueError("need 0 < r_min < r_max")
    edges = [r_min]
    while edges[-1] < r_max:
        r = edges[-1]
        edges.append(r + max(width_min, dlnr * r))
    return np.asarray(edges)


def _in_range(radius, valid, lo, hi):
    return valid & np.isfinite(radius) & (radius >= lo) & (radius <= hi)


def range_mean_lnr(radius, value, valid, lo, hi):
    """Equal-weight-in-ln-R mean of `value` over valid annuli in [lo, hi] (RD5).

    Each valid annulus is weighted by the ln R interval it represents, from
    the midpoints to its neighbours, so unevenly spaced or partly invalid
    profiles still give equal weight per unit ln R.
    """
    sel = _in_range(radius, valid, lo, hi) & np.isfinite(value)
    if sel.sum() == 0:
        return np.nan
    lnr = np.log(radius[sel])
    v = value[sel]
    if sel.sum() == 1:
        return float(v[0])
    mids = 0.5 * (lnr[1:] + lnr[:-1])
    lower = np.concatenate([[max(np.log(lo), lnr[0] - (mids[0] - lnr[0]))], mids])
    upper = np.concatenate([mids, [min(np.log(hi), lnr[-1] + (lnr[-1] - mids[-1]))]])
    w = np.clip(upper - lower, 0, None)
    return float(np.sum(w * v) / np.sum(w)) if w.sum() > 0 else float(np.mean(v))


def range_mean_ivw(radius, value, error, valid, lo, hi):
    sel = _in_range(radius, valid, lo, hi) & np.isfinite(value) & np.isfinite(error) & (error > 0)
    if sel.sum() == 0:
        return np.nan
    w = 1.0 / error[sel] ** 2
    return float(np.sum(w * value[sel]) / np.sum(w))


def gradient_lnr(radius, value, valid, lo, hi):
    """OLS slope of value against ln R over valid annuli in [lo, hi] (H2 statistic)."""
    sel = _in_range(radius, valid, lo, hi) & np.isfinite(value)
    if sel.sum() < 3:
        return np.nan
    x = np.log(radius[sel])
    return float(np.polyfit(x, value[sel], 1)[0])


def phase_coherence(radius, phase, valid, lo, hi, m: int = 1):
    """|mean exp(i m phi_m)| over the range: 1 for a coherent mode, ~0 for random phases."""
    sel = _in_range(radius, valid, lo, hi) & np.isfinite(phase)
    if sel.sum() < 2:
        return np.nan
    return float(np.abs(np.mean(np.exp(1j * m * phase[sel]))))


def a2_max(radius, a2, valid, lo, hi):
    """Maximum of A2_norm inside [lo, hi] and its radius and index."""
    sel = _in_range(radius, valid, lo, hi) & np.isfinite(a2)
    if not sel.any():
        return np.nan, np.nan, -1
    idx = np.where(sel)[0]
    k = idx[np.argmax(a2[idx])]
    return float(a2[k]), float(radius[k]), int(k)


def bar_from_profile(radius, a2, phi2, valid, k_max: int, *, a2_min: float,
                     tol_deg: float, min_annuli: int, min_extent: float = 0.0,
                     r_limit: float = np.inf):
    """Aguerri et al. (2009)-style bar: A2 peak >= a2_min with constant phase.

    The constant-phase region extends inward and outward from the A2 peak
    while the m = 2 phase stays within ``tol_deg`` of the phase at the peak.
    Returns (is_bar, bar_length) with bar_length the outer radius of that
    region, NaN if none.
    """
    if k_max < 0 or not np.isfinite(a2[k_max]):
        return False, np.nan
    ref = phi2[k_max]
    tol = np.radians(tol_deg)

    def close(k):
        if not valid[k] or not np.isfinite(phi2[k]):
            return False
        d = np.mod(2 * (phi2[k] - ref) + np.pi, 2 * np.pi) - np.pi   # m=2 phase has period pi
        return abs(d) / 2 <= tol

    lo = k_max
    while lo - 1 >= 0 and close(lo - 1):
        lo -= 1
    hi = k_max
    while hi + 1 < len(radius) and close(hi + 1):
        hi += 1
    n = hi - lo + 1
    # a genuine local maximum: some valid annulus further out (inside r_limit) has lower A2
    outer = [k for k in range(k_max + 1, len(radius))
             if valid[k] and np.isfinite(a2[k]) and radius[k] <= r_limit]
    local_max = bool(outer) and min(a2[k] for k in outer) < a2[k_max]
    extent = radius[hi] - radius[lo]
    is_bar = bool(a2[k_max] >= a2_min and n >= min_annuli and extent >= min_extent and local_max)
    return is_bar, float(radius[hi]) if is_bar else np.nan
