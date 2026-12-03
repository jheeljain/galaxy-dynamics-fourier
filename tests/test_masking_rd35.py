"""Masking must remove intruders without carving out the disk's own structure (RD35)."""

import numpy as np

from disk_fourier import masking


def _disk(shape=(161, 161), h=12.0):
    ny, nx = shape
    y, x = np.mgrid[0:ny, 0:nx]
    c = ((nx - 1) / 2, (ny - 1) / 2)
    r = np.hypot(x - c[0], y - c[1])
    return x, y, c, r, np.exp(-r / h)


def test_disk_profile_recovers_exponential():
    x, y, c, r, img = _disk()
    prof = masking.disk_profile(img, r < 60, r)
    for rad in (10.0, 25.0, 40.0):
        assert abs(prof(rad) / np.exp(-rad / 12.0) - 1) < 0.08


def test_companion_core_spares_the_arm():
    x, y, c, r, img = _disk()
    # a bright, compact intruder at R = 30 px sitting on a broad arm-like enhancement
    sx, sy = c[0] + 30, c[1]
    star = 4.0 * np.exp(-((x - sx) ** 2 + (y - sy) ** 2) / (2 * 1.5 ** 2))
    phi = np.arctan2(y - c[1], x - c[0])
    arm = 1.0 * np.exp(-r / 12.0) * np.exp(-((r - 30) ** 2) / (2 * 4.0 ** 2)) * (np.cos(phi) > 0.3)
    img = img + star + arm
    target = img > 0.005
    full, n_full = masking.companion_mask(img, target, c, 1.0, 0.0, npixels=10, nlevels=32, contrast=0.001,
                                          contrast_min=5.0, protect_px=5.0, n_dilate_px=0)
    core, n_core = masking.companion_mask(img, target, c, 1.0, 0.0, npixels=10, nlevels=32, contrast=0.001,
                                          contrast_min=5.0, protect_px=5.0, n_dilate_px=0, core_contrast=3.0)
    assert n_full >= 1 and n_core == n_full
    assert core[int(sy), int(sx)]                       # the intruder is masked
    assert core.sum() < full.sum()                      # less of the disk is removed
    arm_only = (arm > 0.3 * arm.max()) & (np.hypot(x - sx, y - sy) > 6)
    assert core[arm_only].mean() < 0.05                 # the arm away from the intruder survives
