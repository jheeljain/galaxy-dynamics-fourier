"""Tests for the per-galaxy pipeline pieces, on synthetic input with known answers."""

import numpy as np
import pytest

from disk_fourier import background as bg
from disk_fourier import centering, geometry, masking, metrics
from disk_fourier.acquisition import cutout_size, frame_url, sky_image
from disk_fourier.config import load_config
from disk_fourier.pipeline import Scales, measure
from disk_fourier.synthetic import Contaminant, make_mock


def test_frame_url_matches_verified_example():
    cfg = load_config()
    url = frame_url(cfg.get("sdss.frame_url_pattern"), "i", 4623, 301, 1, 82)
    assert url == ("https://data.sdss.org/sas/dr17/eboss/photoObj/frames/301/4623/1/"
                   "frame-i-004623-1-0082.fits.bz2")


def test_cutout_size_is_odd_and_floored():
    assert cutout_size(1.0, 3.0, 151, 0.396) == 151
    s = cutout_size(20.0, 3.0, 151, 0.396)
    assert s % 2 == 1 and s >= 2 * 3 * 20 / 0.396


def test_sky_image_reproduces_a_plane_exactly():
    yy, xx = np.mgrid[0:6, 0:8]
    allsky = 1.0 + 0.5 * xx + 0.25 * yy
    xi = np.linspace(0, 7, 30)
    yi = np.linspace(0, 5, 20)
    out = sky_image(allsky, xi, yi)
    expected = 1.0 + 0.5 * xi[None, :] + 0.25 * yi[:, None]
    assert np.allclose(out, expected)


def test_background_plane_recovered():
    rng = np.random.default_rng(1)
    ny = nx = 151
    y, x = np.mgrid[0:ny, 0:nx]
    truth = 0.3 + 1e-3 * (x - 75) - 2e-3 * (y - 75)
    image = truth + rng.normal(0, 0.05, (ny, nx))
    none = np.zeros((ny, nx), bool)
    b = bg.fit_background(image, none, none, clip_sigma=3, maxiters=5, min_pixels=2000, n_sectors=8)
    assert b.plane[0] == pytest.approx(0.3, abs=2e-3)
    assert b.plane[1] == pytest.approx(1e-3, abs=5e-5)
    assert b.plane[2] == pytest.approx(-2e-3, abs=5e-5)
    # rms is the clipped scatter of the sky about the constant, so it includes the plane
    assert b.rms > 0.05


def test_background_refuses_too_few_pixels():
    image = np.zeros((50, 50))
    none = np.zeros((50, 50), bool)
    with pytest.raises(ValueError):
        bg.fit_background(image, none, none, clip_sigma=3, maxiters=5, min_pixels=5000, n_sectors=8)


@pytest.mark.parametrize("cx,cy", [(50.3, 49.6), (50.0, 50.0), (49.55, 50.45)])
def test_nucleus_subpixel_on_symmetric_disk(cx, cy):
    mock = make_mock((101, 101), h=8.0, centre=(cx, cy), psf_fwhm_px=2.8, oversample=5)
    c = centering.find_nucleus(mock.image, None, (50, 50), search_px=5, smooth_fwhm_px=2,
                               smooth_fwhm_alt_px=4, box=3, sigma_floor_px=0.05)
    assert abs(c.x - cx) < 0.05 and abs(c.y - cy) < 0.05


def test_nucleus_ignores_outer_asymmetry_that_moves_global_centroid():
    # outer-disk lopsidedness (a bright clump at 2.5 h) drags the global
    # centroid but must not move the nucleus. (An a1 injected at all radii is
    # not used here: in the mock it extends to R = 0 and shifts the peak itself.)
    mock = make_mock((101, 101), h=8.0, centre=(50.3, 49.6), psf_fwhm_px=2.5, oversample=5,
                     contaminants=[Contaminant(70.3, 49.6, 40.0, 5.0)])
    c = centering.find_nucleus(mock.image, None, (50, 50), search_px=5, smooth_fwhm_px=2,
                               smooth_fwhm_alt_px=4, box=3, sigma_floor_px=0.05)
    assert abs(c.x - 50.3) < 0.05 and abs(c.y - 49.6) < 0.05
    yy, xx = np.mgrid[0:101, 0:101]
    gx = (mock.image * xx).sum() / mock.image.sum()
    assert gx - 50.3 > 0.5


def test_inclination_formula():
    assert geometry.inclination_deg(1.0, 0.124) == pytest.approx(0.0)
    assert geometry.inclination_deg(0.5, 0.124) == pytest.approx(60.8, abs=0.1)
    assert geometry.inclination_deg(0.1, 0.124) == pytest.approx(90.0)


@pytest.mark.parametrize("q,pa", [(0.6, 30.0), (0.9, 100.0), (0.5, 150.0)])
def test_band_moment_geometry_recovers_mock(q, pa):
    mock = make_mock((241, 241), h=12.0, axis_ratio=q, position_angle=np.radians(pa), psf_fwhm_px=3,
                     sky_sigma=0.004, seed=1)
    fit = geometry.band_moment_geometry(mock.image, mock.mask, mock.truth.centre, 25, 50, 0.8, 0.0)
    assert fit[0] == pytest.approx(q, abs=0.015)
    assert np.degrees(geometry.angle_difference(fit[1], np.radians(pa))) < 1.5


def test_band_moment_geometry_unbiased_by_one_sided_mask():
    mock = make_mock((241, 241), h=12.0, axis_ratio=0.6, position_angle=0.5, psf_fwhm_px=3,
                     sky_sigma=0.004, seed=2)
    mask = np.zeros(mock.image.shape, bool)
    mask[130:170, 150:200] = True
    fit = geometry.band_moment_geometry(mock.image, mask, mock.truth.centre, 25, 50, 0.8, 0.0)
    assert fit[0] == pytest.approx(0.6, abs=0.02)


def test_hybrid_edges_floor_then_log():
    e = metrics.hybrid_edges(2.0, 60.0, 1.5, 0.1)
    w = np.diff(e)
    assert np.all(w >= 1.5 - 1e-12)
    assert e[-1] >= 60.0
    assert w[-1] == pytest.approx(0.1 * e[-2])


def test_range_mean_lnr_constant_and_linear():
    r = np.geomspace(5, 50, 30)
    v = np.full(30, 0.1)
    valid = np.ones(30, bool)
    assert metrics.range_mean_lnr(r, v, valid, 10, 40) == pytest.approx(0.1)
    lin = 0.05 * np.log(r)
    # equal weight in ln R: mean of a linear function of ln R is its midpoint value
    assert metrics.range_mean_lnr(r, lin, valid, 10, 40) == pytest.approx(0.05 * np.log(20), abs=2e-3)
    assert metrics.gradient_lnr(r, lin, valid, 10, 40) == pytest.approx(0.05)


def test_phase_coherence_limits():
    r = np.linspace(1, 10, 50)
    valid = np.ones(50, bool)
    assert metrics.phase_coherence(r, np.full(50, 1.0), valid, 0, 20) == pytest.approx(1.0)
    rng = np.random.default_rng(0)
    assert metrics.phase_coherence(r, rng.uniform(0, 2 * np.pi, 50), valid, 0, 20) < 0.4


def test_bar_detection_on_profiles():
    r = np.linspace(1, 30, 30)
    valid = np.ones(30, bool)
    a2 = 0.4 * np.exp(-((r - 8) / 4) ** 2)
    phi_const = np.full(30, 0.5)
    k = int(np.argmax(a2))
    is_bar, length = metrics.bar_from_profile(r, a2, phi_const, valid, k, a2_min=0.2, tol_deg=20,
                                              min_annuli=3, min_extent=3)
    assert is_bar and length > 8
    # a winding phase (spiral) is not a bar
    phi_wind = np.mod(0.5 + 0.6 * np.log(r) * 3, np.pi)
    is_bar, _ = metrics.bar_from_profile(r, a2, phi_wind, valid, k, a2_min=0.2, tol_deg=5,
                                         min_annuli=3, min_extent=3)
    assert not is_bar
    # a weak peak is not a bar
    is_bar, _ = metrics.bar_from_profile(r, a2 / 4, phi_const, valid, k, a2_min=0.2, tol_deg=20,
                                         min_annuli=3)
    assert not is_bar


def test_star_mask_radius_scaling():
    r = masking.star_radius_px([14.0, 18.0, 22.0], 3.0, k_fwhm=1.5, g_ref=18, min_fwhm=2, max_px=50)
    assert r[1] == pytest.approx(6.0)        # floor of 2 FWHM beats 1.5 FWHM
    assert r[0] == pytest.approx(1.5 * 3 * 10 ** 0.8)
    assert r[2] == pytest.approx(6.0)


def test_measure_recovers_injected_amplitudes():
    cfg = load_config()
    mock = make_mock((161, 161), h=10.0, a1=0.1, a2=0.15, phi1=0.3, phi2=1.0, axis_ratio=0.7,
                     position_angle=0.4, i0=10.0, sky_sigma=0.01, seed=3)
    scales = Scales(r50=16.8, r90=38.9, h=10.0, psf_fwhm=2.0)
    _, _, s = measure(mock.image, mock.sigma, mock.mask, mock.truth.centre, 0.7, 0.4, scales, cfg)
    assert s["A1_R50R90"] == pytest.approx(0.1, abs=0.01)
    assert s["A2_R50R90"] == pytest.approx(0.15, abs=0.01)
    assert abs(s["A1_grad"]) < 0.02


def test_companion_mask_flags_bright_intruder_only():
    cfg = load_config()
    mock = make_mock((161, 161), h=10.0, i0=10.0, sky_sigma=0.02, seed=1, psf_fwhm_px=2.5,
                     contaminants=[Contaminant(110, 80, 300.0, 4.0)])
    seg, smooth = masking.segment(mock.image, 0.02, smooth_fwhm_px=2, threshold_sigma=1.5, npixels=10)
    target, _ = masking.source_masks(seg, mock.truth.centre, 3)
    comp, n = masking.companion_mask(smooth, target, mock.truth.centre, 1.0, 0.0, npixels=10, nlevels=32,
                                     contrast=0.005, contrast_min=5, protect_px=5, n_dilate_px=3)
    assert n == 1 and comp[80, 110] and not comp[80, 80]
