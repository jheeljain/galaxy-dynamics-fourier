"""Tests for the synthetic galaxy generator.

The generator's only job is to make structure whose truth is exactly known, so
these tests attack that claim rather than confirm it. In particular they check
the closed-form truth by measuring `A1_norm` and `A2_norm` back out of the
generated image with an independent Fourier fit, on the deprojected annuli the
real pipeline will use.

Tolerances are derived, not tuned. The dominant one is pixellation: an annulus
of finite width across an exponential disk has a radial gradient inside it, and
sampling that at pixel centres leaves a residual that shrinks as the annulus
narrows and as the disk is better resolved. Where a bound is empirical it says
so and says what it is bounding.

Conventions follow the module under test: lengths in pixels, angles in radians,
arrays indexed [y, x], and True means masked.
"""

from __future__ import annotations

import numpy as np
import pytest

from disk_fourier.synthetic import (
    FWHM_TO_SIGMA,
    Contaminant,
    contaminant_mask,
    disk_plane_coordinates,
    gaussian_psf_kernel,
    intrinsic_brightness,
    make_mock,
    make_symmetric_mock,
    project_to_sky,
)
from test_derivations import fit_fourier

SEED = 20261208


# ---------------------------------------------------------------------------
# Helper: measure a mock the way the pipeline will
# ---------------------------------------------------------------------------


def measure_annulus(mock, radius, width, m_max=4, centre=None):
    """Fit one deprojected annulus of a mock and return the fit dictionary.

    Uses the mock's own truth for the geometry, so this isolates the Fourier
    recovery from any error in measuring the geometry. `centre` overrides the
    true centre, which is how a centring error is injected -- the mock itself is
    never built off-centre for that purpose.
    """
    truth = mock.truth
    radius_map, azimuth_map = disk_plane_coordinates(
        truth.shape,
        centre if centre is not None else truth.centre,
        truth.axis_ratio,
        truth.position_angle,
    )
    inside = (
        (radius_map >= radius - width / 2.0)
        & (radius_map < radius + width / 2.0)
        & ~mock.mask
    )
    values = mock.image[inside]
    azimuths = azimuth_map[inside]
    weights = None
    if np.any(mock.sigma[inside] > 0):
        weights = 1.0 / np.clip(mock.sigma[inside], 1e-300, None) ** 2
    return fit_fourier(values, azimuths, m_max=m_max, weights=weights), inside.sum()


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("axis_ratio", [1.0, 0.8, 0.5, 0.4])
@pytest.mark.parametrize("position_angle", [0.0, 0.3, 1.2, 2.7])
def test_deprojection_is_the_exact_inverse_of_the_forward_projection(
    axis_ratio, position_angle
):
    """Sky -> disk and disk -> sky must compose to the identity.

    The two maps are written independently in the module, so this catches a
    change to one that is not mirrored in the other. Tolerance is round-off:
    the composition is a handful of multiplications and additions.
    """
    shape = (41, 47)
    centre = (23.4, 19.6)
    radius, azimuth = disk_plane_coordinates(shape, centre, axis_ratio, position_angle)

    x_back, y_back = project_to_sky(radius, azimuth, centre, axis_ratio, position_angle)
    y_index, x_index = np.mgrid[0 : shape[0], 0 : shape[1]]

    assert np.allclose(x_back, x_index, atol=1e-10)
    assert np.allclose(y_back, y_index, atol=1e-10)


def test_face_on_disk_plane_radius_is_plain_distance():
    """With q = 1 and PA = 0 the transform must reduce to Euclidean distance."""
    shape = (21, 21)
    centre = (10.0, 10.0)
    radius, azimuth = disk_plane_coordinates(shape, centre, 1.0, 0.0)
    y_index, x_index = np.mgrid[0:21, 0:21]
    assert np.allclose(radius, np.hypot(x_index - 10.0, y_index - 10.0), atol=1e-12)
    assert np.allclose(azimuth, np.arctan2(y_index - 10.0, x_index - 10.0), atol=1e-12)


def test_deprojection_rejects_an_impossible_axis_ratio():
    for bad in (0.0, -0.3, 1.5):
        with pytest.raises(ValueError, match="axis_ratio"):
            disk_plane_coordinates((9, 9), (4.0, 4.0), bad, 0.0)


# ---------------------------------------------------------------------------
# The closed-form truth
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("a1", "a2", "phi1", "phi2"),
    [
        (0.00, 0.00, 0.0, 0.0),
        (0.20, 0.00, 0.6, 0.0),
        (0.00, 0.30, 0.0, 1.9),
        (0.15, 0.25, 2.5, 0.4),
    ],
)
def test_azimuthal_mean_of_the_modulation_is_exactly_one(a1, a2, phi1, phi2):
    """The claim the whole module rests on, checked directly.

    ``A1_norm = a1`` holds because the azimuthal mean of
    ``1 + a1 cos(phi-phi1) + a2 cos(2(phi-phi2))`` is exactly 1. Checked by
    quadrature on a ring, where the periodic trapezoid rule is spectrally
    accurate, so the tolerance is machine precision.
    """
    phi = np.linspace(0.0, 2.0 * np.pi, 4096, endpoint=False)
    radius = np.full_like(phi, 3.0)
    values = intrinsic_brightness(
        radius, phi, i0=1.0, h=2.0, a1=a1, a2=a2, phi1=phi1, phi2=phi2
    )
    expected_mean = np.exp(-3.0 / 2.0)
    assert values.mean() == pytest.approx(expected_mean, rel=1e-12)

    fit = fit_fourier(values, phi, m_max=4)
    assert fit["A0"] == pytest.approx(expected_mean, rel=1e-12)
    assert fit["A1_norm"] == pytest.approx(a1, abs=1e-12)
    assert fit["A2_norm"] == pytest.approx(a2, abs=1e-12)


@pytest.mark.parametrize(("a1", "a2"), [(0.20, 0.0), (0.0, 0.30), (0.15, 0.20)])
@pytest.mark.parametrize("axis_ratio", [1.0, 0.6, 0.4])
def test_injected_amplitudes_are_recovered_from_a_noiseless_mock(a1, a2, axis_ratio):
    """A noiseless, unconvolved mock must give back exactly what went in.

    This is the stage-1 rung of the validation ladder, and it also tests
    decision RD10 end to end: the generator compresses the minor axis by q and
    the measurement divides by q, so recovery should be exact for any q. If the
    measurement divided by ``cos i`` instead, the residual ellipticity would
    show up in `A2_norm` at the percent level.

    Tolerance: the only error left is pixellation. The annulus has finite width
    over an exponential gradient, and pixel centres sample it unevenly in
    azimuth, the more so as q falls. This bound is **measured, not derived** --
    it is a property of the sampling, not of the model. At h = 14 px, R = 2h and
    a 2 px annulus, the worst case over q = 1.0 to 0.4 is 1.8e-4 for A1 and
    2.4e-3 for A2, the latter at q = 0.4. The bounds below sit above those with
    margin. The width and axis-ratio dependence is quantified separately in
    `test_m2_recovery_degrades_with_annulus_width_at_low_axis_ratio`.
    """
    h = 14.0
    mock = make_mock(
        (151, 151),
        h=h,
        a1=a1,
        a2=a2,
        phi1=0.7,
        phi2=2.0,
        axis_ratio=axis_ratio,
        position_angle=0.4,
    )
    fit, n_pixels = measure_annulus(mock, radius=2.0 * h, width=2.0)

    assert n_pixels > 100
    assert fit["A1_norm"] == pytest.approx(a1, abs=1e-3)
    assert fit["A2_norm"] == pytest.approx(a2, abs=5e-3)


def test_recovered_amplitude_is_flat_with_radius():
    """The model's truth is independent of R, so the recovered profile must be.

    This is what makes the mock a fair test of the radial-dependence hypothesis:
    if the pipeline manufactured a radial trend, this would catch it.
    """
    h, a1 = 14.0, 0.18
    mock = make_mock((201, 201), h=h, a1=a1, phi1=1.0, axis_ratio=0.7, position_angle=0.9)

    recovered = []
    for radius in (1.0 * h, 1.5 * h, 2.0 * h, 2.5 * h, 3.0 * h):
        fit, _ = measure_annulus(mock, radius=radius, width=2.0)
        recovered.append(fit["A1_norm"])

    recovered = np.array(recovered)
    assert np.all(np.abs(recovered - a1) < 4e-3)
    # No systematic drift across the range: the spread is far below the signal.
    assert np.ptp(recovered) < 4e-3


def test_wider_annuli_are_worse_at_fixed_radius():
    """A measured sampling systematic at ONE radius, recorded as such.

    Scope matters. This measures a single annulus at R = 2h, where a wider
    annulus is unambiguously worse. It does **not** license the general
    claim that narrower annuli are better: across a whole profile the inner
    annuli run out of pixels and a narrower annulus can be worse still. See
    `test_annulus_width_dependence_is_not_monotonic` in
    `tests/test_fourier.py` and `docs/methods.md` section 5.3.

    A disk-plane annulus of width w spans only ``q * w`` image pixels along the
    minor axis, so at low q a narrow annulus is sub-pixel there and the
    azimuthal sampling becomes uneven. m = 2 is the mode most sensitive to a
    major/minor-axis sampling asymmetry, which is the same mechanism by which a
    residual ellipticity fakes a bar.

    Measured at h = 14 px, R = 2h: the A2 error grows from 2.4e-3 at width 2 px
    to 9.5e-3 at width 4 px when q = 0.4, while at q = 1 it stays near 1e-3 for
    both. A1 is barely affected either way. The width must be fixed on mocks
    rather than inherited from a paper -- but jointly with the radial range,
    because the trade-off reverses once the inner annuli run short of pixels.

    The assertions are on ordering and magnitude bands rather than on exact
    numbers, so the test guards the behaviour without pinning arithmetic noise.
    """
    h, a1, a2 = 14.0, 0.20, 0.30

    def error(axis_ratio, width, mode):
        mock = make_mock(
            (151, 151),
            h=h,
            a1=a1,
            a2=a2,
            phi1=0.7,
            phi2=2.0,
            axis_ratio=axis_ratio,
            position_angle=0.4,
        )
        fit, _ = measure_annulus(mock, radius=2.0 * h, width=width)
        truth = a1 if mode == 1 else a2
        return abs(fit[f"A{mode}_norm"] - truth)

    round_narrow, round_wide = error(1.0, 2.0, 2), error(1.0, 4.0, 2)
    flat_narrow, flat_wide = error(0.4, 2.0, 2), error(0.4, 4.0, 2)

    # Face-on, the annulus width barely matters.
    assert round_narrow < 2e-3
    assert round_wide < 2e-3

    # Inclined, a wider annulus is markedly worse, and worse than face-on.
    assert flat_wide > 2.0 * flat_narrow
    assert flat_wide > round_wide

    # A1 stays an order of magnitude more robust than A2 in the worst case.
    assert error(0.4, 4.0, 1) < flat_wide


def test_phases_are_recovered():
    """An injected phase must come back, modulo the mode's period."""
    h, phi1, phi2 = 14.0, 0.9, 2.3
    mock = make_mock((151, 151), h=h, a1=0.2, a2=0.2, phi1=phi1, phi2=phi2)
    fit, _ = measure_annulus(mock, radius=2.0 * h, width=2.0)

    def circular(measured, expected, period):
        return (measured - expected + period / 2.0) % period - period / 2.0

    assert circular(fit["phi_1"], phi1, 2 * np.pi) == pytest.approx(0.0, abs=5e-3)
    assert circular(fit["phi_2"], phi2, np.pi) == pytest.approx(0.0, abs=5e-3)


def test_unphysical_amplitudes_are_refused_rather_than_clipped():
    """Clipping a negative brightness would silently destroy the known truth."""
    # a1 = 1.5 alone is enough: 1 - 1.5 < 0 on the far side.
    with pytest.raises(ValueError, match="non-positive"):
        make_mock((41, 41), h=8.0, a1=1.5)
    with pytest.raises(ValueError, match="non-positive"):
        make_mock((41, 41), h=8.0, a2=1.2)
    # But partly cancelling modes summing above 1 are legitimate, and must
    # NOT be refused: min(1 + 0.8 cos p + 0.5 cos 2p) = 0.34 > 0.
    make_mock((41, 41), h=8.0, a1=0.8, a2=0.5)
    with pytest.raises(ValueError, match="scale length"):
        make_mock((41, 41), h=0.0)


# ---------------------------------------------------------------------------
# Every effect is off unless asked for
# ---------------------------------------------------------------------------


def test_a_bare_call_is_noiseless_unconvolved_and_axisymmetric():
    """Defaults must not smuggle in physics that was never requested."""
    mock = make_mock((51, 51), h=9.0)
    assert mock.truth.a1 == 0.0 and mock.truth.a2 == 0.0
    assert mock.truth.psf_fwhm_px is None
    assert mock.truth.sky_sigma == 0.0 and mock.truth.gain is None
    assert mock.truth.axis_ratio == 1.0
    assert not mock.mask.any()
    assert np.all(mock.sigma == 0.0)

    # Axisymmetric: every mode above m = 0 must vanish to pixellation level.
    fit, _ = measure_annulus(mock, radius=18.0, width=2.0)
    assert fit["A1_norm"] == pytest.approx(0.0, abs=2e-3)
    assert fit["A2_norm"] == pytest.approx(0.0, abs=2e-3)


def test_default_centre_is_the_geometric_centre():
    mock = make_mock((51, 61), h=9.0)
    assert mock.truth.centre == (30.0, 25.0)


def test_noise_is_reproducible_and_matches_the_reported_sigma():
    """The sigma map must be the one the noise was actually drawn from.

    Otherwise a fitter's weights are wrong and its error bars are meaningless.
    Checked against the standard error of the sample standard deviation,
    ``sigma / sqrt(2 N)``, at five sigma.
    """
    shape = (121, 121)
    common = dict(h=12.0, sky_sigma=0.01, seed=SEED)
    noiseless = make_mock(shape, h=12.0)
    noisy = make_mock(shape, **common)
    again = make_mock(shape, **common)

    assert np.array_equal(noisy.image, again.image), "same seed must give the same image"
    assert np.all(noisy.sigma == 0.01)

    residual = (noisy.image - noiseless.image).ravel()
    n = residual.size
    standard_error = 0.01 / np.sqrt(2.0 * n)
    assert residual.std() == pytest.approx(0.01, abs=5.0 * standard_error)
    assert residual.mean() == pytest.approx(0.0, abs=5.0 * 0.01 / np.sqrt(n))


def test_a_different_seed_gives_a_different_image():
    shape = (41, 41)
    first = make_mock(shape, h=8.0, sky_sigma=0.01, seed=1)
    second = make_mock(shape, h=8.0, sky_sigma=0.01, seed=2)
    assert not np.array_equal(first.image, second.image)


def test_gain_reproduces_the_noise_model_exactly():
    """``sigma`` must equal ``sqrt(sky^2 + scene/gain)`` pixel by pixel.

    Checked against a noiseless twin, whose image *is* the scene. This is an
    exact identity, so the tolerance is round-off. An earlier version of this
    test asserted only that the image corner was sky-dominated, which was
    simply false -- at ``i0 = 100`` and ``h = 10`` the disk still contributes
    at the corner of an 81-pixel frame, so shot noise there is four times the
    sky term. Comparing against the scene needs no such assumption.
    """
    shape = (81, 81)
    disk = dict(h=10.0, i0=100.0)
    scene = make_mock(shape, **disk).image  # noiseless, so image == scene
    noisy = make_mock(shape, sky_sigma=0.1, gain=2.0, seed=SEED, **disk)

    expected = np.sqrt(0.1**2 + np.clip(scene, 0.0, None) / 2.0)
    assert np.allclose(noisy.sigma, expected, rtol=1e-12, atol=1e-12)

    # Shot noise dominates where the galaxy is bright, which is the point of
    # having a gain at all.
    assert noisy.sigma[40, 40] > noisy.sigma[0, 0] > 0.1


# ---------------------------------------------------------------------------
# PSF
# ---------------------------------------------------------------------------


def test_psf_kernel_is_normalised_and_has_the_requested_width():
    """A unit-sum kernel conserves flux; the second moment fixes the width."""
    fwhm = 4.0
    kernel = gaussian_psf_kernel(fwhm)
    assert kernel.sum() == pytest.approx(1.0, rel=1e-12)

    half = kernel.shape[0] // 2
    offsets = np.arange(-half, half + 1, dtype=float)
    dx, _ = np.meshgrid(offsets, offsets)
    measured_sigma = np.sqrt((kernel * dx**2).sum())
    assert measured_sigma == pytest.approx(fwhm * FWHM_TO_SIGMA, rel=1e-3)


def test_convolution_conserves_flux_and_suppresses_amplitude():
    """A PSF must conserve total flux and reduce the recovered amplitude.

    The suppression is the resolution systematic the validation experiments
    quantify; here it is only asserted to exist and to have the right sign, so
    that a PSF that did nothing would fail.
    """
    h, a1 = 12.0, 0.25
    sharp = make_mock((161, 161), h=h, a1=a1, phi1=0.5)
    blurred = make_mock((161, 161), h=h, a1=a1, phi1=0.5, psf_fwhm_px=6.0)

    assert blurred.image.sum() == pytest.approx(sharp.image.sum(), rel=2e-3)

    sharp_fit, _ = measure_annulus(sharp, radius=1.2 * h, width=2.0)
    blurred_fit, _ = measure_annulus(blurred, radius=1.2 * h, width=2.0)
    assert blurred_fit["A1_norm"] < sharp_fit["A1_norm"]
    assert sharp_fit["A1_norm"] == pytest.approx(a1, abs=3e-3)


def test_psf_arguments_are_mutually_exclusive():
    with pytest.raises(ValueError, match="not both"):
        make_mock((21, 21), h=5.0, psf_fwhm_px=2.0, psf_kernel=np.ones((3, 3)))


# ---------------------------------------------------------------------------
# Contaminants and masks
# ---------------------------------------------------------------------------


def test_point_source_preserves_flux_and_sub_pixel_position():
    """Bilinear placement must conserve flux and the centroid.

    Getting this wrong would put a spurious m = 1 signal into every mock that
    contains a star, which is precisely the contaminant we care about.
    """
    mock = make_mock(
        (61, 61), h=10.0, i0=0.0, contaminants=[Contaminant(x=30.3, y=24.8, flux=5.0)]
    )
    assert mock.image.sum() == pytest.approx(5.0, rel=1e-12)

    y_index, x_index = np.mgrid[0:61, 0:61]
    total = mock.image.sum()
    assert (mock.image * x_index).sum() / total == pytest.approx(30.3, abs=1e-10)
    assert (mock.image * y_index).sum() / total == pytest.approx(24.8, abs=1e-10)


def test_extended_contaminant_preserves_flux():
    mock = make_mock(
        (81, 81),
        h=10.0,
        i0=0.0,
        contaminants=[Contaminant(x=40.0, y=40.0, flux=3.0, fwhm_px=5.0)],
    )
    assert mock.image.sum() == pytest.approx(3.0, rel=1e-6)


def test_an_unmasked_contaminant_biases_the_amplitude_and_a_mask_removes_it():
    """The contamination experiment in miniature.

    A symmetric galaxy plus one off-centre star must measure as lopsided, and
    masking the star correctly must largely undo that. This is the mechanism
    behind decision RD6: a projected companion inflates `A1_norm`.
    """
    h = 12.0
    star = Contaminant(x=75.0 + 2.0 * h, y=75.0, flux=40.0, fwhm_px=0.0)
    mock = make_symmetric_mock(
        (151, 151), h=h, i0=1.0, psf_fwhm_px=3.0, contaminants=[star]
    )

    dirty, _ = measure_annulus(mock, radius=2.0 * h, width=4.0)
    assert dirty["A1_norm"] > 0.02, "an unmasked star should fake lopsidedness"

    masked = mock.with_mask(contaminant_mask(mock.truth, radius_px=8.0))
    clean, n_pixels = measure_annulus(masked, radius=2.0 * h, width=4.0)
    assert n_pixels > 50
    assert clean["A1_norm"] < dirty["A1_norm"] / 3.0


@pytest.mark.parametrize("quality", ["none", "correct", "offset", "undersized"])
def test_mask_quality_settings_behave_as_named(quality):
    """Each named masking condition must differ from the others as described."""
    star = Contaminant(x=60.0, y=40.0, flux=10.0)
    mock = make_mock((81, 81), h=10.0, contaminants=[star])
    mask = contaminant_mask(
        mock.truth, radius_px=6.0, quality=quality, offset_px=5.0, radius_scale=0.4
    )
    correct = contaminant_mask(mock.truth, radius_px=6.0, quality="correct")

    if quality == "none":
        assert not mask.any()
    elif quality == "correct":
        assert mask[40, 60]
        assert mask.sum() == correct.sum()
    elif quality == "offset":
        assert mask.sum() == correct.sum()
        assert not np.array_equal(mask, correct)
        assert mask[40, 65]
    elif quality == "undersized":
        assert 0 < mask.sum() < correct.sum()


def test_unknown_mask_quality_is_rejected():
    mock = make_mock((21, 21), h=5.0, contaminants=[Contaminant(x=10.0, y=10.0, flux=1.0)])
    with pytest.raises(ValueError, match="unknown mask quality"):
        contaminant_mask(mock.truth, radius_px=2.0, quality="nearly")


def test_mask_shape_is_checked():
    mock = make_mock((21, 21), h=5.0)
    with pytest.raises(ValueError, match="mask shape"):
        mock.with_mask(np.zeros((5, 5), dtype=bool))


# ---------------------------------------------------------------------------
# Pixel-area integration
# ---------------------------------------------------------------------------


def test_oversampling_changes_the_core_but_not_the_recovered_amplitude():
    """Integrating over the pixel area matters where the gradient is steep.

    The central pixel of an exponential disk is the one place pixel-centre
    sampling is badly wrong, because the profile is cusped there. Far out, the
    two agree closely. Either way the recovered amplitude should not care, which
    is what licenses the cheap default.
    """
    h, a1 = 12.0, 0.2
    coarse = make_mock((121, 121), h=h, a1=a1, phi1=0.3)
    fine = make_mock((121, 121), h=h, a1=a1, phi1=0.3, oversample=5)

    centre_index = (60, 60)
    assert fine.image[centre_index] < coarse.image[centre_index]
    assert fine.truth.oversample == 5

    coarse_fit, _ = measure_annulus(coarse, radius=2.0 * h, width=2.0)
    fine_fit, _ = measure_annulus(fine, radius=2.0 * h, width=2.0)
    assert fine_fit["A1_norm"] == pytest.approx(coarse_fit["A1_norm"], abs=1e-3)
    assert fine_fit["A1_norm"] == pytest.approx(a1, abs=2e-3)


def test_oversample_must_be_at_least_one():
    with pytest.raises(ValueError, match="oversample"):
        make_mock((21, 21), h=5.0, oversample=0)


# ---------------------------------------------------------------------------
# The symmetric null of RD8
# ---------------------------------------------------------------------------


def test_symmetric_mock_refuses_injected_structure():
    """The null must be unmistakably a null."""
    with pytest.raises(ValueError, match="a1 must be zero"):
        make_symmetric_mock((21, 21), h=5.0, a1=0.1)
    with pytest.raises(ValueError, match="a2 must be zero"):
        make_symmetric_mock((21, 21), h=5.0, a2=0.1)


def test_symmetric_mocks_measure_as_lopsided_when_noisy():
    """The reason RD8 calibrates the null empirically instead of analytically.

    These galaxies have zero asymmetry by construction. Measured with noise,
    their `A1_norm` is positive and systematically so, because the amplitude is
    positive definite. The distribution of these values *is* the null.
    """
    h = 12.0
    recovered = []
    for realisation in range(60):
        mock = make_symmetric_mock(
            (121, 121), h=h, i0=1.0, sky_sigma=0.02, seed=SEED + realisation
        )
        fit, _ = measure_annulus(mock, radius=2.5 * h, width=3.0)
        recovered.append(fit["A1_norm"])
    recovered = np.array(recovered)

    assert np.all(recovered > 0.0), "a positive-definite amplitude is never zero"
    assert recovered.mean() > 3.0 * recovered.std() / np.sqrt(recovered.size), (
        "the mean of the null must be detectably above zero, which is the bias "
        "the empirical calibration exists to absorb"
    )
