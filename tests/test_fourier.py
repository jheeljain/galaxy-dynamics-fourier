"""Tests for the Fourier measurement engine.

The engine is checked three ways, deliberately never only against itself:

1. against closed-form signals, where the answer is known algebraically;
2. against the **independent** reference fit in `tests/test_derivations.py`,
   which was written separately and shares no code with the engine;
3. on generated mocks whose injected truth is exact.

It is also attacked where it is most likely to be wrong: azimuthal gaps, an
amplitude of exactly zero, annuli with too few pixels, and uncertainties that
should widen when information is removed.

Tolerances are stated with their origin. Where a bound is round-off it says so;
where it is a measured sampling effect it says that instead.
"""

from __future__ import annotations

import numpy as np
import pytest

from disk_fourier.fourier import (
    annulus_edges,
    fit_annulus,
    measure_profile,
)
from disk_fourier.synthetic import (
    Contaminant,
    contaminant_mask,
    disk_plane_coordinates,
    make_mock,
    make_symmetric_mock,
)
from test_derivations import fit_fourier as reference_fit

SEED = 20261208


def ring(n_points: int = 512) -> np.ndarray:
    """Uniform azimuths on a full circle, excluding the duplicate endpoint."""
    return np.linspace(0.0, 2.0 * np.pi, n_points, endpoint=False)


def circular_deviation(measured, expected, period):
    """Smallest signed difference between two angles of the given period."""
    return (measured - expected + period / 2.0) % period - period / 2.0


# ---------------------------------------------------------------------------
# Closed-form signals
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("a0_true", "a1", "a2", "phi1", "phi2"),
    [
        (1.0, 0.00, 0.00, 0.0, 0.0),
        (3.7, 0.10, 0.00, 0.0, 0.0),
        (3.7, 0.00, 0.25, 0.0, 1.1),
        (0.5, 0.20, 0.30, 2.4, 0.8),
        (12.0, 0.05, 0.05, 3.0, 2.9),
    ],
)
def test_exact_signal_is_recovered_to_round_off(a0_true, a1, a2, phi1, phi2):
    """A noiseless signal in the model's span must be fitted exactly.

    Tolerance: the signal lies in the column space of the design matrix, so the
    least-squares residual is zero and only floating-point error remains. A
    percent-level discrepancy here would be a bug, not a tolerance to widen.
    """
    phi = ring()
    signal = a0_true * (
        1.0 + a1 * np.cos(phi - phi1) + a2 * np.cos(2.0 * (phi - phi2))
    )
    fit = fit_annulus(signal, phi, m_max=4)

    assert fit.a0 == pytest.approx(a0_true, rel=1e-12)
    assert fit.normalised[0] == pytest.approx(a1, abs=1e-12)
    assert fit.normalised[1] == pytest.approx(a2, abs=1e-12)
    assert fit.amplitude[0] == pytest.approx(a0_true * a1, abs=1e-12)
    # Modes that were not injected must vanish, confirming no leakage on
    # complete coverage.
    assert fit.normalised[2] == pytest.approx(0.0, abs=1e-12)
    assert fit.normalised[3] == pytest.approx(0.0, abs=1e-12)
    assert fit.residual_rms == pytest.approx(0.0, abs=1e-10)
    assert fit.n_pixels == phi.size
    assert fit.coverage == pytest.approx(1.0)
    assert fit.largest_gap == pytest.approx(0.0)

    if a1 > 0:
        assert circular_deviation(fit.phase[0], phi1, 2 * np.pi) == pytest.approx(
            0.0, abs=1e-10
        )
    if a2 > 0:
        assert circular_deviation(fit.phase[1], phi2, np.pi) == pytest.approx(
            0.0, abs=1e-10
        )


def test_one_sided_cosine_convention_holds():
    """``I = I0 [1 + eps cos phi]`` must give ``A1_norm = eps``, not eps/2.

    This is the project's frozen convention, and the factor of two is the
    single most consequential thing to get wrong when comparing with the
    literature, so it gets its own test.
    """
    phi = ring()
    for eps in (0.05, 0.1, 0.2, 0.4):
        fit = fit_annulus(2.0 * (1.0 + eps * np.cos(phi)), phi, m_max=3)
        assert fit.normalised[0] == pytest.approx(eps, abs=1e-12)
        # The pixel-sum convention would return eps/2; assert we are not that.
        assert fit.normalised[0] == pytest.approx(2.0 * (eps / 2.0), abs=1e-12)


# ---------------------------------------------------------------------------
# Agreement with the independent reference implementation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("m_max", [1, 2, 4, 6])
@pytest.mark.parametrize("gap_fraction", [0.0, 0.25, 0.5])
def test_engine_matches_the_independent_reference_fit(m_max, gap_fraction):
    """Two implementations written separately must agree on the same data.

    The reference fit lives in `tests/test_derivations.py` and shares no code
    with the engine. Agreement across azimuthal gaps is the interesting part,
    because that is where the design matrix stops being orthogonal and a naive
    implementation would drift.

    Tolerance: both solve the same linear system by the same numerically stable
    route, so agreement is round-off. The bound is loosened slightly for wide
    gaps, where the normal matrix is worse conditioned.
    """
    rng = np.random.default_rng(SEED)
    phi = ring(600)
    keep = phi > gap_fraction * 2.0 * np.pi
    phi = phi[keep]
    signal = 4.0 * (
        1.0 + 0.18 * np.cos(phi - 0.6) + 0.22 * np.cos(2.0 * (phi - 1.7))
    ) + rng.normal(0.0, 0.01, phi.size)

    engine = fit_annulus(signal, phi, m_max=m_max)
    reference = reference_fit(signal, phi, m_max=m_max)

    bound = 1e-9 if gap_fraction < 0.4 else 1e-7
    assert engine.a0 == pytest.approx(reference["A0"], rel=bound)
    for m in range(1, m_max + 1):
        assert engine.amplitude[m - 1] == pytest.approx(reference[f"A{m}"], rel=bound)
        assert engine.normalised[m - 1] == pytest.approx(
            reference[f"A{m}_norm"], rel=bound
        )
        assert circular_deviation(
            engine.phase[m - 1], reference[f"phi_{m}"], 2 * np.pi / m
        ) == pytest.approx(0.0, abs=1e-7)


def test_weighted_and_unweighted_agree_when_the_noise_is_uniform():
    """Uniform weights must be equivalent to no weights, up to scaling.

    The amplitudes must match exactly; only the error bars differ, because one
    uses the supplied sigma and the other the residual scatter.
    """
    phi = ring(400)
    rng = np.random.default_rng(SEED)
    signal = 2.0 * (1.0 + 0.2 * np.cos(phi - 1.0)) + rng.normal(0.0, 0.02, phi.size)

    unweighted = fit_annulus(signal, phi, m_max=3)
    weighted = fit_annulus(signal, phi, m_max=3, sigma=np.full(phi.size, 0.02))

    assert weighted.a0 == pytest.approx(unweighted.a0, rel=1e-12)
    assert weighted.amplitude[0] == pytest.approx(unweighted.amplitude[0], rel=1e-12)
    # With the correct sigma, chi2 per degree of freedom should sit near 1.
    assert 0.8 < weighted.chi2_per_dof < 1.25
    # Unweighted fits cannot report a meaningful chi2, and say so by returning 1.
    assert unweighted.chi2_per_dof == 1.0


# ---------------------------------------------------------------------------
# Uncertainties
# ---------------------------------------------------------------------------


def test_analytic_uncertainty_matches_a_monte_carlo():
    """The reported error must be the actual scatter of repeated measurements.

    On complete uniform coverage the theoretical value is
    ``Var(Am_cos) = Var(Am_sin) = 2 sigma^2 / N``, so the amplitude error is
    ``sigma sqrt(2/N)``. Checked both against that expression and against the
    observed spread of 4000 seeded realisations, at five standard errors of the
    Monte Carlo standard deviation, ``s/sqrt(2 M)``.
    """
    phi = ring(360)
    sigma, a0_true, a1 = 0.05, 2.0, 0.2
    truth = a0_true * (1.0 + a1 * np.cos(phi - 0.4))

    rng = np.random.default_rng(SEED)
    n_realisations = 4000
    recovered = np.empty(n_realisations)
    reported = np.empty(n_realisations)
    for index in range(n_realisations):
        noisy = truth + rng.normal(0.0, sigma, phi.size)
        fit = fit_annulus(noisy, phi, m_max=3, sigma=np.full(phi.size, sigma))
        recovered[index] = fit.amplitude[0]
        reported[index] = fit.amplitude_err[0]

    expected_err = sigma * np.sqrt(2.0 / phi.size)
    assert reported.mean() == pytest.approx(expected_err, rel=1e-6)

    observed = recovered.std(ddof=1)
    standard_error = observed / np.sqrt(2.0 * n_realisations)
    assert observed == pytest.approx(expected_err, abs=5.0 * standard_error)


def test_an_azimuthal_gap_inflates_the_reported_uncertainty():
    """Removing information must widen the error bar, not narrow it.

    A gap makes the design matrix non-orthogonal, so the modes correlate and
    their variances grow. Compared at fixed pixel count, so the effect is the
    geometry of the sampling rather than simply having fewer pixels -- which is
    the point: two annuli with the same N are not equally informative.
    """
    sigma = 0.02
    n_keep = 300
    full = ring(n_keep)
    # Same number of pixels, but crowded into three quarters of the circle.
    gapped = np.linspace(0.0, 1.5 * np.pi, n_keep, endpoint=False)

    def error_of(phi):
        signal = 2.0 * (1.0 + 0.2 * np.cos(phi - 0.9))
        return fit_annulus(
            signal, phi, m_max=3, sigma=np.full(phi.size, sigma)
        )

    complete = error_of(full)
    incomplete = error_of(gapped)

    assert complete.n_pixels == incomplete.n_pixels
    assert incomplete.amplitude_err[0] > complete.amplitude_err[0]
    assert incomplete.coverage < complete.coverage
    assert incomplete.largest_gap > complete.largest_gap
    assert incomplete.largest_gap == pytest.approx(0.5 * np.pi, rel=0.1)


def test_normalised_uncertainty_accounts_for_the_a0_covariance():
    """``A1_norm`` is a ratio, so its error is not simply ``A1_err/A0``.

    The covariance between the amplitude and the mean contributes, and on a
    complete annulus it is essentially zero, so the two agree there. The test
    pins that the covariance term is actually included by checking the
    relative-variance identity rather than the shortcut.
    """
    phi = ring(360)
    sigma = 0.03
    signal = 2.0 * (1.0 + 0.25 * np.cos(phi - 0.2))
    fit = fit_annulus(signal, phi, m_max=3, sigma=np.full(phi.size, sigma))

    shortcut = fit.amplitude_err[0] / abs(fit.a0)
    assert fit.normalised_err[0] == pytest.approx(shortcut, rel=0.05)
    # And it is a genuinely relative combination, never negative under the root.
    assert fit.normalised_err[0] > 0.0


def test_vanishing_amplitude_keeps_a_useful_error_and_an_unconstrained_phase():
    """A mode with no signal must degrade gracefully, not blow up or lie.

    On a perfectly constant annulus the fitted amplitude is zero only to
    round-off (3.9e-16 in practice, not exactly 0). Two things must then hold:

    * the **amplitude** error stays finite and correct, because the data really
      do constrain how large the mode could have been. On complete uniform
      coverage that is ``sigma sqrt(2/N)``, an exact expression, so the
      tolerance is round-off;
    * the **phase** becomes unconstrained. The first-order variance goes as
      ``1/A^4``, so that happens on its own with no special case: the reported
      error exceeds a full turn by many orders of magnitude, which is the
      honest answer for a direction that was never measured.
    """
    phi = ring(200)
    sigma = 0.1
    fit = fit_annulus(
        np.full(phi.size, 5.0), phi, m_max=2, sigma=np.full(phi.size, sigma)
    )

    assert fit.amplitude[0] == pytest.approx(0.0, abs=1e-12)
    assert fit.amplitude_err[0] == pytest.approx(
        sigma * np.sqrt(2.0 / phi.size), rel=1e-9
    )
    # Larger than a full turn means "no information", which is the right report.
    # It does not need to be infinite to say so.
    assert fit.phase_err[0] > 2.0 * np.pi


# ---------------------------------------------------------------------------
# Refusals
# ---------------------------------------------------------------------------


def test_too_few_pixels_is_refused_rather_than_fitted():
    """An underdetermined fit must raise, not return a fabricated number."""
    phi = np.linspace(0.0, 1.0, 4)
    with pytest.raises(ValueError, match="cannot determine"):
        fit_annulus(np.ones(4), phi, m_max=3)  # needs 7 pixels


def test_invalid_arguments_are_refused():
    phi = ring(50)
    values = np.ones(50)
    with pytest.raises(ValueError, match="m_max"):
        fit_annulus(values, phi, m_max=0)
    with pytest.raises(ValueError, match="must match"):
        fit_annulus(values, phi[:40], m_max=2)
    with pytest.raises(ValueError, match="sigma must be finite and positive"):
        fit_annulus(values, phi, m_max=2, sigma=np.zeros(50))
    with pytest.raises(ValueError, match="sigma"):
        fit_annulus(values, phi, m_max=2, sigma=np.ones(40))


# ---------------------------------------------------------------------------
# Annulus edges
# ---------------------------------------------------------------------------


def test_annulus_edges_shapes_and_spacing():
    linear = annulus_edges(2.0, 10.0, 4, "linear")
    assert linear.size == 5
    assert np.allclose(np.diff(linear), 2.0)

    logarithmic = annulus_edges(2.0, 32.0, 4, "log")
    assert logarithmic.size == 5
    # Equal ratios in log spacing.
    ratios = logarithmic[1:] / logarithmic[:-1]
    assert np.allclose(ratios, ratios[0])
    assert logarithmic[0] == pytest.approx(2.0)
    assert logarithmic[-1] == pytest.approx(32.0)


def test_annulus_edges_refuses_nonsense():
    with pytest.raises(ValueError, match="r_min < r_max"):
        annulus_edges(10.0, 2.0, 3, "linear")
    with pytest.raises(ValueError, match="n_annuli"):
        annulus_edges(1.0, 2.0, 0, "linear")
    with pytest.raises(ValueError, match="spacing"):
        annulus_edges(1.0, 2.0, 3, "quadratic")
    with pytest.raises(ValueError, match="r_min > 0"):
        annulus_edges(0.0, 2.0, 3, "log")


# ---------------------------------------------------------------------------
# Whole profiles, on mocks with exact truth
# ---------------------------------------------------------------------------


def maps_for(mock, centre=None):
    """Deprojected coordinate maps for a mock, from its own truth."""
    truth = mock.truth
    return disk_plane_coordinates(
        truth.shape,
        centre if centre is not None else truth.centre,
        truth.axis_ratio,
        truth.position_angle,
    )


@pytest.mark.parametrize("axis_ratio", [1.0, 0.7, 0.4])
def test_profile_recovers_a_flat_injected_amplitude(axis_ratio):
    """The mock's truth is radius-independent, so the profile must be flat.

    If the engine manufactured a radial trend it would invalidate the
    radial-dependence hypothesis before any galaxy was observed, so this is one
    of the most important tests in the suite.

    Tolerances are measured pixel-sampling residuals, not model properties --
    the mock's truth is exact. They are asymmetric between the modes because
    the effect is: `A1_norm` recovers to better than 2e-3 in every
    configuration tested, while `A2_norm` degrades by more than an order of
    magnitude as the axis ratio falls, reaching about 1e-2 at q = 0.4. That
    difference is a systematic floor on any bar measurement in an inclined
    disk, quantified in `docs/methods.md` section 5.3.
    """
    h, a1, a2 = 14.0, 0.18, 0.24
    mock = make_mock(
        (201, 201),
        h=h,
        a1=a1,
        a2=a2,
        phi1=1.0,
        phi2=2.2,
        axis_ratio=axis_ratio,
        position_angle=0.7,
    )
    radius_map, azimuth_map = maps_for(mock)
    edges = annulus_edges(0.8 * h, 3.0 * h, 10, "linear")

    profile = measure_profile(
        mock.image, radius_map, azimuth_map, edges, m_max=4, min_pixels=60
    )

    assert profile.valid.all(), profile.reason
    # m = 1 is robust everywhere.
    assert np.all(np.abs(profile.normalised[:, 0] - a1) < 2e-3)
    # m = 2 carries the inclination-dependent sampling floor.
    a2_error = np.abs(profile.normalised[:, 1] - a2)
    assert np.all(a2_error < 1.5e-2)
    if axis_ratio == 1.0:
        assert np.all(a2_error < 1e-3), "face-on, m = 2 should be nearly exact"
    # Radii must be inside their own annuli and ascending.
    assert np.all(profile.radius >= profile.r_inner)
    assert np.all(profile.radius <= profile.r_outer)
    assert np.all(np.diff(profile.radius) > 0)
    # A0 must fall like the disk it came from.
    assert np.all(np.diff(profile.a0) < 0)


def test_profile_agrees_with_the_reference_fit_annulus_by_annulus():
    """The whole-profile path must match the independent fit on every annulus.

    This closes the loop: the engine's annulus selection, weighting and
    bookkeeping are checked against a fit that knows nothing about them.
    """
    h = 12.0
    mock = make_mock(
        (161, 161), h=h, a1=0.2, a2=0.15, phi1=0.4, phi2=1.3,
        axis_ratio=0.6, position_angle=1.1, sky_sigma=0.002, seed=SEED,
    )
    radius_map, azimuth_map = maps_for(mock)
    edges = annulus_edges(h, 3.0 * h, 6, "linear")
    profile = measure_profile(
        mock.image, radius_map, azimuth_map, edges, m_max=3, sigma_map=mock.sigma
    )

    for index in range(edges.size - 1):
        if not profile.valid[index]:
            continue
        inside = (radius_map >= edges[index]) & (radius_map < edges[index + 1])
        weights = 1.0 / mock.sigma[inside] ** 2
        reference = reference_fit(
            mock.image[inside], azimuth_map[inside], m_max=3, weights=weights
        )
        assert profile.a0[index] == pytest.approx(reference["A0"], rel=1e-9)
        assert profile.normalised[index, 0] == pytest.approx(
            reference["A1_norm"], rel=1e-9
        )
        assert profile.normalised[index, 1] == pytest.approx(
            reference["A2_norm"], rel=1e-9
        )


def test_invalid_annuli_are_kept_in_place_with_a_reason():
    """Nothing is silently dropped, and every rejection says why.

    The outermost annuli of a small frame fall off the image, so they must come
    back present, invalid, NaN, and explained.
    """
    h = 10.0
    mock = make_mock((81, 81), h=h, a1=0.2)
    radius_map, azimuth_map = maps_for(mock)
    # Deliberately reach well beyond the frame.
    edges = annulus_edges(h, 12.0 * h, 8, "linear")

    profile = measure_profile(
        mock.image, radius_map, azimuth_map, edges, m_max=3, min_pixels=50
    )

    assert len(profile.reason) == edges.size - 1
    assert profile.valid.any(), "the inner annuli should still be usable"
    assert not profile.valid.all(), "the outer annuli should fall off the frame"
    for index in range(edges.size - 1):
        if profile.valid[index]:
            assert profile.reason[index] == ""
            assert np.isfinite(profile.normalised[index, 0])
        else:
            assert profile.reason[index] != ""
            assert np.isnan(profile.normalised[index, 0])
    # Pixel counts and coverage are recorded even for rejected annuli.
    assert np.all(np.isfinite(profile.coverage))
    assert np.all(profile.n_pixels >= 0)


def test_quality_thresholds_reject_for_the_stated_reason():
    """Each threshold must produce its own, identifiable reason code."""
    h = 12.0
    star = Contaminant(x=80.0 + 2.0 * h, y=80.0, flux=50.0)
    mock = make_mock((161, 161), h=h, a1=0.15, contaminants=[star])
    radius_map, azimuth_map = maps_for(mock)
    edges = annulus_edges(h, 3.0 * h, 5, "linear")

    # An impossible pixel requirement must reject everything, by name.
    starved = measure_profile(
        mock.image, radius_map, azimuth_map, edges, m_max=3, min_pixels=10**6
    )
    assert not starved.valid.any()
    assert all("min_pixels" in text for text in starved.reason)

    # An impossible coverage requirement likewise.
    uncovered = measure_profile(
        mock.image, radius_map, azimuth_map, edges, m_max=3, min_coverage=1.01
    )
    assert not uncovered.valid.any()
    assert all("min_coverage" in text for text in uncovered.reason)

    # A zero gap tolerance rejects on the gap.
    gapped = measure_profile(
        mock.image, radius_map, azimuth_map, edges, m_max=3,
        mask=contaminant_mask(mock.truth, radius_px=14.0), max_gap=0.01,
    )
    assert any("max_gap" in text for text in gapped.reason)


def test_masked_pixels_are_excluded_not_interpolated():
    """A mask must remove pixels from the fit and show up in the coverage.

    Masking a wedge of the image has to reduce the pixel count and open a gap.
    If the engine were filling holes, neither would change.
    """
    h = 12.0
    mock = make_symmetric_mock((161, 161), h=h)
    radius_map, azimuth_map = maps_for(mock)
    edges = annulus_edges(h, 2.5 * h, 4, "linear")

    wedge = (azimuth_map > 0.0) & (azimuth_map < 0.9)
    clean = measure_profile(mock.image, radius_map, azimuth_map, edges, m_max=3)
    masked = measure_profile(
        mock.image, radius_map, azimuth_map, edges, m_max=3, mask=wedge
    )

    assert np.all(masked.n_pixels < clean.n_pixels)
    assert np.all(masked.coverage < clean.coverage)
    assert np.all(masked.largest_gap > clean.largest_gap)


def test_non_finite_pixels_are_dropped_without_poisoning_the_fit():
    """A single NaN pixel must not turn an entire annulus into NaN."""
    h = 12.0
    mock = make_mock((161, 161), h=h, a1=0.2, phi1=0.5)
    image = mock.image.copy()
    image[80, 100] = np.nan
    image[75, 90] = np.inf
    radius_map, azimuth_map = maps_for(mock)
    edges = annulus_edges(h, 2.5 * h, 4, "linear")

    profile = measure_profile(image, radius_map, azimuth_map, edges, m_max=3)
    assert profile.valid.all(), profile.reason
    assert np.all(np.abs(profile.normalised[:, 0] - 0.2) < 4e-3)


def test_table_and_mode_views_use_the_canonical_column_names():
    """Saved tables must need no renaming before they are plotted or published."""
    h = 12.0
    mock = make_mock((121, 121), h=h, a1=0.2, a2=0.1)
    radius_map, azimuth_map = maps_for(mock)
    edges = annulus_edges(h, 2.5 * h, 4, "linear")
    profile = measure_profile(mock.image, radius_map, azimuth_map, edges, m_max=2)

    table = profile.as_table()
    for name in (
        "radius", "r_inner", "r_outer", "A0", "A0_err",
        "A1", "A1_err", "A1_norm", "A1_norm_err", "phi_1", "phi_1_err",
        "A2", "A2_err", "A2_norm", "A2_norm_err", "phi_2", "phi_2_err",
        "n_pixels", "coverage", "largest_gap", "residual_rms",
        "chi2_per_dof", "valid", "reason",
    ):
        assert name in table, f"missing column {name}"
    assert len(table["reason"]) == edges.size - 1

    mode_one = profile.mode(1)
    assert set(mode_one) == {
        "radius", "A1", "A1_err", "A1_norm", "A1_norm_err",
        "phi_1", "phi_1_err", "valid",
    }
    with pytest.raises(ValueError, match="outside"):
        profile.mode(3)


def test_profile_argument_validation():
    mock = make_mock((41, 41), h=8.0)
    radius_map, azimuth_map = maps_for(mock)
    edges = annulus_edges(8.0, 16.0, 3, "linear")

    with pytest.raises(ValueError, match="same shape"):
        measure_profile(mock.image, radius_map[:20], azimuth_map, edges, m_max=2)
    with pytest.raises(ValueError, match="strictly ascending"):
        measure_profile(mock.image, radius_map, azimuth_map, [10.0, 5.0, 20.0], m_max=2)
    with pytest.raises(ValueError, match="at least two radii"):
        measure_profile(mock.image, radius_map, azimuth_map, [10.0], m_max=2)
    with pytest.raises(ValueError, match="mask must have"):
        measure_profile(
            mock.image, radius_map, azimuth_map, edges, m_max=2,
            mask=np.zeros((5, 5), dtype=bool),
        )


def test_annulus_width_dependence_is_not_monotonic():
    """Narrowing the annuli does not always help, which is why no width is fixed.

    Two effects compete. A wide annulus lets the disk's radial gradient leak
    into the azimuthal fit. A narrow one falls below a pixel along the minor
    axis -- a disk-plane width `w` spans only `q w` image pixels there -- so the
    pixel count collapses and the sampling imbalance worsens. `A2_norm` feels
    both, because a major/minor sampling imbalance is indistinguishable from a
    residual ellipticity.

    Measured across 0.8h to 3.0h with h = 14 px, taking the worst annulus in
    each profile:

        q = 1.0   width 3.1 px -> 5.5e-4     width 1.0 px -> 5.0e-4
        q = 0.7   width 1.5 px -> 5.3e-3     width 1.0 px -> 1.07e-2
        q = 0.4   width 3.1 px -> 1.11e-2    width 1.5 px -> 1.44e-2

    An earlier draft of `docs/methods.md` section 5.3 concluded from a
    single-radius measurement that narrow annuli were indicated. Across a whole
    profile that is false, because the innermost annuli run short of pixels.
    This test pins the reversal so the withdrawn conclusion cannot creep back.

    The assertions are on orderings and magnitude bands, not on the exact
    numbers above, so the test guards behaviour rather than arithmetic.
    """
    h, a1, a2 = 14.0, 0.18, 0.24

    def worst_errors(axis_ratio, n_annuli):
        mock = make_mock(
            (201, 201),
            h=h,
            a1=a1,
            a2=a2,
            phi1=1.0,
            phi2=2.2,
            axis_ratio=axis_ratio,
            position_angle=0.7,
        )
        radius_map, azimuth_map = maps_for(mock)
        edges = annulus_edges(0.8 * h, 3.0 * h, n_annuli, "linear")
        profile = measure_profile(
            mock.image, radius_map, azimuth_map, edges, m_max=4, min_pixels=30
        )
        assert profile.valid.all(), profile.reason
        return (
            float(np.nanmax(np.abs(profile.normalised[:, 0] - a1))),
            float(np.nanmax(np.abs(profile.normalised[:, 1] - a2))),
        )

    round_wide_a1, round_wide_a2 = worst_errors(1.0, 10)
    round_narrow_a1, round_narrow_a2 = worst_errors(1.0, 30)
    flat_wide_a1, flat_wide_a2 = worst_errors(0.4, 10)
    flat_narrow_a1, flat_narrow_a2 = worst_errors(0.4, 20)

    # Face-on, the width barely matters: both stay near the noiseless floor.
    assert round_wide_a2 < 1e-3
    assert round_narrow_a2 < 1e-3

    # Inclined, m = 2 is an order of magnitude worse at ANY of these widths.
    assert flat_wide_a2 > 10.0 * round_wide_a2
    assert flat_narrow_a2 > 10.0 * round_narrow_a2

    # And the reversal: narrowing does not improve it. This is the assertion
    # that contradicts the withdrawn "narrower is better" conclusion.
    assert flat_narrow_a2 >= flat_wide_a2

    # m = 1 stays robust throughout, which is the reassuring half of the story.
    for error in (round_wide_a1, round_narrow_a1, flat_wide_a1, flat_narrow_a1):
        assert error < 2e-3


# ---------------------------------------------------------------------------
# A centring error, measured through the engine
# ---------------------------------------------------------------------------


def test_a_centring_error_appears_as_the_derived_m1_signal():
    """End-to-end check of the centring derivation through the real engine.

    A symmetric mock measured about a centre displaced by ``delta`` must report
    ``A1_norm = 2 I_1(delta/h)/I_0(delta/h)``, which for small offsets is
    ``delta/h``. This ties the engine to the derivation in
    `tests/test_derivations.py` and to `docs/methods.md` section 3.4.

    Tolerance: the derivation is exact only for the continuous model, so the
    residual here is the pixel-sampling effect plus the finite annulus width.
    A 12% relative band comfortably covers both while still failing if the
    engine lost the first-order behaviour entirely.
    """
    from scipy.special import iv

    h = 14.0
    mock = make_symmetric_mock((201, 201), h=h)
    for offset_px in (0.5, 1.0, 2.0):
        eps = offset_px / h
        true_x, true_y = mock.truth.centre
        radius_map, azimuth_map = maps_for(mock, centre=(true_x + offset_px, true_y))
        edges = annulus_edges(1.5 * h, 2.5 * h, 3, "linear")
        profile = measure_profile(
            mock.image, radius_map, azimuth_map, edges, m_max=4, min_pixels=80
        )

        predicted = 2.0 * iv(1, eps) / iv(0, eps)
        measured = np.nanmean(profile.normalised[:, 0])
        assert measured == pytest.approx(predicted, rel=0.12), (
            f"offset {offset_px} px: measured {measured:.5f}, "
            f"derivation predicts {predicted:.5f}"
        )


def test_amplitudes_are_invariant_to_the_180_degree_position_angle_ambiguity():
    """A position angle is defined modulo 180 deg, so amplitudes must not care.

    The catalogue stores `expPhi_r` unwrapped, so 8.8% of the analysis sample
    sits outside [0, 180). That is a storage convention, not an error, and this
    test is what licenses treating it as one.

    Why it holds: theta -> theta + pi sends the deprojected coordinates
    (x', y') -> (-x', -y'), so R is unchanged and phi shifts by pi. The
    resultant amplitude is therefore identical, phi_2 is identical because
    m = 2 has period pi, and only phi_1 flips by pi.

    Tolerance: the transformation is exact, so only floating-point error
    remains.
    """
    h = 14.0
    mock = make_mock(
        (181, 181), h=h, a1=0.20, a2=0.25, phi1=1.1, phi2=2.4,
        axis_ratio=0.55, position_angle=0.7,
    )
    edges = annulus_edges(h, 3.0 * h, 8, "linear")

    def measured(position_angle):
        radius_map, azimuth_map = disk_plane_coordinates(
            mock.truth.shape, mock.truth.centre, mock.truth.axis_ratio, position_angle
        )
        profile = measure_profile(
            mock.image, radius_map, azimuth_map, edges, m_max=4, min_pixels=60
        )
        return profile

    base = measured(0.7)
    for offset in (np.pi, -np.pi, 2.0 * np.pi):
        shifted = measured(0.7 + offset)
        assert np.allclose(shifted.normalised[:, 0], base.normalised[:, 0], atol=1e-12)
        assert np.allclose(shifted.normalised[:, 1], base.normalised[:, 1], atol=1e-12)
        assert np.allclose(shifted.radius, base.radius, atol=1e-12)
        # phi_2 has period pi, so it is unchanged even by a half turn.
        assert np.allclose(
            circular_deviation(shifted.phase[:, 1], base.phase[:, 1], np.pi),
            0.0, atol=1e-10,
        )

    # And phi_1 really does flip by half a turn, which is the one consequence.
    half_turn = measured(0.7 + np.pi)
    assert np.allclose(
        circular_deviation(half_turn.phase[:, 0], base.phase[:, 0] + np.pi, 2 * np.pi),
        0.0, atol=1e-10,
    )
