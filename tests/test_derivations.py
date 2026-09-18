"""Executable checks of the derivations that `docs/methods.md` rests on.

Each test corresponds to a numbered claim in the methods document, and each
tolerance is derived from theory rather than chosen to make the test pass. The
justification is stated next to every tolerance; where a tolerance is the
truncation error of a series, the omitted leading term is written down.

Claims tested
-------------
1. The Fourier coefficients of ``exp(-eps cos phi)`` are the modified Bessel
   functions used in the centring derivation (methods sec. 3.4).
2. The reference Fourier fit recovers exactly injected amplitudes and phases
   (methods sec. 5.1, sec. 8.1).
3. A centre offset ``delta`` in an exponential disk of scale length ``h`` gives
   ``A1_norm = 2 I_1(delta/h) / I_0(delta/h)`` (methods sec. 3.4).
4. That expression reduces to ``delta/h`` with relative error ``eps^2/8``
   (methods sec. 3.4).
5. The same offset fakes m = 2 only at second order, ``A2_norm ~ eps^2/4``
   (methods sec. 3.4).
6. ``E[A^2] = A_true^2 + 2 sigma^2``, exactly (methods sec. 7.2).
7. A zero-amplitude signal measured with noise returns
   ``E[A] = sigma sqrt(pi/2)``, not zero (methods sec. 7.2).
8. Neither analytic noise-bias correction is adequate, in the directions
   predicted by theory (methods sec. 7.3, decision RD8).
9. ``tan(theta_p) = 1 / (d phi_2 / d ln R)`` for a logarithmic spiral
   (methods sec. 6).

Conventions follow RD9: ``A0`` is the azimuthal mean, ``Am_cos``/``Am_sin`` the
fitted coefficients, ``Am = hypot(Am_cos, Am_sin)`` the resultant, and
``Am_norm = Am/A0`` the normalised amplitude. Angles are radians. Intensities
are in arbitrary linear units, since every quantity tested here is a ratio.

Monte Carlo tests use a fixed seed, so they are deterministic: a failure is a
real failure, never a random one.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.special import iv

#: Fixed seed for every Monte Carlo test in this module.
SEED = 20261208

#: Azimuthal samples per ring. The integrands here are analytic and periodic,
#: for which the uniform trapezoid rule converges exponentially, so this many
#: points reaches double precision.
N_PHI = 4096


# ---------------------------------------------------------------------------
# Reference implementations
# ---------------------------------------------------------------------------
# These are deliberately independent of `disk_fourier.fourier`, which does not
# exist yet. Their purpose is to validate the mathematics of the derivations.
# When the pipeline engine is built it must be cross-checked against these, so
# that the engine is never tested only against itself.


def fit_fourier(values, phi, m_max, weights=None):
    """Weighted least-squares Fourier fit of one annulus (reference version).

    Fits ``I(phi) = A0 + sum_m [Am_cos cos(m phi) + Am_sin sin(m phi)]`` by
    ordinary or weighted linear least squares, exactly as methods sec. 5.2
    specifies.

    Parameters
    ----------
    values : array
        Intensities at the sampled azimuths.
    phi : array
        Azimuths in radians.
    m_max : int
        Highest mode fitted. Modes above the science modes are included so
        that unmodelled power cannot alias into m = 1 and m = 2.
    weights : array, optional
        Inverse variances. Uniform weighting if omitted.

    Returns
    -------
    dict
        ``A0``, and for each mode ``Am_cos``, ``Am_sin``, ``Am``, ``Am_norm``
        and ``phi_m``, keyed as e.g. ``"A1_norm"``.
    """
    columns = [np.ones_like(phi)]
    for m in range(1, m_max + 1):
        columns.append(np.cos(m * phi))
        columns.append(np.sin(m * phi))
    design = np.column_stack(columns)

    if weights is None:
        coefficients, *_ = np.linalg.lstsq(design, values, rcond=None)
    else:
        root_w = np.sqrt(weights)
        coefficients, *_ = np.linalg.lstsq(
            design * root_w[:, None], values * root_w, rcond=None
        )

    out = {"A0": coefficients[0]}
    for m in range(1, m_max + 1):
        cos_coefficient = coefficients[2 * m - 1]
        sin_coefficient = coefficients[2 * m]
        amplitude = np.hypot(cos_coefficient, sin_coefficient)
        out[f"A{m}_cos"] = cos_coefficient
        out[f"A{m}_sin"] = sin_coefficient
        out[f"A{m}"] = amplitude
        out[f"A{m}_norm"] = amplitude / coefficients[0]
        # Phase of the mode maximum, wrapped into [0, 2 pi / m).
        phase = np.arctan2(sin_coefficient, cos_coefficient) / m
        out[f"phi_{m}"] = phase % (2 * np.pi / m)
    return out


def exponential_disk_ring(radius, scale_length, offset, n_phi=N_PHI):
    """Sample an exponential disk on a ring drawn about a displaced centre.

    The disk ``I(r) = exp(-r / scale_length)`` is centred at the true centre.
    The ring of the given ``radius`` is centred ``offset`` away from it along
    ``+x``, which is the situation of methods sec. 3.4. No ``R >> delta``
    approximation is made here: the true radius of every sample point is
    computed exactly, so this function can falsify the derivation.
    """
    phi = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    true_radius = np.hypot(radius * np.cos(phi) + offset, radius * np.sin(phi))
    return phi, np.exp(-true_radius / scale_length)


def bessel_amplitude_ratio(m, eps):
    """``2 I_m(eps) / I_0(eps)`` -- the leading centring term for mode m."""
    return 2.0 * iv(m, eps) / iv(0, eps)


def offset_a2_norm(eps, radius, scale_length):
    """Predicted ``A2_norm`` from a centre offset, including the ring-curvature term.

    The step ``r ~ R + delta cos(phi)`` drops ``(delta^2/2R) sin^2(phi)``, which
    carries m = 2 power at the same ``O(eps^2)`` as ``2 I_2(eps)/I_0(eps)``.
    Keeping it (methods sec. 3.4) gives

        A2_norm = 2 I_2(eps)/I_0(eps) + delta^2 / (4 R h)

    The dropped term has no m = 1 content, which is why ``A1_norm`` needs no
    such correction.
    """
    offset = eps * scale_length
    return bessel_amplitude_ratio(2, eps) + offset**2 / (4.0 * radius * scale_length)


def circular_deviation(measured, expected, period):
    """Smallest signed difference between two angles of the given period.

    Needed because a phase is only defined modulo its period: a true phase of
    0 can come back as ``2 pi`` after wrapping, which is correct but compares
    badly against ``0``.
    """
    return (measured - expected + period / 2.0) % period - period / 2.0


# ---------------------------------------------------------------------------
# Claim 1 -- the Bessel generating function behind the centring derivation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("eps", [0.01, 0.05, 0.1, 0.2, 0.4])
@pytest.mark.parametrize("m", [1, 2, 3, 4])
def test_bessel_generating_function_coefficients(eps, m):
    """``exp(-eps cos phi) = I_0(eps) + 2 sum_m (-1)^m I_m(eps) cos(m phi)``.

    This is the identity the centring derivation applies term by term, so it
    is checked directly by quadrature rather than assumed.

    Tolerance: the uniform trapezoid rule is spectrally accurate for analytic
    periodic integrands, so with N_PHI samples the quadrature error is far
    below double precision; 1e-12 leaves room only for floating-point
    round-off in the sum.
    """
    phi = np.linspace(0.0, 2.0 * np.pi, N_PHI, endpoint=False)
    signal = np.exp(-eps * np.cos(phi))

    mean = signal.mean()
    cos_coefficient = 2.0 * np.mean(signal * np.cos(m * phi))

    assert mean == pytest.approx(iv(0, eps), abs=1e-12)
    assert cos_coefficient == pytest.approx(2.0 * (-1) ** m * iv(m, eps), abs=1e-12)


# ---------------------------------------------------------------------------
# Claim 2 -- the reference fit is exact on the validation mock
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("a1", "a2", "phi1", "phi2"),
    [
        (0.10, 0.00, 0.0, 0.0),
        (0.00, 0.25, 0.0, 0.0),
        (0.15, 0.30, 0.7, 2.1),
        (0.05, 0.05, 3.0, 1.0),
    ],
)
def test_reference_fit_recovers_injected_amplitudes_exactly(a1, a2, phi1, phi2):
    """The mock of methods sec. 8.1 has closed-form truth, and it must be hit.

    For ``I = A0 [1 + a1 cos(phi - phi1) + a2 cos(2 (phi - phi2))]`` the
    azimuthal mean of the bracket is exactly 1, because both cosines integrate
    to zero. So ``A1_norm = a1`` and ``A2_norm = a2`` exactly, for any radius.

    Tolerance: the noiseless signal lies exactly in the column space of the
    design matrix, so the least-squares residual is zero and only
    floating-point error remains. 1e-12 is round-off, not physics. A percent
    level discrepancy here would be a bug in the fit, not a tolerance to widen.
    """
    phi = np.linspace(0.0, 2.0 * np.pi, N_PHI, endpoint=False)
    a0_true = 3.7  # arbitrary; every tested quantity is a ratio
    signal = a0_true * (
        1.0 + a1 * np.cos(phi - phi1) + a2 * np.cos(2.0 * (phi - phi2))
    )

    fit = fit_fourier(signal, phi, m_max=4)

    assert fit["A0"] == pytest.approx(a0_true, abs=1e-12)
    assert fit["A1_norm"] == pytest.approx(a1, abs=1e-12)
    assert fit["A2_norm"] == pytest.approx(a2, abs=1e-12)
    # Phases are only defined when the corresponding amplitude is non-zero, and
    # only modulo their period (2 pi / m), hence the circular comparison.
    if a1 > 0:
        assert circular_deviation(fit["phi_1"], phi1, 2 * np.pi) == pytest.approx(
            0.0, abs=1e-10
        )
    if a2 > 0:
        assert circular_deviation(fit["phi_2"], phi2, np.pi) == pytest.approx(
            0.0, abs=1e-10
        )
    # Modes that were not injected must come back at round-off, confirming the
    # design matrix does not leak power between modes on complete coverage.
    assert fit["A3_norm"] == pytest.approx(0.0, abs=1e-12)
    assert fit["A4_norm"] == pytest.approx(0.0, abs=1e-12)


# ---------------------------------------------------------------------------
# Claim 3 -- centre offset reproduces the exact Bessel expression
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("eps", [0.01, 0.02, 0.05, 1.0 / 12.0, 0.1, 0.2, 0.4])
def test_centre_offset_matches_bessel_expression(eps):
    """``A1_norm = 2 I_1(delta/h) / I_0(delta/h)`` for a displaced ring.

    Tolerance. The derivation drops terms beyond ``r ~ R + delta cos(phi)``.
    Expanding the exact radius,

        r = R sqrt(1 + 2u cos phi + u^2)
          = R + delta cos(phi) + (delta^2 / 2R) sin^2(phi) + O(u^3),

    with ``u = delta/R``. The first neglected term carries ``sin^2(phi)``,
    i.e. only m = 0 and m = 2 power, so it does not bias m = 1 directly; it
    reaches ``A1_norm`` through ``A0`` at order ``delta^2 / (R h)``. Measuring
    at ``R = 20 h`` therefore leaves a relative error of order
    ``eps^2 / 20``, and the bound below is that with room to spare.
    """
    scale_length = 1.0
    radius = 20.0 * scale_length
    offset = eps * scale_length

    phi, values = exponential_disk_ring(radius, scale_length, offset)
    fit = fit_fourier(values, phi, m_max=6)

    predicted = bessel_amplitude_ratio(1, eps)
    neglected = eps**2 * scale_length / radius  # order of the dropped term
    assert fit["A1_norm"] == pytest.approx(predicted, rel=max(neglected, 1e-9))


def test_centre_offset_relation_holds_at_small_radii_too():
    """The ``R >> delta`` condition is far weaker than it looks.

    Because the leading neglected term is purely m = 0 and m = 2 (see above),
    the m = 1 relation survives well inside one scale length. This test pins
    that down so a future change to the annulus construction cannot quietly
    break it: the relative departure must stay below ``C delta^2 / (R h)``
    with ``C`` of order unity.
    """
    scale_length = 1.0
    eps = 1.0 / 12.0
    offset = eps * scale_length
    predicted = bessel_amplitude_ratio(1, eps)

    for radius_over_h in (0.5, 1.0, 2.0, 5.0, 10.0):
        radius = radius_over_h * scale_length
        phi, values = exponential_disk_ring(radius, scale_length, offset)
        fit = fit_fourier(values, phi, m_max=6)
        bound = 2.0 * offset**2 / (radius * scale_length)
        assert abs(fit["A1_norm"] / predicted - 1.0) < bound, (
            f"R/h={radius_over_h}: departure exceeded the O(delta^2/(R h)) bound"
        )


# ---------------------------------------------------------------------------
# Claim 4 -- the linear approximation and its error term
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("eps", [0.01, 0.02, 0.05, 0.1, 0.15])
def test_linear_approximation_error_is_eps_squared_over_eight(eps):
    """``2 I_1(eps)/I_0(eps) = eps (1 - eps^2/8 + eps^4/48 - ...)``.

    Derived from the series ``I_0(z) = 1 + z^2/4 + z^4/64 + ...`` and
    ``I_1(z) = (z/2)(1 + z^2/8 + z^4/192 + ...)``. The relative error of using
    ``delta/h`` in place of the exact expression is therefore
    ``eps^2/8 - eps^4/48``, which is what justifies calling ``A1_norm ~ delta/h``
    a first-order result.

    Tolerance: the omitted term in the bracket is ``O(eps^6)`` with a
    coefficient below unity (the pattern of denominators is 8, 48, ...), so
    ``eps**6`` is a safe bound. Restricted to ``eps <= 0.15`` so that the bound
    stays small compared with the ``eps^2/8`` term actually being tested.
    """
    exact = bessel_amplitude_ratio(1, eps)
    relative_error = (eps - exact) / eps
    predicted = eps**2 / 8.0 - eps**4 / 48.0

    assert relative_error == pytest.approx(predicted, abs=eps**6)
    # And the sign: the exact value is always below the linear approximation.
    assert exact < eps


def test_one_pixel_centring_error_is_as_large_as_the_signal():
    """The quantitative warning in methods sec. 3.4, as a test.

    For ``h = 12 px`` a one-pixel centring error produces an m = 1 amplitude
    comparable to the median lopsidedness Reichard et al. (2008) report for
    well-resolved galaxies (0.12), i.e. a 1 px mistake is a ~100% error. The
    assertion is deliberately loose -- it guards the order of magnitude, which
    is the thing that matters for the pipeline's centring requirement.
    """
    eps = 1.0 / 12.0
    faked = bessel_amplitude_ratio(1, eps)
    assert 0.05 < faked < 0.12
    # Sub-pixel centring is what makes the measurement possible at all:
    # a tenth of a pixel drops the spurious signal by an order of magnitude.
    assert bessel_amplitude_ratio(1, eps / 10.0) < 0.01


# ---------------------------------------------------------------------------
# Claim 5 -- the same offset fakes m = 2 only at second order
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("radius_over_h", [10.0, 20.0, 50.0, 100.0])
@pytest.mark.parametrize("eps", [0.02, 0.05, 0.1, 0.2])
def test_centre_offset_fakes_m2_only_at_second_order(eps, radius_over_h):
    """``A2_norm = 2 I_2(eps)/I_0(eps) + delta^2/(4 R h) -> (eps^2/4)(1 + h/R)``.

    Since both terms are ``O(eps^2)``, a centring error contaminates m = 2 only
    quadratically. That is why lopsidedness is the fragile measurement and the
    bar measurement is comparatively forgiving -- an asymmetry of the method,
    not of the galaxies.

    The second term comes from the ring-curvature piece of the radius expansion
    and is *not* optional: leaving it out under-predicts ``A2_norm`` by a factor
    ``(1 + h/R)``, which is 10% at ``R = 10h``. The first version of
    methods sec. 3.4 omitted it and this test is what found that.

    Tolerance: the next m = 2 correction enters at relative order
    ``eps^2 (h/R)^2`` (the ``O(u^3)`` term in the radius expansion carries only
    m = 1 and m = 3 power, so there is no ``O(u^3)`` m = 2 contribution). The
    bound allows an order-unity coefficient on that.
    """
    scale_length = 1.0
    radius = radius_over_h * scale_length
    phi, values = exponential_disk_ring(radius, scale_length, eps * scale_length)
    fit = fit_fourier(values, phi, m_max=6)

    predicted = offset_a2_norm(eps, radius, scale_length)
    bound = eps**2 * (scale_length / radius) ** 2
    assert fit["A2_norm"] == pytest.approx(predicted, rel=max(bound, 1e-9))

    # Leading-order form, and the factor the naive expression misses.
    assert predicted == pytest.approx(
        (eps**2 / 4.0) * (1.0 + scale_length / radius), abs=eps**4
    )
    # Second order really is much smaller than first order.
    assert predicted < 0.3 * bessel_amplitude_ratio(1, eps)


@pytest.mark.parametrize("eps", [0.05, 0.1, 0.2])
def test_bessel_only_m2_expression_is_insufficient(eps):
    """Guard against regressing to the Bessel-only m = 2 expression.

    If someone reinstates ``A2_norm = 2 I_2(eps)/I_0(eps)`` alone, this fails.
    The shortfall is the ``delta^2/(4 R h)`` term, i.e. a relative factor
    ``h/R``, so at ``R = 10h`` the naive expression is 10% low -- far outside
    the measurement's own precision.
    """
    scale_length = 1.0
    radius = 10.0 * scale_length
    phi, values = exponential_disk_ring(radius, scale_length, eps * scale_length)
    fit = fit_fourier(values, phi, m_max=6)

    bessel_only = bessel_amplitude_ratio(2, eps)
    shortfall = fit["A2_norm"] / bessel_only - 1.0
    assert shortfall == pytest.approx(scale_length / radius, rel=0.05)


# ---------------------------------------------------------------------------
# Claim 6 -- the exact noise identity for a positive-definite amplitude
# ---------------------------------------------------------------------------

#: Monte Carlo sample size. Large enough that the tolerances below, which are
#: multiples of the analytic standard error, are tight fractions of the value.
N_MC = 400_000

#: Monte Carlo assertions are made at five standard errors. With a fixed seed
#: this is deterministic, so it is a regression bound rather than a p-value.
N_SIGMA = 5.0


@pytest.mark.parametrize(
    ("a_true", "sigma"),
    [(0.0, 0.02), (0.02, 0.02), (0.05, 0.02), (0.10, 0.02), (0.10, 0.05), (0.30, 0.02)],
)
def test_amplitude_squared_noise_identity(a_true, sigma):
    """``E[A^2] = A_true^2 + 2 sigma^2`` for ``A = hypot(c, s)``.

    Derivation: ``E[c^2] = c_true^2 + Var(c)`` and likewise for ``s``, so with
    ``Var(c) = Var(s) = sigma^2`` the identity is exact -- no small-noise
    expansion, and valid at ``A_true = 0``.

    Tolerance: ``A^2/sigma^2`` is non-central chi-square with 2 degrees of
    freedom and non-centrality ``A_true^2/sigma^2``, whose variance is
    ``4 sigma^4 + 4 sigma^2 A_true^2``. The standard error of the Monte Carlo
    mean is therefore ``sqrt(4 sigma^4 + 4 sigma^2 A_true^2) / sqrt(N_MC)``,
    and the test allows five of them.
    """
    rng = np.random.default_rng(SEED)
    cos_coefficient = rng.normal(a_true, sigma, N_MC)
    sin_coefficient = rng.normal(0.0, sigma, N_MC)
    amplitude_squared = cos_coefficient**2 + sin_coefficient**2

    expected = a_true**2 + 2.0 * sigma**2
    variance = 4.0 * sigma**4 + 4.0 * sigma**2 * a_true**2
    standard_error = np.sqrt(variance / N_MC)

    assert amplitude_squared.mean() == pytest.approx(
        expected, abs=N_SIGMA * standard_error
    )


def test_zero_signal_returns_a_positive_amplitude():
    """With no signal at all, ``E[A] = sigma sqrt(pi/2)``, not zero.

    When ``A_true = 0`` the amplitude is Rayleigh distributed, so its mean is
    ``sigma sqrt(pi/2) ~ 1.2533 sigma`` and its variance ``sigma^2 (2 - pi/2)``.
    This is the whole reason the null in RD8 is calibrated rather than assumed:
    a perfectly symmetric galaxy does not measure as symmetric.

    Tolerance: five standard errors of the Rayleigh mean.
    """
    sigma = 0.02
    rng = np.random.default_rng(SEED)
    amplitude = np.hypot(
        rng.normal(0.0, sigma, N_MC), rng.normal(0.0, sigma, N_MC)
    )

    expected = sigma * np.sqrt(np.pi / 2.0)
    standard_error = np.sqrt(sigma**2 * (2.0 - np.pi / 2.0) / N_MC)

    assert amplitude.mean() == pytest.approx(expected, abs=N_SIGMA * standard_error)
    # The bias is a substantial fraction of the amplitudes we care about.
    assert expected > 0.2 * 0.1


# ---------------------------------------------------------------------------
# Claim 8 -- neither analytic correction works, in the predicted directions
# ---------------------------------------------------------------------------


def test_analytic_noise_bias_corrections_both_fail_as_predicted():
    """The evidence behind decision RD8, as directional assertions.

    Two corrections are in circulation for the positive-definite bias:

    * Reichard et al. (2008) Eq. 2, ``sqrt(<a>^2 - (delta<a>)^2)``, applied to
      the radial mean with ``delta<a>`` the error **on the mean**. Averaging N
      annuli divides the variance by N but leaves the per-annulus bias intact,
      so subtracting the variance of the mean can only remove a small fraction
      of it -- of order ``1/N``. It must therefore still be biased high.
    * Per-annulus ``sqrt(A^2 - 2 sigma^2)``. The quantity ``A^2 - 2 sigma^2``
      is unbiased for ``A_true^2``, but the square root of an unbiased
      estimator is not unbiased for the square root (Jensen's inequality,
      ``E[sqrt(X)] <= sqrt(E[X])``), so at good signal-to-noise this must
      overshoot into a *negative* bias.

    Both claims are directional and follow from theory, so they are asserted
    as signs and bounds rather than as remembered percentages.
    """
    rng = np.random.default_rng(SEED)
    n_realisations = 20_000
    n_annuli = 12
    a_true, sigma = 0.10, 0.02

    coefficients_cos = rng.normal(a_true, sigma, (n_realisations, n_annuli))
    coefficients_sin = rng.normal(0.0, sigma, (n_realisations, n_annuli))
    per_annulus = np.hypot(coefficients_cos, coefficients_sin)

    raw_mean = per_annulus.mean(axis=1)
    raw_bias = raw_mean.mean() - a_true

    error_on_mean = per_annulus.std(axis=1, ddof=1) / np.sqrt(n_annuli)
    reichard = np.sqrt(np.clip(raw_mean**2 - error_on_mean**2, 0.0, None))
    reichard_bias = reichard.mean() - a_true

    debiased = np.sqrt(np.clip(per_annulus**2 - 2.0 * sigma**2, 0.0, None))
    debiased_bias = debiased.mean(axis=1).mean() - a_true

    # The raw amplitude is biased high, as claim 6 requires.
    assert raw_bias > 0.0

    # Reichard Eq. 2 stays biased high, and removes at most of order 1/N of it.
    assert reichard_bias > 0.0
    assert (raw_bias - reichard_bias) < raw_bias * (2.0 / n_annuli)

    # The per-annulus correction overshoots into a negative bias (Jensen).
    assert debiased_bias < 0.0

    # Neither is small compared with the other's failure: they bracket the
    # truth rather than converging on it, which is the argument for RD8.
    assert reichard_bias > 0.0 > debiased_bias


def test_zero_truth_defeats_both_analytic_corrections():
    """At ``A_true = 0`` both corrections still report a detection.

    This is the case H1 has to survive, and it is why the null is empirical.
    """
    rng = np.random.default_rng(SEED)
    n_realisations, n_annuli = 20_000, 12
    sigma = 0.05

    per_annulus = np.hypot(
        rng.normal(0.0, sigma, (n_realisations, n_annuli)),
        rng.normal(0.0, sigma, (n_realisations, n_annuli)),
    )
    raw_mean = per_annulus.mean(axis=1)
    error_on_mean = per_annulus.std(axis=1, ddof=1) / np.sqrt(n_annuli)
    reichard = np.sqrt(np.clip(raw_mean**2 - error_on_mean**2, 0.0, None)).mean()
    debiased = np.sqrt(
        np.clip(per_annulus**2 - 2.0 * sigma**2, 0.0, None)
    ).mean(axis=1).mean()

    # Both remain well above zero, so neither can define a detection threshold.
    assert reichard > 0.5 * sigma
    assert debiased > 0.0


# ---------------------------------------------------------------------------
# Claim 9 -- pitch angle from the m = 2 phase gradient
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("pitch_angle_deg", [5.0, 10.0, 20.0, 30.0, 45.0, 60.0])
def test_pitch_angle_from_m2_phase_gradient(pitch_angle_deg):
    """``tan(theta_p) = 1 / (d phi_2 / d ln R)``.

    A logarithmic spiral is ``r = a exp(b phi)``, whose pitch angle satisfies
    ``tan(theta_p) = (dr/dphi)/r = b``. Along an arm ``phi = (ln r - ln a)/b``,
    so the phase of the m = 2 maximum obeys ``d phi_2 / d ln R = 1/b``.

    Tolerance: the phase is exactly linear in ``ln R`` by construction and the
    gradient is obtained by an exact linear fit, so only floating-point error
    remains; 1e-10 degrees is round-off.
    """
    b = np.tan(np.deg2rad(pitch_angle_deg))
    ln_radius = np.linspace(np.log(1.0), np.log(4.0), 200)
    phase_m2 = ln_radius / b  # phase of the m = 2 maximum along the arm

    gradient = np.polyfit(ln_radius, phase_m2, 1)[0]
    recovered_deg = np.rad2deg(np.arctan(1.0 / gradient))

    assert recovered_deg == pytest.approx(pitch_angle_deg, abs=1e-10)


def test_a_bar_has_zero_phase_gradient_and_radial_pitch():
    """A bar holds ``phi_2`` constant, so the pitch angle degenerates to 90 deg.

    This is the correct limit -- a bar is a radial structure -- and it is the
    reason phase constancy, not amplitude, is what distinguishes a bar from a
    two-armed spiral (methods sec. 6, following Aguerri et al. 2009).
    """
    ln_radius = np.linspace(np.log(1.0), np.log(4.0), 200)
    phase_m2 = np.full_like(ln_radius, 1.234)  # constant phase: a bar

    gradient = np.polyfit(ln_radius, phase_m2, 1)[0]
    assert abs(gradient) < 1e-12

    # 1/gradient diverges, so the pitch angle tends to 90 degrees.
    recovered_deg = np.rad2deg(np.arctan(1.0 / np.maximum(abs(gradient), 1e-300)))
    assert recovered_deg == pytest.approx(90.0, abs=1e-6)
