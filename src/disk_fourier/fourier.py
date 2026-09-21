"""Azimuthal Fourier decomposition of a galaxy image.

WHAT THIS CALCULATES
    For each annulus in deprojected radius, the coefficients of

        I(R, phi) = A0(R) + sum_{m=1..M} [ Am_cos(R) cos(m phi)
                                          + Am_sin(R) sin(m phi) ]

    together with the resultant amplitudes, phases, normalised amplitudes and
    their uncertainties, returned as a radial profile table.

WHY
    This is the project's measurement. `A1_norm = A1/A0` is the lopsidedness
    that the m = 1 hypotheses test, and `A2_norm` is the bisymmetric amplitude
    that traces bars and two-armed spirals. Everything upstream exists to make
    this fit meaningful, and everything downstream is a summary of its output.

THE ESTIMATOR, AND WHY IT IS LEAST SQUARES ON PIXELS
    For the `N` unmasked pixels of one annulus, with intensities `y`,
    deprojected azimuths `phi` and per-pixel variances `sigma^2`, the design
    matrix has rows

        X_i = [1, cos(phi_i), sin(phi_i), ..., cos(M phi_i), sin(M phi_i)]

    with `p = 2M + 1` columns, and weights `W = diag(1/sigma^2)`. Then

        theta_hat      = (X^T W X)^-1 X^T W y
        Cov(theta_hat) = (X^T W X)^-1

    A discrete Fourier transform would need complete, uniformly sampled
    azimuthal coverage. Masked stars, frame edges and the non-uniform pixel
    mapping produced by deprojection all violate that, and filling the gaps to
    make a transform possible means inventing light exactly where the mask says
    there is no information. Weighted least squares is defined on whatever
    pixels survive, propagates the real pixel noise, and returns a covariance
    matrix that records what the gaps cost.

WHY THE COVARIANCE IS NEVER ASSUMED DIAGONAL
    With complete uniform coverage and uniform weights, `X^T W X` is diagonal
    and `Var(Am_cos) = Var(Am_sin) = 2 sigma^2 / N` with zero covariance. With
    an azimuthal gap it is not: the modes become correlated, their variances
    inflate, and power leaks between them. So the full matrix is used
    throughout, and the reported uncertainty depends on the mask -- which is a
    direct argument for calibrating the detection null per galaxy rather than
    from a formula.

ASSUMPTIONS
    1. Within an annulus the intrinsic radial variation of `I` is small
       compared with the azimuthal variation being fitted. Narrower annuli
       improve this but reduce `N` and inflate the uncertainties. There is no
       default width here for that reason: it is a systematic to be chosen on
       synthetic data, not inherited.
    2. Pixel noise is independent and Gaussian with known variance. Correlated
       noise -- from the background model, or from a PSF wider than the annulus
       -- is not represented, and is handled by the per-galaxy Monte Carlo
       instead.
    3. The deprojection is correct. An error in `q` or the position angle
       appears here as a spurious m = 2 signal.
    4. `m_max` is large enough that unmodelled higher modes do not alias into
       m = 1 and m = 2. This is why modes above the science modes are fitted
       even though they are not reported as science.

    A caution that follows from the algebra, not from taste: the first-order
    uncertainties below assume the amplitude is large compared with its error.
    They are unreliable exactly where it matters, at low significance, which
    is what the empirical null exists to handle.

UNITS AND CONVENTIONS
    Radii are in pixels, angles in radians, intensities in whatever linear flux
    unit the image carries. Amplitude names follow the project convention:
    `A0`, `Am_cos`, `Am_sin`, `Am = hypot(Am_cos, Am_sin)` and
    `Am_norm = Am/A0`. Phases are the phase of the mode maximum, wrapped into
    `[0, 2 pi / m)`. In masks, True means masked.

HOW UNCERTAINTY IS ESTIMATED
    By first-order propagation from `Cov(theta_hat)`; see
    `docs/methods.md` section 7.1 for the expressions.

HOW THIS IS VALIDATED
    `tests/test_fourier.py` checks it against closed-form signals, against the
    deliberately independent reference fit in `tests/test_derivations.py`, and
    on generated mocks whose truth is known exactly. It is never checked only
    against itself.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Literal, Sequence

import numpy as np

__all__ = [
    "AnnulusFit",
    "FourierProfile",
    "fit_annulus",
    "annulus_edges",
    "measure_profile",
]


# ---------------------------------------------------------------------------
# One annulus
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class AnnulusFit:
    """Result of fitting a single annulus.

    Attributes
    ----------
    a0, a0_err : float
        Azimuthal mean intensity and its uncertainty.
    amplitude, amplitude_err : ndarray, shape (m_max,)
        Resultant amplitudes ``Am`` for m = 1..m_max, and their uncertainties.
    normalised, normalised_err : ndarray, shape (m_max,)
        ``Am_norm = Am/A0`` and its uncertainty, which includes the covariance
        between ``Am`` and ``A0``.
    phase, phase_err : ndarray, shape (m_max,)
        Phase of each mode maximum, in ``[0, 2 pi / m)``, and its uncertainty.
    cos_coefficient, sin_coefficient : ndarray, shape (m_max,)
        The fitted coefficients themselves.
    covariance : ndarray, shape (2 m_max + 1, 2 m_max + 1)
        Full parameter covariance, ordered
        ``[A0, A1_cos, A1_sin, ..., AM_cos, AM_sin]``.
    n_pixels : int
        Unmasked pixels used.
    coverage : float
        Fraction of azimuth occupied, from an azimuthal histogram.
    largest_gap : float
        Largest contiguous empty azimuthal span, in radians.
    residual_rms : float
        Root mean square of the weighted residual, in image units.
    chi2_per_dof : float
        Weighted chi-square per degree of freedom. Near 1 when the supplied
        variances describe the scatter; far from 1 means the noise model is
        wrong or the model is incomplete.
    """

    a0: float
    a0_err: float
    amplitude: np.ndarray
    amplitude_err: np.ndarray
    normalised: np.ndarray
    normalised_err: np.ndarray
    phase: np.ndarray
    phase_err: np.ndarray
    cos_coefficient: np.ndarray
    sin_coefficient: np.ndarray
    covariance: np.ndarray
    n_pixels: int
    coverage: float
    largest_gap: float
    residual_rms: float
    chi2_per_dof: float


def _azimuthal_coverage(phi: np.ndarray, n_bins: int) -> tuple[float, float]:
    """Fraction of azimuth occupied, and the largest contiguous empty span.

    Both are computed from a histogram of the sampled azimuths. The gap is
    tracked separately from the total coverage because a single wide hole
    biases a mode far more than the same number of pixels missing in scattered
    slivers -- Reichard et al. (2008) make the same point about the m = 1 phase
    needing to wrap part of the way around the galaxy.

    The span search wraps around ``2 pi``, since azimuth is periodic.
    """
    if phi.size == 0:
        return 0.0, 2.0 * np.pi
    counts, _ = np.histogram(np.mod(phi, 2.0 * np.pi), bins=n_bins, range=(0.0, 2.0 * np.pi))
    occupied = counts > 0
    coverage = float(occupied.mean())
    if occupied.all():
        return coverage, 0.0
    if not occupied.any():
        return 0.0, 2.0 * np.pi

    # Longest run of empty bins on the circle: double the array so a run that
    # straddles the wrap point appears contiguously, then cap at n_bins.
    doubled = np.concatenate([occupied, occupied])
    longest = current = 0
    for filled in doubled:
        current = 0 if filled else current + 1
        longest = max(longest, current)
    longest = min(longest, n_bins)
    return coverage, float(longest) * 2.0 * np.pi / n_bins


def fit_annulus(
    values: np.ndarray,
    phi: np.ndarray,
    m_max: int,
    *,
    sigma: np.ndarray | None = None,
    coverage_bins: int = 36,
) -> AnnulusFit:
    """Fit one annulus by weighted linear least squares.

    Parameters
    ----------
    values : ndarray
        Pixel intensities of the unmasked pixels in this annulus.
    phi : ndarray
        Their deprojected azimuths, in radians.
    m_max : int
        Highest mode to fit. Must be at least 1. Fit modes above the science
        modes so unmodelled power cannot alias into m = 1 and m = 2.
    sigma : ndarray, optional
        Per-pixel standard deviations. Uniform weighting if omitted, in which
        case the returned uncertainties are scaled by the residual scatter
        instead, and `chi2_per_dof` is 1 by construction.
    coverage_bins : int
        Azimuthal bins used to compute `coverage` and `largest_gap`.

    Returns
    -------
    AnnulusFit

    Raises
    ------
    ValueError
        If `m_max` is below 1, the inputs disagree in length, or there are
        fewer pixels than free parameters -- in which case the fit is not
        determined and returning a number would be worse than refusing.
    """
    if m_max < 1:
        raise ValueError(f"m_max must be at least 1, got {m_max}")
    values = np.asarray(values, dtype=float)
    phi = np.asarray(phi, dtype=float)
    if values.shape != phi.shape:
        raise ValueError(f"values {values.shape} and phi {phi.shape} must match")

    n_parameters = 2 * m_max + 1
    n_pixels = values.size
    if n_pixels < n_parameters:
        raise ValueError(
            f"{n_pixels} pixels cannot determine {n_parameters} parameters "
            f"(m_max={m_max}); the annulus is unusable and must be flagged, "
            "not fitted"
        )

    columns = [np.ones_like(phi)]
    for m in range(1, m_max + 1):
        columns.append(np.cos(m * phi))
        columns.append(np.sin(m * phi))
    design = np.column_stack(columns)

    if sigma is None:
        weights = np.ones_like(values)
        weights_given = False
    else:
        sigma = np.asarray(sigma, dtype=float)
        if sigma.shape != values.shape:
            raise ValueError(f"sigma {sigma.shape} must match values {values.shape}")
        if np.any(sigma <= 0) or not np.all(np.isfinite(sigma)):
            raise ValueError("sigma must be finite and positive everywhere")
        weights = 1.0 / sigma**2
        weights_given = True

    # Solve the weighted normal equations. Scaling the rows by sqrt(w) turns
    # the weighted problem into an ordinary one, which lstsq handles stably.
    root_w = np.sqrt(weights)
    scaled_design = design * root_w[:, None]
    scaled_values = values * root_w
    parameters, *_ = np.linalg.lstsq(scaled_design, scaled_values, rcond=None)

    normal_matrix = scaled_design.T @ scaled_design
    try:
        covariance = np.linalg.inv(normal_matrix)
    except np.linalg.LinAlgError as error:  # pragma: no cover - degenerate input
        raise ValueError(
            "the normal matrix is singular, so the azimuthal sampling does not "
            "constrain every mode; the annulus must be flagged"
        ) from error

    residual = values - design @ parameters
    degrees_of_freedom = max(n_pixels - n_parameters, 1)
    chi2 = float(np.sum(weights * residual**2))
    chi2_per_dof = chi2 / degrees_of_freedom

    if not weights_given:
        # Without a supplied noise model the only available error estimate is
        # the observed scatter, so the covariance is scaled by it. This makes
        # chi2_per_dof exactly 1, which is why it carries no information here.
        covariance = covariance * chi2_per_dof
        chi2_per_dof = 1.0

    a0 = float(parameters[0])
    a0_variance = float(covariance[0, 0])

    amplitude = np.empty(m_max)
    amplitude_err = np.empty(m_max)
    normalised = np.empty(m_max)
    normalised_err = np.empty(m_max)
    phase = np.empty(m_max)
    phase_err = np.empty(m_max)
    cos_coefficient = np.empty(m_max)
    sin_coefficient = np.empty(m_max)

    for m in range(1, m_max + 1):
        index_cos, index_sin = 2 * m - 1, 2 * m
        cos_value = float(parameters[index_cos])
        sin_value = float(parameters[index_sin])
        cos_coefficient[m - 1] = cos_value
        sin_coefficient[m - 1] = sin_value

        var_cos = float(covariance[index_cos, index_cos])
        var_sin = float(covariance[index_sin, index_sin])
        cov_cos_sin = float(covariance[index_cos, index_sin])

        resultant = float(np.hypot(cos_value, sin_value))
        amplitude[m - 1] = resultant
        phase[m - 1] = float(np.arctan2(sin_value, cos_value) / m) % (2.0 * np.pi / m)

        if resultant > 0.0:
            # Var(A) = [c^2 Var(c) + s^2 Var(s) + 2 c s Cov(c,s)] / A^2
            amplitude_variance = (
                cos_value**2 * var_cos
                + sin_value**2 * var_sin
                + 2.0 * cos_value * sin_value * cov_cos_sin
            ) / resultant**2
            # Var(phi_m) = [s^2 Var(c) + c^2 Var(s) - 2 c s Cov(c,s)] / (m^2 A^4)
            phase_variance = (
                sin_value**2 * var_cos
                + cos_value**2 * var_sin
                - 2.0 * cos_value * sin_value * cov_cos_sin
            ) / (m**2 * resultant**4)
        else:
            # A degenerate point: the amplitude is exactly zero, so its
            # direction is undefined and the phase has no meaning. Report the
            # isotropic error on the amplitude and no phase information.
            amplitude_variance = 0.5 * (var_cos + var_sin)
            phase_variance = np.inf
        amplitude_err[m - 1] = float(np.sqrt(max(amplitude_variance, 0.0)))
        phase_err[m - 1] = float(np.sqrt(phase_variance))

        if a0 != 0.0:
            normalised[m - 1] = resultant / a0
            # Cov(Am, A0) = [c Cov(c,A0) + s Cov(s,A0)] / Am
            if resultant > 0.0:
                cov_amplitude_a0 = (
                    cos_value * float(covariance[index_cos, 0])
                    + sin_value * float(covariance[index_sin, 0])
                ) / resultant
            else:
                cov_amplitude_a0 = 0.0
            # Relative variances add, minus twice the relative covariance.
            relative_variance = (
                amplitude_variance / resultant**2 if resultant > 0.0 else np.inf
            )
            if np.isfinite(relative_variance):
                relative_variance += a0_variance / a0**2
                relative_variance -= 2.0 * cov_amplitude_a0 / (resultant * a0)
                normalised_err[m - 1] = float(
                    abs(normalised[m - 1]) * np.sqrt(max(relative_variance, 0.0))
                )
            else:
                normalised_err[m - 1] = float(np.sqrt(amplitude_variance) / abs(a0))
        else:
            normalised[m - 1] = np.nan
            normalised_err[m - 1] = np.nan

    coverage, largest_gap = _azimuthal_coverage(phi, coverage_bins)

    return AnnulusFit(
        a0=a0,
        a0_err=float(np.sqrt(max(a0_variance, 0.0))),
        amplitude=amplitude,
        amplitude_err=amplitude_err,
        normalised=normalised,
        normalised_err=normalised_err,
        phase=phase,
        phase_err=phase_err,
        cos_coefficient=cos_coefficient,
        sin_coefficient=sin_coefficient,
        covariance=covariance,
        n_pixels=int(n_pixels),
        coverage=coverage,
        largest_gap=largest_gap,
        residual_rms=float(np.sqrt(np.mean(residual**2))),
        chi2_per_dof=float(chi2_per_dof),
    )


# ---------------------------------------------------------------------------
# Annuli
# ---------------------------------------------------------------------------


def annulus_edges(
    r_min: float,
    r_max: float,
    n_annuli: int,
    spacing: Literal["linear", "log"],
) -> np.ndarray:
    """Return `n_annuli + 1` annulus edges in deprojected radius.

    There is deliberately no default spacing or count. The annulus width is a
    measured systematic, not a matter of convention: `docs/methods.md` section
    5.3 shows the `A2_norm` bias growing from 2.4e-3 to 9.5e-3 when the width
    doubles at an axis ratio of 0.4, because a disk-plane annulus of width `w`
    spans only `q w` image pixels along the minor axis. The caller must choose,
    and the choice must be justified on synthetic data.

    Logarithmic spacing follows Reichard et al. (2008); linear spacing is
    closer to Zaritsky et al. (2013). Both are offered because the comparison
    between them is itself a sensitivity test.
    """
    if not 0.0 <= r_min < r_max:
        raise ValueError(f"need 0 <= r_min < r_max, got r_min={r_min}, r_max={r_max}")
    if n_annuli < 1:
        raise ValueError(f"n_annuli must be at least 1, got {n_annuli}")
    if spacing == "linear":
        return np.linspace(r_min, r_max, n_annuli + 1)
    if spacing == "log":
        if r_min <= 0.0:
            raise ValueError("logarithmic spacing needs r_min > 0")
        return np.geomspace(r_min, r_max, n_annuli + 1)
    raise ValueError(f"spacing must be 'linear' or 'log', got {spacing!r}")


# ---------------------------------------------------------------------------
# A radial profile
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class FourierProfile:
    """Radial profiles of the Fourier decomposition.

    Every array is indexed by annulus, in the order the edges were given.
    Invalid annuli are kept in place with NaN measurements and a reason code,
    never dropped: a profile with holes is informative, a silently shortened
    one is not.

    Attributes
    ----------
    m_max : int
    radius : ndarray
        Area-weighted mean deprojected radius of the pixels actually used, or
        the geometric centre of the annulus when it has none.
    r_inner, r_outer : ndarray
        The annulus edges.
    a0, a0_err : ndarray
    amplitude, amplitude_err : ndarray, shape (n_annuli, m_max)
    normalised, normalised_err : ndarray, shape (n_annuli, m_max)
    phase, phase_err : ndarray, shape (n_annuli, m_max)
    n_pixels : ndarray of int
    coverage, largest_gap, residual_rms, chi2_per_dof : ndarray
    valid : ndarray of bool
    reason : list of str
        Empty string where valid, otherwise why the annulus was rejected.
    """

    m_max: int
    radius: np.ndarray
    r_inner: np.ndarray
    r_outer: np.ndarray
    a0: np.ndarray
    a0_err: np.ndarray
    amplitude: np.ndarray
    amplitude_err: np.ndarray
    normalised: np.ndarray
    normalised_err: np.ndarray
    phase: np.ndarray
    phase_err: np.ndarray
    n_pixels: np.ndarray
    coverage: np.ndarray
    largest_gap: np.ndarray
    residual_rms: np.ndarray
    chi2_per_dof: np.ndarray
    valid: np.ndarray
    reason: list[str]

    def mode(self, m: int) -> dict[str, np.ndarray]:
        """Columns for a single mode, keyed by the project's column names."""
        if not 1 <= m <= self.m_max:
            raise ValueError(f"mode {m} outside 1..{self.m_max}")
        index = m - 1
        return {
            "radius": self.radius,
            f"A{m}": self.amplitude[:, index],
            f"A{m}_err": self.amplitude_err[:, index],
            f"A{m}_norm": self.normalised[:, index],
            f"A{m}_norm_err": self.normalised_err[:, index],
            f"phi_{m}": self.phase[:, index],
            f"phi_{m}_err": self.phase_err[:, index],
            "valid": self.valid,
        }

    def as_table(self) -> dict[str, np.ndarray | list[str]]:
        """Flat column mapping, ready to become a DataFrame or FITS table.

        Column names are the project's canonical ones, so a saved table needs
        no renaming before it is plotted or published.
        """
        table: dict[str, np.ndarray | list[str]] = {
            "radius": self.radius,
            "r_inner": self.r_inner,
            "r_outer": self.r_outer,
            "A0": self.a0,
            "A0_err": self.a0_err,
            "n_pixels": self.n_pixels,
            "coverage": self.coverage,
            "largest_gap": self.largest_gap,
            "residual_rms": self.residual_rms,
            "chi2_per_dof": self.chi2_per_dof,
            "valid": self.valid,
            "reason": self.reason,
        }
        for m in range(1, self.m_max + 1):
            index = m - 1
            table[f"A{m}"] = self.amplitude[:, index]
            table[f"A{m}_err"] = self.amplitude_err[:, index]
            table[f"A{m}_norm"] = self.normalised[:, index]
            table[f"A{m}_norm_err"] = self.normalised_err[:, index]
            table[f"phi_{m}"] = self.phase[:, index]
            table[f"phi_{m}_err"] = self.phase_err[:, index]
        return table


def measure_profile(
    image: np.ndarray,
    radius_map: np.ndarray,
    azimuth_map: np.ndarray,
    edges: Sequence[float] | np.ndarray,
    m_max: int,
    *,
    sigma_map: np.ndarray | None = None,
    mask: np.ndarray | None = None,
    min_pixels: int | None = None,
    min_coverage: float | None = None,
    max_gap: float | None = None,
    coverage_bins: int = 36,
) -> FourierProfile:
    """Fit every annulus of one image and return the radial profiles.

    Geometry is supplied as precomputed maps rather than as `q` and a position
    angle, so that this function does exactly one thing and the deprojection
    stays testable on its own. Build the maps with
    :func:`disk_fourier.synthetic.disk_plane_coordinates`, or with the
    equivalent from the geometry step.

    Parameters
    ----------
    image : ndarray
        Background-subtracted intensities.
    radius_map, azimuth_map : ndarray
        Deprojected radius and azimuth of every pixel, same shape as `image`.
    edges : sequence of float
        Annulus edges in deprojected radius, ascending, length `n_annuli + 1`.
        Use :func:`annulus_edges`.
    m_max : int
        Highest mode fitted.
    sigma_map : ndarray, optional
        Per-pixel standard deviations. Strongly preferred: without it the
        uncertainties come from the residual scatter and `chi2_per_dof` carries
        no information.
    mask : ndarray of bool, optional
        True where masked. Masked pixels are dropped from the fit, never
        interpolated over.
    min_pixels, min_coverage, max_gap : optional
        Quality thresholds. An annulus failing any of them is marked invalid
        with a reason code, and its measurements are NaN. Passing none of them
        applies no quality cut beyond the algebraic minimum of `2 m_max + 1`
        pixels. There are no defaults, for the same reason the annulus width
        has none.
    coverage_bins : int
        Azimuthal bins for the coverage and gap statistics.

    Returns
    -------
    FourierProfile
    """
    image = np.asarray(image, dtype=float)
    radius_map = np.asarray(radius_map, dtype=float)
    azimuth_map = np.asarray(azimuth_map, dtype=float)
    if radius_map.shape != image.shape or azimuth_map.shape != image.shape:
        raise ValueError("image, radius_map and azimuth_map must have the same shape")
    if sigma_map is not None:
        sigma_map = np.asarray(sigma_map, dtype=float)
        if sigma_map.shape != image.shape:
            raise ValueError("sigma_map must have the same shape as image")
    if mask is None:
        usable = np.ones(image.shape, dtype=bool)
    else:
        mask = np.asarray(mask, dtype=bool)
        if mask.shape != image.shape:
            raise ValueError("mask must have the same shape as image")
        usable = ~mask
    usable &= np.isfinite(image)
    if sigma_map is not None:
        usable &= np.isfinite(sigma_map) & (sigma_map > 0)

    edges = np.asarray(edges, dtype=float)
    if edges.ndim != 1 or edges.size < 2:
        raise ValueError("edges must be a 1-D sequence of at least two radii")
    if np.any(np.diff(edges) <= 0):
        raise ValueError("edges must be strictly ascending")
    n_annuli = edges.size - 1

    radius = np.full(n_annuli, np.nan)
    a0 = np.full(n_annuli, np.nan)
    a0_err = np.full(n_annuli, np.nan)
    amplitude = np.full((n_annuli, m_max), np.nan)
    amplitude_err = np.full((n_annuli, m_max), np.nan)
    normalised = np.full((n_annuli, m_max), np.nan)
    normalised_err = np.full((n_annuli, m_max), np.nan)
    phase = np.full((n_annuli, m_max), np.nan)
    phase_err = np.full((n_annuli, m_max), np.nan)
    n_pixels = np.zeros(n_annuli, dtype=int)
    coverage = np.full(n_annuli, np.nan)
    largest_gap = np.full(n_annuli, np.nan)
    residual_rms = np.full(n_annuli, np.nan)
    chi2_per_dof = np.full(n_annuli, np.nan)
    valid = np.zeros(n_annuli, dtype=bool)
    reason: list[str] = []

    algebraic_minimum = 2 * m_max + 1

    for index in range(n_annuli):
        inner, outer = edges[index], edges[index + 1]
        inside = usable & (radius_map >= inner) & (radius_map < outer)
        count = int(inside.sum())
        n_pixels[index] = count
        radius[index] = (
            float(radius_map[inside].mean()) if count else 0.5 * (inner + outer)
        )

        # Coverage is informative even for a rejected annulus, so record it
        # before deciding validity.
        if count:
            annulus_coverage, annulus_gap = _azimuthal_coverage(
                azimuth_map[inside], coverage_bins
            )
            coverage[index] = annulus_coverage
            largest_gap[index] = annulus_gap
        else:
            coverage[index] = 0.0
            largest_gap[index] = 2.0 * np.pi

        if count < algebraic_minimum:
            reason.append(f"n_pixels={count} < {algebraic_minimum} required by m_max")
            continue
        if min_pixels is not None and count < min_pixels:
            reason.append(f"n_pixels={count} < min_pixels={min_pixels}")
            continue
        if min_coverage is not None and coverage[index] < min_coverage:
            reason.append(f"coverage={coverage[index]:.3f} < min_coverage={min_coverage}")
            continue
        if max_gap is not None and largest_gap[index] > max_gap:
            reason.append(
                f"largest_gap={largest_gap[index]:.3f} rad > max_gap={max_gap}"
            )
            continue

        try:
            fit = fit_annulus(
                image[inside],
                azimuth_map[inside],
                m_max,
                sigma=None if sigma_map is None else sigma_map[inside],
                coverage_bins=coverage_bins,
            )
        except ValueError as error:
            reason.append(f"fit failed: {error}")
            continue

        a0[index] = fit.a0
        a0_err[index] = fit.a0_err
        amplitude[index] = fit.amplitude
        amplitude_err[index] = fit.amplitude_err
        normalised[index] = fit.normalised
        normalised_err[index] = fit.normalised_err
        phase[index] = fit.phase
        phase_err[index] = fit.phase_err
        residual_rms[index] = fit.residual_rms
        chi2_per_dof[index] = fit.chi2_per_dof
        valid[index] = True
        reason.append("")

    return FourierProfile(
        m_max=m_max,
        radius=radius,
        r_inner=edges[:-1].copy(),
        r_outer=edges[1:].copy(),
        a0=a0,
        a0_err=a0_err,
        amplitude=amplitude,
        amplitude_err=amplitude_err,
        normalised=normalised,
        normalised_err=normalised_err,
        phase=phase,
        phase_err=phase_err,
        n_pixels=n_pixels,
        coverage=coverage,
        largest_gap=largest_gap,
        residual_rms=residual_rms,
        chi2_per_dof=chi2_per_dof,
        valid=valid,
        reason=reason,
    )
