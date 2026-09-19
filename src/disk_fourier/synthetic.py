"""Synthetic disk galaxies with exactly known non-axisymmetric structure.

WHAT THIS CALCULATES
    Images of a model disk whose m = 1 and m = 2 Fourier amplitudes are set by
    the caller, together with the per-pixel uncertainty map, a mask, and the
    exact input parameters.

WHY
    The measurement this project reports is a ratio of Fourier amplitudes, and
    nothing about a real galaxy tells us what that ratio truly is. The only way
    to show the pipeline works is to inject a known amplitude and recover it.
    Everything here exists to make the recovery quantity

        Delta A_m = A_m(measured) - A_m(injected)

    computable without human judgement.

THE MODEL, AND WHY ITS TRUTH IS EXACT
    In the plane of the disk,

        I(R, phi) = I0 exp(-R/h)
                    * [ 1 + a1 cos(phi - phi1) + a2 cos(2 (phi - phi2)) ]

    Both cosines integrate to zero over a full circle, so the azimuthal mean of
    the bracket is exactly 1. Therefore, for the continuous model,

        A0(R) = I0 exp(-R/h),   A1_norm(R) = a1,   A2_norm(R) = a2

    exactly, and independently of R. This is not an approximation, and it is
    the reason this particular model is the right validation target: any
    departure the pipeline reports is pipeline error, not model mismatch.

    That statement applies to the *continuous, unprojected, unconvolved* model.
    Projection, PSF convolution, pixellation and noise each change what is
    recoverable, and measuring those changes is the point of the validation
    experiments. So the truth recorded here is always the **injected** value,
    and the departure from it is the result, never an error in the mock.

ASSUMPTIONS AND APPROXIMATIONS, ALL DELIBERATE
    1. The disk is infinitesimally thin and intrinsically circular. Projection
       is therefore an exact compression of the minor axis by the observed axis
       ratio q, which the deprojection in `docs/methods.md` section 4.3 exactly
       inverts. This is why the mock is parameterised by **q, not inclination**:
       q is what the geometry actually depends on, it makes the mock exactly
       invertible, and it keeps a thin/thick-disk mismatch out of the
       inclination experiment. The consequence is that these mocks cannot test
       thick-disk deprojection error (`docs/methods.md` section 11, item 2).
    2. Pixels are sampled at their centres by default, i.e. the pixel value is
       the continuous model evaluated at the pixel centre rather than
       integrated over the pixel area. Pass `oversample > 1` to integrate on a
       finer grid and block-average instead; the difference is itself a
       measurable systematic.
    3. The PSF is a circular Gaussian, specified by its FWHM in pixels. Real
       SDSS PSFs are better described by a Moffat profile, so a supplied kernel
       is also accepted.
    4. Noise is Gaussian, with a constant sky term and an optional
       signal-dependent term. It is added *after* convolution, because
       detector noise is not smeared by the atmosphere.
    5. Contaminants are added *before* convolution, so a point source comes out
       of the generator shaped like the PSF, which is what a real star looks
       like.

    Nothing here has a physically motivated default. Scale lengths, axis
    ratios, PSF widths and noise levels are all required arguments, because the
    ranges worth sweeping should be drawn from the real sample's distribution
    rather than invented here.

UNITS AND CONVENTIONS
    Lengths are in pixels. Angles are in radians. Intensities are in arbitrary
    linear flux units per pixel; every quantity this project reports is a
    ratio, so the absolute scale never matters.

    Arrays are indexed ``[y, x]`` and are meant to be displayed with
    ``origin="lower"``. The position angle is the major-axis angle in the image
    frame, counter-clockwise from ``+x``, matching ``theta`` in
    `docs/methods.md` section 4.3.

    In masks, **True means masked**, i.e. excluded from any fit. This matches
    ``numpy.ma`` and ``photutils``.

HOW UNCERTAINTY IS REPRESENTED
    The returned sigma map is the standard deviation actually used to draw the
    noise, so the weights a fitter derives from it are correct by construction.
    That makes the mock a test of the fitter's error propagation as well as of
    its amplitudes.

HOW THIS IS VALIDATED
    `tests/test_synthetic.py` asserts the closed-form truth above, that the
    sky-to-disk transform is the exact inverse of the forward projection, and
    that each optional effect is off when not requested. It also records a
    sampling systematic the mocks revealed: at low axis ratio a wide annulus
    spans less than a pixel along the minor axis, which biases `A2_norm` by
    up to 1e-2 while leaving `A1_norm` an order of magnitude more robust. See
    `docs/methods.md` section 5.3.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Literal, Sequence

import numpy as np
from scipy.signal import fftconvolve

__all__ = [
    "Contaminant",
    "MockTruth",
    "Mock",
    "FWHM_TO_SIGMA",
    "disk_plane_coordinates",
    "project_to_sky",
    "intrinsic_brightness",
    "gaussian_psf_kernel",
    "make_mock",
    "make_symmetric_mock",
    "contaminant_mask",
]

#: A circular Gaussian of full width at half maximum W has standard deviation
#: W / (2 sqrt(2 ln 2)). Written out so the number is never a magic constant.
FWHM_TO_SIGMA = 1.0 / (2.0 * np.sqrt(2.0 * np.log(2.0)))


# ---------------------------------------------------------------------------
# Truth records
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Contaminant:
    """A foreground source added to the scene before PSF convolution.

    Parameters
    ----------
    x, y : float
        Position in pixels, in array coordinates.
    flux : float
        Total flux, in the same arbitrary units as the disk.
    fwhm_px : float
        Intrinsic FWHM in pixels. ``0.0`` makes it a point source, which after
        convolution looks exactly like the PSF -- i.e. like a star. A non-zero
        value gives an extended contaminant, such as a projected companion.
    """

    x: float
    y: float
    flux: float
    fwhm_px: float = 0.0


@dataclass(frozen=True)
class MockTruth:
    """Exact input parameters of a mock, carried alongside its image.

    Every field is what was *injected*. The recovery quantities in
    `docs/methods.md` section 8.2 are differences against these values.
    """

    # --- injected structure, in the plane of the disk ---
    i0: float
    h: float
    a1: float
    a2: float
    phi1: float
    phi2: float

    # --- geometry as seen on the sky ---
    axis_ratio: float
    position_angle: float
    centre_x: float
    centre_y: float

    # --- observing conditions ---
    shape: tuple[int, int]
    psf_fwhm_px: float | None
    sky_sigma: float
    gain: float | None
    oversample: int
    seed: int | None
    contaminants: tuple[Contaminant, ...] = field(default_factory=tuple)

    @property
    def a1_norm_true(self) -> float:
        """Exact ``A1_norm`` of the continuous, unconvolved model: ``a1``."""
        return self.a1

    @property
    def a2_norm_true(self) -> float:
        """Exact ``A2_norm`` of the continuous, unconvolved model: ``a2``."""
        return self.a2

    @property
    def centre(self) -> tuple[float, float]:
        """True centre as ``(x, y)`` in pixels."""
        return (self.centre_x, self.centre_y)


@dataclass(frozen=True)
class Mock:
    """A generated mock: the image, its uncertainty, its mask, and its truth."""

    image: np.ndarray
    sigma: np.ndarray
    mask: np.ndarray
    truth: MockTruth

    def with_mask(self, mask: np.ndarray) -> "Mock":
        """Return a copy carrying a different mask, leaving the image alone.

        Used by the contamination experiment, which measures the same image
        under correct and deliberately imperfect masking.
        """
        if mask.shape != self.image.shape:
            raise ValueError(f"mask shape {mask.shape} != image shape {self.image.shape}")
        return replace(self, mask=np.asarray(mask, dtype=bool))


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------


def disk_plane_coordinates(
    shape: tuple[int, int],
    centre: tuple[float, float],
    axis_ratio: float,
    position_angle: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Map every pixel of an image onto disk-plane radius and azimuth.

    This is the deprojection of `docs/methods.md` section 4.3, applied pixel by
    pixel:

        x'  =  dx cos(theta) + dy sin(theta)
        y'  = -dx sin(theta) + dy cos(theta)
        y'' =  y' / q
        R   =  hypot(x', y''),    phi = atan2(y'', x')

    The minor-axis coordinate is divided by the **observed axis ratio** q, never
    by ``cos i`` (decision RD10).

    Parameters
    ----------
    shape : (ny, nx)
    centre : (x, y)
        True centre in pixels.
    axis_ratio : float
        Observed q = b/a, in (0, 1].
    position_angle : float
        Major-axis angle in radians, counter-clockwise from ``+x``.

    Returns
    -------
    (R, phi) : arrays of `shape`
        Disk-plane radius in pixels and azimuth in radians on ``(-pi, pi]``.
    """
    if not 0.0 < axis_ratio <= 1.0:
        raise ValueError(f"axis_ratio must be in (0, 1], got {axis_ratio}")
    ny, nx = shape
    centre_x, centre_y = centre
    y_index, x_index = np.mgrid[0:ny, 0:nx]
    dx = x_index - centre_x
    dy = y_index - centre_y

    cos_pa, sin_pa = np.cos(position_angle), np.sin(position_angle)
    x_major = dx * cos_pa + dy * sin_pa
    y_minor = -dx * sin_pa + dy * cos_pa
    y_deprojected = y_minor / axis_ratio

    radius = np.hypot(x_major, y_deprojected)
    azimuth = np.arctan2(y_deprojected, x_major)
    return radius, azimuth


def project_to_sky(
    radius: np.ndarray | float,
    azimuth: np.ndarray | float,
    centre: tuple[float, float],
    axis_ratio: float,
    position_angle: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Forward map: disk-plane ``(R, phi)`` to image coordinates ``(x, y)``.

    Written out independently of :func:`disk_plane_coordinates` so that the two
    can be checked against each other. If the deprojection is ever changed
    without changing this, `tests/test_synthetic.py` fails.
    """
    x_major = radius * np.cos(azimuth)
    y_deprojected = radius * np.sin(azimuth)
    y_minor = y_deprojected * axis_ratio

    cos_pa, sin_pa = np.cos(position_angle), np.sin(position_angle)
    dx = x_major * cos_pa - y_minor * sin_pa
    dy = x_major * sin_pa + y_minor * cos_pa
    return dx + centre[0], dy + centre[1]


# ---------------------------------------------------------------------------
# The brightness model
# ---------------------------------------------------------------------------


def intrinsic_brightness(
    radius: np.ndarray,
    azimuth: np.ndarray,
    *,
    i0: float,
    h: float,
    a1: float = 0.0,
    a2: float = 0.0,
    phi1: float = 0.0,
    phi2: float = 0.0,
) -> np.ndarray:
    """Evaluate the disk-plane model.

        I(R, phi) = i0 exp(-R/h) [1 + a1 cos(phi - phi1) + a2 cos(2(phi - phi2))]

    The bracket can go negative for large amplitudes, which would be
    unphysical, so that is rejected rather than silently clipped: clipping
    would break the closed-form truth this module exists to provide.
    """
    if h <= 0:
        raise ValueError(f"scale length h must be positive, got {h}")
    _check_modulation_is_positive(a1, a2, phi1, phi2)
    modulation = (
        1.0
        + a1 * np.cos(azimuth - phi1)
        + a2 * np.cos(2.0 * (azimuth - phi2))
    )
    return i0 * np.exp(-radius / h) * modulation


#: Azimuth samples used to check that the modulation stays positive. The check
#: deliberately does NOT use the caller's grid: whether the model is physical
#: is a property of the parameters, not of how finely they happen to be
#: sampled, and a coarse grid can miss the minimum entirely.
_MODULATION_SCAN = np.linspace(0.0, 2.0 * np.pi, 4096, endpoint=False)


def _check_modulation_is_positive(a1: float, a2: float, phi1: float, phi2: float) -> None:
    """Refuse parameters that make the azimuthal modulation non-positive.

    The closed-form truth ``A1_norm = a1`` holds only while the model is a
    genuine brightness. Clipping a negative value would keep the image looking
    plausible while silently destroying the truth this module exists to supply,
    so this raises instead.

    Note that ``|a1| + |a2| < 1`` is *sufficient* but not necessary: the two
    modes can partly cancel, so for example ``a1 = 0.8, a2 = 0.5`` sums above 1
    yet stays positive everywhere. The condition actually enforced is the real
    one -- the minimum of the modulation over a full circle.
    """
    modulation = (
        1.0
        + a1 * np.cos(_MODULATION_SCAN - phi1)
        + a2 * np.cos(2.0 * (_MODULATION_SCAN - phi2))
    )
    minimum = float(modulation.min())
    if minimum <= 0.0:
        raise ValueError(
            f"a1={a1}, a2={a2}, phi1={phi1}, phi2={phi2} drive the azimuthal "
            f"modulation non-positive (minimum {minimum:.4f}), so the "
            "closed-form truth A1_norm = a1 would no longer hold. "
            "|a1| + |a2| < 1 is a sufficient condition."
        )


def gaussian_psf_kernel(fwhm_px: float, truncate: float = 5.0) -> np.ndarray:
    """A normalised circular Gaussian kernel of the given FWHM in pixels.

    The kernel is square, odd-sized, and extends to ``truncate`` standard
    deviations, where a Gaussian has fallen to about 4e-6 of its peak. It is
    normalised to unit sum so convolution conserves total flux.
    """
    if fwhm_px <= 0:
        raise ValueError(f"psf_fwhm_px must be positive, got {fwhm_px}")
    sigma = fwhm_px * FWHM_TO_SIGMA
    half = max(1, int(np.ceil(truncate * sigma)))
    offsets = np.arange(-half, half + 1, dtype=float)
    dx, dy = np.meshgrid(offsets, offsets)
    kernel = np.exp(-(dx**2 + dy**2) / (2.0 * sigma**2))
    return kernel / kernel.sum()


# ---------------------------------------------------------------------------
# The generator
# ---------------------------------------------------------------------------


def make_mock(
    shape: tuple[int, int],
    *,
    h: float,
    i0: float = 1.0,
    a1: float = 0.0,
    a2: float = 0.0,
    phi1: float = 0.0,
    phi2: float = 0.0,
    axis_ratio: float = 1.0,
    position_angle: float = 0.0,
    centre: tuple[float, float] | None = None,
    psf_fwhm_px: float | None = None,
    psf_kernel: np.ndarray | None = None,
    sky_sigma: float = 0.0,
    gain: float | None = None,
    contaminants: Sequence[Contaminant] = (),
    oversample: int = 1,
    seed: int | None = None,
) -> Mock:
    """Build one synthetic galaxy and return it with its exact truth.

    Effects are applied in physical order: the intrinsic disk and any
    contaminants are laid down first, then the scene is convolved with the PSF,
    then noise is added. Every effect is off unless its argument is given, so a
    call with only `shape` and `h` returns a noiseless, face-on, unconvolved
    axisymmetric exponential disk.

    Parameters
    ----------
    shape : (ny, nx)
        Image size in pixels.
    h : float
        Disk scale length in pixels. Required: there is no typical value to
        assume, and the range worth testing comes from the real sample.
    i0 : float
        Central surface brightness of the disk, arbitrary units.
    a1, a2 : float
        Injected normalised amplitudes. These *are* the truth:
        ``A1_norm = a1`` and ``A2_norm = a2`` for the continuous model.
        Require ``|a1| + |a2| < 1`` so the model stays positive.
    phi1, phi2 : float
        Phases of the mode maxima, in radians, in the disk plane.
    axis_ratio : float
        Observed q = b/a. ``1.0`` is face-on. See the module docstring for why
        the mock is parameterised by q rather than by inclination.
    position_angle : float
        Major-axis angle, radians counter-clockwise from ``+x``.
    centre : (x, y), optional
        True centre in pixels. Defaults to the geometric centre of the array,
        ``((nx - 1)/2, (ny - 1)/2)``.

        Note that a *centring error* is not set here. It is the difference
        between this true centre and whatever centre a measurement adopts, so
        the centring experiment varies the measurement's centre and leaves the
        mock alone. Placing the galaxy off-centre is supported because real
        cutouts are not perfectly centred, not as a way to inject an error.
    psf_fwhm_px : float, optional
        FWHM of a circular Gaussian PSF, in pixels. Mutually exclusive with
        `psf_kernel`.
    psf_kernel : ndarray, optional
        An explicit convolution kernel, for a non-Gaussian PSF. Normalised to
        unit sum before use.
    sky_sigma : float
        Standard deviation of the constant sky noise term.
    gain : float, optional
        If given, adds a signal-dependent term in quadrature, with variance
        ``max(signal, 0)/gain``, i.e. shot noise for `gain` counts per flux
        unit. Omit for pure sky-limited noise.
    contaminants : sequence of Contaminant
        Foreground sources, added before convolution.
    oversample : int
        Evaluate the model on a grid `oversample` times finer in each axis and
        block-average, which integrates over the pixel area. ``1`` samples
        pixel centres.
    seed : int, optional
        Seed for the noise. Required in practice for reproducibility; noise is
        only drawn when `sky_sigma` or `gain` is set.

    Returns
    -------
    Mock
        ``image``, ``sigma`` (the standard deviation used to draw the noise),
        ``mask`` (all False, i.e. nothing masked), and ``truth``.
    """
    if psf_fwhm_px is not None and psf_kernel is not None:
        raise ValueError("give psf_fwhm_px or psf_kernel, not both")
    if oversample < 1:
        raise ValueError(f"oversample must be >= 1, got {oversample}")
    ny, nx = shape
    if centre is None:
        centre = ((nx - 1) / 2.0, (ny - 1) / 2.0)

    # --- the intrinsic scene, optionally integrated over the pixel area -----
    if oversample == 1:
        radius, azimuth = disk_plane_coordinates(shape, centre, axis_ratio, position_angle)
        scene = intrinsic_brightness(
            radius, azimuth, i0=i0, h=h, a1=a1, a2=a2, phi1=phi1, phi2=phi2
        )
    else:
        fine_shape = (ny * oversample, nx * oversample)
        # A fine pixel centre sits at (index + 0.5)/oversample - 0.5 in coarse
        # pixel units, so the fine grid straddles each coarse pixel evenly.
        fine_centre = (
            (centre[0] + 0.5) * oversample - 0.5,
            (centre[1] + 0.5) * oversample - 0.5,
        )
        radius, azimuth = disk_plane_coordinates(
            fine_shape, fine_centre, axis_ratio, position_angle
        )
        fine = intrinsic_brightness(
            radius / oversample, azimuth, i0=i0, h=h, a1=a1, a2=a2, phi1=phi1, phi2=phi2
        )
        scene = fine.reshape(ny, oversample, nx, oversample).mean(axis=(1, 3))

    # --- contaminants, before convolution so point sources become the PSF ---
    for source in contaminants:
        scene = scene + _contaminant_image(shape, source)

    # --- PSF ---------------------------------------------------------------
    kernel = None
    if psf_fwhm_px is not None:
        kernel = gaussian_psf_kernel(psf_fwhm_px)
    elif psf_kernel is not None:
        kernel = np.asarray(psf_kernel, dtype=float)
        total = kernel.sum()
        if total <= 0:
            raise ValueError("psf_kernel must have positive sum")
        kernel = kernel / total
    if kernel is not None:
        scene = fftconvolve(scene, kernel, mode="same")

    # --- noise, after convolution ------------------------------------------
    variance = np.full(shape, float(sky_sigma) ** 2)
    if gain is not None:
        if gain <= 0:
            raise ValueError(f"gain must be positive, got {gain}")
        variance = variance + np.clip(scene, 0.0, None) / gain
    sigma = np.sqrt(variance)

    image = scene
    if np.any(sigma > 0):
        rng = np.random.default_rng(seed)
        image = scene + rng.normal(0.0, 1.0, shape) * sigma

    truth = MockTruth(
        i0=i0,
        h=h,
        a1=a1,
        a2=a2,
        phi1=phi1,
        phi2=phi2,
        axis_ratio=axis_ratio,
        position_angle=position_angle,
        centre_x=centre[0],
        centre_y=centre[1],
        shape=(ny, nx),
        psf_fwhm_px=psf_fwhm_px,
        sky_sigma=sky_sigma,
        gain=gain,
        oversample=oversample,
        seed=seed,
        contaminants=tuple(contaminants),
    )
    return Mock(
        image=image,
        sigma=sigma,
        mask=np.zeros(shape, dtype=bool),
        truth=truth,
    )


def make_symmetric_mock(shape: tuple[int, int], **kwargs) -> Mock:
    """A mock with **no** injected asymmetry: ``a1 = a2 = 0`` exactly.

    This is the null of decision RD8. Measuring `A1_norm` on a population of
    these, matched to a real galaxy's observing conditions, gives the
    distribution a symmetric galaxy would return -- which is not zero, because
    a positive-definite amplitude is biased high (`docs/methods.md` section
    7.2). Named separately so the null's definition is unmistakable in code.
    """
    for forbidden in ("a1", "a2"):
        if kwargs.pop(forbidden, 0.0):
            raise ValueError(
                f"{forbidden} must be zero in a symmetric mock; "
                "use make_mock if you want to inject structure"
            )
    return make_mock(shape, a1=0.0, a2=0.0, **kwargs)


def _contaminant_image(shape: tuple[int, int], source: Contaminant) -> np.ndarray:
    """One contaminant, before PSF convolution.

    A point source is laid down with bilinear weights over the four
    neighbouring pixels, which preserves both total flux and the sub-pixel
    centroid. An extended source is a normalised Gaussian of the given FWHM.
    """
    ny, nx = shape
    out = np.zeros(shape)

    if source.fwhm_px <= 0:
        x0, y0 = int(np.floor(source.x)), int(np.floor(source.y))
        fx, fy = source.x - x0, source.y - y0
        for dx_index, weight_x in ((0, 1.0 - fx), (1, fx)):
            for dy_index, weight_y in ((0, 1.0 - fy), (1, fy)):
                xi, yi = x0 + dx_index, y0 + dy_index
                if 0 <= xi < nx and 0 <= yi < ny:
                    out[yi, xi] += source.flux * weight_x * weight_y
        return out

    sigma = source.fwhm_px * FWHM_TO_SIGMA
    y_index, x_index = np.mgrid[0:ny, 0:nx]
    squared = (x_index - source.x) ** 2 + (y_index - source.y) ** 2
    profile = np.exp(-squared / (2.0 * sigma**2))
    total = profile.sum()
    return out if total <= 0 else source.flux * profile / total


# ---------------------------------------------------------------------------
# Masks built from the recorded truth
# ---------------------------------------------------------------------------


def contaminant_mask(
    truth: MockTruth,
    radius_px: float,
    *,
    quality: Literal["correct", "offset", "undersized", "none"] = "correct",
    offset_px: float = 0.0,
    radius_scale: float = 1.0,
) -> np.ndarray:
    """Build a circular mask over each recorded contaminant.

    The generator knows exactly where the contaminants are, so a *correct* mask
    is available. Real masking is never correct, which is why the contamination
    experiment also needs deliberately imperfect masks. The `quality` argument
    names the three conditions that experiment compares, so the intent is in
    the call rather than in a comment.

    Parameters
    ----------
    truth : MockTruth
        Truth record carrying the contaminant positions.
    radius_px : float
        Mask radius in pixels for the ``"correct"`` case.
    quality : {"correct", "offset", "undersized", "none"}
        ``"none"`` masks nothing. ``"offset"`` shifts every mask by
        `offset_px` along ``+x``, as a mis-centred mask would be.
        ``"undersized"`` scales the radius by `radius_scale`, leaving the
        source's wings unmasked.
    offset_px, radius_scale : float
        Used by the corresponding `quality` settings.

    Returns
    -------
    ndarray of bool
        ``True`` where masked, matching the convention in the module docstring.
    """
    mask = np.zeros(truth.shape, dtype=bool)
    if quality == "none" or not truth.contaminants:
        return mask

    if quality == "correct":
        shift, scale = 0.0, 1.0
    elif quality == "offset":
        shift, scale = offset_px, 1.0
    elif quality == "undersized":
        shift, scale = 0.0, radius_scale
    else:
        raise ValueError(f"unknown mask quality {quality!r}")

    ny, nx = truth.shape
    y_index, x_index = np.mgrid[0:ny, 0:nx]
    effective_radius = radius_px * scale
    for source in truth.contaminants:
        squared = (x_index - (source.x + shift)) ** 2 + (y_index - source.y) ** 2
        mask |= squared <= effective_radius**2
    return mask
