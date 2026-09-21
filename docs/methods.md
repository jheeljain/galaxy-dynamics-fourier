# Methods

**Dated 2026-09-18.** This document is the authoritative, self-contained
statement of what is measured and how. It is deliberately long: someone else
should be able to reimplement the pipeline from it alone.

Every section that defines a measured quantity answers eight questions: **what**
is calculated, **why**, by **what equation**, under **what assumptions**, what
**physical quantity** it represents, how its **uncertainty** is estimated, how
it is **validated**, and what **systematics** can bias it.

Every number quoted in this file comes from code in this repository that has
run. The derivations in sections 3.4, 6 and 7 are checked by
`tests/test_derivations.py`, which asserts each of them against theory with
tolerances derived from the algebra rather than chosen to pass.

---

## 0. Notation and conventions

These names are canonical (RD9) and must appear verbatim in every table column,
figure axis and variable name.

| symbol | meaning |
|---|---|
| `A0(R)` | azimuthal **mean** intensity in the annulus at deprojected radius R |
| `Am_cos(R)`, `Am_sin(R)` | fitted cosine and sine coefficients of mode m |
| `Am(R)` | resultant amplitude, `hypot(Am_cos, Am_sin)` |
| `Am_norm(R)` | **normalised amplitude**, `Am(R)/A0(R)` — what the abstract writes `A_m/A_0` |
| `phi_m(R)` | phase of the mode maximum |
| `h` | exponential disk scale length |
| `q` | **observed** axis ratio b/a |
| `q0` | intrinsic disk flattening, `0.124` (RD1) |
| `i` | inclination |
| `S` | resolution parameter, `2 R50 / PSF FWHM` |
| `delta` | offset between the adopted and the true centre |

The bare symbol `A_1` has been used elsewhere in the literature to mean the
cosine coefficient, the resultant, and the normalised amplitude. In this project
it always means the **resultant**, and the normalised amplitude is always
written `A1_norm`.

**Units.** Intensities are nanomaggies per pixel; `m = 22.5 - 2.5 log10(f/nmgy)`.
Radii are stored in arcsec, in pixels, and in units of R50 and h. Angles are
radians in code and degrees in tables and plots.

**Coordinates.** Arrays are indexed `[y, x]` and displayed with
`origin="lower"`. The angle `theta` is the major-axis angle in the image frame,
in radians, counter-clockwise from `+x`. SDSS position angles (e.g. `expPhi_r`)
are degrees east of north and SDSS frames are not north-up, so they must be
converted through the WCS before being compared with `theta`.

---

## 1. Data

**1.1 Galaxy Zoo 2.** Vote fractions from the Willett et al. (2013) main-sample
table `zoo2MainSpecz`, with the Hart et al. (2016) debiased fractions. Vote
fractions are probabilistic labels produced by volunteers and debiased for
redshift; they are never treated as ground truth.

**1.2 SDSS DR17 imaging.** Corrected frames, i band primary and r band as the
consistency check (RD3), g later if time allows. DR8-and-later frames are
already sky-subtracted (Blanton et al. 2011), which is why section 3.2 fits a
*residual* background rather than a sky level.

**1.3 SDSS DR17 catalogues.** `PhotoObj` (Petrosian radii, model fits, flags),
`SpecObj` (redshifts), `galSpecExtra` (MPA-JHU stellar masses, from the
Kauffmann et al. 2003 / Brinchmann et al. 2004 method), and `Field` (PSF FWHM,
gain, dark variance — needed for the per-pixel noise model).

**1.4 Gaia DR3.** Used only to identify foreground stars projected on the disk,
which segmentation cannot separate from the galaxy behind them.

Petrosian radii `petroR50_r` and `petroR90_r` are circular-aperture radii.
`expRad_r` is a half-light radius, so the exponential scale length is
`h = expRad_r / 1.678`.

---

## 2. Sample selection

Specified in `docs/analysis_plan.md` section 4, which is the pre-registration
and takes precedence. In summary: the GZ2 conditional thresholds of Willett
et al. (2013) Table 3, then `b/a > 0.4` (provisional, RD4), `S >= 4` and
`S/N > 30` within R50-R90.

No galaxy is silently dropped. Every object entering the parent sample carries a
status row with a reason code, and the selection funnel is reported as a table.

---

## 3. Image preparation

### 3.1 Cutouts and sigma maps

Per-galaxy stamps are cut from the frames, with a per-pixel uncertainty map
built from the SDSS frame data model using `gain` and `darkVariance` from the
`Field` table. Frames are deleted after cutting and the URL manifest is kept, so
anything can be refetched (D006).

The sigma map matters more than it looks: it supplies the weights of the
least-squares fit in section 5 and therefore the entire uncertainty budget.

### 3.2 Residual background

**What.** A constant or planar residual background across the cutout.

**Why.** A gradient across the galaxy makes one side of the faint outer disk
brighter than the other. That is exactly an m = 1 signal, and it is strongest in
the outer annuli where the real lopsidedness signal is also largest — so it is
the most dangerous single contaminant for H1 and H2.

**Equation.** Two models are fitted on pixels outside a dilated source mask and
outside an ellipse of `f_bg * R90` around the target: a sigma-clipped constant,
and a plane `b(x,y) = b0 + b1 x + b2 y` by robust least squares. The plane is
used by default, with a config switch.

**Assumptions.** That the residual is well described by a low-order surface over
the cutout, and that enough uncontaminated sky pixels remain to constrain it.

**Uncertainty.** The background model is one of the quantities perturbed in the
per-galaxy Monte Carlo (section 7), so its error propagates into `A1_norm`.

### 3.3 Masking

Sources are detected by segmentation on a lightly smoothed image; the target is
the segment containing the centre, and other segments are masked outside the
dilated target footprint. Foreground stars projected on the disk are identified
from Gaia DR3 astrometry (a source is treated as a star on parallax or
proper-motion significance), because segmentation cannot separate a star from
the disk behind it. Bright HII regions can appear in Gaia without significant
parallax or motion, so they are listed for visual inspection and never masked
automatically.

Masked pixels are **dropped from the fit**, not interpolated over. Interpolating
across a mask puts invented light into an annulus; Zaritsky et al. (2013)
interpolate, and this project does not (see section 11). The cost of dropping is
an azimuthal gap, which is why section 5 carries explicit coverage and
contiguous-gap quality flags.

### 3.4 The centre

**What.** The position of the galaxy nucleus, to sub-pixel precision.

**Why this is the most critical single choice in the project.** An offset centre
manufactures m = 1 signal. The magnitude is derivable, and it is large.

**Derivation.** Work face-on in the disk plane with an exponential disk
`I(r) = I0 exp(-r/h)`. Let the adopted centre be displaced from the true centre
by `delta` along `x`. A point at azimuth `phi` on a circle of radius `R` about
the adopted centre lies at true radius

```
r = sqrt(R^2 + 2 R delta cos(phi) + delta^2)
```

For `R >> delta` this is `r ~ R + delta cos(phi)`, so the intensity sampled
around that circle is

```
I(R, phi) = I0 exp(-(R + delta cos phi)/h)
          = [I0 exp(-R/h)] * exp(-eps cos phi),      eps = delta/h
```

The exponential of a cosine has the modified-Bessel generating function
`exp(z cos phi) = I_0(z) + 2 sum_{m>=1} I_m(z) cos(m phi)`. With `z = -eps` and
`I_m(-z) = (-1)^m I_m(z)`,

```
exp(-eps cos phi) = I_0(eps) + 2 sum_{m>=1} (-1)^m I_m(eps) cos(m phi)
```

Matching term by term against the model of section 5 gives
`A0 = I0 e^{-R/h} I_0(eps)` and `Am = 2 I0 e^{-R/h} I_m(eps)`, hence

```
A1_norm = 2 I_1(delta/h) / I_0(delta/h)  ->  delta/h        (small eps)
```

**The m = 2 result needs the next term, and the first version of this document
got it wrong.** The step `r ~ R + delta cos(phi)` drops a term that carries
m = 2 power at the *same* order as the Bessel m = 2 term, so the two must be
kept together. Expanding the exact radius one order further, with `u = delta/R`:

```
r = R sqrt(1 + 2u cos phi + u^2)
  = R + delta cos(phi) + (delta^2 / 2R) sin^2(phi) + O(delta^3/R^2)
  = R + delta^2/(4R) + delta cos(phi) - (delta^2/(4R)) cos(2 phi) + ...
```

using `sin^2(phi) = (1 - cos 2phi)/2`. The sampled intensity is therefore a
product of two generating functions,

```
I(R, phi) proportional to exp(-eps cos phi) * exp(+eta cos 2phi),
        eps = delta/h,     eta = delta^2 / (4 R h)
```

The dropped term contains **no m = 1 power at all**, which is why the m = 1
relation is so robust; it perturbs `A1_norm` only through `A0`, at relative
order `eps^2 h / R`. But it contributes to m = 2 at order `eta`, the same
`O(eps^2)` as `2 I_2(eps)/I_0(eps)`. So

```
A2_norm = 2 I_2(delta/h) / I_0(delta/h) + delta^2/(4 R h)
        -> (delta/h)^2 / 4 * (1 + h/R)                      (small eps)
```

The physical conclusion is unchanged — **a centring error fakes m = 1 at first
order and m = 2 only at second** — but the m = 2 coefficient depends on the
radius at which it is measured, and the naive Bessel-only expression
under-predicts it by a factor `(1 + h/R)`.

Lopsidedness is the vulnerable measurement; the bar measurement is far more
forgiving.

**Numerical check** (`tests/test_derivations.py`). Against exact ring sampling
of the true disk, with no `R >> delta` approximation anywhere:

- m = 1 matches `2 I_1(eps)/I_0(eps)` with relative deviation `~ eps^2 h/(4R)`,
  and the relation survives well inside one scale length — it holds to 0.2%
  even at `R/h = 0.5`, because the leading neglected term has no m = 1 content.
- m = 2 matches the two-term expression above to a relative residual below
  `1.3e-5` over `eps = 0.02-0.2` and `R/h = 10-100`, with the residual scaling
  as `eps^2 (h/R)^2` as expected. The Bessel-only expression is wrong by 5% at
  `R = 20h` and by 10% at `R = 10h`, which is what caught the error.

For a disk with `h = 12 px`, a **1 px** centring error gives
`A1_norm = 0.0833`, which is the same size as the median lopsidedness Reichard
et al. (2008) report for well-resolved galaxies. A 1-pixel mistake is therefore
a 100% error.

**Method adopted (D003).** The nucleus, following Reichard et al. (2008): smooth
the inner region, take the brightest pixel near the catalogue position, then
compute the flux-weighted first moment in a small box around it.

**Why the global centroid is forbidden.** If the adopted centre is the
flux-weighted centroid of the image, then by definition

```
sum_i I_i (x_i - x_c) = 0    and    sum_i I_i (y_i - y_c) = 0
```

Those two sums are exactly the components of the image-integrated m = 1 dipole
moment `sum_i I_i R_i e(phi_i)`. Choosing the centroid therefore forces the
flux-weighted integrated m = 1 moment to vanish **identically, for every
galaxy**. It does not null each annulus separately, but it nulls precisely the
integral the science is about. This is a structural impossibility, not a
question of precision.

**Uncertainty.** A centring uncertainty `sigma_c` is estimated and perturbed in
the Monte Carlo (section 7).

**Validation.** Section 9, experiment 1: recover `A1_norm` from mocks with
injected `delta/h` and compare against both expressions above.

---

## 4. Geometry

### 4.1 Position angle and axis ratio

Measured in the **outer** disk, where bars and spirals do not distort the
isophotes, by two independent methods — isophote fitting with the centre fixed
at the section-3.4 nucleus, and flux-weighted second moments in an outer
annulus — and compared with the SDSS `expAB_r` and `expPhi_r`. Disagreement
beyond a tolerance is a quality flag, not a silent averaging.

### 4.2 Inclination

```
cos^2(i) = (q^2 - q0^2) / (1 - q0^2),        q0 = 0.124
```

**Physical meaning.** The disk is modelled as an oblate spheroid of intrinsic
axis ratio `q0` viewed at inclination `i`. `q0 = 0.124` is the measured mean
intrinsic flattening of 133 edge-on S4G spirals (Favaro et al. 2024), the same
population Zaritsky et al. (2013) drew from (RD1). The formula is
self-consistent at both ends: `q = 1` gives `i = 0`, and `q = q0` gives
`i = 90 deg`.

`i` is used **only** where a physical inclination is required — the sample cut,
extinction reasoning, and inclination-dependent amplitude corrections. It is
**not** used to deproject coordinates.

### 4.3 Deprojection

**Equation.** With `(dx, dy)` the offsets from the centre in the image frame and
`theta` the major-axis angle:

```
x'  =  dx cos(theta) + dy sin(theta)          (along the major axis)
y'  = -dx sin(theta) + dy cos(theta)          (along the minor axis)
y'' =  y' / q                                  (stretch the minor axis)
R   =  hypot(x', y'')
phi =  atan2(y'', x')
```

**Why `q` and not `cos i` (RD10).** The transformation must map an observed
isophote with semi-axes `(a, qa)` onto a circle. Substituting the ellipse
`x'^2/a^2 + y'^2/(qa)^2 = 1` into the definitions above gives
`x'^2 + y''^2 = a^2` — a circle of radius `a`, by construction. That is what
"deproject" means geometrically, and it requires the **observed** flattening.

`cos i` is a *derived physical* quantity and equals `q` only when `q0 = 0`. With
`q0 = 0.124` the two differ measurably (`tests/test_derivations.py`):

| q = b/a | cos i | q / cos i | over-stretch if `cos i` were used |
|---|---|---|---|
| 0.80 | 0.79648 | 1.0044 | 0.44% |
| 0.60 | 0.59161 | 1.0142 | 1.42% |
| 0.50 | 0.48815 | 1.0243 | 2.43% |
| 0.40 | 0.38325 | 1.0437 | **4.37%** |

An over-stretched minor axis leaves a residual ellipticity in the deprojected
frame, and a residual ellipticity is an m = 2 signal. At the `b/a > 0.4`
boundary that is a 4.4% spurious elongation feeding straight into `A2_norm` —
the same failure mode as a round bulge faking a bar.

**Surface brightness is not rescaled.** The stretch has Jacobian `1/q`, so it is
not area-preserving. This does not matter, because `Am_norm` is a *ratio* of
quantities measured in the same annulus: any factor that depends only on `R`
cancels exactly. No flux correction is applied to the normalised amplitudes.

**Assumption, and it is the definitional one.** The disk is intrinsically
circular in its own plane. A genuinely elliptical or strongly lopsided disk
violates it. Worse, because `q` is measured from the *outer* isophotes, a real
outer m = 2 distortion is partly absorbed into `q` and thereby removed from
`A2_norm`. This is a known, irreducible limitation of the method (section 11),
not a bug.

**Both deprojected and non-deprojected profiles are computed** for every galaxy
(RD2). The deprojected one is the measurement; the difference between them is
the deprojection systematic, measured rather than assumed.

---

## 5. Fourier decomposition

### 5.1 The model

In each annulus at deprojected radius `R`, with `phi` the deprojected azimuth:

```
I(R, phi) = A0(R) + sum_{m=1..M} [ Am_cos(R) cos(m phi) + Am_sin(R) sin(m phi) ]
```

which is identically the same as the polar form

```
I(R, phi) = A0(R) + sum_{m=1..M} Am(R) cos[ m (phi - phi_m(R)) ]
```

with

```
Am(R)     = hypot(Am_cos, Am_sin)
phi_m(R)  = atan2(Am_sin, Am_cos) / m,    wrapped into [0, 2 pi / m)
Am_norm(R) = Am(R) / A0(R)
```

**Consistency check of the convention.** For `I = A0 [1 + eps cos(phi - phi_1)]`,
expanding gives `A1_cos = A0 eps cos(phi_1)` and `A1_sin = A0 eps sin(phi_1)`,
hence `A1 = A0 eps` and `A1_norm = eps` exactly, with `phi_1` recovered. This is
the one-sided cosine convention (D002, frozen). The "pixel-sum" convention
`|sum I e^{i m phi}| / sum I` returns `eps/2` instead, a factor of two smaller.
The normalisation audit in `docs/literature.md` establishes which convention each
comparison paper uses.

**Physical meaning.** `A0(R)` is the azimuthally averaged surface brightness
profile. `A1_norm` is the fractional amplitude of a one-sided brightness excess:
`A1_norm = 0.1` means one side of the annulus is 10% brighter than the mean and
the other 10% fainter. `A2_norm` is the fractional amplitude of a bisymmetric
(two-fold) distortion — a bar or a two-armed spiral. `phi_1` and `phi_2` give
their orientation; a bar holds `phi_2` nearly constant with radius, while a
spiral winds it with `ln R`.

### 5.2 The estimator

**What.** Weighted linear least squares on the unmasked pixels of the annulus.

For `N` unmasked pixels with intensities `y_i`, deprojected azimuths `phi_i` and
per-pixel variances `sigma_i^2`, build the design matrix with rows

```
X_i = [ 1, cos(phi_i), sin(phi_i), ..., cos(M phi_i), sin(M phi_i) ]
```

(`p = 2M + 1` parameters), and weights `W = diag(1/sigma_i^2)`. Then

```
theta_hat = (X^T W X)^{-1} X^T W y
Cov(theta_hat) = (X^T W X)^{-1}
```

with `theta_hat = [A0, A1_cos, A1_sin, ..., AM_cos, AM_sin]`.

**Why least squares on pixels, rather than binning plus an FFT.** A discrete
Fourier transform requires complete, uniformly sampled azimuthal coverage.
Masked stars, frame edges, and the non-uniform pixel mapping produced by
deprojection all violate that. Filling the gaps to make an FFT possible means
inventing light exactly where the mask says there is no information. Weighted
least squares is defined on whatever pixels survive, propagates the real pixel
noise, and returns a covariance matrix. A binned FFT is retained only as an
independent cross-check on complete annuli.

**Orthogonality, and why gaps matter.** With complete uniform coverage and
uniform weights, `X^T W X` is diagonal, and
`Var(Am_cos) = Var(Am_sin) = 2 sigma^2 / N` with zero covariance. With an
azimuthal gap it is **not** diagonal: the modes become correlated, the variances
inflate, and power leaks between modes. Therefore the full covariance matrix is
always used and never assumed diagonal — and the noise floor of the measurement
depends on the mask, which is a direct argument for calibrating the null
empirically per galaxy (RD8).

**Assumptions.**
1. Within an annulus the intrinsic radial variation of `I` is small compared
   with the azimuthal variation being fitted, i.e. the annulus is thin compared
   with `h`. Narrower annuli improve this but reduce `N` and inflate `sigma`;
   the trade-off is set on mocks, not by preference.
2. Pixel noise is independent and Gaussian with known variance.
3. The deprojection (section 4.3) is correct.
4. `M` is large enough that unmodelled higher modes do not alias into m = 1 and
   m = 2. This is why `M > 2` is fitted even though only m = 1 and m = 2 are
   science products.

### 5.3 Annuli and quality flags

Annuli are defined in deprojected `R`. Spacing (linear or logarithmic), width
and count are **not yet fixed** and are set by the validation experiments —
Reichard et al. (2008) used logarithmic bins with the innermost no smaller than
1.0 px, Zaritsky et al. (2013) stepped by 2 px, Saha et al. (2026) used 1-px
rings, so there is no single inherited answer.

**The annulus width is a trade-off with no single right answer, and the
dependence is not monotonic.** A disk-plane annulus of width `w` spans only
`q w` image pixels along the minor axis, so at low `q` the azimuthal sampling
becomes uneven -- dense near the major axis, sparse near the minor axis.
`A2_norm` is the mode most sensitive to exactly that asymmetry, because a
major/minor sampling imbalance is indistinguishable from a residual
ellipticity. Two competing effects set the width:

- **too wide** and the radial gradient of the disk inside the annulus leaks
  into the azimuthal fit;
- **too narrow** and the annulus falls below a pixel along the minor axis, the
  pixel count collapses, and the sampling imbalance worsens.

Both were measured on noiseless mocks with exact truth, so every number below
is measurement error and none of it is model mismatch.

At a **single radius**, `R = 2h` with `h = 14 px`
(`tests/test_synthetic.py::test_wider_annuli_are_worse_at_fixed_radius`):

| q | annulus width | `A1_norm` error | `A2_norm` error |
|---|---|---|---|
| 1.0 | 2 px | 2e-5 | 1.0e-3 |
| 1.0 | 4 px | <1e-5 | 1.2e-3 |
| 0.4 | 2 px | 1.8e-4 | 2.4e-3 |
| 0.4 | 4 px | 1.2e-3 | 9.5e-3 |

Across a **whole profile**, 0.8h to 3.0h, where the inner annuli have far fewer
pixels (`tests/test_fourier.py::test_annulus_width_dependence_is_not_monotonic`):

| q | annulus width | max `A1_norm` error | max `A2_norm` error |
|---|---|---|---|
| 1.0 | 3.1 px | 1.7e-5 | 5.5e-4 |
| 1.0 | 1.0 px | 5.4e-5 | 5.0e-4 |
| 0.7 | 1.5 px | 8.0e-4 | 5.3e-3 |
| 0.7 | 1.0 px | 1.3e-3 | 1.07e-2 |
| 0.4 | 3.1 px | 8.3e-4 | 1.11e-2 |
| 0.4 | 1.5 px | 9.4e-4 | 1.44e-2 |

So at a fixed radius a wider annulus is worse, but across a profile a narrower
one can be worse still, because the innermost annuli run out of pixels. An
earlier draft of this section concluded from the first table alone that narrow
annuli were indicated; the second table shows that was too strong, and the
conclusion is withdrawn.

What survives is robust and is what matters:

1. `A1_norm` recovers to better than 2e-3 in every configuration tested, so
   the lopsidedness measurement is not sensitive to this choice;
2. `A2_norm` degrades by more than an order of magnitude as `q` falls, reaching
   about 1e-2 at `q = 0.4` regardless of width, which is a systematic floor on
   any bar measurement in an inclined disk;
3. the width must be chosen by the resolution and inclination experiments,
   jointly with the radial range, and not asserted in advance.

Each annulus carries: number of unmasked pixels, fractional azimuthal coverage,
largest contiguous azimuthal gap, and annulus S/N. An annulus failing any
threshold is marked invalid with a reason code and excluded from the radial
averages; it is never quietly deleted. Reichard et al. (2008) note that the
systematic error from an incomplete annulus is reduced when the m = 1 phase
wraps at least a quarter of the way around the galaxy, which is the motivation
for tracking the contiguous gap rather than only the total coverage.

---

## 6. Summary statistics

All are computed from the profiles, which remain the primary observables
(D004a).

| statistic | definition | purpose |
|---|---|---|
| `A1_norm_R50R90` | mean of `A1_norm(R)` over R50-R90, equal weight in `ln R` (RD5) | primary scalar; comparable with Reichard et al. (2008) |
| `A1_norm_R50R90_ivw` | the same range, inverse-variance weighted | the Reichard-matched comparison (RD5) |
| `A1_norm_15_25h` | mean over 1.5-2.5 h, `h = expRad_r/1.678` | comparable with the Rix & Zaritsky line of work and Bournaud et al. (2005) |
| `A1_norm_grad` | `d A1_norm / d ln R` over R50-R90 | the H2 test statistic |
| `phi1_coherence` | `\|mean of exp(i phi_1)\|` over the range; spread `= 1 - coherence` | distinguishes a coherent lopsidedness from radially random noise |
| `A2_norm_max`, `R_A2_norm_max` | maximum of `A2_norm(R)` inside R90, and its radius | bar/spiral strength; equals `A_2^max` and `r_A2` of Díaz-García et al. (2016), same convention |
| `bar_length_phase` | outward from `R_A2_norm_max`, the largest radius over which `phi_2` stays constant to within 20 deg | bar length |
| `pitch_angle` | `arctan[ 1 / (d phi_2 / d ln R) ]` | **secondary**; spiral-dominated profiles only |

**Bar identification** follows Aguerri et al. (2009), whose two criteria were
themselves tuned on artificial galaxies: a local maximum in the relative m = 2
amplitude with contrast `>= 0.2`, **and** an m = 2 phase constant to within
`20 deg` across the bar region. Both are needed — a large `A2_norm` alone does
not distinguish a bar from a two-armed spiral, which is precisely why the phase
is part of the definition.

**Pitch angle.** For a logarithmic spiral `r = a exp(b phi)` the pitch angle
satisfies `tan(theta_p) = (dr/dphi)/r = b`; along an arm `phi = (ln r - ln a)/b`,
so the m = 2 phase obeys `d phi_2 / d ln R = 1/b` and therefore

```
tan(theta_p) = 1 / (d phi_2 / d ln R)
```

Verified against injected log spirals for `theta_p = 5-60 deg`, recovered to 4
decimal places (`tests/test_derivations.py`). A bar gives slope 0 and hence
`theta_p = 90 deg` (radial), the correct limit.

---

## 7. Uncertainties and noise bias

### 7.1 Propagation from the fit

From `Cov(theta_hat)` in section 5.2, writing `c = Am_cos`, `s = Am_sin`,
`A = hypot(c, s)`:

```
Var(Am)    = [ c^2 Var(c) + s^2 Var(s) + 2 c s Cov(c,s) ] / A^2
Var(phi_m) = [ s^2 Var(c) + c^2 Var(s) - 2 c s Cov(c,s) ] / (m^2 A^4)
```

and for the normalised amplitude, with `Cov(Am, A0) = [c Cov(c,A0) + s Cov(s,A0)]/A`,

```
Var(Am_norm)/Am_norm^2 = Var(Am)/Am^2 + Var(A0)/A0^2 - 2 Cov(Am, A0)/(Am A0)
```

**These are first-order expansions and they fail at low significance.** They
assume the uncertainty is small compared with the quantity, which is exactly
false when `Am/sigma` approaches unity — the regime that decides whether a
galaxy counts as lopsided. Hence section 7.2.

### 7.2 Why a positive-definite amplitude is biased high

**Derivation.** `A^2 = c^2 + s^2`, and for any estimator
`E[c^2] = c_true^2 + Var(c)`, likewise for `s`. So

```
E[A^2] = A_true^2 + Var(c) + Var(s)  =  A_true^2 + 2 sigma^2
```

when `Var(c) = Var(s) = sigma^2`. This is **exact** — no small-noise
approximation — and it holds even when `A_true = 0`. The quantity `A/sigma`
follows a Rice distribution, and as `A_true -> 0`,
`E[A] -> sigma sqrt(pi/2) ~ 1.2533 sigma`, not zero.

**Physical consequence.** An amplitude built from squares can never average to
zero. A perfectly symmetric galaxy measured with noise returns a positive
`A1_norm`. Any claim that galaxies are lopsided must therefore be made against a
calibrated noise floor, never against zero.

Monte Carlo confirms the identity to four significant figures over
`A_true = 0` to `0.30` (`tests/test_derivations.py`).

### 7.3 Why neither analytic correction is adopted as primary (RD8)

Two corrections are in circulation, and both were tested
(`tests/test_derivations.py`).

**Reichard et al. (2008) Eq. 2**, `A = sqrt(<a>^2 - (delta<a>)^2)`, applied to
the *radial mean* with `delta<a>` the error **on the mean**. Averaging `N`
annuli divides the variance by `N` but leaves the per-annulus positive-definite
bias untouched, so subtracting the variance of the mean removes only a small
fraction of it. Measured, at `N = 12` annuli:

| `A_true` | `sigma` | raw bias | fraction of bias removed |
|---|---|---|---|
| 0.10 | 0.02 | +0.00208 | **7.9%** |
| 0.05 | 0.05 | +0.02739 | **3.0%** |
| 0.02 | 0.05 | +0.04525 | **1.6%** |

It corrects least where the bias is worst. At `A_true = 0.02, sigma = 0.05` the
corrected value is still 0.065.

**Per-annulus `sqrt(A^2 - 2 sigma^2)`** looks principled, because `A^2 - 2sigma^2`
*is* unbiased for `A_true^2`. But the square root of an unbiased estimator is not
an unbiased estimator of the square root — by Jensen's inequality
`E[sqrt(X)] <= sqrt(E[X])` — and clipping negatives to zero adds bias the other
way. Measured: it **overcorrects by 206%** at `A_true = 0.10, sigma = 0.02`
(final bias `-0.00212`), and still leaves `+0.023` when `A_true = 0`.

**Adopted (RD8).** The primary noise treatment is **empirical**. For each real
galaxy, symmetric mocks are generated with `a_1 = 0` exactly and matched in S/N,
resolution, masked fraction and inclination; the resulting distribution of
recovered `A1_norm` *is* the null. It requires no distributional assumption, it
automatically absorbs the mask-dependent covariance of section 5.2, and it
yields a false-positive rate directly. Both analytic corrections are still
computed and reported alongside, as sensitivity analyses.

*(Caveat on the numbers above: they assume `sigma` known and `A_true` constant
across annuli. Real profiles have `A1_norm` rising with radius, so these figures
show the size and sign of the effect, not the exact correction our data will
need — which is the argument for the empirical route.)*

### 7.4 Per-galaxy Monte Carlo

`N_mc` realisations perturb, together: pixel noise from the sigma map, the
centre within `sigma_c`, `q` and `theta` within their uncertainties, and the
background model. The spread of the resulting summary statistics is the reported
uncertainty, so every number carries an error bar that includes the systematic
choices, not just photon noise.

---

## 8. Validation

Nothing is measured on a real galaxy until the pipeline recovers known
injected structure.

### 8.1 The mock model and its exact ground truth

```
I(R, phi) = I0 exp(-R/h) [ 1 + a_1 cos(phi - phi_1) + a_2 cos(2 (phi - phi_2)) ]
```

The azimuthal mean of the bracket is exactly 1, because both cosines integrate
to zero over `[0, 2 pi)`. Therefore, **before** PSF, noise, inclination or
centring error,

```
A0(R) = I0 exp(-R/h)      A1_norm(R) = a_1      A2_norm(R) = a_2
```

exactly, and independently of `R`. This is not an approximation: it is why this
particular model is the right validation target. The truth is known in closed
form, so any departure is pipeline error rather than model mismatch.

### 8.2 Validation quantities

For every mock:

```
Delta Am = Am(measured) - Am(true)
eps_m    = [Am(measured) - Am(true)] / Am(true)        (where Am(true) != 0)
```

plus the fitted uncertainty and the detection significance `Am/sigma_Am`. The
generator stores the exact input truth alongside every output, so recovery is
computed automatically rather than by hand.

### 8.3 The ladder

Run in this order, each stage adding one effect:

1. noiseless — expect agreement at numerical precision, not at "a few percent";
   this is a closed-form check and a 1% discrepancy here is a bug;
2. Gaussian noise;
3. centre offset;
4. inclination;
5. PSF convolution;
6. foreground contamination;
7. combinations.

Tolerances for stages 2-7 are **derived from the mocks themselves**, not chosen
in advance. The pass criterion for the pipeline as a whole is that injected
against recovered `A1_norm` has unit slope within its uncertainty over the range
of amplitudes the real sample spans.

---

## 9. Systematics

Five experiments, all required before any real-sample analysis, all with a
stated prediction where theory provides one.

**1. Centring.** Recover `A1_norm` from mocks with `a_1 = 0` and injected
`delta/h`, and compare with `A1_norm = 2 I_1(delta/h)/I_0(delta/h)` and with
`delta/h`. Also confirm the second-order prediction
`A2_norm = 2 I_2(delta/h)/I_0(delta/h)`. *Failure* = recovered values departing
from the derivation by more than the fit uncertainty, which would indicate an
error in the annulus construction or the deprojection.

**2. Noise.** At fixed truth, sweep S/N and measure bias, variance and
false-positive rate for the raw amplitude, both analytic corrections, and the
empirical null. Deliverable: the false-positive rate of the adopted null, which
H1 is tested against.

**3. Inclination.** Sweep inclination at fixed intrinsic `a_1`, `a_2` and
measure recovery. This experiment **sets** the axis-ratio cut (RD4) rather than
assuming it; `b/a > 0.4` is the Reichard comparison point, not the
justification. Also quantifies how much real outer m = 2 is absorbed into the
fitted `q` (section 4.3).

**4. Resolution / PSF.** Model the observation as
`I_observed = I_intrinsic * PSF` (convolution) and sweep `S = 2 R50 / FWHM`.
Expectation from the literature: recovery degrades as `S` falls, and Reichard
et al. (2008) report a median `A1` of 0.12 at `S > 7` against 0.07 at `S < 3`
for the same underlying population — so *the measured median is itself a
function of resolution*, and no "typical value" is meaningful without quoting
`S`. Reproducing that trend is an external check.

**5. Foreground contamination.** Inject point sources and extended
contaminants, then measure `A1_norm` and `A2_norm` under three conditions: no
masking, correct masking, and imperfect masking (offset or undersized mask).
This experiment also underpins RD6, because it quantifies how much a projected
companion inflates `A1_norm` — the nuisance variable that H3 must survive.

Each experiment produces a numerical summary table in `results/validation/` and
a figure in `results/figures/`, both reproducible from the saved table.

---

## 10. Statistics

Specified in `docs/analysis_plan.md` section 6, which is the pre-registration:
Spearman with bootstrap confidence intervals that include measurement error,
permutation p-values, partial Spearman against the control set, mass-matched
control samples, ROC AUC for H4, and Benjamini-Hochberg across the five
pre-registered tests and no others.

---

## 11. Known limitations

Stated plainly, because none of them can be fixed by better code.

1. **Intrinsic circularity is assumed.** `q` is measured from the outer
   isophotes, so a real outer m = 2 distortion is partly absorbed into `q` and
   removed from `A2_norm`. The method systematically under-reports outer
   bisymmetric structure by an amount it cannot measure about itself.
2. **Thick-disk deprojection is first order.** With `q0 = 0.124` the disk is not
   a plane, so mapping the observed ellipse to a circle is an approximation that
   degrades with inclination.
3. **Reichard et al. (2008)'s normalisation is inferred, not stated**, from a
   parameter count (11 free parameters in 12 azimuthal bins). Rix & Zaritsky
   (1995)'s is UNVERIFIED — its methods text is an image-only scan. Comparisons
   with the latter carry a possible factor of two. See `docs/literature.md`.
4. **Dust makes a real m = 1 that is not mass lopsidedness.** In an inclined
   disk the near side is dimmed, which is a genuine brightness asymmetry with no
   corresponding mass asymmetry. The i-band choice (RD3) reduces this; the r-i
   comparison measures what remains.
5. **We measure light, not mass.** A mass-to-light gradient or a one-sided
   burst of star formation produces `A1_norm` without a lopsided stellar mass
   distribution.
6. **GZ2 labels are probabilistic**, and the Task 08 merger fraction is
   contaminated by projected pairs as a function of angular separation (RD6).
7. **Statistical power is limited** by the sample ceiling of 500 galaxies.
   Reichard et al. (2008) had 25,155. Null results must be reported with the
   power the sample actually had to detect the published effect size.
8. **Masked pixels are dropped, creating azimuthal gaps**, which correlate the
   modes and inflate their variances (section 5.2). The alternative —
   interpolation — invents light. Neither is free; this project chooses the one
   whose cost is visible in the covariance matrix.
