# Analysis plan

**Dated 2026-09-18. This is the pre-registration.**

Written before any real measurement exists. It fixes the hypotheses, the
statistical tests, and what would falsify each one. After the pipeline is
frozen at the tag `v1.0-pipeline`, this file may change **only** in a clearly
marked "Amendments" section at the bottom, each amendment dated.

Symbols follow RD9: `A0` is the azimuthal mean intensity in an annulus,
`A1_cos`/`A1_sin` the fitted coefficients, `A1 = hypot(A1_cos, A1_sin)` the
resultant amplitude, and **`A1_norm = A1/A0`** the normalised amplitude — the
quantity the submitted abstract calls `A_1/A_0`. Same for m = 2. Full
definitions are in `docs/methods.md`.

## 1. Question

How do the strength and radial dependence of the m = 1 (lopsidedness) and
m = 2 (bars, two-armed spirals) Fourier modes of disk galaxies relate to their
Galaxy Zoo 2 morphology and to their structural properties?

The measurement chain is fixed and explicit: **measurement → correlation →
interpretation → hypothesis.** An association is never reported as a cause.

## 2. Hypotheses

Five pre-registered tests, H1–H5 (RD7). Anything else is exploratory
(section 9) and cannot replace these.

### H1 — Detection above an empirical null

Disk galaxies exhibit measurable radial m = 1 structure above an empirically
calibrated observational null.

The null is **not** an analytic noise-bias formula (RD8). It is the
distribution of `A1_norm` recovered from *symmetric* mocks — mocks built with
`a_1 = 0` exactly — matched to each real galaxy in S/N, resolution, masked
fraction and inclination. H1 asks whether real galaxies exceed that.

### H2 — Radial dependence

The strength of m = 1 structure varies systematically with radius.

Tested on the profile `A1_norm(R)`, not on a scalar summary (D004a). The
literature expectation is a *rise* with radius, found independently by Rix &
Zaritsky (1995), Bournaud et al. (2005), Zaritsky et al. (2013) — out to at
least 3.5 scale lengths — and Saha et al. (2026). H2 as worded is agnostic
about the sign, so a flat or falling profile is a real result, not a failure.

### H3 — Association with disturbed / merger-like morphology

Measured m = 1 structure is associated with morphological indicators of
disturbed or merger-like structure, **while accounting for projected-companion
contamination** (RD6).

This hypothesis carries a known hazard, documented in Willett et al. (2013)
and verified in `docs/literature.md`: GZ2 merger vote fractions rise as
angular separation falls **for projected pairs at unrelated redshifts as well
as for physical pairs**, and an unmasked projected companion independently
inflates our `A1_norm`. One nuisance variable therefore drives both axes. H3 is
only interpretable with the companion controls below, and the plan says so in
advance.

### H4 — m = 2 and bar / spiral morphology

`A2_norm` amplitudes are associated with bar and spiral morphology.

Uses the deprojected measurement (RD2). Reichard et al. (2008) state that
without deprojection the m = 2 amplitude "primarily measures the ellipticity
of the image", so the non-deprojected column is *not* a valid test of H4 — it
is the systematic check.

### H5 — Structural properties

`A1_norm` varies systematically with stellar mass, concentration and stellar
surface mass density.

Added under RD7 because the submitted abstract promises comparison with
"morphological classifications **and structural properties**", which H1–H4 do
not cover. It is also the one test with a published result to replicate:
Reichard et al. (2008) find lopsidedness strongest at low stellar surface mass
density, low concentration and low mass, and Zaritsky et al. (2013) find it
larger for later types and lower surface brightness.

## 3. Per-hypothesis test specification

| | variables | sample | test | supports the hypothesis | refutes the hypothesis |
|---|---|---|---|---|---|
| **H1** | `A1_norm` per galaxy vs its matched symmetric-mock null | full analysis sample | fraction of galaxies above the per-galaxy null at a fixed false-positive rate; binomial CI | a fraction significantly above the false-positive rate built into the null | the fraction is consistent with the false-positive rate, i.e. no detection beyond noise |
| **H2** | `A1_norm(R)` profile; gradient `d A1_norm / d ln R` over R50–R90 | galaxies with enough valid annuli (section 5) | per-galaxy gradient, then a one-sample test on the population of gradients; plus the median profile in ln R with a bootstrap band | the gradient distribution is displaced from zero | the gradient distribution is centred on zero, i.e. flat profiles |
| **H3** | `A1_norm` vs GZ2 Task 08 disturbed/merger vote fractions | GZ2-gated sample (section 4) | Spearman with bootstrap CI and a permutation p-value; **partial** Spearman controlling nearest-neighbour angular separation; mass-matched controls | a correlation that survives the separation control **and** the companion-masking flag | no correlation, or a correlation that vanishes once separation is controlled (which indicates contamination, not physics) |
| **H4** | `A2_norm_max`, `R(A2_norm_max)`, m = 2 phase constancy vs GZ2 bar and spiral vote fractions | GZ2-gated sample | ROC AUC with bootstrap CI for barred vs unbarred; Spearman for the spiral vote fractions | AUC significantly above 0.5 | AUC consistent with 0.5, i.e. no separation |
| **H5** | `A1_norm` vs log M*, concentration `R90/R50`, surface mass density `M*/(2 pi R50^2)` | full analysis sample with MPA-JHU masses | Spearman with bootstrap CI and permutation p-value; partial Spearman controlling z, S, b/a, S/N | monotonic trends surviving the controls, in the sense reported by Reichard et al. (2008) | no trend, or trends that vanish under the controls |

`A1_norm` in this table means the primary radial average defined in
`docs/methods.md` section 6 — equal weight in ln R over R50–R90 (RD5),
debiased empirically (RD8).

## 4. Sample

**Parent:** Galaxy Zoo 2 main-sample table `zoo2MainSpecz` (Willett et al.
2013) joined to SDSS DR17 `PhotoObj`, `SpecObj`, `galSpecExtra` and `Field`,
with the Hart et al. (2016) debiased vote fractions.

**GZ2 gating (Willett et al. 2013, Table 3, verified).** Vote-fraction
thresholds are conditional on earlier tasks and must be applied as such:

| purpose | required cuts |
|---|---|
| disk / not edge-on (all hypotheses) | `p_features/disk >= 0.430`, `p_not_edgeon >= 0.715`, `N >= 20` |
| bar questions (H4) | the same two cuts — **not** 0.619 |
| arm number / winding (H4 spiral part) | additionally `p_spiral >= 0.619` |
| odd-feature / merger (H3) | Task 08 requires Task 06 at `>= 0.420`, `N >= 20` |

Vote fractions are probabilistic labels, never ground truth.

**Measurement cuts**, each with its reason:

| cut | value | why | row |
|---|---|---|---|
| axis ratio | `b/a > 0.4`, provisional | deprojection and dust both degrade at high inclination; matches Reichard et al. (2008) | RD4 |
| resolution | `S = 2 R50 / PSF FWHM >= 4` | below this, seeing suppresses `A1_norm` by more than 1.5x for a quarter of galaxies (Reichard et al. 2008) | methods sec. 9 |
| S/N | `> 30` within R50–R90 | Reichard et al. (2008); the noise bias grows steeply below it | methods sec. 9 |
| redshift | to be set in sample selection | the resolution cut already imposes an effective limit | — |

The final inclination and resolution thresholds are set by the synthetic
experiments (RD4), not by citation alone.

**Expected N.** Unknown until the parent catalogue is built. The ramp is
20 (pilot) → 100 → 500. **No number is written here until it is counted**, per
the project rule that every number comes from code that has run.

**Nothing is silently dropped.** Every galaxy entering the parent sample gets a
status row with a reason code, and the selection funnel is reported as a table.

## 5. Controls, and what disqualifies a measurement

Controls carried through every correlation: redshift `z`, resolution
`S = 2 R50 / FWHM`, axis ratio `b/a`, and S/N. H3 adds nearest-neighbour
angular separation; H5 adds the mass-matched control sample.

Per-annulus quality flags (thresholds set in the Fourier-engine and validation
stages, not here): minimum unmasked pixel count, minimum azimuthal coverage,
maximum contiguous azimuthal gap, minimum annulus S/N. A galaxy is disqualified
if too small a fraction of its annuli in the averaging range are valid; it is
then reported as a failure with a reason code, never omitted.

## 6. Statistics

- **Spearman rank correlation** with bootstrap confidence intervals: at least
  5000 resamples of galaxies, and in each resample every measurement is also
  perturbed within its uncertainty, so measurement error enters the interval.
- **Permutation p-values** for every correlation.
- **Partial Spearman**: rank-transform, then regress out the controls.
- **Mass-matched control samples**: nearest neighbour in log M*, z and b/a with
  a caliper, and the match quality reported.
- **ROC AUC** with a bootstrap CI for H4.
- **Benjamini–Hochberg** correction across the five pre-registered tests H1–H5
  and no others. Exploratory results are reported uncorrected and labelled.

Confidence intervals are 68% unless stated. The significance level is set in
the science-analysis stage and logged in `docs/decisions.md` before any
correlation is computed.

## 7. Systematics to be quantified

Each has a synthetic experiment specified in `docs/methods.md` section 9, and
each must be run **before** the real sample is analysed:

1. **centring** — recovered `A1_norm` vs `delta/h`, against the derived
   `A1_norm = 2 I1(delta/h) / I0(delta/h)`;
2. **noise** — bias, variance and false-positive rate vs S/N, comparing the raw
   amplitude, both analytic corrections, and the empirical null;
3. **inclination** — recovery vs inclination, to *set* the cut rather than
   assume it;
4. **resolution / PSF** — recovery vs galaxy size over PSF FWHM;
5. **foreground contamination** — bias in `A1_norm` and `A2_norm` under no
   masking, correct masking and imperfect masking.

## 8. Null results

A null is a result and is reported with its confidence interval.

Specifically: if H1's excess fraction matches the null's false-positive rate,
if H2's gradients centre on zero, if H3 vanishes under the separation control,
if H4's AUC is consistent with 0.5, or if H5 shows no trend — each is
reported as measured, with the interval, and with the power the sample had to
detect the published effect size. A null caused by our own resolution or S/N
limits is distinguished from a null in the galaxies, using section 7.

## 9. Exploratory analyses (not pre-registered, not corrected)

Reported separately and clearly labelled. These may not replace H1–H5.

- `A1_norm` versus bar presence and bar strength — tests the published **null**
  of Zaritsky et al. (2013), who find lopsidedness uncorrelated with bars.
  Nearly free, since H1 and H4 compute both amplitudes already.
- Stronger m = 1 versus weaker m = 2 in the outer disk (Zaritsky et al. 2013).
- Circular coherence of the m = 1 phase `phi_1` versus merger vote fractions.
- Pitch angle from the m = 2 phase gradient,
  `tan(theta_p) = 1 / (d phi_2 / d ln R)`, for spiral-dominated profiles.
  **Secondary by design** — this must not become the project.
- Band dependence: `A1_norm(i) - A1_norm(r)` versus specific star formation
  rate. Reichard et al. (2008) report `|A1(r) - A1(i)| < 0.04` for most
  galaxies at S/N > 30, which doubles as an external check.
- Our bar lengths versus the GZ2 bar lengths of Hoyle et al. (2011), if that
  catalogue is verified first.

## 10. Deliverables

A0 portrait poster for GEDS-II, IIT Indore, 8–10 December 2026, printed by
3 December 2026. A paper may follow.

## Amendments

*(None. After `v1.0-pipeline`, every change to this file is a dated entry
here, and nowhere else.)*
