# Quantifying Non-Axisymmetric Structures in Disk Galaxies: A Computational Probe of Dynamical Evolution

**Kuldeep Das**

*Draft for GEDS-II, IIT Indore, 8–10 December 2026.*

## Abstract

Lopsidedness (the m = 1 mode) and bars and two-armed spirals (m = 2) are the main departures from axisymmetry in disk galaxies, and they trace how disks evolve. We measure both modes by azimuthal Fourier decomposition of SDSS DR17 i-band images of 525 Galaxy Zoo 2 disk galaxies at 0.01 ≤ z ≤ 0.05. The pipeline centres on the nucleus, deprojects with outer-disk isophotes, and masks Gaia stars and overlapping companions. It was validated on synthetic galaxies for centring, noise, inclination, resolution and contamination, and each galaxy is compared with an empirical null built from 100 symmetric mocks of itself.

In the 481-galaxy random sample, 97% of disks have ⟨A1/A0⟩ over R50–R90 above their own null; the median is 0.13, four times the noise floor. A1/A0 rises outward, from 0.04 at 0.3 R50 to 0.18 near R90. Lopsidedness correlates with the Galaxy Zoo merger vote (partial ρ = +0.29), independently of projected neighbours, and is strongest in disks of low stellar surface density (partial ρ = −0.44), confirming Reichard et al. (2008). Deprojected A2 identifies Galaxy Zoo bars with ROC AUC = 0.85, while without deprojection the separation vanishes (AUC = 0.48). All results survive replacing the fitted geometry with SDSS's and removing every on-disk mask.

## 1. Introduction

Disk galaxies are rarely axisymmetric. Two departures dominate their optical
and near-infrared light. The first is lopsidedness, an m = 1 distortion in
which one half of the disk is brighter or more extended than the other; it is
common: in the near-infrared sample of Rix & Zaritsky (1995), 30% of face-on
spirals have an m = 1 amplitude above 0.20 at 2.5 disk scale lengths (as
summarised by Jog & Combes 2009). The second is the
m = 2 family of bars and two-armed spirals, which redistribute angular
momentum and drive secular evolution (Athanassoula & Misiriotis 2002;
Díaz-García et al. 2016).

The origin of lopsidedness is still debated. Tidal interactions and minor
mergers, asymmetric gas accretion, and an off-centred or lopsided dark halo
have all been proposed, and each predicts a different link between the
asymmetry and the rest of the galaxy (Bournaud et al. 2005; Jog & Combes
2009; Ghosh et al. 2022). Measuring how the strength of the m = 1 and m = 2
modes depends on radius, on visual morphology and on structural properties in
a large, homogeneously measured sample is therefore a direct observational
test of those scenarios.

The standard measurement is an azimuthal Fourier decomposition of the
surface brightness in concentric annuli. Rix & Zaritsky (1995) introduced it
for near-infrared images of face-on spirals; Reichard et al. (2008) applied it
to 25,155 SDSS galaxies and found lopsidedness strongest in galaxies of low
stellar surface mass density, low concentration and low mass; Zaritsky et al.
(2013) found the same trends at 3.6 µm in S4G. Galaxy Zoo 2 (GZ2; Willett et
al. 2013; Hart et al. 2016) now provides crowd-sourced, debiased vote
fractions for bars, spiral-arm number and disturbed or merging morphology for
the same SDSS galaxies, which makes a direct comparison between the measured
Fourier modes and visual classifications possible.

The measurement is easy to describe and easy to get wrong. A centre that is
off by one pixel manufactures an m = 1 amplitude as large as the signal, a
residual sky gradient does the same in the faint outer disk, and an amplitude
built from squared coefficients is biased high by noise. This paper therefore
treats the systematics as part of the result. We measure the m = 1 and m = 2
modes of 525 GZ2 disk galaxies in SDSS i-band imaging with a pipeline
validated on synthetic galaxies of known structure, test five hypotheses that
were fixed in a dated analysis plan before any galaxy was measured, and report
the noise, inclination, resolution and contamination systematics alongside
them.

## 2. Data and sample

**Morphology.** Galaxy Zoo 2 debiased vote fractions come from the Hart et al. (2016) catalogue, joined to SDSS DR17 (Abdurro'uf et al. 2022) through the Willett et al. (2013) `zoo2MainSpecz` table. Stellar masses (`lgm_tot_p50`) and the photometry come from the DR17 `galSpecExtra`, `PhotoObj`, `SpecObj` and `Field` tables. The joined catalogue has 54,219 galaxies.

**Selection.** A galaxy enters the parent sample if it passes each of the following cuts (counts after each cut in `results/tables/selection_funnel.csv`):

1. At least 20 votes on the edge-on question.
2. Debiased "features or disk" fraction of at least 0.43.
3. "Not edge-on" fraction of at least 0.715.
4. At least 20 votes on the bar question, the Willett et al. (2013) gates.
5. Redshift 0.01 ≤ z ≤ 0.05.
6. Resolution S = 2 R50 / FWHM_PSF ≥ 4.
7. Axis ratio b/a ≥ 0.5, which is i ≤ 60.8° for an intrinsic flattening q0 = 0.124 (Favaro et al. 2024). The same cut was used for the Galaxy Zoo bar classifications (Masters et al. 2011).
8. No SATUR_CENTER, NOPETRO or EDGE photometric flag.

This leaves 8,828 galaxies. From these we drew a random sample of 500 with a fixed seed. Because only 5 of them have a merger vote fraction above 0.3, we added 25 such galaxies as a separately flagged enriched set, which gives 525 galaxies. Population statistics use the random galaxies only. The enriched galaxies are used only in a secondary version of the merger test.

**Imaging.** We use SDSS DR17 i-band corrected frames. The i band was chosen over r because it traces the older stellar population and is less affected by dust and young star clusters. For each galaxy a cutout three times the Petrosian R90 on a side (at least 151 px) is cut from the frame. The per-pixel uncertainty map is rebuilt from the frame's calibration vector, sky image, gain and dark variance, following the SDSS frame data model. The WCS pixel scale is 0.396″ to within 0.04% for every frame. The 545 cutouts (pilot plus sample) occupy 0.36 GB, and the whole analysis runs on a laptop.

**The analysis sample.** All 525 galaxies were processed without a pipeline failure. Two have too few valid annuli between R50 and R90, and 21 turn out more inclined than 60.8° once their axis ratio is measured from the image. That leaves **502 galaxies (481 random and 21 enriched)** (`results/tables/analysis_funnel.csv`). For the random galaxies the 5th, 50th and 95th percentiles are:

- redshift: 0.019, 0.033 and 0.048;
- log M*/M⊙: 9.1, 10.1 and 10.9;
- resolution S: 5.4, 9.6 and 19;
- axis ratio: 0.54, 0.75 and 0.93.

Compared with the full catalogue, the selection favours large, blue, low-concentration disks. That is the population in which lopsidedness is known to be strongest (Reichard et al. 2008), and the trends against structure are read with this in mind.

## 3. Method

**Background and masks.** A residual sky plane is fitted to the sigma-clipped pixels outside an ellipse around the galaxy and subtracted, on top of the SDSS sky model. Other sources come from segmentation of the smoothed image at 1.5σ and are masked after a 3 px dilation. Light from a neighbour that the segmentation merged into the galaxy is found by deblending the galaxy's own footprint.

- A deblended child counts as an intruder when its peak is more than 5 times the galaxy's median brightness at the same elliptical radius. Spiral arms and HII regions stay within a factor of about 2–3 of that median.
- For an intruder whose peak lies on the disk (inside R90), only the pixels at least 3 times brighter than the disk at their own radius are masked. For an intruder whose peak lies beyond R90, the whole child is masked.

Foreground stars come from Gaia DR3 (Gaia Collaboration 2023). A source is a star if its parallax exceeds 3σ or its proper motion exceeds 5σ. It is masked with a radius that grows with its brightness. Bright knots inside a galaxy can be given spurious proper motions, so a Gaia source on the disk itself counts as a star only with a parallax above 5σ or a clear brightness excess (3 times the disk) at its position. The last two rules were added after a visual check of the 20-galaxy pilot showed masks covering spiral arms. They were fixed before any correlation was computed (Section 6.3).

**Centre.** The centre is the nucleus: the brightest smoothed pixel, refined by an iterated Gaussian-windowed first moment. It is never the flux-weighted centroid of the whole galaxy, because that removes m = 1 by construction. The median offset from the SDSS catalogue position is 0.05″.

**Geometry.** The position angle and axis ratio q come from the outer disk, 0.6–1.2 R90, where bars distort the isophotes least. Within isophote bands, 1/r² is fitted as A − B cos 2(ψ − θ), which for elliptical isophotes gives B/A = (1 − q²)/(1 + q²) exactly. Unlike plain second moments, this fit is not biased by masked sectors. The SDSS exponential-fit axis ratio and position angle, rotated into the image frame with the WCS, are a cross-check. The disk is deprojected by dividing the minor-axis coordinate by the observed q, and the inclination follows from cos²i = (q² − q0²)/(1 − q0²).

**Fourier decomposition.** In each deprojected annulus we fit

I(R, φ) = A0(R) + Σ_{m=1}^{4} A_m(R) cos m[φ − φ_m(R)]

by weighted linear least squares on the unmasked pixels. The normalised amplitude is a_m = A_m / A0, in the one-sided cosine convention, so that I = I0 (1 + ε cos φ) gives a_1 = ε.

- The annuli run from 1 PSF FWHM to 1.5 R90, with width max(1.5 px, 0.1 R).
- An annulus is used only if it has at least 30 pixels, at least 75% azimuthal coverage, no gap larger than 90° and A0/σ(A0) ≥ 10.
- A galaxy needs at least 60% valid annuli between R50 and R90, and S/N ≥ 30 over that range.

Three summary statistics are used.

1. The primary lopsidedness statistic is ⟨A1/A0⟩, the mean over R50–R90 with equal weight in ln R (Reichard et al. 2008). The mean over 1.5–2.5 disk scale lengths (Zaritsky & Rix 1997) is also reported.
2. The radial trend is the gradient d(A1/A0)/d ln R over R50–R90.
3. The bar statistic is A2_max, the largest A2/A0 inside R90 (Díaz-García et al. 2016). A secondary bar flag requires a local maximum of at least 0.2 with the m = 2 phase constant to 20° over at least 3 annuli and 2 PSF FWHM (Aguerri et al. 2009).

**Uncertainties and the empirical null.** Each galaxy is remeasured in 50 Monte Carlo realisations that perturb the pixels within their noise and redraw the centre, geometry and background within their uncertainties. Because A1 is a positive-definite amplitude, noise biases it upwards. We do not correct this with an analytic formula. On our mocks the Reichard et al. (2008) correction removes only 2–8% of the bias, and the per-annulus √(A² − 2σ²) form over-corrects by 200% (`docs/methods.md`). Instead, every galaxy gets its own empirical null: 100 perfectly symmetric mock images built from its own azimuthal mean profile A0(R), with its own noise map, mask and geometry. These are measured by the same code with the same perturbations. A galaxy is "detected" if its ⟨A1/A0⟩ exceeds the 95th percentile of its null.

**Statistics.** The five hypotheses, their primary tests and their failure criteria were written in a dated analysis plan before any galaxy was measured (`docs/analysis_plan.md`, 2026-09-18).

- Correlations are Spearman or partial Spearman. The partial version ranks the variables and removes the controls (redshift, resolution S, axis ratio, S/N, and for H3 the separation to the nearest neighbour in units of R90).
- Each correlation has a bootstrap 68% interval that also perturbs every measurement within its error, and a permutation p-value from 5,000 permutations.
- The bar test is a ROC AUC.
- One primary p-value per hypothesis is corrected with Benjamini–Hochberg at α = 0.05.

## 4. Validation on synthetic galaxies

Before any real result was trusted, the pipeline was run on synthetic exponential disks of known structure. The mocks are matched to the median galaxy of the sample: h = 9.1 px, R50 = 14.2 px, R90 = 32.0 px, PSF FWHM = 2.9 px, and the sample's median S/N of 199 (`results/validation/`). The mocks gave the following results.

- **Centring.** An offset centre δ produces a spurious A1/A0 = 2 I1(δ/h)/I0(δ/h), with I_n the modified Bessel functions. The pipeline reproduces this to within 0.003 for δ = 0–2 px (the 0.003 is a pixel-sampling floor that is present at zero offset), with and without the PSF (Fig. 1a). On noisy, PSF-convolved mocks the nucleus is recovered to 0.10 px (median, 0.20 px at 95%). That corresponds to a spurious A1/A0 of 0.011–0.022, about a sixth of the sample median. This uncertainty is included in each galaxy's null.
- **Noise and the null.** On symmetric mocks the null's false-positive rate is 5% at S/N = 50–200, as designed, and 15% (3 of 20) at S/N = 400 (Fig. 1b). At the sample's typical S/N, an injected a1 = 0.05 is detected in 20 of 20 mocks and a1 = 0.02 in 6 of 20. The noise bias in ⟨A1/A0⟩ for a1 = 0.10 falls from 0.033 at S/N = 50 to 0.002 at S/N = 200. Below S/N = 30 the galaxy is rejected.
- **Resolution.** With a1 = 0.08 and a2 = 0.10 injected, the recovered ⟨A1/A0⟩ stays within 5% of its high-resolution value down to S = 2. The recovered A2 stays within 7% for S ≥ 3. The sample has S ≥ 4.
- **Inclination.** Through the full geometry chain (fitted q and position angle), ⟨A1/A0⟩ is recovered within 0.014 of the injected 0.08 at every q from 1.0 to 0.3 (Fig. 1c). Without deprojection, A2/A0 grows to 1.05 at q = 0.5 against a true 0.10. That is why the bar test must use deprojected amplitudes. An m = 2 that stays constant out to the edge of the disk is degenerate with ellipticity: 40–70% of it is absorbed into the fitted q, and it is recovered as 0.03–0.06. A bar confined inside 0.4 R90 is not affected. For q ≥ 0.5 it is recovered at A2_max within 0.003 of its true-geometry value, and flagged in 90–100% of mocks.
- **Contamination.** An unmasked foreground star with 2% of the disk flux adds 0.06 to ⟨A1/A0⟩, and one with 5% adds 0.14. With a correct or offset mask the error is below 0.002, and with an undersized mask it is at most 0.010 (Fig. 1d). For an extended companion the correct mask still leaves +0.012 to +0.017. This is the price of the hole the mask cuts in the azimuthal coverage.

## 5. Results

### 5.1 H1: lopsidedness is measurable in nearly every disk

Of the 481 random galaxies, **466 (96.9%, 68% interval 95.9–97.7%) have ⟨A1/A0⟩ above the 95th percentile of their own symmetric null**. The expected rate if there were no lopsidedness is 5%; the binomial p-value is below double precision. The median ⟨A1/A0⟩ is 0.126 (interquartile range 0.104). The median of the galaxies' own nulls is 0.027, so the typical disk is 4.3 times its noise floor (Fig. 2). 63% of disks have ⟨A1/A0⟩ > 0.1, and 22% have ⟨A1/A0⟩ > 0.2.

Over 1.5–2.5 scale lengths the median is 0.101, and 15% of disks exceed 0.2. Rix & Zaritsky (1995) found 30% above 0.20 at 2.5 scale lengths in K′ (Jog & Combes 2009). Their value is measured at the outer edge of that range rather than averaged over it, in a different band and sample, so the two numbers are not directly comparable.

This test has a precisely limited meaning. The null contains noise and measurement error only, not the clumpy, stochastic structure of a real star-forming disk. H1 therefore shows that A1 is measured well above the observational floor in almost every disk. It does not on its own show that every disk is dynamically lopsided.

### 5.2 H2: lopsidedness grows with radius

The stacked median profile rises steadily out to R90 (Fig. 3a). A1/A0 is 0.037 at 0.3 R50, 0.076 at R50, 0.108 at 1.5 R50 and 0.175 at 2.2 R50, close to R90. The gradient d(A1/A0)/d ln R over R50–R90, minus the gradient of each galaxy's own null, has a median of **0.076 (68% interval 0.069–0.082)** and is positive in 73% of disks (Wilcoxon p = 2 × 10⁻³²). Because the null gradient (median 0.022) has been removed, the rise is not caused by the falling S/N in the outer disk. A rise with radius agrees with Rix & Zaritsky (1995) and Zaritsky et al. (2013).

The stacked m = 2 profile behaves differently (Fig. 3b). It peaks at A2/A0 ≈ 0.18 near 0.85 R50, where bars sit, dips to 0.13 at 2 R50, and rises again in the outer disk, where two-armed spirals and noise take over.

### 5.3 H3: A1 tracks disturbed and merger-like morphology

After controlling for redshift, resolution, axis ratio, S/N and nearest-neighbour separation, ⟨A1/A0⟩ correlates with the Galaxy Zoo merger vote with **ρ = +0.29 (0.25–0.33, p < 10⁻³, n = 481)**. Several variants agree:

- with the 21 enriched merger galaxies included: ρ = +0.33;
- with the "disturbed" vote instead of the merger vote: ρ = +0.33;
- with the number of masked companions as an extra control: ρ = +0.29.

The confound feared in the plan, a projected neighbour inflating both A1 and the merger vote, does not show up here. The neighbour separation correlates with the merger vote (ρ = −0.14), as Willett et al. (2013) warned, but not with A1 (ρ = +0.01, p = 0.77).

Two cautions keep this from being read as "mergers cause lopsidedness". First, volunteers vote "disturbed" or "merger" partly because a galaxy looks asymmetric, and asymmetry is exactly what A1 measures, so part of the correlation is shared definition. Second, the correlation comes mainly from the bulk of the sample at merger votes below 0.2. The direct comparison of the 13 strong mergers (vote > 0.3) with mass-, redshift- and inclination-matched controls gives a median difference of +0.077 that is not significant (p = 0.11). H3 is supported as an association with visual morphology, not as a causal statement.

### 5.4 H4: A2 recovers Galaxy Zoo bars

The deprojected A2_max separates galaxies voted barred (p_bar ≥ 0.5, N = 158) from those voted unbarred (p_bar ≤ 0.2, N = 199) with a **ROC AUC of 0.85 (0.81–0.86, p < 10⁻³)**. The median A2_max is 0.41 for barred galaxies and 0.23 for unbarred ones (Fig. 4). Across all 481 galaxies, A2_max rises with the bar vote (partial ρ = +0.55). Among clearly spiral galaxies, A2/A0 over R50–R90 rises with the "two arms" vote (partial ρ = +0.52, n = 384).

The same test on amplitudes measured **without deprojection** gives AUC = 0.48, no better than chance. The unbarred galaxies are on average more inclined (median q 0.71 against 0.78), and projection alone gives an inclined disk a large m = 2 that swamps the bar. Deprojection is therefore essential for an m = 2 measurement in this sample. The secondary bar flag is less clean than the continuous statistic: it is set for 87% of Galaxy Zoo bars but also for 43% of Galaxy Zoo unbarred disks, where spiral arms raise the inner A2.

Lopsidedness and bar strength are unrelated (exploratory partial ρ = +0.04, p = 0.40). Zaritsky et al. (2013) found the same at 3.6 µm.

### 5.5 H5: lopsidedness is strongest in low-density disks

⟨A1/A0⟩ falls with stellar surface mass density, **partial ρ = −0.44 (−0.47 to −0.39, p < 10⁻³)** after the controls (Fig. 5c). Over the sample's range of log Σ* (about 7.2 to 9.1 M⊙ kpc⁻²), the binned median falls from about 0.20 to 0.07. It also falls with stellar mass (partial ρ = −0.40) and with concentration (−0.26). Reichard et al. (2008) found the same ordering in 25,155 SDSS galaxies, with Σ* the strongest of the three.

S/N and Σ* are strongly correlated in this sample (ρ = 0.78), because denser disks have brighter surfaces. ⟨A1/A0⟩ also falls with S/N (ρ = −0.44). The trend is not a noise artefact, for three reasons:

- it survives controlling for S/N (−0.44);
- it survives using the null-subtracted amplitude (−0.44);
- it holds in the high-S/N half of the sample alone (ρ = −0.40, 240 galaxies), where the noise bias is negligible.

The two variables cannot be separated completely with this sample.

All four primary tests that could fail (H2–H5) are significant after the Benjamini–Hochberg correction, and so is H1 (all q ≤ 2 × 10⁻⁴, the permutation floor; `results/tables/hypotheses.csv`).

## 6. Systematics

**6.1 Dependence on observing conditions.** Across the 481 galaxies, ⟨A1/A0⟩ shows no trend with:

- resolution S: ρ = −0.035, p = 0.44;
- residual sky gradient across R90: ρ = −0.024, p = 0.60;
- PSF width: ρ = +0.013;
- the fraction of the cutout off the frame edge: ρ = +0.006.

Its weak trends with axis ratio (ρ = +0.12) and with centre uncertainty (ρ = +0.12) are of the size expected from the validation and are among the controls (`results/tables/systematics_real.csv`, Fig. 5).

**6.2 Geometry.** For nearly face-on disks the position angle is poorly defined, and two-armed spirals pull the fitted isophotes toward their own orientation. We therefore remeasured every galaxy with the SDSS exponential-fit geometry instead of our own (`results/tables/geometry_systematic_stage500.csv`).

- The median position-angle difference is 6.2°.
- ⟨A1/A0⟩ changes by a median of 0.000 (16–84% range −0.016 to +0.012), and 59 of 525 galaxies move by more than 0.03.
- Every primary result survives the swap: H3 ρ = +0.28, H4 AUC = 0.79, H5 ρ = −0.46.

**6.3 Masking.** A visual check of the pilot found masks covering a spiral arm and HII regions. This led to the on-disk masking rules of Section 3, fixed before any correlation was computed. As a test, every masked patch on the disk was removed and each galaxy remeasured (`results/tables/mask_audit_stage500_*.csv`). The median change in ⟨A1/A0⟩ is zero, and 47 of 523 galaxies change by more than 0.02. The primary results are unchanged: H3 ρ = +0.31, H5 ρ = −0.43, and the bar AUC is 0.85.

## 7. Discussion

Taken together, the results describe lopsidedness in the following way. It is measurable in essentially every disk in the sample. It grows outward through the disk. It is stronger where the disk is diffuse and of low mass, and it goes with a disturbed visual appearance. It is unrelated to the strength of the bar.

The density dependence is what one expects if a given external push, whether a tidal encounter, a minor merger or asymmetric gas accretion, distorts a self-gravitating disk more easily when the disk is less dense. A lopsided or off-centre dark halo would affect diffuse, dark-matter-dominated disks most for the same reason (Jog & Combes 2009). The outward rise is also expected in all of these pictures, because the outer disk is the least self-bound part.

The association with merger votes is consistent with an interaction origin for part of the lopsidedness (Bournaud et al. 2005; Ghosh et al. 2022). However, our strongest mergers are too few for a decisive matched test, and our data cannot rank the scenarios against each other. Doing so would need kinematics, H I, or environment measures that are independent of the image.

The m = 2 results show that a pipeline that deprojects reproduces the visual bar classifications well. Not deprojecting does not merely add noise to the bar signal: in this sample it removes the signal entirely.

## 8. Limitations

- **The null.** It is a noise-and-measurement null. Real disks contain stochastic, clumpy structure that the null does not, so H1 measures detectability, not dynamical lopsidedness.
- **Galaxy Zoo labels.** The vote fractions are probabilistic labels, not ground truth. The merger vote also partly records the asymmetry that A1 measures.
- **The sample.** It favours large, blue, low-concentration disks. The strong-merger tail is small: 26 galaxies, of which 13 could be matched to controls.
- **The band.** Measurements are in the i band only. Young stars and dust contribute less than in g or r, but not nothing.
- **Disk-wide m = 2.** An m = 2 that persists to the edge of the disk is partly absorbed into the fitted axis ratio. A2_max is therefore a bar measure, and it underestimates the strength of outer two-armed spirals.
- **Thin disk.** The mocks are infinitesimally thin, so deprojection errors from disk thickness are not tested.

## 9. Conclusions

We measured the m = 1 and m = 2 Fourier modes of 525 Galaxy Zoo 2 disk galaxies in SDSS i-band images. The pipeline was validated on synthetic galaxies, and each galaxy was compared with its own symmetric null.

1. Lopsidedness is measurable above the observational floor in 97% of disks. The median ⟨A1/A0⟩ over R50–R90 is 0.13.
2. A1/A0 rises outward, from 0.04 at 0.3 R50 to 0.18 near R90.
3. A1 correlates with the Galaxy Zoo merger and disturbed votes (ρ ≈ +0.3), independently of projected neighbours. Part of this link is shared definition, and the strongest mergers are too few for a decisive matched test.
4. Deprojected A2 identifies Galaxy Zoo bars with AUC = 0.85. Without deprojection the separation disappears.
5. Lopsidedness is strongest in low-surface-density, low-mass, low-concentration disks (partial ρ = −0.44 with Σ*). This confirms Reichard et al. (2008) with a deprojected, null-calibrated measurement.

All results survive replacing our geometry with SDSS's and removing every mask on the disk.

## Data and code

All data are public: Galaxy Zoo 2 (Hart et al. 2016), SDSS DR17 and Gaia DR3. Every number in this paper is produced by the scripts in the project repository: `scripts/run_galaxies.py`, `run_validation.py`, `run_analysis.py`, `audit_masks.py` and `geometry_systematic.py`. The tables they write are in `results/`.

## Figures

- **Fig. 1.** Validation on synthetic galaxies. (a) Spurious A1 from a centring error against the Bessel-function prediction, and the nucleus position error (`results/figures/validation/centring.png`). (b) Noise bias and the null's detection rate against S/N (`noise.png`). (c) Recovery of A1 and A2 against axis ratio through the full geometry chain (`inclination.png`). (d) The effect of stars and companions, unmasked and masked (`contamination.png`).
- **Fig. 2.** H1: measured ⟨A1/A0⟩ against each galaxy's own null (`results/figures/analysis/h1_a1_vs_null.png`).
- **Fig. 3.** H2: stacked median profiles of A1/A0 and A2/A0 against R/R50 (`h2_stacked_profiles.png`).
- **Fig. 4.** H4: A2_max for Galaxy Zoo barred and unbarred galaxies, and against p_bar (`h4_bars.png`).
- **Fig. 5.** H3 and H5: ⟨A1/A0⟩ against the merger vote, the neighbour separation and log Σ* (`h3_h5_scatter.png`). Systematics against S, q and S/N (`systematics_real.png`).

## References

- Abdurro'uf et al. 2022, ApJS 259, 35 (SDSS DR17)
- Aguerri J. A. L., Méndez-Abreu J., Corsini E. M. 2009, A&A 495, 491
- Athanassoula E., Misiriotis A. 2002, MNRAS 330, 35
- Bournaud F., Combes F., Jog C. J., Puerari I. 2005, A&A 438, 507
- Díaz-García S., Salo H., Laurikainen E., Herrera-Endoqui M. 2016, A&A 587, A160
- Favaro et al. 2024, ApJ 978, 63
- Gaia Collaboration, Vallenari A. et al. 2023, A&A 674, A1
- Ghosh S., Saha K., Jog C. J., Combes F., Di Matteo P. 2022, MNRAS 511, 5878
- Hart R. E. et al. 2016, MNRAS 461, 3663
- Jog C. J., Combes F. 2009, Phys. Rep. 471, 75
- Masters K. L. et al. 2011, MNRAS 411, 2026
- Reichard T. A., Heckman T. M., Rudnick G., Brinchmann J., Kauffmann G. 2008, ApJ 677, 186
- Rix H.-W., Zaritsky D. 1995, ApJ 447, 82
- Willett K. W. et al. 2013, MNRAS 435, 2835
- Zaritsky D., Rix H.-W. 1997, ApJ 477, 118
- Zaritsky D. et al. 2013, ApJ 772, 135
