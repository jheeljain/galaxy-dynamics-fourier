# Research log

One dated entry per work session, appended when that stage is finished. Newest last.

Every number quoted here must come from code in this repo that has actually
run, and the entry must name the script or table it came from.

## Template

```
## YYYY-MM-DD — Pxx <title>

**Done.**
- …

**Found.** (numbers only, each with the script or table it came from)
- …

**Open issues / uncertain.**
- …

**Next.**
- …

**Commit.** `<short sha>` `<message>`
```

---

## 2026-09-18 — Project setup

**Done.**
- Checked the environment: Python 3.13 and 3.12 installed, git 2.49.0,
  17.48 GB free on C:, 7.71 GB total RAM. Not inside OneDrive.
- Confirmed the git top level is the project folder. The repository already
  existed with commit `e0d94c6` (project notes and the literature list), so
  `git init` was not needed; the branch was renamed
  `master` -> `main`.
- Created `.venv` on Python 3.12.5, upgraded pip to 26.2.1, installed the
  dependency list, and installed the optional `statmorph` successfully.
- Wrote `requirements.txt` (direct deps, minimum versions) and
  `requirements-lock.txt` (`pip freeze`, 134 packages).
- Created the planned layout: `src/disk_fourier/` with 14 docstring-only
  modules plus a working `config.py`; `scripts/`, `scripts/figures/`, `tests/`,
  `notebooks/`, `config/`, `docs/`, `logs/`, `poster/`, `paper/`;
  `data/{external,raw,interim,processed}` and `results/{tables,figures,validation}`,
  each with a `.gitkeep`.
- Wrote `config/config.yaml` with the eight required sections and PLACEHOLDER
  values, each commented with the stage that decides it, and
  `src/disk_fourier/config.py` (loader, `config_hash()`, and a `get()` that
  refuses to return a PLACEHOLDER).
- Wrote `.gitignore`, `data/README.md`, `docs/decisions.md`,
  `docs/analysis_plan.md`, `docs/methods.md` and `README.md`.
- Added `tests/test_smoke.py` (imports every module, loads the config, checks
  the hash is stable and that the layout exists).

**Found.** (from `pip freeze` / `tests/test_smoke.py`)
- Installed versions: numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, astropy 8.0.1,
  astroquery 0.4.11, photutils 3.0.0, scikit-image 0.26.0,
  scikit-learn 1.9.1, statsmodels 0.15.0, matplotlib 3.11.2, pyarrow 25.0.1,
  statmorph 0.7.2, pytest 9.1.1.
- `config/config.yaml` currently holds 55 PLACEHOLDER values and hashes to
  `d075c5b6e8c1` (`disk_fourier.config.load_config().placeholders()`).

**Open issues / uncertain.**
- No astronomy data has been downloaded. Nothing scientific has been verified.
- 17.48 GB free is only just above the 15 GB gate, and the 500-galaxy
  run has not been sized yet. per-galaxy disk cost must be estimated before any
  bulk download, and `sdss.min_free_disk_gb` (5 GB) aborts it otherwise.
- pandas 3.0 and numpy 2.5 are recent majors. pandas 3.0 changes the default
  string dtype and copy semantics; if a later stage hits an incompatibility
  with astropy/statsmodels, pinning pandas <3 is the fallback.
- No GitHub remote yet.

**Next.**
- Research design: fill `docs/analysis_plan.md` and `docs/methods.md`, and
  fix the hypothesis list before any data is touched.

**Commit.** see `git log`

---

## 2026-09-19 — Research design, methods and derivation tests

**Done.**
- Verified every entry in `docs/literature.md` tagged as required reading or as
  a method source: arXiv metadata through the arXiv API, and journal, volume,
  pages and year through CrossRef DOI records. Six journal references were
  wrong or incomplete and are now fixed.
- Read the defining Fourier equation out of each method paper and wrote the
  result up as a normalisation audit. This was the thing I was most worried
  about, because amplitude conventions differ by factors of two.
- Wrote `docs/analysis_plan.md` as a dated pre-registration: five hypotheses,
  each with its variables, sample, test, and what would support **and** refute
  it; the Galaxy Zoo gating thresholds; the controls; and the exploratory list
  kept separate.
- Wrote `docs/methods.md` as the authoritative, self-contained methods
  statement, with the derivations worked through rather than asserted.
- Recorded ten research-design decisions (RD1-RD10) and one amendment (D004a)
  in `docs/decisions.md`.
- Added `tests/test_derivations.py`: 73 tests covering the centring
  derivation, the noise identity, the analytic bias corrections and the
  pitch-angle relation, with seeded Monte Carlo and tolerances derived from the
  algebra.

**Found.**
- Every method paper whose defining equation could be read uses the same
  one-sided cosine convention this project uses, so no factor-of-two conversion
  is needed for them. Two exceptions: Reichard et al. (2008) never state their
  normalisation (it is inferred from a parameter count, 11 free parameters in
  12 azimuthal bins), and Rix & Zaritsky (1995) cannot be checked at all
  because the only available scan has no text layer.
- No verified source exists for the `q0 = 0.2` I had assumed. Favaro et al.
  (2024) measure `<c/a> = 0.124 +/- 0.033` on 133 edge-on S4G spirals, which is
  the population our comparison samples come from, so `q0 = 0.124` is now the
  adopted value (RD1).
- Deprojection must divide the minor-axis coordinate by the **observed** axis
  ratio `q`, not by `cos i`. With `q0 = 0.124` the two differ by 4.4% at
  `b/a = 0.4`, and the residual is an uncorrected ellipticity that feeds
  straight into `A2_norm` (RD10, `tests/test_derivations.py`).
- Neither analytic noise-bias correction is usable as the primary treatment.
  The Reichard et al. (2008) correction removes 1.6-7.9% of the bias over
  `A_true = 0.02-0.10`; the per-annulus `sqrt(A^2 - 2 sigma^2)` form
  overcorrects by 206% at `A_true = 0.10`. The null is therefore calibrated
  empirically on symmetric mocks (RD8).
- **My m = 2 centring expression was wrong**, and the new tests caught it.
  Dropping the `(delta^2/2R) sin^2(phi)` term in the radius expansion removes
  m = 2 power at the same order as the Bessel term it keeps. The correct result
  is `A2_norm = 2 I_2(eps)/I_0(eps) + delta^2/(4 R h)`, so the Bessel-only
  expression is 10% low at `R = 10h`. The m = 1 result is unaffected, because
  the dropped term has no m = 1 content — which is also why `A1_norm ~ delta/h`
  survives to within 0.2% even at `R = 0.5h`.
- A centring error contaminates m = 1 at first order and m = 2 only at second
  order. Lopsidedness is the fragile measurement; the bar measurement is
  comparatively forgiving.

**Open issues / uncertain.**
- Still no data of any kind, and no pipeline code beyond configuration.
- Four decided values are not yet written into `config/config.yaml`:
  `geometry.q0`, `sdss.band_primary`, `sample.axis_ratio_min` and
  `fourier.metrics.bar_phase_tolerance_deg`. Listed at the bottom of
  `docs/decisions.md`.
- Rudnick & Rix (1998) is missing from the literature list but is the source
  Reichard et al. cite for the noise-bias correction. Verify and add it.
- The inclination and resolution cuts are provisional. They are meant to be set
  by the synthetic experiments, not by citation.

**Next.**
- Build the synthetic galaxy generator, with the exact input truth retained so
  recovery can be measured automatically.

---

## 2026-09-20 — Configuration values and the synthetic galaxy generator

**Done.**
- Wrote the four already-recorded decisions into `config/config.yaml`:
  `geometry.q0 = 0.124`, `sdss.band_primary = i`, `sample.axis_ratio_min = 0.4`
  (provisional) and `fourier.metrics.bar_phase_tolerance_deg = 20`. Also moved
  r into `bands_secondary`, which follows from the band change. Configuration
  now hashes to `3678b42fc8ed`, with 52 values still undecided.
- Built `src/disk_fourier/synthetic.py`: exponential disk with injected m = 1
  and m = 2 at arbitrary phase, projection, centre placement, Gaussian or
  supplied PSF, sky and shot noise, point-source and extended contaminants,
  and mask construction from the recorded truth. Nothing has a physically
  motivated default, because the ranges worth sweeping should come from the
  real sample rather than from me.
- Added `tests/test_synthetic.py`, 56 tests. 182 in total now, all passing,
  identical across repeated runs.

**Found.**
- The generator recovers injected amplitudes to better than 2e-4 in `A1_norm`
  across axis ratios 1.0 to 0.4, so the closed-form truth holds in practice as
  well as on paper.
- **A sampling systematic worth knowing about before choosing annuli.** A
  disk-plane annulus of width w spans only `q w` image pixels along the minor
  axis. At `q = 0.4` a 4 px annulus is therefore badly undersampled near the
  minor axis, and the `A2_norm` error grows to 9.5e-3 against 2.4e-3 for a 2 px
  annulus; at `q = 1` both stay near 1e-3. `A1_norm` is an order of magnitude
  more robust throughout. The mock's truth is exact, so this is purely a
  measurement effect, and it argues for narrow annuli. Recorded in
  `docs/methods.md` section 5.3 with the numbers.
- Two of my own assumptions were wrong and the tests caught both. I had
  asserted that `|a1| + |a2| < 1` is required for the model to stay positive;
  it is sufficient but not necessary, since the modes can partly cancel
  (`a1 = 0.8, a2 = 0.5` has a minimum of 0.34). And I had asserted that the
  corner of an 81-pixel frame would be sky-dominated at `i0 = 100`, `h = 10`;
  the disk still contributes there and shot noise is four times the sky term.
  The positivity check is now grid-independent, and the noise test compares
  against a noiseless twin instead of guessing.

**Open issues / uncertain.**
- Still no real data. The mocks are structurally right but not yet
  photometrically SDSS-like: the PSF width distribution and the per-pixel noise
  parameters have to come from the `Field` table, so `validation.psf_fwhm_arcsec`
  stays undecided on purpose.
- The mocks assume an infinitesimally thin disk, so they cannot test
  thick-disk deprojection error. Parameterising by observed `q` rather than by
  inclination keeps that limitation out of the inclination experiment, but it
  does not remove it.
- The empirical null of RD8 can be built and tested now, but cannot be
  computed until there are real galaxies to match in signal-to-noise,
  resolution, masked fraction and inclination.

**Next.**
- The Fourier measurement engine, returning the per-annulus profile table with
  uncertainties and pixel counts. It must be cross-checked against the
  independent reference fit already in `tests/test_derivations.py`, never
  against itself.

---

## 2026-09-22 — The Fourier measurement engine

**Done.**
- Built `src/disk_fourier/fourier.py`: `fit_annulus` for a single annulus,
  `annulus_edges` for linear or logarithmic binning, and `measure_profile` for
  a whole galaxy. Returns `A0`, `Am_cos`, `Am_sin`, `Am`, `Am_norm`, phases,
  uncertainties from the full fit covariance, pixel counts, azimuthal coverage,
  largest contiguous gap, residual RMS and chi-square per degree of freedom.
- Neither the annulus width nor the quality thresholds have defaults. The
  caller must choose, because both are measured systematics.
- Invalid annuli stay in the profile with NaN measurements and a reason string,
  so a profile never silently shortens.
- Added `tests/test_fourier.py`, 65 tests. 221 in total, all passing and
  identical across runs.

**Found.**
- The engine agrees with the independent reference fit to round-off for
  `m_max` = 1 to 6, including with a quarter and a half of the azimuth removed.
  Two separately written implementations landing on the same answer through
  non-orthogonal design matrices is the strongest check available here.
- The reported uncertainty is the real one. On complete coverage the amplitude
  error matches `sigma sqrt(2/N)` exactly, and it matches the scatter of 4000
  seeded realisations to within five standard errors.
- An azimuthal gap widens the error bar at **fixed pixel count**, so two
  annuli with the same number of pixels are not equally informative. This is
  the covariance term doing its job, and it is a concrete argument for
  calibrating the detection null per galaxy rather than from a formula.
- **A conclusion I put in `docs/methods.md` two commits ago was wrong, and is
  now withdrawn in the document.** I had written that narrow annuli were
  indicated, on the basis of two widths at one radius. Sweeping widths across a
  whole profile shows the dependence is not monotonic: at an axis ratio of 0.4
  the worst `A2_norm` error is 1.11e-2 with 3.1 px annuli and *worse*, 1.44e-2,
  with 1.5 px annuli, because the innermost annuli run short of pixels. Two
  effects compete and there is no general rule. Both tables are now in the
  document with the reversal stated plainly.
- What does survive: `A1_norm` recovers to better than 2e-3 in every
  configuration tested, while `A2_norm` degrades by more than an order of
  magnitude as the axis ratio falls, reaching about 1e-2 at 0.4 regardless of
  width. That is a systematic floor on any bar measurement in an inclined disk,
  and it is a property of the sampling, not of the mock, whose truth is exact.
- A mode with no signal degrades gracefully without a special case. On a
  constant annulus the amplitude comes back at round-off, its error stays
  correct at `sigma sqrt(2/N)`, and the phase error exceeds a full turn by many
  orders of magnitude because the first-order variance goes as `1/A^4`. That
  is the honest report for a direction that was never measured.

**Open issues / uncertain.**
- Still no real data, and the engine has never seen a galaxy.
- The annulus width, radial range and quality thresholds remain undecided on
  purpose. They are now clearly joint choices, not independent ones, and the
  resolution and inclination experiments have to set them together.
- The engine assumes independent Gaussian pixel noise. Correlated noise, from
  the background model or from a PSF wider than the annulus, is not represented
  and is left to the per-galaxy Monte Carlo.
- The `A2_norm` floor at low axis ratio may end up driving the inclination cut
  harder than the citation-based value currently in the configuration.

**Next.**
- The validation experiments: centring, noise, inclination, resolution and
  contamination, each producing a numerical summary table and a figure
  reproducible from it.

---

## 2026-09-25 — The master catalogue

**Done.**
- Downloaded the Hart et al. (2016) debiased Galaxy Zoo 2 table and its column
  notes, with URL, date, size and SHA-256 recorded in `data/README.md`.
- Queried SDSS DR17, joining `zoo2MainSpecz` to `PhotoObj`, `SpecObj`,
  `galSpecExtra` and `Field` server-side, under loose pre-cuts only.
- Joined the two on `dr7objid` and derived the physical quantities, producing
  `data/processed/master_catalog.parquet`, 54,219 rows x 125 columns.
- Wrote `docs/gz2_columns.md` and `docs/master_catalog_columns.md`, the latter
  generated from the saved table so it cannot drift out of step with it.
- Added `tests/test_catalog.py`; 232 tests in total, all passing.
- Diagnostic histograms in `results/figures/catalogues/`.

**Found.**
- Row counts: 239,695 in Hart16; 187,335 from the SDSS join alone; 55,520 after
  the loose pre-cuts; 54,219 matched (97.66%), one-to-one on both identifiers.
- **The Galaxy Zoo 2 table has six variants per answer, not four.** `_weight`
  and `_weighted_fraction` also exist. The debiased fractions are used, the raw
  ones kept for comparison, and the weighted pair ignored rather than mixed.
- **There is no `dr8objid` in the Hart16 table.** Only `dr7objid`, so
  `zoo2MainSpecz` is what bridges Galaxy Zoo to DR17 photometry.
- **The conditionality of the decision tree is not a detail, it is most of the
  sample.** `p_bar` is exactly zero for 22,232 galaxies (41%), and 96.7% of
  those have fewer than 20 votes on the bar question -- median 3. They were
  never asked. After the Willett et al. (2013) gate the sample is 16,081, only
  4.4% are exactly zero, and the median `p_bar` rises from 0.120 to 0.304.
- **A photometry failure mode that is not in any sentinel list.** 171 rows have
  `M_r > -17`, and the most extreme all sit at `petroMag_r` = 24.80 to five
  decimal places. These are not faint galaxies: they have R50 around 4 arcsec
  and log M* of 9 to 10.5. The Petrosian magnitude has failed and returned a
  fixed value. It needs an explicit cut at sample selection.
- The largest object has R50 = 86.5 arcsec, giving a resolution parameter of
  171, but log M* = 8.45. A 35 kpc half-light radius with 10^8.4 solar masses is
  not self-consistent; it looks like a deblending failure. A handful of such
  objects inflate the R50 and S tails.
- True sentinels converted to NaN: 341 in `sfr_tot_p50`, 619 in
  `specsfr_tot_p50`, 1 in `expPhi_r`.
- 52 rows (0.10%) have `expAB_r` below the intrinsic flattening q0 = 0.124, so
  cos^2 i is negative. Clipped to 90 degrees and flagged, not dropped.
- `expPhi_r` runs from -65.8 to 250.7 degrees, so it is not wrapped into a
  standard range. The geometry step has to handle that.
- `psffwhm_r` (per-object, 0.59-2.05 arcsec) and `psfWidth_r` (per-field,
  0.81-2.33 arcsec) are different measurements and are not interchangeable. The
  per-object value is used for the resolution parameter.
- The apparent comb in the axis-ratio histogram is not a data problem:
  `expAB_r` takes 53,913 distinct values across 54,219 rows. There are small
  pile-ups at round values, the largest being 85 galaxies at exactly 0.20,
  which look like fit boundaries.
- astroquery worked first time against numpy 2.5, pandas 3.0 and astropy 8,
  returning the full query in 17 seconds. The SkyServer fallback is kept but
  unused. Separately, pandas 3.0's string extension dtype is not a numpy dtype,
  which broke an `np.issubdtype` call in the documentation generator -- the
  first time the recent-majors risk noted at setup has actually bitten.

**Open issues / uncertain.**
- The 1,301 unmatched rows are only partly explained. `zoo2MainSpecz` has
  243,500 rows server-side against Hart16's 239,695, so Hart16 is the smaller
  selection; our unmatched skew brighter, and only 3.9% are fainter than the
  r <= 17.0 limit Hart16 states. Its exclusion criteria are not documented in
  the column notes.
- The Petrosian-failure and deblending-failure objects need explicit cuts, and
  the photometric flag bitmask has not yet been used for anything.
- Stripe 82 contributes 160 of the matched rows. All three sub-samples are
  normal depth, but Stripe 82 covers different sky and remains a candidate cut.
- The vote-count requirement is not neutral: it preferentially keeps galaxies
  that attracted more classifications, which correlates with apparent size and
  brightness. That selection has to be remembered when interpreting any trend
  against those quantities.

**Next.**
- Sample selection: the funnel from 54,219 to the analysis sample, with every
  cut counted and every rejection given a reason code.

---

## 2026-12-04 — Sample selection

**Done.**
- `scripts/build_parent_sample.py` applies the Galaxy Zoo 2 gate, the redshift,
  resolution and axis-ratio cuts and the photometric-flag cuts, with a reason
  code for every rejection (`data/processed/rejected.parquet`), and draws the
  pilot (20), the 100 and the 500 samples with the fixed seed.
- Funnel table `results/tables/selection_funnel.csv`; figures in
  `results/figures/selection/`.
- Decisions RD20-RD24 recorded.

**Found.** (from `results/tables/selection_funnel.csv` and the sample files)
- 54,219 -> 8,828 galaxies in the parent sample. The largest single cut is
  the 20-vote requirement on the Galaxy Zoo task 02 (-32,214).
- The random 500 contained only 5 galaxies with `p_merger_marg > 0.3`, so 25
  more were added as a flagged enriched set (RD23): 525 rows in total.
- The parent sample leans toward large, blue, low-concentration disks (RD24).

**Open issues / uncertain.**
- The image-dependent cuts (fits in the cutout, contamination, S/N) can only
  be applied after acquisition; they are listed as pending funnel rows.

**Next.**
- Image acquisition for the pilot, then the per-galaxy preprocessing.


## 2026-12-04 — Pipeline, validation, full-sample measurement and the paper

**Done.**
- Cutouts, preprocessing, Monte Carlo uncertainties (50 realisations) and a
  100-mock empirical null per galaxy, run on the 525-galaxy sample on the laptop.
- Masking fixed after the pilot visual check (RD35): companions inside R90 are
  trimmed to their cores, and Gaia sources on the disk count as stars only with
  significant parallax or a clear contrast.
- Mask audit (`scripts/audit_masks.py`) and geometry systematic
  (`scripts/geometry_systematic.py`) on the full sample.
- Synthetic validation: centring, noise, inclination (disk and bar), resolution
  and contamination (`results/validation/`).
- Hypothesis tests H1-H5 (`scripts/run_analysis.py`, `results/tables/hypotheses.csv`)
  and the paper draft (`paper/paper.md`).

**Found.** (from `results/tables/hypotheses.csv` and the audit tables)
- 466 of 481 random-sample disks (96.9%) have <A1/A0> over R50-R90 above their
  own null; median 0.126 against a null median of 0.027.
- A1/A0 rises outward; the null-corrected gradient is positive in 73% of disks.
- Merger vote vs lopsidedness: partial rho = +0.29; the matched test on the 13
  strongest mergers is not significant (p = 0.11).
- Deprojected A2_max separates GZ2 barred from unbarred with AUC 0.85; 0.48
  without deprojection, 0.79 with SDSS geometry, 0.85 with masks removed.
- Stellar surface density vs lopsidedness: partial rho = -0.44, -0.40 in the
  high-S/N half alone.

**Open issues / uncertain.**
- S/N and surface density are collinear (rho = 0.78); the H5 trend survives the
  S/N controls but cannot be fully separated from it.
- The merger vote partly reflects visible asymmetry, so H3 is partly circular.
- The bar result depends on deprojection; unbarred galaxies are more inclined.
- `results/figures/stage500/` holds diagnostics from before the mask fix and is
  not part of the record.
## 2026-12-05 — Sample enlarged to 3,025 galaxies

**Done.** Drew a larger random sample (stage5000: the 525 galaxies of stage500
followed by 4,500 random draws) and analysed its first 3,025 rows (stage3000),
so the sample stays random and nested. Added a spectroscopic close-pair test
(Ellison et al. 2008 criteria), synthetic amplitude recovery, bootstrap
intervals on every headline number, and the S/N-split test for H5. The
502-galaxy results are kept in `results/snapshot_stage500/` as a fallback.

**Found (2,885 random galaxies; `results/tables/hypotheses.csv`, `analysis_numbers.csv`).**
- 96.7% (96.4–97.1%) of disks are above their own null; median <A1/A0> 0.120.
- Null-corrected gradient +0.084, positive in 76% of disks.
- Merger vote: partial rho = +0.23 (0.21–0.24). The 50 matched strong mergers
  are more lopsided by +0.081 (p = 2e-5), significant now.
- Spectroscopic pairs (273): partial rho = +0.063 (p = 0.002); within 30 kpc
  (45) +0.060 (p = 4e-4).
- Bars: AUC 0.87; 0.52 without deprojection; 0.82 SDSS geometry; 0.84 masks removed.
- Surface density: partial rho = -0.47; -0.51 in the high-S/N half, -0.41 in
  the low-S/N half.

**Open issues / uncertain.**
- Measurement-perturbed bootstrap intervals can sit below the point estimate
  (bar AUC 0.87 vs 0.84–0.86); explained in the paper.
- S/N and surface density remain collinear (rho = 0.79).
- Contact sheet of 30 galaxies sent for a visual check; masks on knots inside
  a few disks to be confirmed.
