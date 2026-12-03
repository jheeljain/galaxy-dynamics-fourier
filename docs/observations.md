# Observations and watch list

A running record of what the data are doing: anomalies, failure modes,
surprising distributions, and the places a reader (or I) could be misled.
Newest entries at the bottom of each section. Every number names its source.

## Key focus areas (what to look at before trusting any result)

1. **Centring.** A 1 px centre error gives `A1_norm ~ 0.08` for `h = 12 px`,
   the same size as the signal (`docs/methods.md` 3.4). Check centre overlays
   on the pilot, and the correlation of `A1_norm` with the centre offset.
2. **Residual sky gradients.** A gradient makes a fake m = 1 in the faint outer
   disk, exactly where real lopsidedness is largest. Watch the background
   residual maps and whether outer `A1_norm` correlates with the fitted slope.
3. **Projected companions and stars.** Both inflate `A1_norm` and both raise
   the Galaxy Zoo merger vote (Willett et al. 2013). H3 is only meaningful with
   the separation control.
4. **Resolution and S/N dependence.** The measured median `A1_norm` is itself a
   function of `S = 2 R50 / FWHM` (Reichard et al. 2008). Never quote a
   "typical" value without the resolution it was measured at.
5. **Inclination and m = 2.** The `A2_norm` sampling floor rises from ~5e-3 at
   q = 0.7 to ~1e-2 at q = 0.4; and a real outer m = 2 is partly absorbed into
   the fitted axis ratio.

## Anomalies found so far

- 2026-09-25, catalogue: 17 galaxies have `petroMag_r = 24.80` exactly, a
  Petrosian failure rather than faint galaxies; removed by the NOPETRO flag
  (RD22).
- 2026-09-25, catalogue: 7 apparent giants (R50 up to 86.5 arcsec with
  log M* ~ 8.5) are deblending failures; 6 of 7 removed by the EDGE flag.
- 2026-09-25, catalogue: 41% of galaxies have `p_bar = 0` exactly because they
  were never asked the bar question; the vote gate fixes this, but any table
  using `p_bar` without the gate is wrong.
- 2026-09-26, selection: the random 500 had only 5 merger-like galaxies; 25
  were added and flagged `enriched` (RD23). Population numbers must use the
  random 500 only.
- 2026-09-26, selection: the sample leans toward large, blue, low-concentration
  disks, which pre-selects toward the lopsided population and narrows the
  concentration range to 0.71 of the catalogue's (RD24).

## Things that could be missed

- The 20-vote Galaxy Zoo gate keeps galaxies that are larger and brighter on
  the sky (RD19). Trends against apparent size are partly selection.
- `expPhi_r` is east of north and not wrapped; SDSS frames are not north-up.
  Any comparison of our PA with SDSS needs the WCS rotation.
- SDSS frames are already sky-subtracted by the pipeline, and that sky model
  can over-subtract around large galaxies. Our residual-background fit sits on
  top of it.

## Pipeline run notes

- 2026-12-04, acquisition: frames are 3.75 MB on average and take 3.9 s each
  (`data/raw/cutouts/manifest.csv`); 545 cutouts take 0.36 GB. The WCS pixel
  scale is 0.396 arcsec to within 0.04% for every frame.
- 2026-12-04, acquisition: the free-disk guard stopped the 525-galaxy run
  after the downloads were written but before the manifest was, because free
  space on C: fell by about 7 GB from something outside the project (the
  project's data is 0.36 GB). The manifest was rebuilt from the cutout headers
  (`scripts/rebuild_manifest.py`); frame checksums for those rows are lost.
  **Watch the free disk**: it was 19.9 GB at the start of the day, 13.1 GB after.
- 2026-12-04, acquisition: 39 of 545 cutouts run off the frame edge (up to
  23% of the stamp). Masked as NaN; the coverage and gap flags deal with it.
- 2026-12-04, Gaia: the VizieR mirror returned HTTP 404 for every query, so
  the ESA Gaia archive was used instead (2,775 sources over the 525 stamps).
- 2026-12-04, pilot: **merged companions.** Two of five "disturbed" pilot
  galaxies had a neighbouring galaxy inside the target's segmentation
  footprint; unmasked, it drove `A1_norm` to 1.7 at 1.5 R90 (RD27).
- 2026-12-04, pilot: **photutils isophotes returned the starting ellipse**
  unchanged on noiseless mocks (stop code 2), so a q that "agreed with SDSS"
  could simply have been the SDSS starting value. Replaced (RD28).
- 2026-12-04, tests: **the 3x3 box centroid is biased by up to 0.7 px**,
  i.e. a fake `A1_norm` of order 0.06 at the sample's scale length. Replaced
  by a windowed centroid accurate to 0.05 px (RD29).
- 2026-12-04, pilot: every pilot galaxy lies above its own noise-only null.
  This is expected (the null holds no clumpy structure), so H1 can only show
  that A1 is measurable, not that disks are dynamically lopsided (RD32).
- 2026-12-04, pilot: SDSS `expAB_r` can be pulled toward the bar's
  elongation in strongly barred galaxies (one pilot bar: q = 0.58 from SDSS against 0.90 from the outer
  isophotes). Galaxies with `geometry_disagrees` set should be looked at.
- 2026-12-04, researcher's visual check of the pilot contact sheet: masks inside the
  disk ellipse. The audit (`scripts/audit_masks.py`,
  `results/figures/mask_audit/pilot20_patches.png`) found two faults, fixed by RD35:
  a companion mask covering a spiral arm (1237664668433907879, 1,278 px, galaxy
  unmeasurable before, A1 = 0.085 after), and Gaia "stars" on disks with weak
  astrometry and no brightness excess (10 demoted across the 525,
  `summary_stage500.n_gaia_demoted`). After the fix 523 of 525 galaxies have a valid
  A1; removing every on-disk mask patch changes A1 by more than 0.02 in 47 of 523
  (`results/tables/mask_audit_stage500_galaxies.csv`).
- 2026-12-04, geometry: for nearly face-on disks the position angle is ill-defined
  and two-armed spirals pull the fitted angle (1237658203437596764: fitted 57 deg,
  SDSS 30 deg, A1 0.178 vs 0.151). Across the 525 the median PA difference is 6.2 deg,
  A1(SDSS geometry) - A1(fitted) has median 0.000 and 16-84% range [-0.016, 0.012],
  and 59 galaxies move by more than 0.03 (`results/tables/geometry_systematic_stage500.csv`).
- 2026-12-04, validation: a disk-wide m = 2 is partly absorbed into the fitted axis
  ratio (true 0.10 recovered as 0.03-0.06), but a bar confined inside 0.4 R90 is
  recovered in 100% of mocks for q >= 0.5 (`results/validation/bar_inclination.csv`).
  A2_max is a bar measure, not a measure of outer two-armed spirals.

## Findings to keep in view when interpreting

- **S/N and surface density are collinear** (Spearman 0.78 between S/N and
  log Sigma*). A1 falls with S/N (rho = -0.44, `results/tables/systematics_real.csv`).
  The H5 trend survives controlling for S/N (partial rho = -0.44), using
  null-subtracted A1 (-0.44), and in the high-S/N half alone (-0.40, 240 galaxies),
  so it is not a noise artefact, but the two cannot be separated completely.
- **H3 is partly circular.** Volunteers vote "merger" or "disturbed" partly because a
  galaxy looks asymmetric, which is what A1 measures. The partial correlation is
  driven by the bulk at p_merger < 0.2; the matched test on the 13 strong mergers is
  not significant (p = 0.11). Present H3 as consistency with visual morphology, not
  as evidence that mergers cause lopsidedness.
- **Without deprojection the bar signal vanishes** (AUC 0.48 against 0.85): GZ2
  unbarred galaxies are more inclined (median q 0.71 vs 0.78), so projection-induced
  m = 2 swamps the bar. Deprojection is essential, not optional.
- **A2_max floor.** GZ2-unbarred galaxies still have median A2_max = 0.23 and 43%
  carry the bar flag; spiral arms and residual ellipticity contribute. Use the
  continuous AUC, not the flag, for the bar result.
- **No dependence on resolution** (rho = -0.035, p = 0.44) or on residual sky
  gradient (rho = -0.024), the two systematics most feared in the plan.
