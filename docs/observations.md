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

*(filled in as the pilot and full runs proceed)*
