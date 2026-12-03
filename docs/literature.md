# Literature: verified reading list

**Verification round 1 (17 Sep 2026).** Each entry's arXiv identifier, title, author surnames and year were checked against the arXiv API or ADS. Journal volume and page numbers marked *(check)* were not verified.

**Verification round 2 (18 Sep 2026), research design.** For every **[MUST]** and **[METHOD]** entry:
- arXiv metadata re-checked through the arXiv API (`export.arxiv.org/api/query`, one batched request);
- journal, volume, pages and year resolved through CrossRef DOI content negotiation (`doi.org`, `application/vnd.citationstyles.csl+json`) — these are publisher records, so the *(check)* marks below are now resolved or explicitly marked UNVERIFIED;
- methods sections read from ar5iv HTML (`ar5iv.labs.arxiv.org/html/<id>`), or from the publisher/ADS PDF where ar5iv had no rendering.
- Author first names are still left out on purpose. Add them from ADS when you build the BibTeX file.
- Entries **not** tagged [MUST] or [METHOD] were not re-checked in round 2; they still carry their round-1 status.

**What could not be verified.** ADS (`ui.adsabs.harvard.edu`) requires JavaScript and served a CAPTCHA, so it was unusable this session. The ADS scan of Rix & Zaritsky (1995) downloaded (23 pages) but carries **no OCR text layer** (459 extractable characters), so its methods section could not be read. Its row in the method table is marked UNVERIFIED where it depends on that text, and is filled from two verified secondary sources instead, each labelled.

**Tags.**
- **[MUST]** Read this in week 1.
- **[METHOD]** Its method details go in the table at the bottom.
- ✓ = bibliographic record confirmed in round 2.

## Lopsidedness: observations

- **[MUST]** ✓ Jog & Combes (2009). *Lopsided spiral galaxies.* Physics Reports **471**, 75–111. doi:[10.1016/j.physrep.2008.12.002](https://doi.org/10.1016/j.physrep.2008.12.002). [arXiv:0811.1101](https://arxiv.org/abs/0811.1101)
  - The standard review: origin, dynamics and observations. Pages confirmed as 75–111.
  - Useful because it states the earlier results in one place: for Rix & Zaritsky (1995), "A1 … was given at the outermost point measured in the disk, i.e. at 2.5 exponential disk scalelengths … The mean value is 0.14, and 30% have A1 values more than 0.20".
- **[MUST] [METHOD]** ✓ Rix & Zaritsky (1995). *Nonaxisymmetric structures in the stellar disks of galaxies.* ApJ **447**, 82. doi:[10.1086/175858](https://doi.org/10.1086/175858). [ADS 1995ApJ...447...82R](https://ui.adsabs.harvard.edu/abs/1995ApJ...447...82R/abstract)
  - Sample: 18 face-on spirals in the K′ band.
  - A1 quoted **at 2.5 scale lengths**, not averaged over a range (Jog & Combes 2009, §2). Mean 0.14; 30% above 0.20.
  - **Methods section unreadable this session** (image-only ADS scan). See the note above.
- ✓ **[METHOD]** Zaritsky & Rix (1997). *Lopsided spiral galaxies and a limit on the galaxy accretion rate.* ApJ **477**, 118–127. doi:[10.1086/303692](https://doi.org/10.1086/303692). [arXiv:astro-ph/9608086](https://arxiv.org/abs/astro-ph/9608086)
  - *Promoted to [METHOD] in round 2.* This is the direct companion to Rix & Zaritsky (1995): same authors, **same analysis software**, and it is the paper that actually defines the ⟨A1⟩-over-1.5–2.5-h statistic that this project uses as its secondary measure. It is readable, so it stands in for the RZ95 methods text.
  - 60 field spirals (43 new + 17 re-analysed from RZ95), I (0.8 µm) and K′ (2.2 µm).
  - Round-1 note said ApJ *(check volume)*; CrossRef resolves it to **ApJ 477, 118–127 (1997 March)**.
- **[METHOD]** ✓ Bournaud, Combes, Jog & Puerari (2005). *Lopsided spiral galaxies: evidence for gas accretion.* A&A **438**, 507–520. doi:[10.1051/0004-6361:20052631](https://doi.org/10.1051/0004-6361:20052631). [arXiv:astro-ph/0503314](https://arxiv.org/abs/astro-ph/0503314)
- Rudnick, Rix & Kennicutt (2000). *Lopsided galaxies, weak interactions, and boosting the star formation rate.* ApJ *(check volume)*. [arXiv:astro-ph/0003109](https://arxiv.org/abs/astro-ph/0003109)
- **GAP found in round 2: Rudnick & Rix (1998)** is missing from this list but is needed twice — Reichard et al. (2008) take their noise-bias correction "in the manner used in the past (e.g., Rudnick & Rix 1998)", and Jog & Combes (2009) cite it for 54 early-type (S0–Sab) galaxies in R band, 20% of which have A1 > 0.19 over 1.5–2.5 R_exp. Add and verify it in round 3.
- **[MUST] [METHOD]** ✓ Reichard, Heckman, Rudnick, Brinchmann & Kauffmann (2008). *The lopsidedness of present-day galaxies: results from the Sloan Digital Sky Survey.* ApJ **677**, 186–200. doi:[10.1086/526506](https://doi.org/10.1086/526506). [arXiv:0710.0589](https://arxiv.org/abs/0710.0589)
  - Sample: 67,107 SDSS DR4 Main-sample galaxies at z ≤ 0.06, reduced to **25,155** after the inclination, seeing and S/N cuts. Measured in g, r and i.
  - A1 is averaged over R50–R90, with no deprojection.
  - Cuts: b/a > 0.4, S = 2R50/FWHM ≥ 4, S/N > 30 in **any** of g, r, i.
  - Lopsidedness is strongest in galaxies with low stellar surface mass density.
  - Noise-bias correction: `A_m = sqrt(⟨a_m⟩² − (δ⟨a_m⟩)²)`.
  - Their A1 > 0.08 is the threshold at which "clear distortions in shape and/or brightness are visible".
- Reichard, Heckman, Rudnick et al. (2009). *The lopsidedness of present-day galaxies: connections to the formation of stars, the chemical evolution of galaxies, and the growth of black holes.* ApJ 691, 1005. [arXiv:0809.3310](https://arxiv.org/abs/0809.3310)
- **[METHOD]** ✓ van Eymeren, Jütte, Jog, Stein & Dettmar (2011). *Lopsidedness in WHISP galaxies.* A&A **530**.
  - I. Rotation curves and kinematic lopsidedness, **A29**. doi:[10.1051/0004-6361/201016177](https://doi.org/10.1051/0004-6361/201016177). [arXiv:1103.4928](https://arxiv.org/abs/1103.4928)
  - II. Morphological lopsidedness, **A30**. doi:[10.1051/0004-6361/201016178](https://doi.org/10.1051/0004-6361/201016178). [arXiv:1103.4929](https://arxiv.org/abs/1103.4929)
  - **This is H I (21 cm), not starlight.** Its amplitudes are not directly comparable with ours.
- **[MUST] [METHOD]** ✓ Zaritsky, Salo, Laurikainen et al. (2013). *On the origin of lopsidedness in galaxies as determined from the Spitzer Survey of Stellar Structure in Galaxies (S4G).* ApJ **772**, 135. doi:[10.1088/0004-637X/772/2/135](https://doi.org/10.1088/0004-637X/772/2/135). [arXiv:1305.2940](https://arxiv.org/abs/1305.2940)
  - 26 authors. Sample: 2,352 → 186 meeting the selection criteria → **167** with profiles covering 1.5–2.5 R_S completely. 3.6 µm.
  - Lopsidedness is generic; it rises with radius out to at least 3.5 scale lengths.
  - Weaker spiral arms go with stronger lopsidedness.
  - **No correlation with the presence or absence of a bar, or with bar strength when a bar is present.**
  - Inversely correlated with the stellar mass fraction within one scale length; directly correlated with it over the range where lopsidedness is measured.
  - Their equation (verified) is the same one-sided cosine convention this project uses.
- Angiras, Jog, Dwarakanath & Verheijen (2007). *Spatial and kinematical lopsidedness of atomic hydrogen in the Ursa Major group.* MNRAS 378, 276. [arXiv:astro-ph/0703709](https://arxiv.org/abs/astro-ph/0703709)
- **[METHOD]** ✓ Saha, Sarkar & Banerjee (2026). *Identifying lopsidedness in spiral galaxies using a deep convolutional neural network.* A&A **708**, A149. doi:[10.1051/0004-6361/202555659](https://doi.org/10.1051/0004-6361/202555659). [arXiv:2505.19583](https://arxiv.org/abs/2505.19583)
  - Submitted May 2025, revised Jan 2026, published A&A 708, A149 (2026). CrossRef issue date 2026-04.
  - A CNN applied to face-on SDSS spirals at 0.01 ≤ z ≤ 0.1; 452 new lopsided galaxies identified.
  - Lopsided galaxies are bluer, more star-forming, lower-mass and less concentrated. 39% sit in sheets and voids.
  - **Directly relevant neighbour work**, and closer to us than round 1 recorded: same Fourier convention, same R50–R90 range, SDSS *i*-band imaging.

## Lopsidedness: theory and simulations

*(Round-1 status; not re-verified in round 2.)*

- Saha, Combes & Jog (2007). *Global lopsided instability in a purely stellar galactic disc.* MNRAS. [arXiv:0708.2873](https://arxiv.org/abs/0708.2873)
- Saha & Jog (2014). *Angular momentum transport and evolution of lopsided galaxies.* MNRAS. [arXiv:1407.3349](https://arxiv.org/abs/1407.3349)
- Prasad & Jog (2017). *Off-centred dark matter halo leading to strong central disc lopsidedness.* A&A 600, A17 *(volume from the Saha et al. 2026 reference list, not independently verified)*. [arXiv:1610.01702](https://arxiv.org/abs/1610.01702)
- Ghosh, Saha, Jog, Combes & Di Matteo (2022). *Genesis of morpho-kinematic lopsidedness in minor merger of galaxies.* MNRAS 511, 5878. [arXiv:2105.05270](https://arxiv.org/abs/2105.05270)
- Ghosh, Di Matteo, Jog & Frankel (2025). *Chemical dissection of merger-induced m=1 lopsidedness in Milky Way-like galaxies.* Submitted. [arXiv:2511.07549](https://arxiv.org/abs/2511.07549)
- Łokas (2021). *Lopsided galactic bars.* A&A 655, A97. [arXiv:2109.04305](https://arxiv.org/abs/2109.04305)
- Łokas (2022). *Lopsided galactic disks in IllustrisTNG.* A&A 662, A53. [arXiv:2204.01456](https://arxiv.org/abs/2204.01456)
- Varela-Lavin, Gómez, Tissera, Besla, Garavito-Camargo et al. (2023). *Lopsided galaxies in a cosmological context: a new galaxy–halo connection.* MNRAS *(check volume and year)*. [arXiv:2211.16577](https://arxiv.org/abs/2211.16577)
- Dolfi, Gómez, Monachesi, Varela-Lavin, Tissera et al. (2023). *Lopsidedness as a tracer of early galactic assembly history.* MNRAS *(check)*. [arXiv:2306.04639](https://arxiv.org/abs/2306.04639)
- Dolfi, Gómez, Monachesi, Tissera & Sifón (2025). *Tracing the origins of galaxy lopsidedness across cosmic time.* A&A 699, A11. [arXiv:2411.19426](https://arxiv.org/abs/2411.19426)
- Fontirroig, Gómez, Jaque Arancibia et al. (2025). *A statistical study of lopsided galaxies using random forest.* A&A 699, A118. [arXiv:2411.19723](https://arxiv.org/abs/2411.19723)
  - Uses TNG50.
- Dolfi, Gómez, Bieri, Fragkoudi, Grand et al. (2026). *Coupling between stellar and HI lopsidedness in Milky Way-type galaxies from the Auriga Superstars cosmological simulations.* Submitted. [arXiv:2604.27057](https://arxiv.org/abs/2604.27057)

## Galaxy Zoo

- **[MUST]** ✓ Willett, Lintott, Bamford et al. (2013). *Galaxy Zoo 2: detailed morphological classifications for 304,122 galaxies from the Sloan Digital Sky Survey.* MNRAS **435**, 2835–2860. doi:[10.1093/mnras/stt1458](https://doi.org/10.1093/mnras/stt1458). [arXiv:1308.3496](https://arxiv.org/abs/1308.3496)
  - **Table 3 verified in round 2.** It lists, per task, the prior task(s) and the vote-fraction threshold on them, for both a 10-vote and a 20-vote requirement. For **N_task ≥ 20** (the column we use):

    | Task | Depends on | Threshold (N ≥ 20) |
    |---|---|---|
    | 01 smooth / features / star | — | — |
    | 02 edge-on? | 01 | 0.430 |
    | 03 bar? | 01, 02 | 0.715 |
    | 04 spiral? | 01, 02 | 0.715 |
    | 05 bulge prominence | 01, 02 | 0.715 |
    | 06 anything odd? | — | — |
    | 07 roundness | 01 | 0.469 |
    | 08 odd feature (ring / disturbed / merger / …) | 06 | 0.420 |
    | 09 bulge shape | 01, 02 | 0.602 |
    | 10 arm winding | 01, 02, 04 | 0.619 |
    | 11 arm number | 01, 02, 04 | 0.619 |

    The caption's own worked example: to select galaxies that may or may not contain a bar, cut on `p_features/disk > 0.430`, `p_not_edgeon > 0.715` and `N_not_edgeon ≥ 20`. So the round-1 summary ("features ≥ 0.430; not edge-on ≥ 0.715; spiral ≥ 0.619; N ≥ 20") is **correct**, with the clarification that 0.619 applies to the *arm* questions (10, 11) and not to the bar question (03).
  - **Two warnings in the paper that matter for the interaction hypothesis**, both verified:
    - Task 08 suffers **crosstalk**: only one odd-feature response can be chosen, so "a merging galaxy may display a strong dust lane, be highly irregular in shape, [and] have a disturbed appearance", but the volunteer "will usually choose the 'merger' classification and information about the other morphological features is lost". For close pairs this crosstalk is a function of angular separation.
    - The redshift bias "is particularly strong for Task 08 ('odd features') and its 'merger' classification. The mean merger vote fractions of both physically close galaxies with similar redshifts **and projected pairs with very different redshifts** increase strongly as a function of decreasing angular separation. This results in projected pairs of non-interacting galaxies being classified as mergers."
    - Also: "early-stage merging spirals avoid the 'merger' classification, with only late-stage mergers with extremely disturbed morphologies recording high vote fractions".
- **[MUST]** ✓ Hart, Bamford, Willett et al. (2016). *Galaxy Zoo: comparing the demographics of spiral arm number and a new method for correcting redshift bias.* MNRAS **461**, 3663–3682. doi:[10.1093/mnras/stw1588](https://doi.org/10.1093/mnras/stw1588). [arXiv:1607.01019](https://arxiv.org/abs/1607.01019)
  - Catalogue: [gz2_hart16.fits.gz](https://gz2hart.s3.amazonaws.com/gz2_hart16.fits.gz). Column notes: [gz2_hart16.txt](https://gz2hart.s3.amazonaws.com/gz2_hart16.txt).
  - URLs recorded in round 1 and **not** re-fetched in round 2 (no data download at this stage). Confirm on first use.
- Masters, Nichol, Hoyle et al. (2011). *Galaxy Zoo: bars in disc galaxies.* MNRAS 411, 2026. [arXiv:1003.0449](https://arxiv.org/abs/1003.0449)
- Hoyle, Masters, Nichol et al. (2011). *Galaxy Zoo: bar lengths in nearby disc galaxies.* MNRAS *(check)*. [arXiv:1104.5394](https://arxiv.org/abs/1104.5394)
  - The bar-length catalogue is on [data.galaxyzoo.org](https://data.galaxyzoo.org).
  - Needed for the bar-length half of the bar hypothesis. **Not yet verified** — do it before that test is run.
- Masters, Nichol, Haynes et al. (2012). *Galaxy Zoo and ALFALFA: atomic gas and the regulation of star formation in barred disc galaxies.* MNRAS. [arXiv:1205.5271](https://arxiv.org/abs/1205.5271)
- Hart, Bamford, Kruk et al. (2017). *Galaxy Zoo: star-formation versus spiral arm number.* MNRAS. [arXiv:1703.02053](https://arxiv.org/abs/1703.02053)
- Kruk, Lintott, Bamford et al. (2018). *Galaxy Zoo: secular evolution of barred galaxies from structural decomposition of multi-band images.* MNRAS. [arXiv:1710.00093](https://arxiv.org/abs/1710.00093)
- Géron, Smethurst, Lintott et al. (2021). *Galaxy Zoo: stronger bars facilitate quenching in star-forming galaxies.* MNRAS. [arXiv:2107.06913](https://arxiv.org/abs/2107.06913)

## Bars and Fourier methods

- **[METHOD]** ✓ Athanassoula & Misiriotis (2002). *Morphology, photometry and kinematics of N-body bars. I. Three models with different halo central concentrations.* MNRAS **330**, 35–52. doi:[10.1046/j.1365-8711.2002.05028.x](https://doi.org/10.1046/j.1365-8711.2002.05028.x). [arXiv:astro-ph/0111449](https://arxiv.org/abs/astro-ph/0111449)
  - Subtitle recovered in round 2.
- **[METHOD]** ✓ Aguerri, Méndez-Abreu & Corsini (2009). *The population of barred galaxies in the local universe. I. Detection and characterisation of bars.* A&A **495**, 491–504. doi:[10.1051/0004-6361:200810931](https://doi.org/10.1051/0004-6361:200810931). [arXiv:0901.2346](https://arxiv.org/abs/0901.2346)
  - **The source of a citable bar criterion:** a galaxy hosts a bar when (1) the m = 2 relative Fourier amplitude shows a local maximum with Δ(I₂/I₀) ≥ 0.2, and (2) the m = 2 phase is roughly constant within the bar region, Δφ₂ ≤ 20°. Both thresholds were tuned on artificial galaxies.
- **[METHOD]** ✓ Díaz-García, Salo, Laurikainen & Herrera-Endoqui (2016). *Characterization of galactic bars from 3.6 µm S4G imaging.* A&A **587**, A160. doi:[10.1051/0004-6361/201526161](https://doi.org/10.1051/0004-6361/201526161). [arXiv:1509.06743](https://arxiv.org/abs/1509.06743)
  - Defines `A_2^max` (the maximum m = 2 amplitude in the bar region) and `r_A2` (the radius where it occurs) — exactly this project's `a2_max` and `R(a2_max)`, in the same convention.
- Marinova & Jogee (2007). *Characterizing bars at z ~ 0 in the optical and NIR.* ApJ 659, 1176. [arXiv:astro-ph/0608039](https://arxiv.org/abs/astro-ph/0608039)
- Barazza, Jogee & Marinova (2008). *Bars in disk-dominated and bulge-dominated galaxies at z ~ 0.* ApJ *(check volume)*. [arXiv:0710.4674](https://arxiv.org/abs/0710.4674)

## Data, tools and systematics

- ✓ **Favaro, Courteau, Comerón & Stone (2024).** *The Intrinsic Flattening of Galaxy Disks.* ApJ **978**, 63. doi:[10.3847/1538-4357/ad932e](https://doi.org/10.3847/1538-4357/ad932e). [arXiv:2409.06768](https://arxiv.org/abs/2409.06768)
  - **Added in round 2.** Needed because the inclination formula `cos²i = (q² − q0²)/(1 − q0²)` has no cited source for `q0` yet.
  - 133 edge-on spirals from S4G at 3.6 µm — the same survey as Zaritsky et al. (2013). Measures the intrinsic flattening directly: **⟨c/a⟩ = 0.124 ± 0.001 (stat) ± 0.033 (intrinsic/systematic)**, "mostly constant" and "greater for earlier types"; no correlation with stellar mass, concentration, H I mass, circular velocity or model scales beyond the early/late split.
- Abdurro'uf et al. (2022). *The Seventeenth Data Release of the Sloan Digital Sky Surveys.* ApJS *(check volume)*. [arXiv:2112.02026](https://arxiv.org/abs/2112.02026)
- Blanton, Kazin, Muna, Weaver et al. (2011). *Improved background subtraction for the Sloan Digital Sky Survey images.* AJ 142, 31. [arXiv:1105.1960](https://arxiv.org/abs/1105.1960)
- SDSS frame data model, covering the HDUs and the per-pixel noise recipe: [data.sdss.org datamodel: frame](https://data.sdss.org/datamodel/files/BOSS_PHOTOOBJ/frames/RERUN/RUN/CAMCOL/frame.html)
- Kauffmann, Heckman, White et al. (2003). *Stellar masses and star formation histories for 10^5 galaxies.* MNRAS. [arXiv:astro-ph/0204055](https://arxiv.org/abs/astro-ph/0204055)
  - Origin of the MPA-JHU stellar masses.
- Brinchmann, Charlot, White et al. (2004). *The physical properties of star-forming galaxies in the low-redshift universe.* MNRAS. [arXiv:astro-ph/0311060](https://arxiv.org/abs/astro-ph/0311060)
- Barden, Jahnke & Häußler (2008). *FERENGI: redshifting galaxies from SDSS to GEMS, STAGES and COSMOS.* ApJS 175, 105. [arXiv:0812.1022](https://arxiv.org/abs/0812.1022)
- Rodriguez-Gomez, Snyder, Lotz et al. (2019). *The optical morphologies of galaxies in the IllustrisTNG simulation.* MNRAS. [arXiv:1809.08239](https://arxiv.org/abs/1809.08239)
  - The `statmorph` paper.
- Gaia Collaboration, Vallenari et al. (2023). *Gaia Data Release 3: summary of the content and survey properties.* A&A *(check volume)*.
- For the extensions:
  - Haynes, Giovanelli, Kent et al. (2018). ALFALFA extragalactic HI catalogue, ApJS. [arXiv:1805.11499](https://arxiv.org/abs/1805.11499)
  - Dey, Schlegel, Lang et al. (2019). Overview of the DESI Legacy Imaging Surveys, AJ. [arXiv:1804.08657](https://arxiv.org/abs/1804.08657)
  - Yang, Mo, van den Bosch et al. (2007). Galaxy groups in SDSS DR4, ApJ. [arXiv:0707.4640](https://arxiv.org/abs/0707.4640)

---

## Normalisation audit: where the factor of 2 actually bites

This project's conventions (docs/methods.md section 0) warn that amplitude conventions differ by factors of 2 and that literature values must be converted before comparison. Round 2 read the defining equation out of each [METHOD] paper. **Result: every paper whose equation could be read uses the same one-sided cosine convention as this project, so no factor-of-2 conversion is needed for any of them.** The risk is real but it does not, on this evidence, apply to our comparison set.

Our convention (docs/methods.md section 5.1): `I = A0 + Σ A_m cos[m(φ − φ_m)]`, `a_m = A_m/A0`, so `I = I0[1 + ε cos φ]` gives `a_1 = ε`.

| Paper | Equation as printed | Normalised by | Same as ours? |
|---|---|---|---|
| Zaritsky+ 2013, Eq. (1) | `I(r,θ) = A0 + Σ_{m=1..∞} A_m(r) cos(m(θ − θ_m(r)))` | `A0` | **Yes** — identical form |
| Díaz-García+ 2016, Eq. (7) | `Σ(r,φ) = I0(r)[1 + Σ_{m=1..∞} A_m(r) cos[m(φ − φ_m(r))]]` | built in; `A_m` *is* the normalised amplitude | **Yes** |
| Bournaud+ 2005, Eq. (1) | `μ(r,φ) = μ0(r) + Σ_m a_m(r) cos(mφ − φ_m(r))`, with `A_m = a_m/μ0` | `μ0` | **Yes** (phase written as `mφ − φ_m`, so their `φ_m` is m× our angle — amplitude unaffected) |
| van Eymeren+ 2011 II, Eq. (1) | `σ(R,φ) = a0(R) + Σ a_m(R) cos(mφ − φ_m(R))`, `a0` = mean surface density | `a0` | **Yes** (but H I, not starlight) |
| Saha+ 2026, Eq. (1) | `I(r,φ) = a0(r) + Σ_m (a_m cos mφ + b_m sin mφ)`, `A_1 = √(a1²+b1²)/a0` | `a0` | **Yes** — identical to our fit form |
| Aguerri+ 2009, Eqs. (3)–(6) | `I(R,φ) = A0(R)/2 + Σ (A_m cos mφ + B_m sin mφ)`, `A_m = (1/π)∫I cos mφ dφ`; **`I0 ≡ A0/2`**, `I_m = √(A_m²+B_m²)` | `I0 = A0/2` | **Yes** — the `/2` is exactly what makes `I0` the azimuthal mean, so `I_m/I0 = ε`. *Quoting `A_m/A0` instead would give ε/2; do not do that.* |
| Athanassoula & Misiriotis 2002, Eqs. (6)–(7) | `A_m(r) = (1/π)∫Σ cos(mθ)dθ`, same integrals as Aguerri; bar work uses `I_b/I_ib` ratios, not `A_m/A0` | ratios of even modes | n/a for a1; ratio-based, so convention-free |
| Rix & Zaritsky 1995 / Zaritsky & Rix 1997 | "the ratio of the amplitudes of the m = 1 to m = 0 azimuthal Fourier components" — **the defining integral is never written out** | `A0` | **UNVERIFIED.** The wording is consistent with ours but does not exclude a factor of 2. |
| Reichard+ 2008, Eq. (1) | `μ(r_k,φ) = Σ_{m=0..m_max} b_m(r_k) e^{im(φ − φ_m(r_k))}`, solved as "a general linear least squares problem"; `a_m = b_m/b0` | `b0` | **Very probably yes, but inferred, not stated** — see below. |

**The two that are not airtight, and what to do about them.**

1. **Reichard+ 2008** — this is our primary comparison, so it matters most. Their equation is written with a complex exponential over `m = 0..m_max`, which is formally ambiguous: read as a two-sided DFT magnitude it would give ε/2. The argument that it is nevertheless our convention is a **parameter count**: they state they used "exactly 12 azimuthal bins … so that the first six Fourier modes (m = 0,1,2,…,5) could be determined", and solved it as a general linear least squares problem. A real cosine-basis fit for m = 0..5 has 1 + 2×5 = **11 free parameters**, which fits in 12 bins; a two-sided complex DFT of 12 real samples would instead reach the Nyquist mode m = 6. The 11-parameter reading is the one consistent with their own sentence, and it makes `b_m` the cosine amplitude, i.e. `a_1 = ε`. Their reported numbers are also consistent with the cosine reading: A1 > 0.08 is where distortion becomes visually obvious, and the S4G/OSUBGS papers — which unambiguously use the cosine convention — report closely comparable typical values (≈0.10–0.12).
   **Do not rely on the inference.** Settle it empirically in the validation step: inject a known `ε` and confirm the recovered `a_1` equals `ε` (not `ε/2`); then, separately, replicate Reichard's median on a resolution-matched SDSS subsample and check it lands near 0.12 rather than 0.06.
2. **Rix & Zaritsky 1995 / Zaritsky & Rix 1997** — genuinely UNVERIFIED, because RZ95's methods text is an un-OCR'd scan and ZR97 never writes the integral. Treat the "≈⅓ of face-on spirals have A1 ≳ 0.2" expectation as carrying a factor-of-2 uncertainty until it can be checked against the printed RZ95 figures.

**A third trap: prose descriptions of the threshold are loose even when the equations are not.** Zaritsky et al. (2013) gloss "strong" lopsidedness as an asymmetry "from one side of the galaxy to the other … greater than 20% of the mean surface brightness at that radius". Taken literally that is `(I_max − I_min)/I0 = 2ε > 0.2`, i.e. `ε > 0.1` — half the `A1 > 0.2` threshold their own equation implies. Read as `(I_max − I_min)/(I_max + I_min) = ε > 0.2` it agrees. Their equation is unambiguous and is what we match; **never take a threshold from a paper's prose when its equation is available.**

---

## Method table

Filled in during round 2 from the papers' own methods sections. "UNVERIFIED" means the paper was read but the item was not found, or the source text was unreadable — it never means "assumed".

| Paper | Band | Sample | Radial range | Normalisation | Centre | Deprojected? | Masking | Incl. cut | S/N & resolution cuts | Typical A1 |
|---|---|---|---|---|---|---|---|---|---|---|
| **Rix & Zaritsky 1995** | K′ (2.2 µm); I (0.8 µm) in the companion | 18 face-on spirals | A1 quoted **at 2.5 h**, the outermost measured point, set by near-IR sky noise (per Jog & Combes 2009) | `A1` = m=1 over m=0 amplitude ratio; **factor UNVERIFIED** | brightest point near the image centre; "the galaxies all have well-defined nuclei" (per Zaritsky & Rix 1997, same software) | UNVERIFIED for RZ95; the companion selects face-on instead | pixels above a threshold ≈ the galaxy's central surface brightness replaced with the sky value (companion) | face-on; companion uses kinematic i < 32° (cos i = 0.85) | UNVERIFIED | mean **0.14**; **30%** above 0.20 (Jog & Combes 2009, quoting RZ95) |
| **Zaritsky & Rix 1997** | I (0.8 µm) and K′ (2.2 µm) | 60 field spirals (43 new + 17 re-analysed from RZ95); 18 have both bands | **⟨A1⟩ averaged over 1.5–2.5 scale lengths** — the origin of this project's secondary statistic | ratio of m=1 to m=0 Fourier amplitudes; **factor UNVERIFIED** | brightest point near the image centre | not stated; face-on selection instead | threshold replacement with sky, to suppress foreground stars | kinematic i < 32° (cos i = 0.85), from inverse Tully–Fisher | UNVERIFIED; error on ⟨A1⟩ = **rms of A1 within the radial interval** | ⟨A1⟩ > 0.2 for **≈30%**; ⟨A1⟩ spread roughly evenly over 0–0.25 |
| **Reichard+ 2008** | g, r, i | 67,107 SDSS DR4 Main at z ≤ 0.06 → **25,155** after cuts | **R50–R90**; logarithmic radial bins, innermost bin ≥ 1.0 px; grid set by min R50 / max R90 across gri and reused in all three bands | complex form, `a_m = b_m/b0`; **cosine-equivalent inferred from the 11-parameter/12-bin count, not stated**. Noise-bias corrected: `A_m = √(⟨a_m⟩² − (δ⟨a_m⟩)²)` | inner region smoothed at 3 px radius → brightest pixel (assumed within 3 px of centre) → **flux-weighted first moment in a 3×3 px box** | **No** — circular polar grid | DAOPHOT (IDL Astron. Lib.) for stars, masked to the radius where the star's light falls to half the 1σ sky noise; SDSS PHOTO catalogue positions + Petrosian R90 for intervening galaxies; the fit uses only "good" pixels | **b/a > 0.4** | **S/N > 30** in any of g, r, i (S/N measured on light within R50–R90); **S ≡ 2R50/FWHM ≥ 4** (g band); at S = 4 seeing suppresses A1 by <1.5× for 75% of galaxies | median A1(i) **0.12** at S > 7 and **0.07** at S < 3; A1 > 0.20 in ~1 in 4 at S > 7; 5th pct 0.05 at S = 7; **A1 > 0.08 = visible distortion**; majority < 0.20; typical error = **max(0.02, 0.10·A1)**; \|A1(r) − A1(i)\| < 0.04 for most galaxies with S/N(i) > 30 |
| **Bournaud+ 2005** | near-IR (OSUBGS) | **149** galaxies analysed; the appendix profile figure quotes 163 at i < 70° | **1.5–2.5 exponential radii** | `μ = μ0 + Σ a_m cos(mφ − φ_m)`, `A_m = a_m/μ0` — **ours** | UNVERIFIED | **Yes** — deprojected density maps from the near-IR images | UNVERIFIED | **i < 70°** | UNVERIFIED | mean ⟨A1⟩ = **0.11**; 34% above that mean; 63% "lopsided" on their own criterion. Jog & Combes (2009) summarise the same data as "≈30% show 0.1 or larger" |
| **van Eymeren+ 2011 II** | **H I 21 cm** (WHISP), not starlight | 70 disc galaxies | out beyond the optical radius in almost all 70, thanks to the low column-density limit | `σ = a0 + Σ a_m cos(mφ − φ_m)`, `a0` = mean surface density — **ours** | tilted-ring centres | **Yes** — tilted-ring analysis | n/a (interferometric maps) | **20° < i < 75°** (tilted-ring requirement) | UNVERIFIED | WHISP shows **less** lopsidedness than the Eridanus group, where the mean exceeds 0.2 over the same radial range |
| **Zaritsky+ 2013** | 3.6 µm | 2,352 S4G → 186 meeting criteria → **167** with full 1.5–2.5 R_S coverage | ⟨A1/A0⟩ and ⟨A2/A0⟩ over **1.5–2.5 R_S**; profiles run out to ≥ 3.5 h; annuli stepped by **2 px (1.5″)** | `I = A0 + Σ A_m cos(m(θ − θ_m))` — **ours, explicitly** | benefits from face-on selection, which gives "a less ambiguous definition of the galaxy center"; method otherwise UNVERIFIED | **No** — face-on selection instead, plus **small explicit inclination corrections** to the amplitudes | foreground stellar masks from Muñoz-Mateos+ 2013 / Salo+ 2013, then **interpolated across** (we fit unmasked pixels instead — see note below) | **i < 30°** from face-on (retains ~14% of a randomly oriented sample); i from outer-isophote axis ratio assuming **intrinsically round disks, i.e. q0 = 0** | UNVERIFIED | no single median stated in the text read; "strong" lopsidedness is conventionally A1 > 0.2, defined as a one-side-to-other asymmetry above 20% of the mean surface brightness at that radius |
| **Saha+ 2026** | **i band** (7480 Å), SDSS DR18 FITS, chosen to trace the old stellar population | ~7,000 face-on SDSS spirals at 0.01 ≤ z ≤ 0.1 screened; 2,000 extracted → **813** after the inclination cut; 105 lopsided + 105 symmetric used for training; **452** new lopsided galaxies found | **R50–R90** (same as Reichard+ 2008); concentric rings of **1 px** width | `I = a0 + Σ (a_m cos mφ + b_m sin mφ)`, `A1 = √(a1²+b1²)/a0` — **ours** | IRAF `imcentroid` photometric centre | **No** — face-on selection | none automated; they name **unmasked foreground flux** as a source of their own misclassifications | face-on, enforced on the axial ratio after they found the GZ2 label alone was insufficient | UNVERIFIED | median ⟨A1⟩ **0.12** (lopsided class) vs **0.04** (symmetric class); they adopt **⟨A1⟩ = 0.08** from Reichard+ 2008 as the lopsided/symmetric threshold |
| **Aguerri+ 2009** | UNVERIFIED in the section read | UNVERIFIED in the section read; thresholds tuned on artificial galaxies | bar region | `I = A0/2 + Σ(A_m cos + B_m sin)`, `I0 ≡ A0/2`, `I_m = √(A_m²+B_m²)` — `I_m/I0` is **ours** | UNVERIFIED | UNVERIFIED | UNVERIFIED | UNVERIFIED | UNVERIFIED | — (bar paper) |
| **Athanassoula & Misiriotis 2002** | simulation (N-body), 3 models with different halo central concentrations | N-body bars | bar strength and length | `A_m = (1/π)∫Σ cos mθ dθ`, `B_m` likewise, on equal-width annuli; bar work uses even-mode ratios | — | — | — | — | — | — |
| **Díaz-García+ 2016** | 3.6 µm | S4G disk galaxies at i ≤ 65°; 860 barred per Buta+ 2015 → 654 with isophotal bar sizes → **599** with Fourier/torque bar forces | bar region; even modes **m = 0–20** (main bar modes 2, 4, 6, 8) | `Σ = I0(r)[1 + Σ A_m cos(m(φ − φ_m))]` — `A_m` already normalised, **ours** | UNVERIFIED | **Yes** — images deprojected to face-on; deprojections visually checked so no structure looked artificially stretched | UNVERIFIED | **i ≤ 65°**, with `i = cos⁻¹(b/a)_outer` assuming an infinitesimally thin, intrinsically circular disk, i.e. **q0 = 0** | UNVERIFIED | — (bar paper). Defines **`A_2^max`** and **`r_A2`** = this project's `a2_max` and `R(a2_max)` |
| **Favaro+ 2024** | 3.6 µm | 133 **edge-on** S4G spirals + early-type extension | vertical/radial axes at suitable stellar densities | n/a (shape, not Fourier) | n/a | n/a | n/a | edge-on by selection | n/a | n/a — gives **⟨c/a⟩ = 0.124 ± 0.001 (stat) ± 0.033 (sys)**, the `q0` we need |

### Bar-length and bar-strength definitions found (for the m = 2 work)

- **Aguerri+ 2009 bar detection:** m = 2 relative amplitude shows a local maximum with **Δ(I₂/I₀) ≥ 0.2**, *and* the m = 2 phase is constant to **Δφ₂ ≤ 20°** across the bar region. Both tuned on artificial galaxies, not on real data.
- **Bar/interbar length (Aguerri et al. 2000, as used by Aguerri+ 2009 and validated on analytic models by Athanassoula & Misiriotis 2002):** with `I_b = I0 + I2 + I4 + I6` and `I_ib = I0 − I2 + I4 − I6`, the bar length is the outer radius at which `I_b/I_ib = 0.5[(I_b/I_ib)_max − (I_b/I_ib)_min] + (I_b/I_ib)_min` — i.e. the FWHM of the bar/interbar contrast curve. This supersedes the older fixed `I_b/I_ib = 2` criterion (Ohta et al. 1990), which cannot cope with the range of real bar luminosities.
- **Díaz-García+ 2016 bar strength:** `A_2^max`, the maximum m = 2 amplitude in the bar region, with `r_A2` its radius. Using the polar (Fourier) method "effectively suppresses possible spurious maxima that may arise in the noisy outer parts of the images".

### Methodological differences between this project and its comparison set

Worth keeping visible, because each one can shift a1 or a2:

1. **We deproject; Reichard+ 2008, Zaritsky+ 2013 and Saha+ 2026 do not.** They select face-on (or accept b/a > 0.4) and work on circular annuli. Reichard notes the consequence explicitly: without deprojection "the amplitude of the second mode primarily measures the ellipticity of the image", so their a2 is not a bar measurement at all. Bournaud+ 2005, van Eymeren+ 2011 and Díaz-García+ 2016 do deproject.
2. **We fit unmasked pixels directly; Zaritsky+ 2013 interpolate across masked regions** and Reichard+ 2008 bin into 12 azimuthal bins with 9×9 sub-pixel bilinear interpolation. Interpolating across a masked star puts invented light into an annulus; dropping the pixels does not, but it leaves an azimuthal gap. Both choices need their own quality flag.
3. **Reichard's ⟨a_m⟩ is inverse-variance weighted across radius**, which by construction "counts the dimmer, outer reaches of the galaxy less than the brighter, inner region". Since lopsidedness *rises* with radius in every study here, that weighting systematically pulls their ⟨a1⟩ down relative to an equal-weight-in-ln R average. Report both.
4. **Notation clash to avoid.** Reichard+ 2008 use lowercase `a_m(r_k)` for the per-annulus normalised amplitude, `⟨a_m⟩` for its weighted radial mean, and **uppercase `A_m` for the noise-debiased galaxy-level number**. This project uses `A1` for the *un-normalised* per-annulus resultant and `A1_norm = A1/A0` for the normalised one (docs/methods.md section 0). When comparing, Reichard's `A_1` corresponds to our debiased `A1_norm`, not to our `A1`.
5. **q0.** Every inclination prescription read here assumes a thin disk (`q0 = 0`): Zaritsky+ 2013 ("disks are intrinsically round") and Díaz-García+ 2016 (`i = cos⁻¹(b/a)_outer`). Favaro+ 2024 measures `⟨c/a⟩ = 0.124` for the same S4G population. These are inconsistent with each other and with a `q0 = 0.2` default; see `docs/decisions.md`.


### Ellison, Patton, Simard & McConnachie (2008), AJ 135, 1877: Galaxy pairs in the SDSS I
- arXiv: https://arxiv.org/abs/0803.0161 (verified 2026-12-04)
- Close-pair criteria used for the independent interaction test: projected separation < 80 kpc, line-of-sight velocity difference < 500 km/s, mass ratio 0.1-10.