# Decisions

Every choice that could have gone another way, with its reason and its
sensitivity test. Rules:

- **Justify every threshold.** Cite it, or justify it and run a sensitivity
  test. No threshold enters the pipeline without a row here.
- Pipeline parameters are tuned only on synthetic validation and the
  pilot visual inspection, then frozen at the git tag `v1.0-pipeline`.
  After the freeze a definition changes only with the explicit approval of the
  researcher, logged here as a new row.
- **Status** is one of: `proposed`, `adopted`, `frozen`, `superseded`,
  `rejected`.

| ID | date | decision | alternatives | reason | reference | sensitivity test | status |
|---|---|---|---|---|---|---|---|
| D001 | 2026-09-18 | Python 3.12.5 in a project-local `.venv`, called as `.venv\Scripts\python.exe` | Python 3.13 (the system default); the system Python | 3.12 is the better-supported target for the astropy/photutils stack, and a local venv keeps the system Python out (it carries a development build of photutils) | project environment notes | none needed (environment, not science) | adopted |
| D002 | 2026-09-18 | Normalised amplitude uses the one-sided cosine convention, `a_m = A_m / A0` | pixel-sum `\|sum I e^(im phi)\| / sum I`, which gives `eps/2`; complex two-sided expansions | fixed by the project conventions so that `I = I0[1 + eps cos phi]` gives `a_1 = eps`; literature values must be converted before comparison | docs/methods.md, "Conventions" | n/a — but every literature comparison must state the conversion | frozen |
| D003 | 2026-09-18 | The centre is the nucleus: first moment around the brightest pixel | flux-weighted centroid of the whole galaxy; the SDSS catalogue position | the global centroid cancels m = 1 by construction, so it cannot be used for a lopsidedness measurement | Reichard et al. (2008); docs/methods.md, "Centre" | the preprocessing step compares the alternatives, and the pilot run propagates a centring error through the Monte Carlo | adopted |
| D004 | 2026-09-18 | Primary statistic is mean `a1` over R50-R90; secondary is 1.5-2.5 h | a single radius; a fixed arcsec range | R50-R90 follows Reichard et al. (2008) and 1.5-2.5 h follows the Rix and Zaritsky (1995) line of work, so both connect to published distributions | docs/methods.md, "Summary statistics" | both ranges are reported for every galaxy, so the choice is testable | adopted |
| D005 | 2026-09-18 | Every parameter lives in `config/config.yaml`, stamped onto products via a 12-hex-character SHA-256 of the file | hard-coded constants; a Python settings module | makes provenance mechanical: a table can be traced to exact parameters, and `Config.get` raises rather than returning a PLACEHOLDER | docs/methods.md, "Parameters" | n/a | adopted |
| D006 | 2026-09-18 | Keep cutouts only; delete SDSS frames after cutting (`keep_frames: false`), keep the URL manifest | keep all frames | only 17.5 GB free on C: at setup; the manifest makes any frame re-fetchable | project environment notes | the real per-galaxy disk cost is measured on the pilot before the 500-galaxy run | adopted |
| D007 | 2026-09-18 | Branch renamed `master` -> `main` | leave it as `master` | the project convention is `main`; no remote existed, so the rename was free | project setup | n/a | adopted |
| D004a | 2026-09-18 | **Amends D004.** The radial profiles `A1_norm(R)` and `A2_norm(R)` are primary observables in their own right; the scalar means over R50-R90 and 1.5-2.5 h are *summaries* of them | keep the scalar mean as the sole primary statistic (D004 as originally worded) | H2 is a statement about radial dependence, so the profile and its gradient carry science that a single scalar destroys by construction. D004 is not wrong, just narrower than the hypothesis set now requires | docs/analysis_plan.md H1, H2 | the scalar means are still reported for every galaxy, so D004's literature comparisons survive unchanged | adopted |

## Research-design decisions (RD series)

**Why a separate prefix.** The `D00x` rows above were fixed while setting up the
environment and already use the numbers D006 and D007 for unrelated matters
("keep cutouts only" and the branch rename). The research-design discussion
independently produced decisions numbered 1-8. To keep this document
unambiguous, research-design rows are prefixed **RD** and the two series never
share a number. Where a conversation referred to "D6", "D7" or "D8" about
research design, it means **RD6**, **RD7**, **RD8** below.

| ID | date | decision | alternatives | reason | reference | sensitivity test | status |
|---|---|---|---|---|---|---|---|
| RD1 | 2026-09-18 | Intrinsic disk flattening `q0 = 0.124` in `cos^2 i = (q^2 - q0^2)/(1 - q0^2)` | `q0 = 0` (a thin disk, as used by Zaritsky et al. 2013 and Diaz-Garcia et al. 2016); `q0 = 0.2` (no verified source was found for this value) | Favaro et al. (2024) measure `<c/a> = 0.124 +/- 0.001 (stat) +/- 0.033 (sys)` from 133 edge-on S4G spirals at 3.6 um - the same survey population as Zaritsky et al. (2013) - and find it mostly constant with galaxy properties | Favaro et al. (2024), ApJ 978, 63, doi:10.3847/1538-4357/ad932e | re-run the full analysis at `q0 = 0` and `q0 = 0.2`; report the change in `A1_norm` and `A2_norm`. The systematic error on q0 itself (+/-0.033) is the natural range | adopted |
| RD2 | 2026-09-18 | Deproject to the disk plane as the primary measurement, **and** emit a non-deprojected column for every galaxy | deproject only; do not deproject at all | our three most comparable samples do **not** deproject (Reichard et al. 2008, Zaritsky et al. 2013, Saha et al. 2026), so a deprojected-only pipeline cannot be compared with any of them; deprojection is nevertheless required for `A2_norm` to mean bisymmetric *structure* rather than projected ellipticity, which Reichard states explicitly | docs/literature.md, "Methodological differences"; Reichard et al. (2008) sec. 2 | the two columns are a direct measurement of the deprojection systematic, galaxy by galaxy | adopted |
| RD3 | 2026-09-18 | Primary band is **i**; r is measured for every galaxy as a band-consistency check | r primary (the original project default); g | Reichard et al. (2008) quote their headline distributions in i, and Saha et al. (2026) chose i (7480 A) deliberately "so that we can trace the old stellar population". Redder bands are less affected by dust and by young star-forming clumps, both of which manufacture m = 1 | Reichard et al. (2008); Saha et al. (2026) | Reichard find `\|A1(r) - A1(i)\| < 0.04` for most galaxies with S/N(i) > 30; reproducing that spread is a free external check on our pipeline | adopted |
| RD4 | 2026-09-18 | Provisional inclination cut `b/a > 0.4`, to be **replaced** by a threshold set empirically from the synthetic inclination experiment | adopt `b/a > 0.4` as final on the citation alone; adopt a much stricter face-on cut (Zaritsky et al. 2013 use i < 30 deg, retaining ~14% of a random sample) | `b/a > 0.4` matches Reichard et al. (2008), which preserves comparability, and a stricter cut is unaffordable at N = 500. But a cited threshold is not a measured one: the synthetic experiment must show where recovery actually degrades | Reichard et al. (2008); Diaz-Garcia et al. (2016) use i <= 65 deg, i.e. b/a >~ 0.42 | the inclination experiment reports recovery bias vs b/a; the final cut is whatever that curve justifies, and the analysis is re-run at the Reichard value for comparison | proposed |
| RD5 | 2026-09-18 | Radial averages use an **equal-weight mean in ln R** as primary; the inverse-variance weighted mean is reported alongside as the Reichard-matched comparison | inverse-variance weighting as primary (what Reichard et al. 2008 use) | inverse-variance weighting "counts the dimmer, outer reaches of the galaxy less than the brighter, inner region" (their words). Since `A1_norm` rises with radius in every study in docs/literature.md, that weighting systematically pulls the mean down and partly cancels the very radial trend H2 is about | Reichard et al. (2008) sec. 2; docs/literature.md, "Methodological differences" note 3 | both means are computed for every galaxy, so the choice is measurable rather than assumed | adopted |
| RD6 | 2026-09-18 | Keep H3 pre-registered, but explicitly control and flag projected-companion contamination | demote H3 to exploratory; keep H3 with no companion control | Willett et al. (2013) document that GZ2 merger vote fractions rise with decreasing angular separation **for projected pairs at very different redshifts as well as for physical pairs**, so "projected pairs of non-interacting galaxies [are] classified as mergers". An unmasked projected companion also inflates our measured `A1_norm`. One nuisance variable therefore drives both axes of H3 and could manufacture the correlation | Willett et al. (2013) sec. 4-5, verified in docs/literature.md | H3 is tested with, and without, a control on the angular separation of the nearest catalogued neighbour; the companion-masking flag is reported per galaxy; the contamination experiment in sec. 9 of docs/methods.md quantifies the bias directly | adopted |
| RD7 | 2026-09-18 | Pre-registered family is **H1-H5** (five tests). Everything else is exploratory and cannot replace them | H1-H4 only (four tests); the earlier six-hypothesis set | four core tests were requested to limit multiple comparisons, and H1-H4 are kept exactly as specified. H5 is added because the submitted abstract promises comparison with "morphological classifications **and structural properties**", and none of H1-H4 tests structural properties - so H1-H4 alone is narrower than the abstract. H5 also replicates the headline result of Reichard et al. (2008), the strongest external falsification test available to this project | the submitted GEDS-II abstract; Reichard et al. (2008) | Benjamini-Hochberg across the five pre-registered tests only; exploratory results are reported without correction and labelled as such | adopted |
| RD8 | 2026-09-18 | Noise bias is calibrated **empirically**, from symmetric (zero-lopsidedness) mocks matched in S/N, resolution, masking and inclination. Analytic corrections are reported as sensitivity analyses, never as the primary number | Reichard et al. (2008) Eq. 2 as primary; per-annulus `sqrt(A^2 - 2 sigma^2)` as primary | `E[A^2] = A_true^2 + 2 sigma^2` is exact, but neither analytic correction is adequate. Monte Carlo (`tests/test_derivations.py`) shows Reichard Eq. 2 removes only **1.6-7.9%** of the bias over `A_true` = 0.02-0.10 at N = 12 annuli, while per-annulus `sqrt(A^2 - 2 sigma^2)` **overcorrects by 206%** at `A_true` = 0.10, sigma = 0.02, because `E[sqrt(X)] < sqrt(E[X])` | Reichard et al. (2008) Eq. 2; Rice distribution; docs/methods.md sec. 7 | both analytic corrections are computed and reported for every galaxy next to the empirical result, so the three can be compared directly | adopted |
| RD9 | 2026-09-18 | Canonical symbol and column names: `A0`, `A1_cos`, `A1_sin`, `A1 = hypot(A1_cos, A1_sin)`, `A1_norm = A1/A0` (and the same for m = 2) | the earlier convention, in which `A_m` denoted the resultant and lowercase `a_m` the normalised amplitude; a notation in which `A_m` denotes the cosine coefficient and `C_m` the resultant | three different meanings of the bare symbol `A_1` were in circulation, one of which makes `A_1/A_0` mean cosine-coefficient-over-mean rather than the normalised amplitude. The submitted abstract writes the normalised amplitude as `A_1/A_0`, and these names are the only set under which that is literally true. **No mathematics changes; D002 stays frozen** | the submitted GEDS-II abstract; D002 | n/a (naming) - but every table column and figure axis must use these names verbatim | adopted |
| RD10 | 2026-09-18 | Deprojection divides the minor-axis coordinate by the **observed axis ratio q**, not by `cos i` | divide by `cos i` | mapping an observed isophote of semi-axes `(a, qa)` onto a circle of radius `a` requires dividing by `q`; that is what "deproject" means geometrically. `cos i` is a *physical* inclination derived from `q` **and** `q0`, and with `q0 = 0.124` (RD1) the two differ by 1.4% at q = 0.6 and **4.4% at q = 0.4**, the RD4 boundary. The residual is an uncorrected ellipticity, which leaks directly into `A2_norm` - the same failure mode as a round bulge faking m = 2. The two agree only for `q0 = 0` | geometry; consistency with RD1 | with `q0 = 0` the two prescriptions coincide, so the RD1 sensitivity test at `q0 = 0` also bounds this choice | adopted |

## Values written into the configuration

The decisions above are now in `config/config.yaml`, which hashes to
`3678b42fc8ed`:

| config key | value | row | source |
|---|---|---|---|
| `geometry.q0` | `0.124` | RD1 | Favaro et al. (2024), ApJ 978, 63 |
| `sdss.band_primary` | `"i"` | RD3 | Reichard et al. (2008); Saha et al. (2026) |
| `sdss.bands_secondary` | `["r", "g"]` | RD3 | follows from RD3: with i primary, r becomes the band-consistency check, so it moves into the secondary list. Leaving `["i", "g"]` would have listed i twice |
| `sample.axis_ratio_min` | `0.4` | RD4 | Reichard et al. (2008). **Provisional** -- the synthetic inclination experiment replaces it |
| `fourier.metrics.bar_phase_tolerance_deg` | `20` | docs/methods.md sec. 6 | Aguerri et al. (2009), tuned by them on artificial galaxies |

`q0` is used **only** for the physical inclination. Deprojection divides by the
observed axis ratio `q` (RD10), never by `cos i`; the configuration comment
says so beside the value, because that is the easiest place to get it wrong.

## Still undecided (PLACEHOLDER in config)

52 values in `config/config.yaml` remain `PLACEHOLDER`. Each carries a comment
naming the stage that decides it, and `Config.get` raises rather than
returning one, so an undecided parameter cannot reach a result. Every one of
them needs a row above before it is used.
