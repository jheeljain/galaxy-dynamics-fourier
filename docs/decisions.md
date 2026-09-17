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

## Undecided (PLACEHOLDER in config)

55 values in `config/config.yaml` are still `PLACEHOLDER`. Each carries a
comment naming the stage that decides it. Every one of them needs a row above
before it is used.
