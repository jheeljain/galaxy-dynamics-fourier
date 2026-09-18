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
