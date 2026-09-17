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
