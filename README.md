# Quantifying Non-Axisymmetric Structures in Disk Galaxies

A computational probe of dynamical evolution: the m = 1 (lopsidedness) and
m = 2 (bars, two-armed spirals) Fourier modes of SDSS disk galaxies, and how
their strength and radial dependence relate to Galaxy Zoo 2 morphology and to
structural properties.

Poster for **GEDS-II, IIT Indore, 8-10 December 2026** (abstract accepted).

## What it measures

Per galaxy, per band, the azimuthal intensity in deprojected annuli is fitted
as

```
I(R, phi) = A0(R) + sum_{m=1..M} A_m(R) cos[m (phi - phi_m(R))]
```

by weighted linear least squares on unmasked pixels, giving the normalised
amplitude `a_m(R) = A_m(R) / A0(R)` — the one-sided cosine convention, so
`I = I0 [1 + eps cos phi]` gives `a_1 = eps`. The headline statistics are the
mean `a1` over R50-R90 (following Reichard et al. 2008) and, for m = 2,
`a2_max`, `R(a2_max)` and a phase-constancy bar length.

**Sample ramp:** 20 (pilot) -> 100 -> 500 galaxies.

## Setup

Windows 11, PowerShell. The venv interpreter is always called explicitly, so
no activation is needed.

```powershell
py -3.12 -m venv .venv
.venv\Scripts\python.exe -m pip install --upgrade pip
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe -m pip install -e .
.venv\Scripts\python.exe -m pytest -q
```

To reproduce the exact environment instead of the minimum versions:

```powershell
.venv\Scripts\python.exe -m pip install -r requirements-lock.txt
```

Built and tested with Python 3.12.5.

## Layout

| path | contents |
|---|---|
| `src/disk_fourier/` | the importable package — all pipeline logic lives here |
| `scripts/` | thin command-line entry points (`scripts/figures/` for figures) |
| `tests/` | pytest; every numerical function is tested on synthetic input with a known answer |
| `config/config.yaml` | single source of truth for every parameter |
| `docs/` | literature, methods, decisions, analysis plan, research log |
| `data/` | git-ignored; provenance recorded in `data/README.md` |
| `results/` | `tables/`, `figures/`, `validation/` |
| `notebooks/` | exploration only; imports from `src`, never defines pipeline logic |
| `poster/`, `paper/` | deliverables |

## How the project is run

The work runs in stages: catalogue build, sample selection, image acquisition,
preprocessing, geometry, Fourier decomposition, validation on synthetic
galaxies, a 20-galaxy pilot, then the full sample, systematics and statistics.
Each stage ends with a review of its figures and tables before the next one
starts. Parameters are fixed in `config/config.yaml`, choices are recorded in
`docs/decisions.md`, and progress is logged in `docs/research_log.md`.

The pipeline is frozen at the git tag `v1.0-pipeline` once the pilot has been
inspected. After that, no measurement definition changes without a recorded
decision, so results cannot be tuned after the fact.

## Ground rules

- No invented data, numbers, column names, file names, URLs or citations.
- Every number in any document, figure or caption comes from code in this repo
  that has actually run, and names the script or table it came from.
- Every threshold is cited, or justified and given a sensitivity test, and
  logged in `docs/decisions.md`.
- Galaxy Zoo vote fractions are probabilistic labels, not ground truth.
- Pipeline parameters are tuned only on synthetic validation and the pilot
  visual inspection, then frozen at the git tag `v1.0-pipeline`. Never tuned on
  science correlations.
- Null and negative results are reported.

## Data sources

Galaxy Zoo 2 (Willett et al. 2013; Hart et al. 2016 debiased vote fractions),
SDSS DR17 imaging and catalogues (`PhotoObj`, `SpecObj`, `galSpecExtra`,
`Field`), and Gaia DR3 for masking foreground stars. See `docs/literature.md`.

## Licence

MIT (code). Catalogue and imaging data remain under the terms of their
respective surveys.
