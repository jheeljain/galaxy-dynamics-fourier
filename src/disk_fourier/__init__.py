"""GEDS-II: Fourier modes (m = 1, m = 2) of SDSS disk galaxies.

An importable package holding every piece of pipeline logic. Scripts in
``scripts/`` are thin command-line wrappers; notebooks import from here and
never define pipeline logic themselves.

Conventions (see docs/methods.md):
- I(R, phi) = A0(R) + sum_m A_m(R) * cos[m (phi - phi_m(R))]
- normalised amplitude a_m = A_m / A0 (one-sided cosine convention)
- arrays indexed [y, x]; angles in radians in code, degrees in tables and plots
- fluxes in nanomaggies per pixel
"""

__all__ = [
    "config",
    "catalog",
    "acquisition",
    "background",
    "masking",
    "centering",
    "geometry",
    "fourier",
    "metrics",
    "synthetic",
    "uncertainty",
    "pipeline",
    "stats",
    "plotting",
]

__version__ = "0.1.0.dev0"
