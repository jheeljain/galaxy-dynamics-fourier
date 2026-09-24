"""Diagnostic histograms of the master catalogue.

Purpose is to make anything wrong with the catalogue visible: sentinel spikes,
impossible ranges, pile-ups at a cut boundary. Reproducible from the saved
table alone, so the figure can always be regenerated from the data rather than
from memory.

    .venv\\Scripts\\python.exe scripts/figures/plot_catalog_diagnostics.py
"""

from __future__ import annotations

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from disk_fourier.config import PROJECT_ROOT

#: Okabe-Ito, a colour-blind-safe qualitative palette.
BLUE = "#0072B2"
ORANGE = "#E69F00"

#: Panels: (column, axis label, whether to take log10 of the x axis)
PANELS = [
    ("redshift", "redshift $z$", False),
    ("M_r", r"$M_r$ [mag]", False),
    ("petroR50_r", r"$R_{50,r}$ [arcsec]", False),
    ("expAB_r", r"axis ratio $q = b/a$", False),
    ("resolution_S", r"$S = 2R_{50}/\mathrm{FWHM}$", False),
    ("lgm_tot_p50", r"$\log_{10}(M_\star/M_\odot)$", False),
    ("p_features", r"$p_\mathrm{features/disk}$ (debiased)", False),
    ("p_bar", r"$p_\mathrm{bar}$ (debiased)", False),
    ("p_merger_marg", r"$p_\mathrm{merger}$ (marginal)", False),
]


def main() -> int:
    table = PROJECT_ROOT / "data" / "processed" / "master_catalog.parquet"
    if not table.exists():
        print(f"missing {table}; run scripts/build_master_catalog.py first")
        return 1
    frame = pd.read_parquet(table)

    out_dir = PROJECT_ROOT / "results" / "figures" / "catalogues"
    out_dir.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 10, "axes.titlesize": 9,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "figure.dpi": 110,
    })
    figure, axes = plt.subplots(3, 3, figsize=(11.0, 9.0))

    print(f"{'column':18s} {'N finite':>9} {'min':>11} {'median':>11} {'max':>11}")
    for axis, (column, label, use_log) in zip(axes.ravel(), PANELS):
        values = pd.to_numeric(frame[column], errors="coerce").to_numpy(dtype=float)
        finite = values[np.isfinite(values)]
        print(f"{column:18s} {finite.size:9,d} {finite.min():11.4f} "
              f"{np.median(finite):11.4f} {finite.max():11.4f}")

        axis.hist(finite, bins=60, color=BLUE, alpha=0.85, edgecolor="none")
        axis.set_xlabel(label)
        axis.set_ylabel("galaxies")
        axis.set_title(f"N = {finite.size:,}" + (
            f"   ({values.size - finite.size:,} non-finite)"
            if finite.size != values.size else ""
        ))
        if use_log:
            axis.set_xscale("log")
        axis.grid(alpha=0.25, linewidth=0.5)

    figure.suptitle(
        f"Master catalogue diagnostics  —  {len(frame):,} galaxies, "
        f"config {frame['config_hash'].iloc[0]}",
        fontsize=11,
    )
    figure.tight_layout(rect=(0, 0, 1, 0.97))

    for suffix, kwargs in ((".pdf", {}), (".png", {"dpi": 300})):
        path = out_dir / f"catalog_diagnostics{suffix}"
        figure.savefig(path, bbox_inches="tight", **kwargs)
        print(f"wrote {path.relative_to(PROJECT_ROOT).as_posix()}")
    plt.close(figure)
    return 0


if __name__ == "__main__":
    sys.exit(main())
