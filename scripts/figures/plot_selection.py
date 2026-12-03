"""Two figures describing the sample selection.

1. the selection funnel, as a horizontal bar chart read top to bottom;
2. the parent sample against the full catalogue, in the properties that decide
   which population the selection favours.

Both are reproducible from the saved tables alone.

    .venv\\Scripts\\python.exe scripts/figures/plot_selection.py
"""

from __future__ import annotations

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from disk_fourier.config import PROJECT_ROOT

# Okabe-Ito, colour-blind safe.
BLUE, ORANGE, GREY = "#0072B2", "#E69F00", "#999999"


def save(figure, name: str, out_dir) -> None:
    for suffix, kwargs in ((".pdf", {}), (".png", {"dpi": 300})):
        path = out_dir / f"{name}{suffix}"
        figure.savefig(path, bbox_inches="tight", **kwargs)
        print(f"wrote {path.relative_to(PROJECT_ROOT).as_posix()}")
    plt.close(figure)


def funnel_figure(funnel: pd.DataFrame, out_dir) -> None:
    applied = funnel[funnel.reason != "pending"].reset_index(drop=True)
    pending = funnel[funnel.reason == "pending"]

    figure, axis = plt.subplots(figsize=(9.5, 6.0))
    y = np.arange(len(applied))
    axis.barh(y, applied.n_remaining, color=BLUE, alpha=0.9, height=0.62)
    axis.set_yticks(y)
    axis.set_yticklabels(
        [f"{row.stage}\n{row.description}" for row in applied.itertuples()], fontsize=7.5
    )
    axis.invert_yaxis()
    axis.set_xlabel("galaxies remaining")
    axis.set_xscale("log")
    axis.set_xlim(1e3, applied.n_remaining.max() * 1.6)
    axis.grid(axis="x", alpha=0.3, linewidth=0.5)

    for index, row in enumerate(applied.itertuples()):
        label = f"{row.n_remaining:,}"
        if row.n_removed:
            label += f"   (-{row.n_removed:,})"
        axis.text(row.n_remaining * 1.05, index, label, va="center", fontsize=8)

    axis.set_title(
        f"Selection funnel: {applied.n_remaining.iloc[0]:,} -> "
        f"{applied.n_remaining.iloc[-1]:,} galaxies\n"
        f"{len(pending)} image-level cuts still pending "
        f"({', '.join(pending.stage.str.replace('pending_', ''))})",
        fontsize=10,
    )
    figure.tight_layout()
    save(figure, "selection_funnel", out_dir)


def population_figure(master: pd.DataFrame, parent: pd.DataFrame, out_dir) -> None:
    panels = [
        ("redshift", "redshift $z$"),
        ("M_r", r"$M_r$ [mag]"),
        ("petroR50_r", r"$R_{50,r}$ [arcsec]"),
        ("lgm_tot_p50", r"$\log_{10}(M_\star/M_\odot)$"),
        ("g_minus_r", r"$(g-r)_0$ [mag]"),
        ("concentration", r"$C = R_{90}/R_{50}$"),
        ("expAB_r", r"axis ratio $q = b/a$"),
        ("log_sigma_star", r"$\log_{10}\Sigma_\star$ [$M_\odot\,\mathrm{kpc}^{-2}$]"),
    ]
    figure, axes = plt.subplots(2, 4, figsize=(15.0, 6.6))

    print(f"{'property':16s} {'master':>9} {'parent':>9} {'shift':>8}")
    for axis, (column, label) in zip(axes.ravel(), panels):
        a = master[column].to_numpy(dtype=float)
        b = parent[column].to_numpy(dtype=float)
        a, b = a[np.isfinite(a)], b[np.isfinite(b)]
        lo, hi = np.percentile(np.concatenate([a, b]), [0.2, 99.8])
        bins = np.linspace(lo, hi, 50)

        # Densities, because the samples differ by a factor of six in size.
        axis.hist(a, bins=bins, density=True, color=GREY, alpha=0.65,
                  label=f"catalogue ({len(a):,})")
        axis.hist(b, bins=bins, density=True, histtype="step", color=BLUE,
                  linewidth=1.9, label=f"parent ({len(b):,})")
        axis.axvline(np.median(a), color=GREY, linestyle=":", linewidth=1.2)
        axis.axvline(np.median(b), color=BLUE, linestyle="--", linewidth=1.2)
        axis.set_xlabel(label)
        axis.set_ylabel("density")
        axis.set_title(f"median shift {np.median(b) - np.median(a):+.3f}", fontsize=8.5)
        axis.grid(alpha=0.22, linewidth=0.5)
        print(f"{column:16s} {np.median(a):9.3f} {np.median(b):9.3f} "
              f"{np.median(b)-np.median(a):+8.3f}")

    axes.ravel()[0].legend(fontsize=7.5, loc="upper left")
    figure.suptitle(
        "Which population does the selection favour? "
        "parent sample against the full catalogue "
        "(dotted = catalogue median, dashed = parent median)",
        fontsize=11,
    )
    figure.tight_layout(rect=(0, 0, 1, 0.95))
    save(figure, "parent_vs_catalogue", out_dir)


def main() -> int:
    processed = PROJECT_ROOT / "data" / "processed"
    funnel_path = PROJECT_ROOT / "results" / "tables" / "selection_funnel.csv"
    for path in (funnel_path, processed / "parent_sample.parquet",
                 processed / "master_catalog.parquet"):
        if not path.exists():
            print(f"missing {path}; run scripts/build_parent_sample.py first")
            return 1

    out_dir = PROJECT_ROOT / "results" / "figures" / "selection"
    out_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 9.5, "xtick.labelsize": 8,
        "ytick.labelsize": 8, "figure.dpi": 110,
    })

    funnel_figure(pd.read_csv(funnel_path), out_dir)
    population_figure(
        pd.read_parquet(processed / "master_catalog.parquet"),
        pd.read_parquet(processed / "parent_sample.parquet"),
        out_dir,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
