"""Plotting helpers: per-galaxy diagnostic figure."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Ellipse


def diagnostic_figure(prep, prof, valid, summary, row, path) -> None:
    """Image with mask, nucleus and the R50/R90 ellipses; A1 and A2 profiles."""
    img = prep.image
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))
    finite = np.isfinite(img)
    lo, hi = np.nanpercentile(img[finite], [5, 99.7])
    stretch = np.arcsinh(np.clip((img - lo) / (hi - lo), 0, None) * 10)
    ax = axes[0]
    ax.imshow(stretch, origin="lower", cmap="gray_r")
    ax.imshow(np.where(prep.mask, 1.0, np.nan), origin="lower", cmap="autumn", alpha=0.45, vmin=0, vmax=1)
    ax.plot(prep.centre.x, prep.centre.y, "c+", ms=12, mew=1.5)
    for r, colour in ((prep.scales.r50, "tab:blue"), (prep.scales.r90, "tab:green"),
                      (1.5 * prep.scales.r90, "tab:purple")):
        ax.add_patch(Ellipse((prep.centre.x, prep.centre.y), 2 * r, 2 * r * prep.geom.q,
                             angle=np.degrees(prep.geom.theta), fill=False, color=colour, lw=1))
    half = 1.8 * prep.scales.r90
    ax.set_xlim(prep.centre.x - half, prep.centre.x + half)
    ax.set_ylim(prep.centre.y - half, prep.centre.y + half)
    ax.set_title(f"{row['dr8objid']}\nq={prep.geom.q:.2f} ({prep.geom.source}), masked {prep.flags.get('masked_frac_R90', 0):.0%} in R90",
                 fontsize=8)
    ax.set_xticks([]); ax.set_yticks([])

    r_arc = prof.radius / prep.scales.r50
    for k, (ax, name) in enumerate(zip(axes[1:], ("A1_norm", "A2_norm"))):
        y = prof.normalised[:, k]
        e = prof.normalised_err[:, k]
        ax.errorbar(r_arc[valid], y[valid], e[valid], fmt="o", ms=3, color="k", label="valid")
        ax.plot(r_arc[~valid], y[~valid], "x", color="0.6", label="invalid")
        ax.axvspan(1.0, prep.scales.r90 / prep.scales.r50, color="tab:green", alpha=0.08)
        ax.set_xlabel("R / R50")
        ax.set_ylabel(name)
        ax.set_xscale("log")
        ax.set_ylim(0, max(0.3, np.nanmax(np.where(valid, y, np.nan)) * 1.15 if valid.any() else 0.3))
    axes[1].set_title(f"<A1> R50-R90 = {summary['A1_R50R90']:.3f}, S/N = {summary.get('snr_R50R90', np.nan):.0f}", fontsize=9)
    axes[2].set_title(f"A2 max = {summary['A2_max']:.3f}, bar = {summary['is_bar']}", fontsize=9)
    axes[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=90)
    plt.close(fig)
