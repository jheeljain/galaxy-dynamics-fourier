"""Contact sheet for a visual check of masks, centres and geometry.

Usage:
    .venv\\Scripts\\python.exe scripts/contact_sheet.py data/processed/samples/stage3000.csv stage3000

Shows 30 galaxies: 15 drawn at random from the measured random sample and 15
flagged by the automatic checks, chosen in this order of priority:

- the fitted and SDSS geometries disagree (``geometry_disagrees``);
- the largest change in <A1/A0> when every on-disk mask is removed
  (``mask_audit_<run>_galaxies.csv``);
- the largest masked fraction inside R90.

Each panel shows the i-band image (asinh stretch), the mask in yellow, the
nucleus as a cyan cross, and the fitted R50 and R90 ellipses. Writes
``results/figures/<run>/<run>_contact_sheet.png``.
"""

from __future__ import annotations

import sys
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Ellipse

from disk_fourier.config import PROJECT_ROOT, load_config

N_EACH = 15


def pick(run: str, cfg) -> pd.DataFrame:
    proc = PROJECT_ROOT / cfg.get("paths.data_processed")
    summ = pd.read_parquet(proc / f"summary_{run}.parquet")
    ok = summ[summ.status == "ok"].copy()
    rng = np.random.default_rng(cfg.get("sample.random_seed") + 3000)
    flagged = []
    gd = ok[ok.geometry_disagrees.astype(bool)]
    flagged.append(gd.assign(reason="geometry disagrees with SDSS").head(5))
    audit = PROJECT_ROOT / cfg.get("paths.results_tables") / f"mask_audit_{run}_galaxies.csv"
    if audit.exists():
        a = pd.read_csv(audit)
        a["dA1"] = (a.A1_unmasked - a.A1_masked).abs()
        top = a.sort_values("dA1", ascending=False).dr8objid.head(5)
        flagged.append(ok[ok.dr8objid.isin(top)].assign(reason="masks change A1 most"))
    flagged.append(ok.sort_values("masked_frac_R90", ascending=False)
                   .assign(reason="most masked inside R90").head(10))
    fl = pd.concat(flagged).drop_duplicates("dr8objid").head(N_EACH)
    rest = ok[~ok.dr8objid.isin(fl.dr8objid)]
    rnd = rest.iloc[rng.choice(len(rest), N_EACH, replace=False)].assign(reason="random")
    return pd.concat([rnd, fl], ignore_index=True)


def main(sample_path: str, run: str) -> None:
    warnings.filterwarnings("ignore")
    from astropy.io import fits
    from astropy.wcs import WCS

    from disk_fourier import pipeline as pl

    cfg = load_config()
    chosen = pick(run, cfg)
    cols = ["dr8objid", "ra", "dec", "petroR50_r", "petroR90_r", "expRad_r", "expAB_r", "expPhi_r", "psffwhm_r"]
    master = pd.read_parquet(PROJECT_ROOT / cfg.get("paths.data_processed") / "master_catalog.parquet",
                             columns=cols)
    gaia = pd.read_parquet(PROJECT_ROOT / cfg.get("paths.gaia_cache") / f"gaia_{run}.parquet")
    band = cfg.get("sdss.band_primary")
    fig, axes = plt.subplots(6, 5, figsize=(15, 19))
    for ax, (_, g) in zip(axes.flat, chosen.iterrows()):
        row = master[master.dr8objid == g.dr8objid].iloc[0]
        path = PROJECT_ROOT / cfg.get("paths.data_raw") / "cutouts" / f"{g.dr8objid}_{band}.fits"
        with fits.open(path) as h:
            image, sigma, hdr = h[0].data.astype(float), h[1].data.astype(float), h[0].header
        prep = pl.preprocess(image, sigma, WCS(hdr), row, gaia[gaia.dr8objid == g.dr8objid], cfg,
                             float(hdr["PIXSCALE"]))
        img = prep.image
        lo, hi = np.nanpercentile(img, [1, 99.7])
        ax.imshow(np.arcsinh((img - lo) / (0.05 * (hi - lo))), origin="lower", cmap="gray_r")
        overlay = np.zeros((*img.shape, 4))
        overlay[prep.mask] = (1.0, 0.9, 0.0, 0.55)
        ax.imshow(overlay, origin="lower")
        cx, cy = prep.centre.x, prep.centre.y
        ax.plot(cx, cy, "+", color="cyan", ms=10, mew=1.5)
        q, th = prep.geom.q, prep.geom.theta
        for r, col in ((prep.scales.r50, "tab:blue"), (prep.scales.r90, "tab:green")):
            ax.add_patch(Ellipse((cx, cy), 2 * r, 2 * r * q, angle=np.degrees(th), fill=False, color=col, lw=1))
        colour = "black" if g.reason == "random" else "tab:red"
        ax.set_title(f"{g.dr8objid}\n{g.reason}; A1={g.A1_R50R90:.3f}", fontsize=7, color=colour)
        ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle(f"{run}: 15 random (black) and 15 flagged (red). Yellow = masked, cyan + = nucleus, "
                 "blue/green = R50/R90 ellipses", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    out = PROJECT_ROOT / cfg.get("paths.results_figures") / run
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f"{run}_contact_sheet.png", dpi=110)
    chosen[["dr8objid", "reason", "A1_R50R90", "masked_frac_R90"]].to_csv(out / f"{run}_contact_sheet.csv", index=False)
    print("wrote", out / f"{run}_contact_sheet.png")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
