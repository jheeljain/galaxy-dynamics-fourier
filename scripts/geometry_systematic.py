"""Geometry systematic: every galaxy measured with the fitted and with the SDSS geometry.

Usage:
    .venv\\Scripts\\python.exe scripts/geometry_systematic.py data/processed/samples/stage500.csv stage500

The fitted (band-moment) geometry and the SDSS exponential-fit geometry can
disagree, most of all for nearly face-on disks, where the position angle is
poorly defined, and in barred or two-armed disks, whose m = 2 structure
elongates the isophotes. Here each galaxy is measured three ways with the
same masks and centre: fitted geometry, SDSS geometry (expAB_r, expPhi_r) and
no deprojection (q = 1). The spread is the geometry systematic.

Output: ``results/tables/geometry_systematic_<run>.csv``
"""

from __future__ import annotations

import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from disk_fourier.config import PROJECT_ROOT, load_config

KEYS = ("A1_R50R90", "A1_15_25h", "A2_R50R90", "A2_max")


def one(dr8objid, row, gaia):
    warnings.filterwarnings("ignore")
    from astropy.io import fits
    from astropy.wcs import WCS
    from disk_fourier import geometry, pipeline as pl

    cfg = load_config()
    path = PROJECT_ROOT / cfg.get("paths.data_raw") / "cutouts" / f"{dr8objid}_{cfg.get('sdss.band_primary')}.fits"
    with fits.open(path) as h:
        image, sigma, hdr = h[0].data.astype(float), h[1].data.astype(float), h[0].header
    prep = pl.preprocess(image, sigma, WCS(hdr), pd.Series(row), gaia, cfg, float(hdr["PIXSCALE"]))
    g = prep.geom
    c = (prep.centre.x, prep.centre.y)
    edges = pl.annulus_edges_for(prep.scales, cfg)
    out = {"dr8objid": dr8objid, "q_fit": g.q, "q_sdss": g.q_sdss, "source": g.source,
           "dPA_deg": float(np.degrees(geometry.angle_difference(g.theta, g.theta_sdss))),
           "theta_err_deg": float(np.degrees(g.theta_err))}
    for name, (q, th) in {"fit": (g.q, g.theta), "sdss": (g.q_sdss, g.theta_sdss), "flat": (1.0, g.theta)}.items():
        _, _, s = pl.measure(prep.image, prep.sigma, prep.mask, c, q, th, prep.scales, cfg, edges=edges)
        for k in KEYS:
            out[f"{k}_{name}"] = s[k]
    return out


def main(sample_path, run):
    cfg = load_config()
    sample = pd.read_csv(sample_path)
    cols = ["dr8objid", "ra", "dec", "petroR50_r", "petroR90_r", "expRad_r", "expAB_r", "expPhi_r", "psffwhm_r"]
    master = pd.read_parquet(PROJECT_ROOT / cfg.get("paths.data_processed") / "master_catalog.parquet", columns=cols)
    rows = sample[["dr8objid"]].merge(master, on="dr8objid", how="left")
    gaia = pd.read_parquet(PROJECT_ROOT / cfg.get("paths.gaia_cache") / f"gaia_{Path(sample_path).stem}.parquet")
    groups = {k: v for k, v in gaia.groupby("dr8objid")}
    res = []
    with ProcessPoolExecutor(max_workers=cfg.get("validation.n_workers")) as pool:
        futs = [pool.submit(one, int(r["dr8objid"]), r, groups.get(r["dr8objid"], gaia.iloc[0:0]))
                for r in rows.to_dict("records")]
        for f in futs:
            try:
                res.append(f.result())
            except Exception as error:
                print("failed:", error)
    df = pd.DataFrame(res)
    df.to_csv(PROJECT_ROOT / cfg.get("paths.results_tables") / f"geometry_systematic_{run}.csv", index=False)
    d = df.A1_R50R90_sdss - df.A1_R50R90_fit
    print(f"{len(df)} galaxies; dPA median {df.dPA_deg.median():.1f} deg")
    print("A1(sdss) - A1(fit): median %.4f, 16-84%% [%.4f, %.4f], |d|>0.03: %d" % (
        np.nanmedian(d), *np.nanquantile(d, [0.16, 0.84]), int((d.abs() > 0.03).sum())))
    da2 = df.A2_max_sdss - df.A2_max_fit
    print("A2max(sdss) - A2max(fit): median %.4f, 16-84%% [%.4f, %.4f]" % (np.nanmedian(da2), *np.nanquantile(da2, [0.16, 0.84])))
    print("Spearman A1 fit vs sdss: %.3f" % df.A1_R50R90_fit.corr(df.A1_R50R90_sdss, method="spearman"))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
