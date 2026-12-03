"""Run the full per-galaxy pipeline on a sample.

Usage:
    .venv\\Scripts\\python.exe scripts/run_galaxies.py data/processed/samples/pilot20.csv pilot20 [--diagnostics]

For every galaxy: preprocess (background, masks, nucleus, geometry), measure
the deprojected and the non-deprojected profiles, run the Monte Carlo and the
symmetric-mock null, and save

- ``data/processed/profiles/<run>/<dr8objid>.parquet``  per-annulus profile
- ``data/processed/summary_<run>.parquet``             one row per galaxy
- ``data/processed/mc_<run>.npz``                      Monte Carlo draws of the key statistics
- ``results/figures/<run>/diag_<dr8objid>.png``        with --diagnostics

A galaxy that fails keeps its row with a reason code.
"""

from __future__ import annotations

import subprocess
import sys
import time
import traceback
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

from disk_fourier.config import PROJECT_ROOT, load_config

MC_KEYS = ("A1_R50R90", "A1_15_25h", "A1_grad", "A2_max", "A2_R50R90", "phi1_coherence")


def git_version() -> str:
    try:
        return subprocess.check_output(["git", "describe", "--always", "--dirty"],
                                       cwd=PROJECT_ROOT, text=True).strip()
    except Exception:
        return "unknown"


def process_one(dr8objid: int, row: dict, gaia: pd.DataFrame, run: str, diagnostics: bool) -> dict:
    warnings.filterwarnings("ignore")
    from astropy.io import fits
    from astropy.wcs import WCS
    from disk_fourier import pipeline as pl

    cfg = load_config()
    band = cfg.get("sdss.band_primary")
    out = {"dr8objid": dr8objid, "status": "ok", "reason": ""}
    path = PROJECT_ROOT / cfg.get("paths.data_raw") / "cutouts" / f"{dr8objid}_{band}.fits"
    if not path.exists():
        return {**out, "status": "failed", "reason": "no_cutout"}
    try:
        with fits.open(path) as hdul:
            image = hdul[0].data.astype(float)
            sigma = hdul[1].data.astype(float)
            header = hdul[0].header
        wcs = WCS(header)
        scale = float(header["PIXSCALE"])
        r = pd.Series(row)
        off = float(np.mean(~np.isfinite(image)))
        prep = pl.preprocess(image, sigma, wcs, r, gaia, cfg, scale)
        edges = pl.annulus_edges_for(prep.scales, cfg)
        prof, valid, summ = pl.measure(prep.image, prep.sigma, prep.mask, (prep.centre.x, prep.centre.y),
                                       prep.geom.q, prep.geom.theta, prep.scales, cfg, edges=edges)
        _, _, flat = pl.measure(prep.image, prep.sigma, prep.mask, (prep.centre.x, prep.centre.y),
                                1.0, prep.geom.theta, prep.scales, cfg, edges=edges)
        seed = int(cfg.get("validation.synthetic_seed")) + int(dr8objid % 1_000_003)
        rng = np.random.default_rng(seed)
        mc = pl.monte_carlo(prep, cfg, rng, cfg.get("validation.monte_carlo.n_mc"), edges)
        model = pl.symmetric_model(prep, prof.radius, prof.a0, valid)
        null = pl.null_distribution(prep, model, cfg, rng, cfg.get("fourier.n_null"), edges)

        out.update(summ)
        out.update({f"{k}_flat": flat[k] for k in ("A1_R50R90", "A2_R50R90", "A2_max")})
        for k in MC_KEYS:
            vals = np.array([m[k] for m in mc], dtype=float)
            out[f"{k}_err"] = float(np.nanstd(vals))
            out[f"{k}_mc"] = vals
        null_a1 = np.array([n["A1_R50R90"] for n in null], dtype=float)
        null_a2 = np.array([n["A2_max"] for n in null], dtype=float)
        null_grad = np.array([n["A1_grad"] for n in null], dtype=float)
        qnt = cfg.get("fourier.null_quantile")
        out["A1_null_median"] = float(np.nanmedian(null_a1))
        out["A1_null_q"] = float(np.nanquantile(null_a1, qnt)) if np.isfinite(null_a1).any() else np.nan
        out["A1_null_p"] = (float((1 + np.sum(null_a1 >= summ["A1_R50R90"])) / (1 + np.isfinite(null_a1).sum()))
                            if np.isfinite(summ["A1_R50R90"]) else np.nan)
        out["A1_grad_null_median"] = float(np.nanmedian(null_grad))
        out["A2_null_median"] = float(np.nanmedian(null_a2))
        out["A2_null_q"] = float(np.nanquantile(null_a2, qnt)) if np.isfinite(null_a2).any() else np.nan
        out.update({
            "centre_x": prep.centre.x, "centre_y": prep.centre.y, "centre_sigma_px": prep.centre.sigma,
            "q_fit": prep.geom.q, "q_err": prep.geom.q_err, "theta_deg": np.degrees(prep.geom.theta),
            "theta_err_deg": np.degrees(prep.geom.theta_err), "geometry_source": prep.geom.source,
            "n_isophotes": prep.geom.n_isophotes, "q_sdss": prep.geom.q_sdss,
            "bg_constant": prep.back.constant, "bg_slope_x": prep.back.plane[1], "bg_slope_y": prep.back.plane[2],
            "bg_rms": prep.back.rms, "bg_sector_scatter": prep.back.sector_scatter,
            "off_frame_frac": off, "pixel_scale": scale, "r50_px": prep.scales.r50, "r90_px": prep.scales.r90,
            "h_px": prep.scales.h, "psf_px": prep.scales.psf_fwhm, "n_annuli": len(edges) - 1,
            "n_stars_masked": len(prep.star_xy),
        })
        out.update(prep.flags)

        prof_dir = PROJECT_ROOT / cfg.get("paths.data_processed") / "profiles" / run
        prof_dir.mkdir(parents=True, exist_ok=True)
        table = pd.DataFrame(prof.as_table())
        table["valid_final"] = valid
        table["dr8objid"] = dr8objid
        table["band"] = band
        table.to_parquet(prof_dir / f"{dr8objid}.parquet", index=False)
        if diagnostics:
            from disk_fourier.plotting import diagnostic_figure
            fig_dir = PROJECT_ROOT / cfg.get("paths.results_figures") / run
            fig_dir.mkdir(parents=True, exist_ok=True)
            diagnostic_figure(prep, prof, valid, summ, row, fig_dir / f"diag_{dr8objid}.png")
    except Exception as error:
        out["status"] = "failed"
        out["reason"] = f"{type(error).__name__}: {error}"
        out["traceback"] = traceback.format_exc()[-1500:]
    return out


def main(sample_path: str, run: str, diagnostics: bool) -> None:
    cfg = load_config()
    sample = pd.read_csv(sample_path)
    cols = ["dr8objid", "ra", "dec", "petroR50_r", "petroR90_r", "expRad_r", "expAB_r", "expPhi_r",
            "psffwhm_r"]
    master = pd.read_parquet(PROJECT_ROOT / cfg.get("paths.data_processed") / "master_catalog.parquet",
                             columns=cols)
    rows = sample[["dr8objid"]].merge(master, on="dr8objid", how="left")
    gaia_path = PROJECT_ROOT / cfg.get("paths.gaia_cache") / f"gaia_{Path(sample_path).stem}.parquet"
    gaia = pd.read_parquet(gaia_path) if gaia_path.exists() else pd.DataFrame(columns=["dr8objid"])
    if not gaia_path.exists():
        print("WARNING: no Gaia cache; stars will not be masked")
    groups = {k: v for k, v in gaia.groupby("dr8objid")}
    results = []
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=cfg.get("validation.n_workers")) as pool:
        futures = [pool.submit(process_one, int(r["dr8objid"]), r, groups.get(r["dr8objid"], gaia.iloc[0:0]),
                               run, diagnostics) for r in rows.to_dict("records")]
        for i, fut in enumerate(as_completed(futures), 1):
            results.append(fut.result())
            if i % 20 == 0 or i == len(futures):
                print(f"{i}/{len(futures)} {time.time() - t0:.0f} s", flush=True)
    mc = {}
    flat = []
    for res in results:
        for k in list(res):
            if k.endswith("_mc"):
                mc[f"{res['dr8objid']}:{k}"] = res.pop(k)
        flat.append(res)
    summary = pd.DataFrame(flat)
    summary["git_describe"] = git_version()
    summary["config_hash"] = cfg.hash
    summary["band"] = cfg.get("sdss.band_primary")
    proc = PROJECT_ROOT / cfg.get("paths.data_processed")
    summary.to_parquet(proc / f"summary_{run}.parquet", index=False)
    np.savez_compressed(proc / f"mc_{run}.npz", **mc)
    print(summary.status.value_counts().to_string())
    failed = summary[summary.status != "ok"]
    if len(failed):
        print(failed[["dr8objid", "reason"]].to_string())


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], "--diagnostics" in sys.argv)
