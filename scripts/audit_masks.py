"""Audit every masked patch that falls on the disk, and what masking it changes.

Usage:
    .venv\\Scripts\\python.exe scripts/audit_masks.py data/processed/samples/stage500.csv stage500 [--figure pilot20]

For each galaxy the preprocessing is rerun and the three mask layers are kept
apart: other segmentation sources (``segments``), bright children deblended
out of the target footprint (``companions``) and Gaia stars (``stars``). Each
connected patch of each layer that reaches inside the fitted radial range
(deprojected R <= r_max) is listed with its radius, area, peak contrast over
the disk at the same radius, and, for Gaia patches, the Gaia astrometry.

The effect of the masking is measured by re-fitting each galaxy with every
on-disk patch unmasked: the change in <A1/A0>_R50-R90 and A2_max. That is an
upper bound on what a wrong masking decision could do; for a real star or
companion the masked value is the right one.

Outputs:
- ``results/tables/mask_audit_<run>_patches.csv``   one row per on-disk patch
- ``results/tables/mask_audit_<run>_galaxies.csv``  one row per galaxy (masked vs unmasked)
- ``results/figures/mask_audit/<run>_patches.png``  with --figure: zoomed panels, patches numbered
"""

from __future__ import annotations

import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from disk_fourier.config import PROJECT_ROOT, load_config

LAYERS = ("segments", "companions", "stars")


def _disk_radius(shape, centre, q, theta):
    ny, nx = shape
    y, x = np.mgrid[0:ny, 0:nx]
    dx, dy = x - centre[0], y - centre[1]
    xp = dx * np.cos(theta) + dy * np.sin(theta)
    yp = (-dx * np.sin(theta) + dy * np.cos(theta)) / q
    return np.hypot(xp, yp)


def audit_one(dr8objid, row, gaia, keep_images=False):
    warnings.filterwarnings("ignore")
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy import ndimage
    from disk_fourier import pipeline as pl

    cfg = load_config()
    band = cfg.get("sdss.band_primary")
    path = PROJECT_ROOT / cfg.get("paths.data_raw") / "cutouts" / f"{dr8objid}_{band}.fits"
    with fits.open(path) as hdul:
        image = hdul[0].data.astype(float)
        sigma = hdul[1].data.astype(float)
        header = hdul[0].header
    wcs = WCS(header)
    scale = float(header["PIXSCALE"])
    prep = pl.preprocess(image, sigma, wcs, pd.Series(row), gaia, cfg, scale)
    c = (prep.centre.x, prep.centre.y)
    rdisk = _disk_radius(image.shape, c, prep.geom.q, prep.geom.theta)
    r_max = cfg.get("fourier.annuli.r_max_r90_factor") * prep.scales.r90
    on_disk = rdisk <= r_max
    # reference brightness: azimuthal median of the unmasked disk at each radius
    smooth = ndimage.gaussian_filter(np.nan_to_num(prep.image), 1.0)

    gx = gy = None
    if gaia is not None and len(gaia):
        gx, gy = wcs.world_to_pixel_values(gaia.ra.values, gaia.dec.values)

    patches = []
    unmask = np.zeros(image.shape, dtype=bool)
    for layer in LAYERS:
        lab, n = ndimage.label(prep.mask_parts[layer])
        for k in range(1, n + 1):
            patch = lab == k
            if not (patch & on_disk).any():
                continue
            unmask |= patch & on_disk
            yy, xx = np.nonzero(patch)
            vals = smooth[yy, xx]
            j = int(np.argmax(vals))
            px, py = xx[j], yy[j]
            r_pk = rdisk[py, px]
            ring = (~prep.mask) & (np.abs(rdisk - r_pk) < 1.5)
            ref = np.median(smooth[ring]) if ring.sum() > 10 else np.nan
            rec = {"dr8objid": dr8objid, "layer": layer, "patch": k,
                   "x": float(xx.mean()), "y": float(yy.mean()), "area_px": int(patch.sum()),
                   "area_on_disk_px": int((patch & on_disk).sum()),
                   "R_over_R90": float(r_pk / prep.scales.r90),
                   "inside_target_segment": bool(prep.target[py, px]) if prep.target is not None else False,
                   "peak_contrast": float(vals[j] / ref) if ref and ref > 0 else np.nan}
            if layer == "stars" and gx is not None:
                d = np.hypot(gx - xx.mean(), gy - yy.mean())
                i = int(np.argmin(d))
                g = gaia.iloc[i]
                pm_err = np.hypot(g.pmra * g.pmra_error, g.pmdec * g.pmdec_error) / g.pm if g.pm > 0 else np.nan
                rec.update({"source_id": int(g.source_id), "G": float(g.phot_g_mean_mag),
                            "parallax_over_error": float(g.parallax_over_error),
                            "pm_significance": float(g.pm / pm_err) if pm_err and pm_err > 0 else np.nan})
            patches.append(rec)

    edges = pl.annulus_edges_for(prep.scales, cfg)
    _, _, s_mask = pl.measure(prep.image, prep.sigma, prep.mask, c, prep.geom.q, prep.geom.theta,
                              prep.scales, cfg, edges=edges)
    if unmask.any():
        _, _, s_open = pl.measure(prep.image, prep.sigma, prep.mask & ~unmask, c, prep.geom.q, prep.geom.theta,
                                  prep.scales, cfg, edges=edges)
    else:
        s_open = s_mask
    gal = {"dr8objid": dr8objid, "n_patches_on_disk": len(patches),
           **{f"n_{layer}": sum(p["layer"] == layer for p in patches) for layer in LAYERS},
           "masked_px_on_disk": int(unmask.sum()), "disk_px": int(on_disk.sum()),
           "A1_masked": s_mask["A1_R50R90"], "A1_unmasked": s_open["A1_R50R90"],
           "A2max_masked": s_mask["A2_max"], "A2max_unmasked": s_open["A2_max"]}
    images = None
    if keep_images:
        images = {"image": prep.image, "parts": prep.mask_parts, "centre": c, "q": prep.geom.q,
                  "theta": prep.geom.theta, "r90": prep.scales.r90, "r_max": r_max}
    return patches, gal, images


def figure(results, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Ellipse

    n = len(results)
    ncol = 5
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.4 * ncol, 3.6 * nrow))
    colours = {"segments": "yellow", "companions": "magenta", "stars": "red"}
    for ax, (dr8, patches, gal, im) in zip(axes.flat, results):
        img = im["image"]
        lo, hi = np.nanpercentile(img, [5, 99.7])
        ax.imshow(np.arcsinh((img - lo) / (hi - lo) * 10), origin="lower", cmap="gray")
        for layer, col in colours.items():
            part = im["parts"][layer]
            if part.any():
                ax.contour(part, levels=[0.5], colors=col, linewidths=0.8)
        for r, ls in ((im["r90"], "-"), (im["r_max"], "--")):
            ax.add_patch(Ellipse(im["centre"], 2 * r, 2 * r * im["q"], angle=np.degrees(im["theta"]),
                                 fill=False, ec="cyan", lw=0.7, ls=ls))
        for p in patches:
            tag = {"segments": "S", "companions": "C", "stars": "G"}[p["layer"]]
            ax.text(p["x"], p["y"], f"{tag}{p['patch']}", color=colours[p["layer"]], fontsize=7,
                    ha="center", va="bottom", fontweight="bold")
        half = im["r_max"] * 1.25
        ax.set_xlim(im["centre"][0] - half, im["centre"][0] + half)
        ax.set_ylim(im["centre"][1] - half, im["centre"][1] + half)
        ax.set_title(f"{dr8}\nA1 {gal['A1_masked']:.3f} -> {gal['A1_unmasked']:.3f} unmasked", fontsize=7)
        ax.set_xticks([]); ax.set_yticks([])
    for ax in list(axes.flat)[n:]:
        ax.axis("off")
    fig.suptitle("Masked patches on the disk. Red G = Gaia star, magenta C = deblended companion, "
                 "yellow S = separate source. Cyan: R90 (solid) and fit limit (dashed).", fontsize=9)
    fig.tight_layout()
    fig.savefig(out, dpi=110)
    plt.close(fig)


def main(sample_path: str, run: str, figure_for: str | None):
    cfg = load_config()
    sample = pd.read_csv(sample_path)
    cols = ["dr8objid", "ra", "dec", "petroR50_r", "petroR90_r", "expRad_r", "expAB_r", "expPhi_r", "psffwhm_r"]
    master = pd.read_parquet(PROJECT_ROOT / cfg.get("paths.data_processed") / "master_catalog.parquet", columns=cols)
    rows = sample[["dr8objid"]].merge(master, on="dr8objid", how="left")
    gaia = pd.read_parquet(PROJECT_ROOT / cfg.get("paths.gaia_cache") / f"gaia_{Path(sample_path).stem}.parquet")
    groups = {k: v for k, v in gaia.groupby("dr8objid")}
    fig_ids = set()
    if figure_for:
        fig_ids = set(pd.read_csv(PROJECT_ROOT / f"data/processed/samples/{figure_for}.csv").dr8objid)
    all_patches, gals, fig_res = [], [], []
    with ProcessPoolExecutor(max_workers=cfg.get("validation.n_workers")) as pool:
        futs = {int(r["dr8objid"]): pool.submit(audit_one, int(r["dr8objid"]), r,
                                                groups.get(r["dr8objid"], gaia.iloc[0:0]),
                                                int(r["dr8objid"]) in fig_ids)
                for r in rows.to_dict("records")}
        for dr8, fut in futs.items():
            try:
                patches, gal, im = fut.result()
            except Exception as error:
                print(dr8, "failed:", error)
                continue
            all_patches += patches
            gals.append(gal)
            if im is not None:
                fig_res.append((dr8, patches, gal, im))
    tab = PROJECT_ROOT / cfg.get("paths.results_tables")
    tab.mkdir(parents=True, exist_ok=True)
    p = pd.DataFrame(all_patches)
    g = pd.DataFrame(gals)
    p.to_csv(tab / f"mask_audit_{run}_patches.csv", index=False)
    g.to_csv(tab / f"mask_audit_{run}_galaxies.csv", index=False)
    if fig_res:
        out = PROJECT_ROOT / cfg.get("paths.results_figures") / "mask_audit"
        out.mkdir(parents=True, exist_ok=True)
        figure(fig_res, out / f"{figure_for}_patches.png")
    print(f"{len(g)} galaxies, {len(p)} on-disk patches")
    if len(p):
        print(p.groupby("layer").agg(n=("patch", "size"), median_R=("R_over_R90", "median"),
                                     median_contrast=("peak_contrast", "median"),
                                     inside_target=("inside_target_segment", "mean")).to_string())
    g["dA1"] = g.A1_unmasked - g.A1_masked
    print(g.dA1.describe().to_string())


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    fig_for = None
    if "--figure" in sys.argv:
        fig_for = sys.argv[sys.argv.index("--figure") + 1]
        args = [a for a in args if a != fig_for]
    main(args[0], args[1], fig_for)
