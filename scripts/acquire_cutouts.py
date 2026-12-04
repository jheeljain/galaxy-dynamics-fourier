"""Download SDSS DR17 frames for a sample and write per-galaxy cutouts.

Usage:
    .venv\\Scripts\\python.exe scripts/acquire_cutouts.py data/processed/samples/pilot20.csv

Writes ``data/raw/cutouts/<dr8objid>_<band>.fits`` (HDU0 image in nanomaggies
per pixel with the stamp WCS, HDU1 sigma map) and appends one row per galaxy
to ``data/raw/cutouts/manifest.csv``. Galaxies already cut are skipped, since
data/raw is read-only once written. Frames are never written to disk.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from disk_fourier import acquisition as acq
from disk_fourier.config import PROJECT_ROOT, load_config


def git_version() -> str:
    try:
        return subprocess.check_output(["git", "describe", "--always", "--dirty"],
                                       cwd=PROJECT_ROOT, text=True).strip()
    except Exception:
        return "unknown"


def main(sample_path: str) -> None:
    cfg = load_config()
    band = cfg.get("sdss.band_primary")
    out_dir = PROJECT_ROOT / cfg.get("paths.data_raw") / "cutouts"
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = out_dir / "manifest.csv"

    sample = pd.read_csv(sample_path, usecols=["dr8objid"])
    master = pd.read_parquet(
        PROJECT_ROOT / cfg.get("paths.data_processed") / "master_catalog.parquet",
        columns=["dr8objid", "ra", "dec", "run", "rerun", "camcol", "field",
                 "petroR90_r", f"gain_{band}", f"darkVariance_{band}"])
    rows = sample.merge(master, on="dr8objid", how="left", validate="one_to_one")
    todo = rows[[not (out_dir / f"{r}_{band}.fits").exists() for r in rows.dr8objid]]
    print(f"{len(rows)} galaxies, {len(todo)} to fetch")

    free_gb = shutil.disk_usage(PROJECT_ROOT).free / 1e9
    if free_gb < cfg.get("sdss.min_free_disk_gb"):
        raise SystemExit(f"only {free_gb:.1f} GB free; aborting")

    limiter = acq.RateLimiter(cfg.get("sdss.max_requests_per_second"))
    pattern = cfg.get("sdss.frame_url_pattern")
    pixel_scale_nominal = cfg.get("sdss.pixel_scale_arcsec")
    version, chash = git_version(), cfg.hash

    def one(row) -> dict:
        url = acq.frame_url(pattern, band, row.run, row.rerun, row.camcol, row.field)
        t0 = time.time()
        raw = acq.download_bytes(url, timeout=cfg.get("sdss.download_timeout_s"),
                                 retries=cfg.get("sdss.download_retries"),
                                 backoff=cfg.get("sdss.download_backoff_s"), limiter=limiter)
        frame = acq.read_frame(raw, getattr(row, f"gain_{band}"), getattr(row, f"darkVariance_{band}"))
        scale = acq.pixel_scale_from_wcs(frame.wcs)
        size = acq.cutout_size(row.petroR90_r, cfg.get("sdss.cutout_size_r90_factor"),
                               cfg.get("sdss.cutout_size_min_px"), scale)
        image, sigma, wcs, off = acq.make_cutout(frame, row.ra, row.dec, size)
        header = wcs.to_header()
        header["DR8OBJID"] = str(row.dr8objid)
        header["BAND"] = band
        header["BUNIT"] = "nanomaggy"
        header["PIXSCALE"] = (scale, "arcsec/px from the frame WCS")
        header["FRAMEURL"] = url
        header["GITDESC"] = version
        header["CFGHASH"] = chash
        hdul = fits.HDUList([fits.PrimaryHDU(image.astype(np.float32), header=header),
                             fits.ImageHDU(sigma.astype(np.float32), name="SIGMA")])
        hdul.writeto(out_dir / f"{row.dr8objid}_{band}.fits", overwrite=False)
        return {"dr8objid": row.dr8objid, "band": band, "url": url, "frame_bytes": len(raw),
                "frame_sha256": acq.sha256(raw), "size_px": size, "off_frame_fraction": off,
                "pixel_scale_arcsec": scale,
                "pixel_scale_vs_nominal": scale / pixel_scale_nominal,
                "download_s": time.time() - t0,
                "fetched_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                "git_describe": version, "config_hash": chash, "status": "ok"}

    results = []
    t_start = time.time()
    try:
        _fetch_all(todo, one, results, band, cfg, t_start)
    finally:
        _write_manifest(results, manifest_path)


def _fetch_all(todo, one, results, band, cfg, t_start) -> None:
    with ThreadPoolExecutor(max_workers=cfg.get("sdss.download_workers")) as pool:
        futures = {pool.submit(one, row): row for row in todo.itertuples(index=False)}
        for i, fut in enumerate(as_completed(futures), 1):
            row = futures[fut]
            try:
                results.append(fut.result())
            except Exception as error:  # recorded, never hidden
                results.append({"dr8objid": row.dr8objid, "band": band, "status": f"failed: {error}"})
            if i % 25 == 0 or i == len(futures):
                print(f"{i}/{len(futures)} done, {time.time() - t_start:.0f} s", flush=True)
                if shutil.disk_usage(PROJECT_ROOT).free / 1e9 < cfg.get("sdss.min_free_disk_gb"):
                    raise SystemExit("disk below the minimum; stopping")


def _write_manifest(results, manifest_path) -> None:
    """Append this run's rows; called even when the run stops early."""
    if results:
        new = pd.DataFrame(results)
        if manifest_path.exists():
            new = pd.concat([pd.read_csv(manifest_path), new], ignore_index=True)
        new.to_csv(manifest_path, index=False)
        ok = new[new.status == "ok"]
        print(f"ok {len(ok)}; failed {int((new.status != 'ok').sum())}; "
              f"mean frame {ok.frame_bytes.mean() / 1e6:.2f} MB; mean time {ok.download_s.mean():.1f} s")


if __name__ == "__main__":
    main(sys.argv[1])
