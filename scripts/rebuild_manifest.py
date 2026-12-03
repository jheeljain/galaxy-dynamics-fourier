"""Add manifest rows for cutouts that exist but are missing from the manifest.

The first full acquisition run stopped on the free-disk guard after writing
most cutouts but before writing its manifest. Every cutout carries its frame
URL, pixel scale, git version and config hash in its header, so the rows are
rebuilt from there. The frame checksum is not recoverable (frames are never
written to disk) and is recorded as missing.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from disk_fourier.config import PROJECT_ROOT, load_config


def main() -> None:
    cfg = load_config()
    band = cfg.get("sdss.band_primary")
    out_dir = PROJECT_ROOT / cfg.get("paths.data_raw") / "cutouts"
    manifest_path = out_dir / "manifest.csv"
    manifest = pd.read_csv(manifest_path) if manifest_path.exists() else pd.DataFrame(columns=["dr8objid"])
    known = set(manifest.loc[manifest.get("status", pd.Series(dtype=str)) == "ok", "dr8objid"].astype(int))
    rows = []
    for path in sorted(out_dir.glob(f"*_{band}.fits")):
        dr8 = int(path.name.split("_")[0])
        if dr8 in known:
            continue
        with fits.open(path) as hdul:
            h = hdul[0].header
            data = hdul[0].data
        rows.append({"dr8objid": dr8, "band": band, "url": h["FRAMEURL"], "frame_bytes": np.nan,
                     "frame_sha256": "not recorded (manifest rebuilt from header)",
                     "size_px": data.shape[0], "off_frame_fraction": float(np.mean(~np.isfinite(data))),
                     "pixel_scale_arcsec": h["PIXSCALE"],
                     "pixel_scale_vs_nominal": h["PIXSCALE"] / cfg.get("sdss.pixel_scale_arcsec"),
                     "download_s": np.nan, "fetched_utc": "", "git_describe": h["GITDESC"],
                     "config_hash": h["CFGHASH"], "status": "ok"})
    if rows:
        manifest = pd.concat([manifest, pd.DataFrame(rows)], ignore_index=True)
        manifest.to_csv(manifest_path, index=False)
    print(f"added {len(rows)} rows; manifest now {len(manifest)}")


if __name__ == "__main__":
    main()
