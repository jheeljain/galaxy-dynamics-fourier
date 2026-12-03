"""Query Gaia DR3 sources over every cutout of a sample, in batches.

Usage:
    .venv\\Scripts\\python.exe scripts/query_gaia.py data/processed/samples/stage500.csv

Writes ``data/external/gaia/gaia_<sample>.parquet`` with one row per
(galaxy, Gaia source) pair inside the galaxy's stamp search circle. Uses the
ESA Gaia archive TAP service; the VizieR mirror returned HTTP 404 on
2026-12-04.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.gaia import Gaia

from disk_fourier.acquisition import cutout_size
from disk_fourier.config import PROJECT_ROOT, load_config

BATCH = 25
COLUMNS = ("source_id, ra, dec, phot_g_mean_mag, parallax, parallax_over_error, "
           "pm, pmra, pmra_error, pmdec, pmdec_error")


def main(sample_path: str) -> None:
    cfg = load_config()
    out = PROJECT_ROOT / cfg.get("paths.gaia_cache") / f"gaia_{Path(sample_path).stem}.parquet"
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists():
        print(f"{out} exists; data/external is read-only once written")
        return
    sample = pd.read_csv(sample_path, usecols=["dr8objid", "ra", "dec", "petroR90_r"])
    scale = cfg.get("sdss.pixel_scale_arcsec")
    size = np.array([cutout_size(r, cfg.get("sdss.cutout_size_r90_factor"),
                                 cfg.get("sdss.cutout_size_min_px"), scale) for r in sample.petroR90_r])
    radius_deg = cfg.get("preprocessing.masking.gaia.search_radius_factor") * size * scale * np.sqrt(2) / 2 / 3600
    frames = []
    for start in range(0, len(sample), BATCH):
        part = sample.iloc[start:start + BATCH]
        rad = radius_deg[start:start + BATCH]
        circles = " OR ".join(
            f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra:.7f},{r.dec:.7f},{rd:.6f}))"
            for r, rd in zip(part.itertuples(), rad))
        query = f"SELECT {COLUMNS} FROM gaiadr3.gaia_source WHERE {circles}"
        for attempt in range(5):
            try:
                table = Gaia.launch_job(query).get_results().to_pandas()
                break
            except Exception as error:
                print(f"batch {start}: retry {attempt + 1}: {error}")
                time.sleep(2 * 2 ** attempt)
        else:
            raise SystemExit(f"batch {start} failed")
        table.columns = [c.lower() for c in table.columns]
        stars = SkyCoord(table.ra.values * u.deg, table.dec.values * u.deg)
        for r, rd in zip(part.itertuples(), rad):
            sep = SkyCoord(r.ra * u.deg, r.dec * u.deg).separation(stars).deg
            sel = table[sep <= rd].copy()
            sel.insert(0, "dr8objid", r.dr8objid)
            sel["sep_arcsec"] = sep[sep <= rd] * 3600
            frames.append(sel)
        print(f"{min(start + BATCH, len(sample))}/{len(sample)}: {len(table)} sources", flush=True)
        time.sleep(0.5)
    result = pd.concat(frames, ignore_index=True)
    result.to_parquet(out, index=False)
    print(f"wrote {out}: {len(result)} rows")


if __name__ == "__main__":
    main(sys.argv[1])
