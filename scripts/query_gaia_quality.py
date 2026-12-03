"""Fetch Gaia DR3 quality columns for sources already in the Gaia cache.

Usage:
    .venv\\Scripts\\python.exe scripts/query_gaia_quality.py stage500

Bright knots and HII regions inside a galaxy can be detected by Gaia and
given spurious proper motions, so a significant proper motion alone does not
prove a source is a star. These columns let the masking tell the two apart:
``ruwe`` and ``astrometric_excess_noise_sig`` (poor single-star fit),
``ipd_frac_multi_peak`` (multiple peaks in the window), the corrected BP/RP
flux excess (extended sources have more flux in the BP and RP windows than
in G), and the DSC galaxy probability.

Output: ``data/external/gaia/gaia_quality_<sample>.parquet`` keyed by source_id.
"""

from __future__ import annotations

import sys
import time

import pandas as pd
from astroquery.gaia import Gaia

from disk_fourier.config import PROJECT_ROOT, load_config

COLUMNS = ("source_id, ruwe, astrometric_excess_noise, astrometric_excess_noise_sig, ipd_frac_multi_peak, "
           "phot_bp_rp_excess_factor, bp_rp, astrometric_params_solved, classprob_dsc_combmod_star, "
           "classprob_dsc_combmod_galaxy")


def main(sample: str):
    cfg = load_config()
    cache = PROJECT_ROOT / cfg.get("paths.gaia_cache")
    ids = pd.read_parquet(cache / f"gaia_{sample}.parquet").source_id.unique()
    out = []
    batch = 400
    for start in range(0, len(ids), batch):
        chunk = ",".join(str(int(i)) for i in ids[start:start + batch])
        query = f"SELECT {COLUMNS} FROM gaiadr3.gaia_source WHERE source_id IN ({chunk})"
        for attempt in range(5):
            try:
                out.append(Gaia.launch_job(query).get_results().to_pandas())
                break
            except Exception as error:
                print(f"batch {start}: retry {attempt + 1}: {error}")
                time.sleep(2 ** attempt)
        time.sleep(0.5)
    df = pd.concat(out, ignore_index=True)
    df.columns = [c.lower() for c in df.columns]
    df.to_parquet(cache / f"gaia_quality_{sample}.parquet", index=False)
    print(f"{len(df)} of {len(ids)} sources")


if __name__ == "__main__":
    main(sys.argv[1])
