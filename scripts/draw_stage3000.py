"""The 3,000-galaxy sample: the first 3,025 rows of the 5,000-galaxy sample.

Usage:
    .venv\\Scripts\\python.exe scripts/draw_stage3000.py

The SDSS image server slowed to about a minute per frame in December 2026, so
the run was cut at 3,000 random galaxies. ``stage5000.csv`` lists the
500-galaxy sample (500 random + 25 flagged merger-enriched) first, then 4,500
galaxies in the random order in which they were drawn. Its first 3,025 rows
are therefore the 500-galaxy sample plus the first 2,500 of a random draw:
still a uniform random sample of the parent, nested around the 500-galaxy run,
and not chosen by anything that finished downloading first.

Writes ``data/processed/samples/stage3000.csv`` and the matching subsets of
the Gaia, neighbour and close-pair tables.
"""

from __future__ import annotations

import pandas as pd

from disk_fourier.config import PROJECT_ROOT, load_config

N_ROWS = 3025


def main() -> None:
    cfg = load_config()
    proc = PROJECT_ROOT / cfg.get("paths.data_processed")
    s5 = pd.read_csv(proc / "samples" / "stage5000.csv")
    s3 = s5.iloc[:N_ROWS].copy()
    s3.to_csv(proc / "samples" / "stage3000.csv", index=False)
    ids = set(s3.dr8objid)
    gaia_dir = PROJECT_ROOT / cfg.get("paths.gaia_cache")
    for src, dst in ((gaia_dir / "gaia_stage5000.parquet", gaia_dir / "gaia_stage3000.parquet"),
                     (proc / "nearest_neighbour_stage5000.parquet", proc / "nearest_neighbour_stage3000.parquet"),
                     (proc / "spec_pairs_stage5000.parquet", proc / "spec_pairs_stage3000.parquet")):
        t = pd.read_parquet(src)
        t[t.dr8objid.isin(ids)].to_parquet(dst, index=False)
    print(f"stage3000: {len(s3)} galaxies, {int((~s3.enriched.astype(bool)).sum())} random + "
          f"{int(s3.enriched.astype(bool).sum())} enriched")


if __name__ == "__main__":
    main()
