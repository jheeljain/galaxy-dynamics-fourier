"""Draw the 5,000-galaxy random sample, nested around the 500-galaxy one.

Usage:
    .venv\\Scripts\\python.exe scripts/draw_stage5000.py

The 500-galaxy run is kept unchanged as the fallback, so the larger sample
contains it: its 500 random galaxies and its 25 flagged merger-enriched
galaxies, plus 4,500 new galaxies drawn at random from the rest of the parent
sample (pilot galaxies excluded, as before). The random part is then 5,000
galaxies drawn uniformly from the parent sample, and the enriched add-on stays
flagged so population numbers use only the random part.

Writes ``data/processed/samples/stage5000.csv``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from disk_fourier.config import PROJECT_ROOT, load_config

N_RANDOM = 5000


def main() -> None:
    cfg = load_config()
    proc = PROJECT_ROOT / "data" / "processed"
    parent = pd.read_parquet(proc / "parent_sample.parquet")
    s500 = pd.read_csv(proc / "samples" / "stage500.csv")
    pilot = pd.read_csv(proc / "samples" / "pilot20.csv")
    n_have = int((~s500.enriched.astype(bool)).sum())
    pool = parent[~parent.dr8objid.isin(s500.dr8objid) & ~parent.dr8objid.isin(pilot.dr8objid)]
    rng = np.random.default_rng(cfg.get("sample.random_seed") + 5000)
    extra = pool.iloc[rng.choice(len(pool), size=N_RANDOM - n_have, replace=False)].copy()
    extra["enriched"] = False
    extra["enriched_for"] = ""
    extra = extra[[c for c in s500.columns if c in extra.columns]]
    out = pd.concat([s500, extra], ignore_index=True)
    assert out.dr8objid.is_unique
    out.to_csv(proc / "samples" / "stage5000.csv", index=False)
    print(f"stage5000: {len(out)} galaxies, {int((~out.enriched.astype(bool)).sum())} random "
          f"+ {int(out.enriched.astype(bool).sum())} enriched; parent pool left {len(pool) - len(extra)}")


if __name__ == "__main__":
    main()
