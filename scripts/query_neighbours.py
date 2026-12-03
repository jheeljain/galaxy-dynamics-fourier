"""Nearest projected galaxy neighbour for every galaxy in a sample (the H3 control).

Usage:
    .venv\\Scripts\\python.exe scripts/query_neighbours.py data/processed/samples/stage500.csv

Uses the SDSS DR17 ``Neighbors`` table, which lists every photometric object
within 0.5 arcmin. A neighbour counts when it is a primary galaxy
(``type = 3``) no more than ``MAG_RANGE`` magnitudes fainter than the target
in r, so faint background specks do not set the separation. Galaxies with no
such neighbour inside 30 arcsec get the separation 30 arcsec and a censoring
flag. Writes ``data/external/sdss/neighbours_<sample>.parquet`` (raw rows)
and ``data/processed/nearest_neighbour_<sample>.parquet`` (one row per galaxy).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from disk_fourier.catalog import query_sdss
from disk_fourier.config import PROJECT_ROOT, load_config

MAG_RANGE = 3.0
MAX_SEP_ARCSEC = 30.0
BATCH = 150


def main(sample_path: str) -> None:
    cfg = load_config()
    stem = Path(sample_path).stem
    raw_path = PROJECT_ROOT / cfg.get("paths.data_external") / "sdss" / f"neighbours_{stem}.parquet"
    sample = pd.read_csv(sample_path, usecols=["dr8objid", "petroMag_r", "petroR90_r"])
    if raw_path.exists():
        raw = pd.read_parquet(raw_path)
    else:
        frames = []
        ids = sample.dr8objid.astype("int64").tolist()
        for start in range(0, len(ids), BATCH):
            chunk = ",".join(str(i) for i in ids[start:start + BATCH])
            sql = ("SELECT n.objID AS dr8objid, n.neighborObjID, n.distance, p.petroMag_r AS nb_petroMag_r, "
                   "p.petroR90_r AS nb_petroR90_r FROM Neighbors AS n JOIN PhotoPrimary AS p "
                   "ON p.objID = n.neighborObjID "
                   f"WHERE n.neighborType = 3 AND n.objID IN ({chunk})")
            result = query_sdss(sql)
            frames.append(result.frame)
            print(f"{min(start + BATCH, len(ids))}/{len(ids)} via {result.route}: {result.n_rows} rows", flush=True)
        raw = pd.concat(frames, ignore_index=True)
        raw_path.parent.mkdir(parents=True, exist_ok=True)
        raw.to_parquet(raw_path, index=False)
    raw = raw.merge(sample, on="dr8objid")
    raw["sep_arcsec"] = raw.distance * 60.0
    keep = raw[(raw.nb_petroMag_r <= raw.petroMag_r + MAG_RANGE) & (raw.sep_arcsec <= MAX_SEP_ARCSEC)]
    nearest = keep.sort_values("sep_arcsec").groupby("dr8objid").first().reset_index()
    out = sample[["dr8objid", "petroR90_r"]].merge(
        nearest[["dr8objid", "sep_arcsec", "nb_petroMag_r"]], on="dr8objid", how="left")
    out["nn_censored"] = out.sep_arcsec.isna()
    out["nn_sep_arcsec"] = out.sep_arcsec.fillna(MAX_SEP_ARCSEC)
    out["nn_sep_r90"] = out.nn_sep_arcsec / out.petroR90_r
    counts = keep.groupby("dr8objid").size()
    out["n_neighbours_30"] = out.dr8objid.map(counts).fillna(0).astype(int)
    out = out.drop(columns=["sep_arcsec", "petroR90_r"])
    path = PROJECT_ROOT / cfg.get("paths.data_processed") / f"nearest_neighbour_{stem}.parquet"
    out.to_parquet(path, index=False)
    print(f"wrote {path}: {len(out)} rows, {int((~out.nn_censored).sum())} with a neighbour inside 30 arcsec")


if __name__ == "__main__":
    main(sys.argv[1])
