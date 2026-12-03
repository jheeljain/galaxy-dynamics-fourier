"""Spectroscopic close-pair companions for every galaxy in a sample (independent H3 test).

Usage:
    .venv\\Scripts\\python.exe scripts/query_spec_pairs.py data/processed/samples/stage500.csv

The Galaxy Zoo merger vote is a visual judgement of the same images in which
lopsidedness is measured, so a correlation between the two is partly circular.
A spectroscopic close pair is an interaction tracer that does not use the image.
The pair criteria follow Ellison et al. (2008, AJ 135, 1877; arXiv:0803.0161):

- projected separation r_p <= 80 kpc, at the target's angular-diameter scale;
- line-of-sight velocity difference |dv| <= 500 km/s;
- luminosity ratio within a factor of 10 (|d m_r| <= 2.5), standing in for their
  stellar-mass ratio 0.1-10.

SDSS fibres cannot be placed closer than 55 arcsec on one plate, so pairs closer
than that are only partly in the spectroscopic catalogue. Pairs are therefore
incomplete at small separation, and a galaxy without a pair may still have one.
The test can find an association, but a null result is weaker than it looks.

Downloads once (about 134,000 rows, a few MB) to
``data/external/sdss/specobj_lowz.parquet`` and writes
``data/processed/spec_pairs_<sample>.parquet``.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from disk_fourier.catalog import query_sdss
from disk_fourier.config import PROJECT_ROOT, load_config

C_KMS = 299792.458
RP_MAX_KPC = 80.0
DV_MAX_KMS = 500.0
DMAG_MAX = 2.5
Z_RANGE = (0.005, 0.055)


def main(sample_path: str) -> None:
    cfg = load_config()
    stem = Path(sample_path).stem
    raw_path = PROJECT_ROOT / cfg.get("paths.data_external") / "sdss" / "specobj_lowz.parquet"
    if raw_path.exists():
        spec = pd.read_parquet(raw_path)
    else:
        sql = ("SELECT s.specObjID, s.bestObjID, s.ra, s.dec, s.z, p.petroMag_r "
               "FROM SpecObj AS s JOIN PhotoObj AS p ON p.objID = s.bestObjID "
               f"WHERE s.class = 'GALAXY' AND s.z BETWEEN {Z_RANGE[0]} AND {Z_RANGE[1]} "
               "AND s.zWarning = 0 AND s.sciencePrimary = 1")
        result = query_sdss(sql, timeout_s=600)
        spec = result.frame
        raw_path.parent.mkdir(parents=True, exist_ok=True)
        spec.to_parquet(raw_path, index=False)
        print(f"downloaded {len(spec)} rows via {result.route}")
    sample = pd.read_csv(sample_path, usecols=["dr8objid", "ra", "dec", "redshift", "petroMag_r"])
    master = pd.read_parquet(PROJECT_ROOT / cfg.get("paths.data_processed") / "master_catalog.parquet",
                             columns=["dr8objid", "kpc_per_arcsec"])
    sample = sample.merge(master, on="dr8objid", how="left")

    ra_s, dec_s = np.radians(spec.ra.to_numpy()), np.radians(spec.dec.to_numpy())
    rows = []
    for g in sample.itertuples():
        ra0, dec0 = np.radians(g.ra), np.radians(g.dec)
        cosd = np.sin(dec0) * np.sin(dec_s) + np.cos(dec0) * np.cos(dec_s) * np.cos(ra_s - ra0)
        sep = np.degrees(np.arccos(np.clip(cosd, -1, 1))) * 3600.0
        rp = sep * g.kpc_per_arcsec
        dv = C_KMS * np.abs(spec.z.to_numpy() - g.redshift) / (1 + g.redshift)
        dmag = np.abs(spec.petroMag_r.to_numpy() - g.petroMag_r)
        comp = (sep > 2.0) & (rp <= RP_MAX_KPC) & (dv <= DV_MAX_KMS) & (dmag <= DMAG_MAX)
        idx = np.flatnonzero(comp)
        rows.append({"dr8objid": g.dr8objid, "n_spec_pairs": len(idx),
                     "pair_rp_kpc": float(rp[idx].min()) if len(idx) else np.nan,
                     "pair_dv_kms": float(dv[idx][np.argmin(rp[idx])]) if len(idx) else np.nan,
                     "pair_sep_arcsec": float(sep[idx].min()) if len(idx) else np.nan})
    out = pd.DataFrame(rows)
    out["has_spec_pair"] = out.n_spec_pairs > 0
    path = PROJECT_ROOT / cfg.get("paths.data_processed") / f"spec_pairs_{stem}.parquet"
    out.to_parquet(path, index=False)
    print(f"wrote {path}: {int(out.has_spec_pair.sum())} of {len(out)} galaxies have a close pair; "
          f"median r_p {out.pair_rp_kpc.median():.1f} kpc")


if __name__ == "__main__":
    main(sys.argv[1])
