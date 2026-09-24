"""Build the master galaxy catalogue.

Joins the Galaxy Zoo 2 debiased vote fractions of Hart et al. (2016) to SDSS
DR17 photometry, spectroscopy, stellar masses and per-field noise parameters,
derives the physical quantities the analysis needs, and writes
`data/processed/master_catalog.parquet` with a data dictionary.

Run with the project interpreter:

    .venv\\Scripts\\python.exe scripts/build_master_catalog.py

Downloads and the SDSS query are cached, so a rerun is cheap and does not
re-fetch anything. Nothing here modifies `data/external/`, which is read-only
once written.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.cosmology import Planck18
from astropy.io import fits

from disk_fourier.catalog import (
    GZ2_HART_FITS_URL,
    GZ2_HART_NOTES_URL,
    build_sdss_query,
    download_file,
    query_sdss,
)
from disk_fourier.config import PROJECT_ROOT, load_config

# --- the GZ2 answers this project uses -------------------------------------
# Column stems verified against the file itself, not assumed. Each carries
# _count, _weight, _fraction, _weighted_fraction, _debiased and _flag.
GZ2_TASKS: dict[str, dict[str, object]] = {
    "t01": {
        "question": "Is the galaxy smooth, featured, or a star/artifact?",
        "answers": [
            "t01_smooth_or_features_a01_smooth",
            "t01_smooth_or_features_a02_features_or_disk",
            "t01_smooth_or_features_a03_star_or_artifact",
        ],
        "used": {"t01_smooth_or_features_a02_features_or_disk": "p_features"},
        "depends_on": [],
    },
    "t02": {
        "question": "Is it edge-on?",
        "answers": ["t02_edgeon_a04_yes", "t02_edgeon_a05_no"],
        "used": {"t02_edgeon_a05_no": "p_not_edgeon"},
        "depends_on": ["t01 features/disk"],
    },
    "t03": {
        "question": "Is there a bar?",
        "answers": ["t03_bar_a06_bar", "t03_bar_a07_no_bar"],
        "used": {"t03_bar_a06_bar": "p_bar"},
        "depends_on": ["t01 features/disk", "t02 not edge-on"],
    },
    "t04": {
        "question": "Is there a spiral pattern?",
        "answers": ["t04_spiral_a08_spiral", "t04_spiral_a09_no_spiral"],
        "used": {"t04_spiral_a08_spiral": "p_spiral"},
        "depends_on": ["t01 features/disk", "t02 not edge-on"],
    },
    "t05": {
        "question": "How prominent is the central bulge?",
        "answers": [
            "t05_bulge_prominence_a10_no_bulge",
            "t05_bulge_prominence_a11_just_noticeable",
            "t05_bulge_prominence_a12_obvious",
            "t05_bulge_prominence_a13_dominant",
        ],
        "used": {
            "t05_bulge_prominence_a10_no_bulge": "p_no_bulge",
            "t05_bulge_prominence_a12_obvious": "p_bulge_obvious",
            "t05_bulge_prominence_a13_dominant": "p_bulge_dominant",
        },
        "depends_on": ["t01 features/disk", "t02 not edge-on"],
    },
    "t06": {
        "question": "Is there anything odd?",
        "answers": ["t06_odd_a14_yes", "t06_odd_a15_no"],
        "used": {"t06_odd_a14_yes": "p_odd"},
        "depends_on": [],
    },
    "t08": {
        "question": "What is the odd feature?",
        "answers": [
            "t08_odd_feature_a19_ring",
            "t08_odd_feature_a20_lens_or_arc",
            "t08_odd_feature_a21_disturbed",
            "t08_odd_feature_a22_irregular",
            "t08_odd_feature_a23_other",
            "t08_odd_feature_a24_merger",
            "t08_odd_feature_a38_dust_lane",
        ],
        "used": {
            "t08_odd_feature_a19_ring": "p_ring_given_odd",
            "t08_odd_feature_a21_disturbed": "p_disturbed_given_odd",
            "t08_odd_feature_a22_irregular": "p_irregular_given_odd",
            "t08_odd_feature_a24_merger": "p_merger_given_odd",
        },
        "depends_on": ["t06 odd = yes"],
    },
    "t10": {
        "question": "How tightly wound are the arms?",
        "answers": [
            "t10_arms_winding_a28_tight",
            "t10_arms_winding_a29_medium",
            "t10_arms_winding_a30_loose",
        ],
        "used": {
            "t10_arms_winding_a28_tight": "p_arms_tight",
            "t10_arms_winding_a30_loose": "p_arms_loose",
        },
        "depends_on": ["t01 features/disk", "t02 not edge-on", "t04 spiral"],
    },
    "t11": {
        "question": "How many spiral arms?",
        "answers": [
            "t11_arms_number_a31_1",
            "t11_arms_number_a32_2",
            "t11_arms_number_a33_3",
            "t11_arms_number_a34_4",
            "t11_arms_number_a36_more_than_4",
            "t11_arms_number_a37_cant_tell",
        ],
        "used": {
            "t11_arms_number_a31_1": "p_arms_1",
            "t11_arms_number_a32_2": "p_arms_2",
        },
        "depends_on": ["t01 features/disk", "t02 not edge-on", "t04 spiral"],
    },
}

GZ2_METADATA = ["dr7objid", "ra", "dec", "sample", "gz2_class",
                "total_classifications", "total_votes"]

#: MPA-JHU marks a missing measurement with this value, not with a null.
MPA_JHU_SENTINEL = -9999.0

#: SDSS uses -1 in `expPhi_r` where the exponential fit gave no angle.
EXP_PHI_SENTINEL = -1.0


def log(message: str) -> None:
    print(message, flush=True)


def load_gz2(path: Path) -> pd.DataFrame:
    """Load only the GZ2 columns this project uses, to keep RAM modest."""
    wanted = list(GZ2_METADATA)
    for task in GZ2_TASKS.values():
        for stem in task["answers"]:                     # type: ignore[index]
            wanted.append(f"{stem}_count")               # task denominators
        for stem in task["used"]:                        # type: ignore[index]
            wanted += [f"{stem}_debiased", f"{stem}_fraction", f"{stem}_flag"]

    with fits.open(path, memmap=True) as hdul:
        available = set(hdul[1].columns.names)
        missing = [c for c in wanted if c not in available]
        if missing:
            raise KeyError(f"columns absent from {path.name}: {missing}")
        data = hdul[1].data
        frame = pd.DataFrame({c: np.asarray(data[c]) for c in dict.fromkeys(wanted)})

    for column in ("sample", "gz2_class"):
        if frame[column].dtype == object:
            frame[column] = frame[column].astype("string").str.strip()
    return frame


def derive(frame: pd.DataFrame, q0: float) -> pd.DataFrame:
    """Add the derived physical columns. Every derivation is documented below."""
    out = frame.copy()

    # --- sentinels to NaN, before anything is computed from them -----------
    for column in ("sfr_tot_p50", "specsfr_tot_p50", "lgm_tot_p50"):
        n = int((out[column] <= MPA_JHU_SENTINEL + 1).sum())
        out.loc[out[column] <= MPA_JHU_SENTINEL + 1, column] = np.nan
        if n:
            log(f"    {column}: {n:,} MPA-JHU sentinels -> NaN")
    n = int((out["expPhi_r"] == EXP_PHI_SENTINEL).sum())
    out.loc[out["expPhi_r"] == EXP_PHI_SENTINEL, "expPhi_r"] = np.nan
    if n:
        log(f"    expPhi_r: {n:,} sentinel(-1) -> NaN")

    # --- distances. Planck18; no k-correction, valid at z < 0.06 -----------
    z = out["redshift"].to_numpy()
    distance_modulus = Planck18.distmod(z).value
    kpc_per_arcsec = (Planck18.kpc_proper_per_arcmin(z).value / 60.0)
    out["kpc_per_arcsec"] = kpc_per_arcsec

    # Galactic extinction corrected; no k-correction (small at z < 0.06, and
    # applying one would need a template choice we do not want to make here).
    out["M_r"] = (out["petroMag_r"] - out["extinction_r"]) - distance_modulus

    out["R50_kpc"] = out["petroR50_r"] * kpc_per_arcsec
    out["R90_kpc"] = out["petroR90_r"] * kpc_per_arcsec
    # Concentration is a ratio of radii, so it is unit-free and identical in
    # arcsec or kpc.
    out["concentration"] = out["petroR90_r"] / out["petroR50_r"]

    out["g_minus_r"] = (
        (out["modelMag_g"] - out["extinction_g"])
        - (out["modelMag_r"] - out["extinction_r"])
    )

    # Stellar surface mass density. Kauffmann et al. (2003) and Reichard et al.
    # (2008) use the z-band R50; we use the r-band R50, so values are not
    # directly interchangeable with theirs.
    stellar_mass = 10.0 ** out["lgm_tot_p50"]
    out["sigma_star"] = stellar_mass / (2.0 * np.pi * out["R50_kpc"] ** 2)
    out["log_sigma_star"] = np.log10(out["sigma_star"])

    # Resolution parameter of Reichard et al. (2008). psffwhm_r is the
    # per-object PSF FWHM from PhotoObj, in arcsec.
    out["resolution_S"] = 2.0 * out["petroR50_r"] / out["psffwhm_r"]

    # Inclination from the exponential-fit axis ratio, with the intrinsic
    # flattening q0 from configuration. cos^2 i < 0 is unphysical and means the
    # galaxy appears flatter than q0 allows; those are flagged, not clipped
    # silently.
    q = out["expAB_r"].to_numpy(dtype=float)
    cos2i = (q**2 - q0**2) / (1.0 - q0**2)
    out["inclination_unphysical"] = cos2i < 0.0
    out["inclination_deg"] = np.degrees(np.arccos(np.sqrt(np.clip(cos2i, 0.0, 1.0))))
    n_bad = int(out["inclination_unphysical"].sum())
    if n_bad:
        log(f"    inclination: {n_bad:,} rows with q < q0={q0} -> clipped to 90 deg "
            f"and flagged")

    # --- marginal Galaxy Zoo probabilities ---------------------------------
    # Task 08 is asked only of galaxies answered "odd = yes" in Task 06, so its
    # fractions are conditional. The marginal probability multiplies through.
    for conditional, marginal in [
        ("p_merger_given_odd", "p_merger_marg"),
        ("p_disturbed_given_odd", "p_disturbed_marg"),
        ("p_irregular_given_odd", "p_irregular_marg"),
        ("p_ring_given_odd", "p_ring_marg"),
    ]:
        out[marginal] = out["p_odd"] * out[conditional]

    return out


def main() -> int:
    config = load_config()
    q0 = config.get("geometry.q0")
    log(f"configuration hash {config.hash}, q0 = {q0}")

    external = PROJECT_ROOT / "data" / "external"
    processed = PROJECT_ROOT / "data" / "processed"
    processed.mkdir(parents=True, exist_ok=True)

    # --- 1. external catalogue --------------------------------------------
    log("\n[1] Galaxy Zoo 2, Hart et al. (2016)")
    records = [
        download_file(GZ2_HART_NOTES_URL, external / "gz2" / "gz2_hart16.txt"),
        download_file(GZ2_HART_FITS_URL, external / "gz2" / "gz2_hart16.fits.gz"),
    ]
    for record in records:
        log(f"    {'reused ' if record.reused else 'fetched'} "
            f"{record.path.name:22s} {record.size_mb:8.2f} MB  {record.sha256[:16]}...")

    gz2 = load_gz2(external / "gz2" / "gz2_hart16.fits.gz")
    log(f"    loaded {len(gz2):,} rows x {len(gz2.columns)} selected columns")

    # --- 2. SDSS DR17 ------------------------------------------------------
    log("\n[2] SDSS DR17")
    cache = external / "sdss" / "sdss_dr17_zoo2mainspecz_precut.parquet"
    if cache.exists():
        sdss = pd.read_parquet(cache)
        route = "cached"
    else:
        result = query_sdss(build_sdss_query(), timeout_s=1800)
        sdss, route = result.frame, result.route
        cache.parent.mkdir(parents=True, exist_ok=True)
        sdss.to_parquet(cache, index=False)
    log(f"    {len(sdss):,} rows ({route}) after loose pre-cuts "
        f"0.005 < z < 0.06, zWarning = 0, petroR50_r > 2 arcsec")

    # --- 3. join -----------------------------------------------------------
    log("\n[3] join on dr7objid")
    # Rename the GZ2 answer columns to their short analysis names.
    rename: dict[str, str] = {}
    for task in GZ2_TASKS.values():
        for stem, short in task["used"].items():         # type: ignore[union-attr]
            rename[f"{stem}_debiased"] = short
            rename[f"{stem}_fraction"] = f"{short}_raw"
            rename[f"{stem}_flag"] = f"{short}_clean_flag"
    gz2 = gz2.rename(columns=rename)

    # Per-task vote totals, which are the denominators the thresholds apply to.
    for task_id, task in GZ2_TASKS.items():
        columns = [f"{stem}_count" for stem in task["answers"]]  # type: ignore[union-attr]
        gz2[f"n_votes_{task_id}"] = gz2[columns].sum(axis=1)
        gz2 = gz2.drop(columns=columns)

    merged = sdss.merge(
        gz2.drop(columns=["ra", "dec"]), on="dr7objid", how="inner", validate="1:1"
    )
    log(f"    matched   {len(merged):,}  ({100*len(merged)/len(sdss):.2f}% of SDSS rows)")
    log(f"    unmatched {len(sdss) - len(merged):,}")

    # --- 4. derive ---------------------------------------------------------
    log("\n[4] derived columns")
    master = derive(merged, q0=q0)

    # --- 5. provenance stamp ----------------------------------------------
    import subprocess

    try:
        version = subprocess.run(
            ["git", "describe", "--always", "--dirty"],
            cwd=PROJECT_ROOT, capture_output=True, text=True, timeout=30,
        ).stdout.strip() or "unknown"
    except Exception:  # noqa: BLE001
        version = "unknown"
    master.attrs["git_describe"] = version
    master["git_describe"] = version
    master["config_hash"] = config.hash

    destination = processed / "master_catalog.parquet"
    master.to_parquet(destination, index=False)
    log(f"\n[5] wrote {destination.relative_to(PROJECT_ROOT).as_posix()}  "
        f"{len(master):,} rows x {len(master.columns)} columns  "
        f"({destination.stat().st_size/1e6:.2f} MB)")
    log(f"    git describe = {version}, config hash = {config.hash}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
