"""Select the parent disk sample and draw the working sub-samples.

Every cut is named, configured in `config/config.yaml`, and counted. Nothing is
dropped silently: each rejected galaxy is written out with the reason code of
the *first* cut it failed, so the funnel and the rejection file always agree.

    .venv\\Scripts\\python.exe scripts/build_parent_sample.py

Outputs
-------
data/processed/parent_sample.parquet
data/processed/rejected.parquet
data/processed/samples/{pilot20,stage100,stage500}.csv
results/tables/selection_funnel.csv
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from disk_fourier.config import PROJECT_ROOT, load_config

#: Columns every saved sample list carries, so a list is usable on its own.
LIST_COLUMNS = [
    "dr8objid", "dr7objid", "ra", "dec", "redshift",
    "run", "rerun", "camcol", "field",
    "petroR50_r", "petroR90_r", "psffwhm_r", "resolution_S",
    "expAB_r", "expPhi_r", "inclination_deg",
    "petroMag_r", "M_r", "lgm_tot_p50", "concentration", "g_minus_r",
    "p_features", "p_not_edgeon", "p_bar", "p_spiral",
    "p_arms_2", "p_odd", "p_merger_marg", "p_disturbed_marg",
    "n_votes_t02", "n_votes_t03",
]


def log(message: str = "") -> None:
    print(message, flush=True)


def git_version() -> str:
    try:
        out = subprocess.run(
            ["git", "describe", "--always", "--dirty"],
            cwd=PROJECT_ROOT, capture_output=True, text=True, timeout=30,
        ).stdout.strip()
        return out or "unknown"
    except Exception:  # noqa: BLE001
        return "unknown"


def main() -> int:
    config = load_config()
    s = config["sample"]
    log(f"configuration hash {config.hash}")

    catalog = PROJECT_ROOT / "data" / "processed" / "master_catalog.parquet"
    frame = pd.read_parquet(catalog)
    log(f"master catalogue: {len(frame):,} galaxies\n")

    # `flags` collides with pandas' own DataFrame.flags attribute, so it must
    # always be reached by subscript. Attribute access silently returns the
    # wrong object.
    flags = frame["flags"].to_numpy(dtype=np.int64)

    # --- the cuts, in order. Each is (code, description, keep-mask) ---------
    cuts: list[tuple[str, str, np.ndarray]] = [
        ("gz2_votes_t02",
         f"T02 votes >= {s['gz2_min_votes']}",
         frame["n_votes_t02"] >= s["gz2_min_votes"]),
        ("gz2_features",
         f"p_features >= {s['p_disk_min']}",
         frame["p_features"] >= s["p_disk_min"]),
        ("gz2_not_edgeon",
         f"p_not_edgeon >= {s['p_not_edgeon_min']}",
         frame["p_not_edgeon"] >= s["p_not_edgeon_min"]),
        ("gz2_votes_t03",
         f"T03 votes >= {s['gz2_min_votes']} (bar question answerable)",
         frame["n_votes_t03"] >= s["gz2_min_votes"]),
        ("redshift",
         f"{s['redshift_min']} <= z <= {s['redshift_max']}",
         frame["redshift"].between(s["redshift_min"], s["redshift_max"])),
        ("resolution",
         f"S = 2 R50 / psffwhm_r >= {s['resolution_S_min']}",
         frame["resolution_S"] >= s["resolution_S_min"]),
        ("axis_ratio",
         f"b/a >= {s['axis_ratio_min']}",
         frame["expAB_r"] >= s["axis_ratio_min"]),
    ]
    for name, bit in s["reject_flags"].items():
        cuts.append((f"flag_{name.lower()}", f"{name} not set", (flags & int(bit)) == 0))

    # --- apply them, recording the first failure per galaxy ----------------
    surviving = np.ones(len(frame), dtype=bool)
    reason = np.array([""] * len(frame), dtype=object)
    funnel: list[dict[str, object]] = [
        {"stage": "master_catalog", "description": "joined GZ2 x SDSS DR17",
         "n_remaining": len(frame), "n_removed": 0, "reason": ""}
    ]

    for code, description, keep in cuts:
        keep = np.asarray(keep.fillna(False) if hasattr(keep, "fillna") else keep, dtype=bool)
        removed = surviving & ~keep
        reason[removed] = code
        surviving = surviving & keep
        funnel.append({
            "stage": code, "description": description,
            "n_remaining": int(surviving.sum()), "n_removed": int(removed.sum()),
            "reason": code,
        })
        log(f"  {code:22s} {description:48s} -{int(removed.sum()):6,d}  "
            f"-> {int(surviving.sum()):7,d}")

    # Image-level cuts cannot be evaluated without the images. They are listed
    # so the funnel is honest about what is still to come.
    for code, description in [
        ("pending_frame_edge", "galaxy fits inside the cutout (needs imaging)"),
        ("pending_contamination", "no unmaskable contaminant (needs imaging)"),
        ("pending_snr", "S/N over R50-R90 above threshold (needs imaging)"),
        ("pending_processing", "background, mask, centre and geometry all succeeded"),
    ]:
        funnel.append({"stage": code, "description": description,
                       "n_remaining": int(surviving.sum()), "n_removed": 0,
                       "reason": "pending"})

    parent = frame[surviving].copy()
    rejected = frame[~surviving].copy()
    rejected["reject_reason"] = reason[~surviving]

    # --- flags recorded rather than cut ------------------------------------
    parent["flag_spiral_reliable"] = parent["p_spiral"] >= s["p_spiral_flag_min"]
    parent["flag_has_stellar_mass"] = parent["lgm_tot_p50"].notna()
    parent["flag_relaxed_gate_only"] = False  # all of parent passes the strict gate
    parent["git_describe"] = git_version()
    parent["config_hash"] = config.hash

    log(f"\nparent sample {len(parent):,}   rejected {len(rejected):,}   "
        f"(sum = {len(parent) + len(rejected):,} = master)")
    assert len(parent) + len(rejected) == len(frame), "funnel does not balance"
    log(f"  spiral-reliable flag set : {int(parent['flag_spiral_reliable'].sum()):,}")
    log(f"  stellar mass available   : {int(parent['flag_has_stellar_mass'].sum()):,}")

    # --- sub-samples -------------------------------------------------------
    rng = np.random.default_rng(s["random_seed"])
    p = s["pilot"]
    easy = parent[
        (parent["resolution_S"] >= p["resolution_S_min"])
        & parent["redshift"].between(*p["redshift_range"])
    ]
    log(f"\npilot pool (S >= {p['resolution_S_min']}, "
        f"z in {p['redshift_range']}): {len(easy):,}")

    groups = {
        "disturbed": easy[easy["p_merger_marg"] >= p["p_merger_marg_min"]],
        "strong_bar": easy[easy["p_bar"] >= p["p_bar_strong_min"]],
        "twoarm_unbarred": easy[
            (easy["p_bar"] < p["p_bar_weak_max"]) & (easy["p_arms_2"] >= p["p_arms_2_min"])
        ],
        "quiet_disk": easy[
            (easy["p_odd"] <= p["p_odd_quiet_max"]) & (easy["p_bar"] < p["p_bar_weak_max"])
        ],
    }
    picked: list[pd.DataFrame] = []
    for name, pool in groups.items():
        take = min(p["n_per_group"], len(pool))
        log(f"  {name:18s} pool {len(pool):5,d}  drawing {take}")
        if take:
            chosen = pool.iloc[rng.choice(len(pool), size=take, replace=False)].copy()
            chosen["pilot_group"] = name
            picked.append(chosen)
    pilot = pd.concat(picked, ignore_index=True)
    # A galaxy can qualify for two groups; keep the first assignment only.
    pilot = pilot.drop_duplicates(subset="dr8objid", keep="first")
    log(f"  pilot20: {len(pilot)} galaxies")

    remaining = parent[~parent["dr8objid"].isin(pilot["dr8objid"])]
    n100 = min(config.get("sample.ramp")[1], len(remaining))
    stage100 = remaining.iloc[rng.choice(len(remaining), size=n100, replace=False)].copy()

    # stage500 must contain stage100, so draw the extra from what is left.
    n500 = min(config.get("sample.ramp")[2], len(remaining))
    pool500 = remaining[~remaining["dr8objid"].isin(stage100["dr8objid"])]
    extra = pool500.iloc[rng.choice(len(pool500), size=n500 - n100, replace=False)].copy()
    stage500 = pd.concat([stage100, extra], ignore_index=True)
    assert stage100["dr8objid"].isin(stage500["dr8objid"]).all(), "stage100 not nested"
    log(f"  stage100: {len(stage100)}   stage500: {len(stage500)}  "
        f"(stage100 nested: yes)")

    # --- tail check, and enrichment where a tail is too thin ---------------
    # The hypotheses need a usable number of galaxies in particular tails. A
    # random draw will not supply them if the tail is rare, so an enriched
    # add-on is drawn and FLAGGED, and population-level numbers must use only
    # the random part.
    log()
    log("tail check on stage500:")
    minimum = s["tail_min_galaxies"]
    stage500["enriched"] = False
    stage500["enriched_for"] = ""
    enrichment = []

    for column, threshold in s["tails"].items():
        n = int((stage500[column] > threshold).sum())
        in_parent = int((parent[column] > threshold).sum())
        pool = parent[
            (parent[column] > threshold)
            & ~parent["dr8objid"].isin(stage500["dr8objid"])
            & ~parent["dr8objid"].isin(pilot["dr8objid"])
        ]
        if n >= minimum:
            log(f"  {column} > {threshold}: {n:4,d} in the random draw   ok")
            continue
        need, take = minimum - n, min(minimum - n, len(pool))
        log(f"  {column} > {threshold}: {n:4,d} in the random draw, below {minimum}. "
            f"{in_parent:,} exist in the parent sample, {len(pool):,} unused "
            f"-> drawing {take} as a flagged enriched add-on")
        if take:
            add = pool.iloc[rng.choice(len(pool), size=take, replace=False)].copy()
            add["enriched"] = True
            add["enriched_for"] = column
            enrichment.append(add)
        if take < need:
            log(f"      WARNING: only {take} available, {need - take} short")

    if enrichment:
        stage500 = pd.concat([stage500, *enrichment], ignore_index=True)
        n_enriched = int(stage500["enriched"].sum())
        log(f"  stage500 now {len(stage500)} galaxies: {len(stage500) - n_enriched} "
            f"random + {n_enriched} enriched (flagged). Population-level numbers "
            f"must use the random part only.")


    # --- write everything --------------------------------------------------
    processed = PROJECT_ROOT / "data" / "processed"
    samples = processed / "samples"
    samples.mkdir(parents=True, exist_ok=True)
    tables = PROJECT_ROOT / "results" / "tables"
    tables.mkdir(parents=True, exist_ok=True)

    parent.to_parquet(processed / "parent_sample.parquet", index=False)
    rejected.to_parquet(processed / "rejected.parquet", index=False)
    pd.DataFrame(funnel).to_csv(tables / "selection_funnel.csv", index=False)

    for name, table in [("pilot20", pilot), ("stage100", stage100), ("stage500", stage500)]:
        columns = [c for c in LIST_COLUMNS if c in table.columns]
        for extra in ("pilot_group", "enriched", "enriched_for"):
            if extra in table.columns:
                columns = [extra] + columns
        table[columns].to_csv(samples / f"{name}.csv", index=False)

    log(f"\nwrote parent_sample.parquet ({len(parent):,}), rejected.parquet "
        f"({len(rejected):,}), selection_funnel.csv, and 3 sample lists")
    return 0


if __name__ == "__main__":
    sys.exit(main())
