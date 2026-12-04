"""Hypothesis tests H1-H5, systematics on the real sample, and the science figures.

Usage:
    .venv\\Scripts\\python.exe scripts/run_analysis.py stage500

Reads the per-galaxy summary written by ``scripts/run_galaxies.py``, applies
the measurement-quality cuts (each with a reason code), runs the tests fixed
in decision RD33, and writes

- ``results/tables/analysis_funnel.csv``     cut -> remaining
- ``results/tables/hypotheses.csv``          one row per test, primaries and secondaries
- ``results/tables/systematics_real.csv``    A1 against the observational controls
- ``results/tables/analysis_numbers.csv``    every other number quoted in the paper
- ``results/tables/galaxy_measurements.csv`` the per-galaxy table behind every figure
- ``results/figures/analysis/*.png``
"""

from __future__ import annotations

import sys
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd
from scipy import stats as st

from disk_fourier import stats
from disk_fourier.config import PROJECT_ROOT, load_config

warnings.filterwarnings("ignore")
cfg = load_config()
NB = cfg.get("stats.n_bootstrap")
NP = cfg.get("stats.n_permutations")
SEED = cfg.get("stats.random_seed")
CI = cfg.get("stats.ci_level")
TAB = PROJECT_ROOT / cfg.get("paths.results_tables")
FIG = PROJECT_ROOT / cfg.get("paths.results_figures") / "analysis"
FIG.mkdir(parents=True, exist_ok=True)
NUMBERS: list[dict] = []


def note(name, value, source="scripts/run_analysis.py", ci_lo=np.nan, ci_hi=np.nan):
    NUMBERS.append({"quantity": name, "value": value, "ci_lo": ci_lo, "ci_hi": ci_hi, "source": source})


def note_boot(name, values, func=np.nanmedian, seed=0):
    """Note a statistic with its bootstrap interval (galaxies resampled with replacement)."""
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    rng = np.random.default_rng(SEED + seed)
    b = np.array([func(v[rng.integers(0, len(v), len(v))]) for _ in range(NB)])
    note(name, float(func(v)), ci_lo=float(np.quantile(b, (1 - CI) / 2)),
         ci_hi=float(np.quantile(b, (1 + CI) / 2)))


def load(run: str) -> pd.DataFrame:
    proc = PROJECT_ROOT / cfg.get("paths.data_processed")
    summ = pd.read_parquet(proc / f"summary_{run}.parquet")
    sample = pd.read_csv(proc / "samples" / f"{run}.csv")
    master = pd.read_parquet(proc / "master_catalog.parquet",
                             columns=["dr8objid", "log_sigma_star", "n_votes_t06", "expRad_r", "M_r",
                                      "R50_kpc", "kpc_per_arcsec"])
    nn = pd.read_parquet(proc / f"nearest_neighbour_{run}.parquet")
    df = sample.merge(master, on="dr8objid", how="left").merge(summ, on="dr8objid", how="left",
                                                                 suffixes=("", "_meas"))
    df = df.merge(nn, on="dr8objid", how="left")
    pairs = proc / f"spec_pairs_{run}.parquet"     # scripts/query_spec_pairs.py
    if pairs.exists():
        df = df.merge(pd.read_parquet(pairs), on="dr8objid", how="left")
    return df


def apply_cuts(df):
    funnel = [("measured sample", len(df), "")]
    reason = pd.Series("", index=df.index)
    rules = [
        ("pipeline_failed", df.status != "ok"),
        ("too_few_valid_annuli", df.A1_R50R90.isna()),
        ("low_snr", df.snr_R50R90 < cfg.get("fourier.metrics.min_galaxy_snr")),
        ("too_inclined_measured", df.too_inclined.astype(bool)),
    ]
    keep = pd.Series(True, index=df.index)
    for code, bad in rules:
        bad = bad.fillna(True) & keep
        reason[bad] = code
        keep &= ~bad
        funnel.append((code, int(keep.sum()), int(bad.sum())))
    df["analysis_reason"] = reason
    df["in_analysis"] = keep
    pd.DataFrame(funnel, columns=["stage", "n_remaining", "n_removed"]).to_csv(TAB / "analysis_funnel.csv",
                                                                             index=False)
    return df


def controls(d, extra=()):
    cols = ["redshift", "resolution_S", "q_fit", "snr_R50R90", *extra]
    return d[cols].to_numpy(float)


def main(run: str) -> None:
    df = apply_cuts(load(run))
    a = df[df.in_analysis].copy()
    rnd = a[~a.enriched.astype(bool)].copy()
    note("n_measured", len(df))
    note("n_failed", int((df.status != "ok").sum()))
    note("n_analysis_all", len(a))
    note("n_analysis_random", len(rnd))
    note("n_analysis_enriched", int(a.enriched.astype(bool).sum()))
    rows = []

    # ---------------- H1 -----------------------------------------------------
    det = rnd.A1_R50R90 > rnd.A1_null_q
    k, n = int(det.sum()), len(rnd)
    p_h1 = float(st.binomtest(k, n, 0.05, alternative="greater").pvalue)
    lo, hi = stats.binomial_interval(k, n, CI)
    rows.append({"hypothesis": "H1", "primary": True, "test": "fraction above own null (95%) vs 5%",
                 "statistic": k / n, "ci_lo": lo, "ci_hi": hi, "p": p_h1, "n": n})
    for name, col in (("A1_R50R90", "A1_R50R90"), ("A1_null_median", "A1_null_median"),
                      ("A1_null_q95", "A1_null_q"), ("A1_15_25h", "A1_15_25h")):
        note(f"median_{name}", float(np.nanmedian(rnd[col])))
        note(f"iqr_{name}", float(np.nanquantile(rnd[col], .75) - np.nanquantile(rnd[col], .25)))
    excess = rnd.A1_R50R90 / rnd.A1_null_median
    note("median_A1_over_null_median", float(np.nanmedian(excess)))
    # headline numbers with bootstrap intervals
    note_boot("boot_frac_detected", det.astype(float), np.mean, seed=11)
    note_boot("boot_median_A1_R50R90", rnd.A1_R50R90, seed=12)
    note_boot("boot_median_A1_null_median", rnd.A1_null_median, seed=13)
    note_boot("boot_median_A1_over_null", excess, seed=14)
    note_boot("boot_median_A1_15_25h", rnd.A1_15_25h, seed=15)
    for thr in (0.1, 0.2):
        note(f"frac_A1_gt_{thr}", float((rnd.A1_R50R90 > thr).mean()))
    for lo_s, hi_s in ((4, 7), (7, 10), (10, 40)):
        sel = (rnd.resolution_S >= lo_s) & (rnd.resolution_S < hi_s)
        note(f"median_A1_S_{lo_s}_{hi_s}", float(np.nanmedian(rnd.A1_R50R90[sel])))
        note(f"n_S_{lo_s}_{hi_s}", int(sel.sum()))

    # ---------------- H2 -----------------------------------------------------
    d = (rnd.A1_grad - rnd.A1_grad_null_median).dropna()
    w = st.wilcoxon(d)
    boots = [np.median(np.random.default_rng(SEED + i).choice(d, len(d))) for i in range(2000)]
    rows.append({"hypothesis": "H2", "primary": True,
                 "test": "Wilcoxon: dA1/dlnR (minus null) over R50-R90 vs 0",
                 "statistic": float(np.median(d)), "ci_lo": float(np.quantile(boots, (1 - CI) / 2)),
                 "ci_hi": float(np.quantile(boots, (1 + CI) / 2)), "p": float(w.pvalue), "n": len(d)})
    note("frac_positive_gradient", float((d > 0).mean()))
    note_boot("boot_frac_positive_gradient", (d > 0).astype(float), np.mean, seed=16)
    note("median_null_gradient", float(np.nanmedian(rnd.A1_grad_null_median)))

    # ---------------- H3 -----------------------------------------------------
    gate = a.n_votes_t06 >= cfg.get("sample.gz2_min_votes")
    for label, sub, primary in (("random", rnd[rnd.n_votes_t06 >= cfg.get("sample.gz2_min_votes")], True),
                                ("random+enriched", a[gate], False)):
        res = stats.correlation_test(sub.A1_R50R90, sub.p_merger_marg, controls(sub, ["nn_sep_r90"]),
                                     x_err=sub.A1_R50R90_err, n_boot=NB, n_perm=NP, ci=CI, seed=SEED)
        rows.append({"hypothesis": "H3", "primary": primary,
                     "test": f"partial Spearman A1 vs p_merger_marg | z,S,q,SNR,sep ({label})",
                     "statistic": res["rho"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                     "n": res["n"]})
        if primary:
            p_h3 = res["p_perm"]
            h3sub = sub
    for label, ctrl, y in (("no controls", None, "p_merger_marg"),
                           ("z,S,q,SNR only", [], "p_merger_marg"),
                           ("+ masked companions", ["nn_sep_r90", "n_companions_masked"], "p_merger_marg"),
                           ("z,S,q,SNR,sep", ["nn_sep_r90"], "p_disturbed_marg")):
        c = None if ctrl is None else controls(h3sub, ctrl)
        res = stats.correlation_test(h3sub.A1_R50R90, h3sub[y], c, x_err=h3sub.A1_R50R90_err,
                                     n_boot=NB // 5, n_perm=NP // 5, ci=CI, seed=SEED + 1)
        rows.append({"hypothesis": "H3", "primary": False, "test": f"Spearman A1 vs {y} ({label})",
                     "statistic": res["rho"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                     "n": res["n"]})
    # separation itself vs both axes (the contamination channel)
    for y in ("A1_R50R90", "p_merger_marg"):
        res = stats.correlation_test(h3sub.nn_sep_r90, h3sub[y], None, n_boot=NB // 5, n_perm=NP // 5,
                                     ci=CI, seed=SEED + 2)
        rows.append({"hypothesis": "H3", "primary": False, "test": f"Spearman nn_sep_r90 vs {y}",
                     "statistic": res["rho"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                     "n": res["n"]})
    # mass-matched controls for the merger tail
    tail = a[gate & (a.p_merger_marg > cfg.get("sample.tails.p_merger_marg"))]
    pool = a[gate & (a.p_merger_marg < 0.1)]
    mv = ["lgm_tot_p50", "redshift", "q_fit"]
    ok_t = tail[mv].notna().all(axis=1)
    ok_p = pool[mv].notna().all(axis=1)
    tail, pool = tail[ok_t], pool[ok_p]
    idx, _ = stats.nearest_neighbour_match(tail[mv].to_numpy(float), pool[mv].to_numpy(float),
                                           cfg.get("stats.matching.caliper"))
    m = idx >= 0
    diff = tail.A1_R50R90.to_numpy()[m] - pool.A1_R50R90.to_numpy()[idx[m]]
    rng = np.random.default_rng(SEED + 3)
    bd = [np.median(rng.choice(diff, len(diff))) for _ in range(2000)]
    rows.append({"hypothesis": "H3", "primary": False,
                 "test": "matched (log M*, z, q): median A1(p_merger>0.3) - A1(control)",
                 "statistic": float(np.median(diff)), "ci_lo": float(np.quantile(bd, (1 - CI) / 2)),
                 "ci_hi": float(np.quantile(bd, (1 + CI) / 2)),
                 "p": float(st.wilcoxon(diff).pvalue) if len(diff) > 5 else np.nan, "n": int(m.sum())})
    note("n_merger_tail", len(tail))
    note("n_merger_tail_matched", int(m.sum()))

    # Independent interaction tracer: spectroscopic close pairs (scripts/query_spec_pairs.py).
    # The merger vote is read off the same images as A1, so H3 is partly circular; a pair
    # found from redshifts is not. Fibre collisions make pairs incomplete below 55 arcsec.
    if "has_spec_pair" in rnd.columns:
        pr = rnd.dropna(subset=["has_spec_pair"])
        inp = pr.has_spec_pair.astype(bool)
        note("n_spec_pair", int(inp.sum()))
        note("n_spec_pair_rp30", int((pr.pair_rp_kpc <= 30).sum()))
        rng = np.random.default_rng(SEED + 20)
        x1, x0 = pr.A1_R50R90[inp].to_numpy(), pr.A1_R50R90[~inp].to_numpy()
        bd = [np.median(rng.choice(x1, len(x1))) - np.median(rng.choice(x0, len(x0))) for _ in range(NB)]
        rows.append({"hypothesis": "H3", "primary": False,
                     "test": "independent: median A1(spectroscopic pair, rp<=80 kpc) - A1(no pair)",
                     "statistic": float(np.median(x1) - np.median(x0)),
                     "ci_lo": float(np.quantile(bd, (1 - CI) / 2)), "ci_hi": float(np.quantile(bd, (1 + CI) / 2)),
                     "p": float(st.mannwhitneyu(x1, x0, alternative="greater").pvalue), "n": len(pr)})
        # the same comparison with the observational controls removed (a 4-variable caliper
        # match keeps too few of the 39 pairs, so the controls are partialled out as elsewhere)
        res = stats.correlation_test(pr.A1_R50R90, inp.astype(float), controls(pr), x_err=pr.A1_R50R90_err,
                                     n_boot=NB // 5, n_perm=NP // 5, ci=CI, seed=SEED + 24)
        rows.append({"hypothesis": "H3", "primary": False,
                     "test": "independent: partial Spearman A1 vs has_spec_pair | z,S,q,SNR",
                     "statistic": res["rho"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                     "n": res["n"]})
        close = pr.pair_rp_kpc <= 30
        if close.sum() >= 5:
            x1c = pr.A1_R50R90[close].to_numpy()
            bd = [np.median(rng.choice(x1c, len(x1c))) - np.median(rng.choice(x0, len(x0))) for _ in range(NB)]
            rows.append({"hypothesis": "H3", "primary": False,
                         "test": "independent: median A1(pair, rp<=30 kpc) - A1(no pair)",
                         "statistic": float(np.median(x1c) - np.median(x0)),
                         "ci_lo": float(np.quantile(bd, (1 - CI) / 2)),
                         "ci_hi": float(np.quantile(bd, (1 + CI) / 2)),
                         "p": float(st.mannwhitneyu(x1c, x0, alternative="greater").pvalue),
                         "n": int(close.sum())})
        # do the volunteers' merger votes track the spectroscopic pairs?
        res = stats.auc_test(pr.p_merger_marg, inp, n_boot=NB // 5, n_perm=NP // 5, ci=CI, seed=SEED + 21)
        rows.append({"hypothesis": "H3", "primary": False,
                     "test": "AUC of p_merger_marg for spectroscopic pair vs no pair",
                     "statistic": res["auc"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                     "n": res["n_pos"] + res["n_neg"]})
        note_boot("boot_median_A1_spec_pair", x1, seed=22)
        note_boot("boot_median_A1_no_pair", x0, seed=23)

    # ---------------- H4 -----------------------------------------------------
    bar_hi = cfg.get("sample.tails.p_bar")
    lab = rnd[(rnd.p_bar >= bar_hi) | (rnd.p_bar <= 0.2)].dropna(subset=["A2_max"])
    res = stats.auc_test(lab.A2_max, lab.p_bar >= bar_hi, score_err=lab.A2_max_err, n_boot=NB, n_perm=NP,
                         ci=CI, seed=SEED)
    p_h4 = res["p_perm"]
    rows.append({"hypothesis": "H4", "primary": True, "test": "ROC AUC of A2_max: p_bar>=0.5 vs p_bar<=0.2",
                 "statistic": res["auc"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": p_h4,
                 "n": res["n_pos"] + res["n_neg"]})
    note("n_gz2_barred", res["n_pos"])
    note("n_gz2_unbarred", res["n_neg"])
    res = stats.auc_test(lab.A2_max_flat, lab.p_bar >= bar_hi, n_boot=NB // 5, n_perm=NP // 5, ci=CI, seed=SEED)
    rows.append({"hypothesis": "H4", "primary": False, "test": "ROC AUC, NOT deprojected A2_max (systematic check)",
                 "statistic": res["auc"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                 "n": res["n_pos"] + res["n_neg"]})
    res = stats.correlation_test(rnd.A2_max, rnd.p_bar, controls(rnd), x_err=rnd.A2_max_err,
                                 n_boot=NB // 5, n_perm=NP // 5, ci=CI, seed=SEED)
    rows.append({"hypothesis": "H4", "primary": False, "test": "partial Spearman A2_max vs p_bar | z,S,q,SNR",
                 "statistic": res["rho"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                 "n": res["n"]})
    sp = rnd[rnd.p_spiral >= cfg.get("sample.p_spiral_flag_min")].dropna(subset=["A2_R50R90"])
    res = stats.correlation_test(sp.A2_R50R90, sp.p_arms_2, controls(sp), n_boot=NB // 5, n_perm=NP // 5,
                                 ci=CI, seed=SEED)
    rows.append({"hypothesis": "H4", "primary": False,
                 "test": "partial Spearman A2(R50-R90) vs p_arms_2 | z,S,q,SNR (p_spiral>=0.619)",
                 "statistic": res["rho"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                 "n": res["n"]})
    gz_bar = lab.p_bar >= bar_hi
    note("bar_flag_rate_gz2_barred", float(lab.is_bar[gz_bar].astype(bool).mean()))
    note("bar_flag_rate_gz2_unbarred", float(lab.is_bar[~gz_bar].astype(bool).mean()))
    note("median_A2max_gz2_barred", float(lab.A2_max[gz_bar].median()))
    note("median_A2max_gz2_unbarred", float(lab.A2_max[~gz_bar].median()))
    note_boot("boot_median_A2max_gz2_barred", lab.A2_max[gz_bar], seed=17)
    note_boot("boot_median_A2max_gz2_unbarred", lab.A2_max[~gz_bar], seed=18)

    # ---------------- H5 -----------------------------------------------------
    h5 = rnd.dropna(subset=["log_sigma_star", "lgm_tot_p50"])
    for var, primary in (("log_sigma_star", True), ("lgm_tot_p50", False), ("concentration", False)):
        res = stats.correlation_test(h5.A1_R50R90, h5[var], controls(h5), x_err=h5.A1_R50R90_err,
                                     n_boot=NB if primary else NB // 5, n_perm=NP if primary else NP // 5,
                                     ci=CI, seed=SEED)
        rows.append({"hypothesis": "H5", "primary": primary, "test": f"partial Spearman A1 vs {var} | z,S,q,SNR",
                     "statistic": res["rho"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                     "n": res["n"]})
        if primary:
            p_h5 = res["p_perm"]
        res = stats.correlation_test(h5.A1_R50R90, h5[var], None, x_err=h5.A1_R50R90_err,
                                     n_boot=NB // 5, n_perm=NP // 5, ci=CI, seed=SEED)
        rows.append({"hypothesis": "H5", "primary": False, "test": f"Spearman A1 vs {var} (no controls)",
                     "statistic": res["rho"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                     "n": res["n"]})

    # H5 against the S/N confound: S/N rises with surface density, so state that
    # correlation and repeat the primary in each half of the S/N distribution.
    res = stats.correlation_test(h5.snr_R50R90, h5.log_sigma_star, None, n_boot=NB // 5, n_perm=NP // 5,
                                 ci=CI, seed=SEED + 30)
    rows.append({"hypothesis": "H5", "primary": False, "test": "Spearman S/N vs log_sigma_star (the confound)",
                 "statistic": res["rho"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                 "n": res["n"]})
    snr_med = h5.snr_R50R90.median()
    note("h5_snr_split", float(snr_med))
    for half, sub in (("high-S/N half", h5[h5.snr_R50R90 >= snr_med]), ("low-S/N half", h5[h5.snr_R50R90 < snr_med])):
        res = stats.correlation_test(sub.A1_R50R90, sub.log_sigma_star, controls(sub), x_err=sub.A1_R50R90_err,
                                     n_boot=NB // 5, n_perm=NP // 5, ci=CI, seed=SEED + 31)
        rows.append({"hypothesis": "H5", "primary": False,
                     "test": f"partial Spearman A1 vs log_sigma_star | z,S,q,SNR ({half})",
                     "statistic": res["rho"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                     "n": res["n"]})
    # null-subtracted amplitude, which removes the noise floor that falls with S/N
    h5n = h5.assign(A1_excess=h5.A1_R50R90 - h5.A1_null_median)
    res = stats.correlation_test(h5n.A1_excess, h5n.log_sigma_star, controls(h5n), n_boot=NB // 5,
                                 n_perm=NP // 5, ci=CI, seed=SEED + 32)
    rows.append({"hypothesis": "H5", "primary": False,
                 "test": "partial Spearman (A1 - null median) vs log_sigma_star | z,S,q,SNR",
                 "statistic": res["rho"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                 "n": res["n"]})

    # ---------------- exploratory -----------------------------------------
    res = stats.correlation_test(rnd.A1_R50R90, rnd.A2_max, controls(rnd), n_boot=NB // 5, n_perm=NP // 5,
                                 ci=CI, seed=SEED)
    rows.append({"hypothesis": "exploratory", "primary": False, "test": "partial Spearman A1 vs A2_max | z,S,q,SNR",
                 "statistic": res["rho"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                 "n": res["n"]})
    res = stats.correlation_test(rnd.phi1_coherence, rnd.p_merger_marg, controls(rnd), n_boot=NB // 5,
                                 n_perm=NP // 5, ci=CI, seed=SEED)
    rows.append({"hypothesis": "exploratory", "primary": False,
                 "test": "partial Spearman phi1 coherence vs p_merger_marg | z,S,q,SNR",
                 "statistic": res["rho"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                 "n": res["n"]})

    # ---------------- robustness: geometry and masking choices ------------
    # The primaries re-run with (i) the SDSS exponential-fit geometry instead of the fitted one
    # and (ii) every on-disk mask patch removed (scripts/geometry_systematic.py, scripts/audit_masks.py).
    geo_path = TAB / f"geometry_systematic_{run}.csv"
    msk_path = TAB / f"mask_audit_{run}_galaxies.csv"
    if geo_path.exists() and msk_path.exists():
        geo = pd.read_csv(geo_path)[["dr8objid", "A1_R50R90_sdss", "A2_max_sdss"]]
        msk = pd.read_csv(msk_path)[["dr8objid", "A1_unmasked", "A2max_unmasked"]]
        rb = rnd.merge(geo, on="dr8objid", how="left").merge(msk, on="dr8objid", how="left")
        for a1col, tag in (("A1_R50R90_sdss", "SDSS geometry"), ("A1_unmasked", "on-disk masks removed")):
            s3 = rb[(rb.n_votes_t06 >= cfg.get("sample.gz2_min_votes"))].dropna(subset=[a1col])
            res = stats.correlation_test(s3[a1col], s3.p_merger_marg, controls(s3, ["nn_sep_r90"]),
                                         n_boot=NB // 5, n_perm=NP // 5, ci=CI, seed=SEED + 7)
            rows.append({"hypothesis": "H3", "primary": False, "test": f"robustness ({tag}): H3 primary",
                         "statistic": res["rho"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"],
                         "p": res["p_perm"], "n": res["n"]})
            s5 = rb.dropna(subset=[a1col, "log_sigma_star"])
            res = stats.correlation_test(s5[a1col], s5.log_sigma_star, controls(s5), n_boot=NB // 5,
                                         n_perm=NP // 5, ci=CI, seed=SEED + 8)
            rows.append({"hypothesis": "H5", "primary": False, "test": f"robustness ({tag}): H5 primary",
                         "statistic": res["rho"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"],
                         "p": res["p_perm"], "n": res["n"]})
        lb = lab.merge(geo, on="dr8objid", how="left").dropna(subset=["A2_max_sdss"])
        res = stats.auc_test(lb.A2_max_sdss, lb.p_bar >= bar_hi, n_boot=NB // 5, n_perm=NP // 5, ci=CI, seed=SEED)
        rows.append({"hypothesis": "H4", "primary": False, "test": "robustness (SDSS geometry): H4 primary",
                     "statistic": res["auc"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                     "n": res["n_pos"] + res["n_neg"]})
        lm = lab.merge(msk, on="dr8objid", how="left").dropna(subset=["A2max_unmasked"])
        res = stats.auc_test(lm.A2max_unmasked, lm.p_bar >= bar_hi, n_boot=NB // 5, n_perm=NP // 5, ci=CI, seed=SEED)
        rows.append({"hypothesis": "H4", "primary": False, "test": "robustness (on-disk masks removed): H4 primary",
                     "statistic": res["auc"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"], "p": res["p_perm"],
                     "n": res["n_pos"] + res["n_neg"]})
        # is the H4 separation an inclination artefact? barred vs unbarred axis ratios
        note("median_q_gz2_barred", float(lab.q_fit[lab.p_bar >= bar_hi].median()))
        note("median_q_gz2_unbarred", float(lab.q_fit[lab.p_bar <= 0.2].median()))
        note("median_dA1_sdss_minus_fit", float(np.nanmedian(rb.A1_R50R90_sdss - rb.A1_R50R90)))
        note("median_dA1_unmasked_minus_masked", float(np.nanmedian(rb.A1_unmasked - rb.A1_R50R90)))

    hyp = pd.DataFrame(rows)
    prim = hyp.primary.astype(bool)
    hyp.loc[prim, "q_BH"] = stats.benjamini_hochberg(hyp.loc[prim, "p"].to_numpy())
    hyp["significant_BH"] = hyp.q_BH < cfg.get("stats.alpha")
    hyp.to_csv(TAB / "hypotheses.csv", index=False)

    # ---------------- systematics on the real sample ----------------------
    rnd["bg_gradient_over_r90"] = (np.hypot(rnd.bg_slope_x, rnd.bg_slope_y) * rnd.r90_px)
    srows = []
    for var in ("resolution_S", "q_fit", "snr_R50R90", "redshift", "centre_sigma_px", "masked_frac_R90",
                "n_stars_masked", "n_companions_masked", "bg_gradient_over_r90", "off_frame_frac", "psf_px",
                "chi2_median", "nn_sep_r90"):
        sub = rnd.dropna(subset=[var])
        r = st.spearmanr(sub.A1_R50R90, sub[var])
        r2 = st.spearmanr(sub.A2_max, sub[var], nan_policy="omit")
        srows.append({"variable": var, "rho_A1": r.statistic, "p_A1": r.pvalue, "rho_A2max": r2.statistic,
                      "p_A2max": r2.pvalue, "median": float(sub[var].median())})
    pd.DataFrame(srows).to_csv(TAB / "systematics_real.csv", index=False)
    note("n_geometry_fallback_sdss", int((a.geometry_source == "sdss").sum()))
    note("n_geometry_disagrees", int(a.geometry_disagrees.astype(bool).sum()))
    note("median_centre_sigma_px", float(a.centre_sigma_px.median()))
    note("median_centre_offset_arcsec", float(a.centre_offset_arcsec.median()))
    note("median_masked_frac_R90", float(a.masked_frac_R90.median()))
    note("n_with_companion_masked", int((a.n_companions_masked > 0).sum()))
    note("median_snr", float(a.snr_R50R90.median()))
    note("median_chi2", float(a.chi2_median.median()))
    note("median_q_fit_minus_q_sdss", float((a.q_fit - a.q_sdss).median()))

    keep_cols = ["dr8objid", "enriched", "in_analysis", "analysis_reason", "redshift", "resolution_S", "q_fit",
                 "q_sdss", "snr_R50R90", "A1_R50R90", "A1_R50R90_err", "A1_R50R90_ivw", "A1_15_25h", "A1_grad",
                 "A1_null_median", "A1_null_q", "A1_null_p", "phi1_coherence", "A2_R50R90", "A2_max", "A2_max_err",
                 "R_A2_max", "is_bar", "bar_length", "A2_max_flat", "p_bar", "p_spiral", "p_arms_2",
                 "p_merger_marg", "p_disturbed_marg", "lgm_tot_p50", "concentration", "log_sigma_star",
                 "nn_sep_r90", "n_companions_masked", "r50_px", "r90_px", "h_px"]
    df[keep_cols].to_csv(TAB / "galaxy_measurements.csv", index=False)
    pd.DataFrame(NUMBERS).to_csv(TAB / "analysis_numbers.csv", index=False)
    figures(df, a, rnd, run)
    pd.set_option("display.width", 220)
    print(hyp[["hypothesis", "primary", "test", "statistic", "ci_lo", "ci_hi", "p", "q_BH", "n"]].round(4).to_string())
    print(pd.DataFrame(NUMBERS).to_string())


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------


def stacked_profiles(ids, run, col, grid):
    prof_dir = PROJECT_ROOT / cfg.get("paths.data_processed") / "profiles" / run
    rows = []
    for gid, r50 in ids:
        path = prof_dir / f"{gid}.parquet"
        if not path.exists():
            continue
        p = pd.read_parquet(path)
        p = p[p.valid_final]
        if len(p) < 3:
            rows.append(np.full(len(grid), np.nan))
            continue
        x = p.radius.to_numpy() / r50
        y = p[col].to_numpy()
        v = np.interp(grid, x, y, left=np.nan, right=np.nan)
        rows.append(v)
    return np.array(rows)


def figures(df, a, rnd, run):
    plt.rcParams.update({"font.size": 10})
    # Fig: A1 distribution against the null
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    bins = np.linspace(0, 0.5, 41)
    ax[0].hist(rnd.A1_R50R90.clip(upper=0.5), bins, color="0.3", label=r"measured $\langle A_1/A_0\rangle$")
    ax[0].hist(rnd.A1_null_q.clip(upper=0.5), bins, histtype="step", color="C1", lw=1.5,
               label="own null, 95th percentile")
    ax[0].set_xlabel(r"$\langle A_1/A_0\rangle_{R_{50}-R_{90}}$"); ax[0].set_ylabel("galaxies"); ax[0].legend(fontsize=8)
    ax[1].scatter(rnd.A1_null_q, rnd.A1_R50R90, s=6, c=rnd.snr_R50R90, cmap="viridis", norm=matplotlib.colors.LogNorm())
    lim = [0.005, 1.0]
    ax[1].plot(lim, lim, "k--", lw=0.8); ax[1].set_xscale("log"); ax[1].set_yscale("log")
    ax[1].set_xlim(lim); ax[1].set_ylim(lim)
    ax[1].set_xlabel("own null, 95th percentile"); ax[1].set_ylabel(r"measured $\langle A_1/A_0\rangle$")
    cb = fig.colorbar(ax[1].collections[0], ax=ax[1]); cb.set_label("S/N")
    fig.tight_layout(); fig.savefig(FIG / "h1_a1_vs_null.png", dpi=150); plt.close(fig)

    # Fig: stacked radial profiles (H2)
    grid = np.geomspace(0.3, 3.0, 40)
    ids = list(zip(rnd.dr8objid, rnd.r50_px))
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for k, col in enumerate(("A1_norm", "A2_norm")):
        stack = stacked_profiles(ids, run, col, grid)
        med = np.nanmedian(stack, axis=0)
        rng = np.random.default_rng(SEED)
        bs = np.array([np.nanmedian(stack[rng.integers(0, len(stack), len(stack))], axis=0) for _ in range(300)])
        q1, q3 = np.nanquantile(stack, [0.25, 0.75], axis=0)
        ax[k].fill_between(grid, q1, q3, color="0.85", label="interquartile range")
        ax[k].fill_between(grid, *np.nanquantile(bs, [0.16, 0.84], axis=0), color="C0", alpha=0.5,
                           label="median, 68% bootstrap")
        ax[k].plot(grid, med, "C0-")
        ax[k].axvspan(1, np.median(rnd.r90_px / rnd.r50_px), color="C2", alpha=0.08)
        ax[k].set_xscale("log"); ax[k].set_xlabel(r"$R/R_{50}$")
        ax[k].set_xticks([0.3, 0.5, 1, 2, 3]); ax[k].set_xticklabels(["0.3", "0.5", "1", "2", "3"])
        ax[k].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax[k].set_ylabel(r"$A_1/A_0$" if k == 0 else r"$A_2/A_0$")
        nvalid = np.sum(np.isfinite(stack), axis=0)
        np.savetxt(TAB / f"stacked_profile_{col}.csv",
                   np.column_stack([grid, med, q1, q3, nvalid]), delimiter=",",
                   header="R_over_R50,median,q25,q75,n_galaxies", comments="")
    ax[0].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "h2_stacked_profiles.png", dpi=150); plt.close(fig)

    # Fig: H3 and H5 scatter
    fig, ax = plt.subplots(1, 3, figsize=(13, 4))
    enr = a[a.enriched.astype(bool)]
    ax[0].scatter(rnd.p_merger_marg, rnd.A1_R50R90, s=6, color="0.3", label=f"random (N={len(rnd)})")
    ax[0].scatter(enr.p_merger_marg, enr.A1_R50R90, s=14, color="C3", marker="^", label="merger-enriched")
    ax[0].set_xlabel("GZ2 merger vote fraction (marginal)"); ax[0].set_ylabel(r"$\langle A_1/A_0\rangle$")
    ax[0].set_yscale("log"); ax[0].legend(fontsize=8)
    sc = ax[1].scatter(rnd.nn_sep_r90, rnd.A1_R50R90, s=6, c=rnd.p_merger_marg, cmap="magma_r", vmin=0, vmax=0.4)
    ax[1].set_xlabel(r"nearest neighbour separation / $R_{90}$"); ax[1].set_yscale("log")
    fig.colorbar(sc, ax=ax[1]).set_label("merger vote")
    ax[2].scatter(rnd.log_sigma_star, rnd.A1_R50R90, s=6, color="0.3")
    xs = rnd.log_sigma_star.dropna()
    edges = np.quantile(xs, np.linspace(0, 1, 7))
    mid = 0.5 * (edges[1:] + edges[:-1])
    meds = [np.nanmedian(rnd.A1_R50R90[(rnd.log_sigma_star >= lo) & (rnd.log_sigma_star < hi)])
            for lo, hi in zip(edges[:-1], edges[1:])]
    ax[2].plot(mid, meds, "C1o-", label="binned median")
    ax[2].set_xlabel(r"$\log\,\Sigma_*$ [M$_\odot$ kpc$^{-2}$]"); ax[2].set_yscale("log"); ax[2].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "h3_h5_scatter.png", dpi=150); plt.close(fig)

    # Fig: H4
    bar_hi = cfg.get("sample.tails.p_bar")
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    bins = np.linspace(0, 1, 26)
    barred = rnd[rnd.p_bar >= bar_hi]
    unbarred = rnd[rnd.p_bar <= 0.2]
    ax[0].hist(unbarred.A2_max.clip(upper=1), bins, alpha=0.6, density=True, label=f"GZ2 unbarred (N={len(unbarred)})")
    ax[0].hist(barred.A2_max.clip(upper=1), bins, alpha=0.6, density=True, label=f"GZ2 barred (N={len(barred)})")
    ax[0].set_xlabel(r"$A_2/A_0$ maximum inside $R_{90}$ (deprojected)"); ax[0].legend(fontsize=8)
    ax[1].scatter(rnd.p_bar, rnd.A2_max, s=6, color="0.3")
    ax[1].set_xlabel(r"GZ2 $p_{\rm bar}$"); ax[1].set_ylabel(r"$A_2/A_0$ max")
    fig.tight_layout(); fig.savefig(FIG / "h4_bars.png", dpi=150); plt.close(fig)

    # Fig: systematics on the real sample
    fig, ax = plt.subplots(1, 3, figsize=(13, 4))
    for axis, var, lab in ((ax[0], "resolution_S", r"$S = 2R_{50}/{\rm FWHM}$"), (ax[1], "q_fit", "axis ratio q"),
                           (ax[2], "snr_R50R90", "S/N over R50-R90")):
        axis.scatter(rnd[var], rnd.A1_R50R90, s=5, color="0.4")
        e = np.quantile(rnd[var].dropna(), np.linspace(0, 1, 7))
        m = [0.5 * (lo + hi) for lo, hi in zip(e[:-1], e[1:])]
        v = [np.nanmedian(rnd.A1_R50R90[(rnd[var] >= lo) & (rnd[var] <= hi)]) for lo, hi in zip(e[:-1], e[1:])]
        nm = [np.nanmedian(rnd.A1_null_median[(rnd[var] >= lo) & (rnd[var] <= hi)]) for lo, hi in zip(e[:-1], e[1:])]
        axis.plot(m, v, "C0o-", label="binned median")
        axis.plot(m, nm, "C1s--", label="null median")
        axis.set_yscale("log"); axis.set_xlabel(lab)
        if var in ("resolution_S", "snr_R50R90"):
            axis.set_xscale("log")
        if var == "resolution_S":
            axis.set_xticks([5, 10, 20, 40]); axis.set_xticklabels(["5", "10", "20", "40"])
            axis.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax[0].set_ylabel(r"$\langle A_1/A_0\rangle$"); ax[0].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "systematics_real.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "stage500")
