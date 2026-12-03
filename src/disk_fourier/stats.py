"""Statistics for the hypothesis tests (``docs/analysis_plan.md`` section 6).

Spearman correlations with bootstrap intervals that also perturb each
measurement within its uncertainty, permutation p-values, partial Spearman
(rank-transform, regress out the controls, correlate the residuals), ROC AUC,
Benjamini-Hochberg, binomial intervals, and nearest-neighbour matching.
"""

from __future__ import annotations

import numpy as np
from scipy import stats as st


def _rank(a):
    return st.rankdata(a, axis=-1)


def spearman(x, y) -> float:
    return float(st.spearmanr(x, y).statistic)


def _residual_ranks(v, controls):
    r = _rank(v)
    if controls is None or controls.shape[1] == 0:
        return r - r.mean()
    design = np.column_stack([np.ones(len(r)), np.apply_along_axis(_rank, 0, controls)])
    coef, *_ = np.linalg.lstsq(design, r, rcond=None)
    return r - design @ coef


def partial_spearman(x, y, controls=None) -> float:
    """Spearman of x and y after linearly removing the ranked controls from both."""
    rx = _residual_ranks(np.asarray(x, float), controls)
    ry = _residual_ranks(np.asarray(y, float), controls)
    return float(np.corrcoef(rx, ry)[0, 1])


def correlation_test(x, y, controls=None, *, x_err=None, n_boot=5000, n_perm=5000, ci=0.68, seed=0):
    """Point estimate, bootstrap CI (with measurement perturbation) and permutation p.

    The permutation shuffles x against (y, controls), which tests the null of
    no association once the controls are removed: for the partial case the
    shuffled x is residualised against the controls in each permutation.
    """
    rng = np.random.default_rng(seed)
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(x)
    point = partial_spearman(x, y, controls)
    boots = np.empty(n_boot)
    for b in range(n_boot):
        idx = rng.integers(0, n, n)
        xb = x[idx]
        if x_err is not None:
            xb = xb + rng.normal(0, 1, n) * np.nan_to_num(np.asarray(x_err, float)[idx])
        cb = None if controls is None else controls[idx]
        boots[b] = partial_spearman(xb, y[idx], cb)
    lo, hi = np.nanquantile(boots, [(1 - ci) / 2, (1 + ci) / 2])
    ry = _residual_ranks(y, controls)
    ry = ry / np.linalg.norm(ry)
    perm = np.empty(n_perm)
    for k in range(n_perm):
        rx = _residual_ranks(rng.permutation(x), controls)
        perm[k] = rx @ ry / np.linalg.norm(rx)
    p = float((1 + np.sum(np.abs(perm) >= abs(point))) / (1 + n_perm))
    return {"rho": point, "ci_lo": float(lo), "ci_hi": float(hi), "p_perm": p, "n": n}


def roc_auc(scores, labels) -> float:
    """Probability that a random positive outscores a random negative (ties count half)."""
    scores = np.asarray(scores, float)
    labels = np.asarray(labels, bool)
    pos, neg = scores[labels], scores[~labels]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    ranks = _rank(np.concatenate([pos, neg]))
    return float((ranks[: len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


def auc_test(scores, labels, *, score_err=None, n_boot=5000, n_perm=5000, ci=0.68, seed=0):
    rng = np.random.default_rng(seed)
    scores = np.asarray(scores, float)
    labels = np.asarray(labels, bool)
    point = roc_auc(scores, labels)
    n = len(scores)
    boots = np.empty(n_boot)
    for b in range(n_boot):
        idx = rng.integers(0, n, n)
        s = scores[idx]
        if score_err is not None:
            s = s + rng.normal(0, 1, n) * np.nan_to_num(np.asarray(score_err, float)[idx])
        boots[b] = roc_auc(s, labels[idx])
    lo, hi = np.nanquantile(boots, [(1 - ci) / 2, (1 + ci) / 2])
    perm = np.array([roc_auc(scores, rng.permutation(labels)) for _ in range(n_perm)])
    p = float((1 + np.sum(perm >= point)) / (1 + n_perm))          # one-sided: AUC > 0.5
    return {"auc": point, "ci_lo": float(lo), "ci_hi": float(hi), "p_perm": p,
            "n_pos": int(labels.sum()), "n_neg": int((~labels).sum())}


def benjamini_hochberg(pvalues) -> np.ndarray:
    """BH-adjusted p-values (q-values), in the input order."""
    p = np.asarray(pvalues, float)
    n = len(p)
    order = np.argsort(p)
    adjusted = p[order] * n / np.arange(1, n + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(adjusted, 0, 1)
    return out


def binomial_interval(k: int, n: int, ci: float = 0.68):
    """Clopper-Pearson interval for a proportion."""
    a = (1 - ci) / 2
    lo = st.beta.ppf(a, k, n - k + 1) if k > 0 else 0.0
    hi = st.beta.ppf(1 - a, k + 1, n - k) if k < n else 1.0
    return float(lo), float(hi)


def nearest_neighbour_match(treated: np.ndarray, pool: np.ndarray, caliper: float):
    """Match each treated row to its nearest pool row (with replacement) in standardised units.

    Returns the pool indices (-1 where no pool row lies within the caliper)
    and the distances.
    """
    scale = np.nanstd(np.vstack([treated, pool]), axis=0)
    t = treated / scale
    p = pool / scale
    d = np.sqrt(((t[:, None, :] - p[None, :, :]) ** 2).sum(-1))
    idx = np.argmin(d, axis=1)
    dist = d[np.arange(len(t)), idx]
    idx = np.where(dist <= caliper, idx, -1)
    return idx, dist
