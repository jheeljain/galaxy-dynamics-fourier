import numpy as np
import pytest

from disk_fourier import stats


def test_auc_known_values():
    assert stats.roc_auc([1, 2, 3, 4], [0, 0, 1, 1]) == 1.0
    assert stats.roc_auc([4, 3, 2, 1], [0, 0, 1, 1]) == 0.0
    assert stats.roc_auc([1, 1, 1, 1], [0, 1, 0, 1]) == 0.5


def test_partial_spearman_removes_confounder():
    rng = np.random.default_rng(0)
    z = rng.normal(size=2000)
    x = z + 0.3 * rng.normal(size=2000)
    y = z + 0.3 * rng.normal(size=2000)
    assert stats.spearman(x, y) > 0.8
    assert abs(stats.partial_spearman(x, y, z[:, None])) < 0.08


def test_correlation_test_detects_and_nulls():
    rng = np.random.default_rng(1)
    x = rng.normal(size=300)
    y = 0.5 * x + rng.normal(size=300)
    r = stats.correlation_test(x, y, n_boot=300, n_perm=300)
    assert r["p_perm"] < 0.01 and r["ci_lo"] < r["rho"] < r["ci_hi"]
    r0 = stats.correlation_test(x, rng.normal(size=300), n_boot=200, n_perm=500)
    assert r0["p_perm"] > 0.01


def test_benjamini_hochberg_matches_hand_calculation():
    q = stats.benjamini_hochberg([0.01, 0.04, 0.03, 0.2, 0.005])
    assert q == pytest.approx([0.025, 0.05, 0.05, 0.2, 0.025])


def test_binomial_interval_covers_proportion():
    lo, hi = stats.binomial_interval(50, 100)
    assert lo < 0.5 < hi and hi - lo < 0.12


def test_matching_respects_caliper():
    t = np.array([[0.0, 0.0], [10.0, 10.0]])
    pool = np.array([[0.1, 0.0], [5.0, 5.0], [-3.0, 0.0]])
    idx, _ = stats.nearest_neighbour_match(t, pool, caliper=0.25)
    assert idx[0] == 0 and idx[1] == -1
