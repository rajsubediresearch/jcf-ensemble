"""Checks of the JCF layer. Run: python -m pytest -q"""
import numpy as np
import pytest
import quantdiffforecast as q

import jcf
from jcf.datasets import KEYS, dataset
from jcf.paths import DATA
from jcf.score import score, score_prep
from jcf.stats import dm_test, turning_points
from jcf.weights import jcf_weights, one_hot


# ---- dataset designs: window counts as documented ------------------------------------
@pytest.mark.parametrize("key,n", [("ebola", 6), ("covid", 92), ("covid42", 92), ("flu", 233),
                                   ("ili_nat", 190), ("ili_r2", 190), ("ili_r6", 190), ("ili_r10", 190),
                                   ("ebola_sl", 41), ("mpox_us", 35), ("measles_jal", 32)])
def test_window_counts(key, n):
    D = dataset(key)
    assert len(D["tstarts"]) == n
    y = np.loadtxt(DATA / D["file"], ndmin=2)
    assert D["tstarts"][-1] + D["W"] + D["H"] - 1 <= y.shape[0]       # every window has a full horizon
    for mk in D["models"]:
        b = D["bounds"][mk]
        assert np.all(np.array(b["LB"]) <= np.array(b["initial"]))
        assert np.all(np.array(b["initial"]) <= np.array(b["UB"]))


def test_covid_origins_match_paper_windows():
    import pandas as pd
    w = pd.read_csv(DATA / "covid-deaths-usa_windows.csv")
    assert len(w) == 92
    # covid and covid42 share forecast origins (tstart + W - 1)
    a, b = dataset("covid"), dataset("covid42")
    assert [t + a["W"] for t in a["tstarts"]] == [t + b["W"] for t in b["tstarts"]]


def test_ili_windows_do_not_cross_seasons():
    D = dataset("ili_nat")
    breaks = [w for w in range(2, len(D["tstarts"]) + 1) if not jcf.datasets.has_previous(D, w)]
    assert len(breaks) == 8                                             # 9 seasons -> 8 season starts after the first


# ---- scoring --------------------------------------------------------------------------
def _draws(seed=0, T=16, N=3000):
    rng = np.random.default_rng(seed)
    mu = np.linspace(50, 200, T)[:, None]
    return rng.gamma(20, mu / 20, size=(T, N)), rng.poisson(np.linspace(50, 200, T)).astype(float)


def test_score_components_add_up():
    X, y = _draws()
    R = score(score_prep(X), np.ones(X.shape[1]) / X.shape[1], y, 12, 4)
    assert np.allclose(R["DispF"] + R["UnderF"] + R["OverF"], R["WISF"])
    assert R["WISC"] > 0 and np.all(np.diff(R["levels"]) > 0)


def test_score_close_to_toolbox_wis():
    # quantdiffforecast interpolates quantiles (hazen); JCF uses the exact generalized
    # inverse. With 3,000 continuous draws the two WIS agree closely.
    X, y = _draws()
    R = score(score_prep(X), np.ones(X.shape[1]) / X.shape[1], y, 12, 4)
    dl = np.column_stack([np.arange(16), y])
    ref = q.forecast_scores(X, dl, 12, 4)["cumulative"]["WIS"].to_numpy()
    assert np.allclose(R["WISF"], ref, rtol=0.01)


def test_linear_pool_one_hot_equals_member():
    X1, y = _draws(1)
    X2, _ = _draws(2)
    P = score_prep(np.hstack([X1, X2]))
    N = X1.shape[1]
    pooled = score(P, np.r_[np.ones(N) / N, np.zeros(N)], y, 12, 4)
    single = score(score_prep(X1), np.ones(N) / N, y, 12, 4)
    assert np.allclose(pooled["WISF"], single["WISF"]) and np.isclose(pooled["WISC"], single["WISC"])


# ---- weights --------------------------------------------------------------------------
def test_jcf_weights():
    WISC, F = np.array([1.0, 2.0, 4.0]), np.array([4.0, 2.0, 1.0])
    w1, _ = jcf_weights(1, WISC, F)
    assert np.allclose(w1, (1 / WISC) / np.sum(1 / WISC))
    w0, _ = jcf_weights(0, WISC, F)
    assert np.allclose(w0, (1 / F) / np.sum(1 / F))
    wn, _ = jcf_weights(0.3, WISC, None)                 # no previous window -> calibration only
    assert np.allclose(wn, w1)
    with pytest.warns(UserWarning):
        we, _ = jcf_weights(0.5, np.array([1.0, np.nan]), np.array([1.0, 1.0]))
    assert np.allclose(we, 0.5)
    assert np.array_equal(one_hot([3, np.nan, 1, 1]), [0, 0, 1, 0])


# ---- statistics -------------------------------------------------------------------------
def test_dm_test():
    rng = np.random.default_rng(3)
    p0, *_ = dm_test(rng.normal(0, 1, 200), 2)
    p1, *_ = dm_test(rng.normal(-0.5, 1, 200), 2)
    assert p0 > 0.01 and p1 < 1e-6
    assert np.isnan(dm_test(np.zeros(10), 1)[0])


def test_turning_points():
    t = np.arange(120)
    y = 10 + 100 * np.exp(-((t - 30) ** 2) / 50) + 60 * np.exp(-((t - 85) ** 2) / 50)
    pk, tr = turning_points(y, 5, 0.25, 0.10)
    assert pk == [31, 86]                                # 1-based rows
    assert len(tr) == 1 and 50 < tr[0] < 70
