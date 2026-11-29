"""Exact scoring of weighted empirical predictive distributions.

Line-by-line port of jcf_score_prep.m and jcf_score.m. Quantiles are the
generalized inverse Q(p) = inf{x : F(x) >= p} of the weighted empirical CDF, so
an ensemble is scored as the exact linear pool of its members' draws, with no
resampling. Quantile levels and WIS weights are those of the toolbox's
computeWIS (alphas = [0.02 0.05 0.1:0.1:0.9], median weight 1/2, bounds
truncated at 0). Forecast quantities are cumulative means over steps 1..h.
"""
from dataclasses import dataclass

import numpy as np

ALPHAS = np.array([0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
KA = ALPHAS.size
LEVELS = np.concatenate([ALPHAS / 2, [0.5], (1 - ALPHAS / 2)[::-1]])   # 23 increasing levels
I95 = int(np.where(np.abs(ALPHAS - 0.05) < 1e-12)[0][0])


@dataclass
class Prep:
    XS: np.ndarray      # T x N row-sorted draws
    I: np.ndarray       # T x N sort permutation
    N: int
    T: int


def score_prep(X):
    """jcf_score_prep: clamp at 0 and sort every row once."""
    X = np.maximum(np.asarray(X, dtype=float), 0)
    I = np.argsort(X, axis=1, kind="stable")
    XS = np.take_along_axis(X, I, axis=1)
    return Prep(XS=XS, I=I, N=X.shape[1], T=X.shape[0])


def score(P: Prep, v, y, n, H):
    """jcf_score: WIS (with components), MAE, 95% coverage and width.

    P  output of score_prep (T x N draws)
    v  N nonnegative column weights summing to 1
    y  observations for rows 1..n+H; n calibration rows (0 allowed); H horizon
    Returns a dict with WISC, WISF, MAEF, CovF, DispF, UnderF, OverF, WidthF (H,), Q, WISrow.
    """
    T = n + H
    v = np.asarray(v, dtype=float).ravel()
    if v.size != P.N:
        raise ValueError(f"jcf_score:size - weights have {v.size} entries; draws have {P.N} columns")
    if T > P.T:
        raise ValueError(f"jcf_score:rows - need {T} rows of draws, have {P.T}")
    y = np.asarray(y, dtype=float).ravel()[:T]

    CW = np.cumsum(v[P.I[:T, :]], axis=1)
    CW = CW / CW[:, -1:]
    XS = P.XS[:T, :]
    Q = np.empty((T, LEVELS.size))
    rows = np.arange(T)
    for j, p in enumerate(LEVELS):
        k = np.minimum((CW < p - 1e-12).sum(axis=1), P.N - 1)     # first index with F >= p
        Q[:, j] = XS[rows, k]

    L = np.maximum(Q[:, :KA], 0)                 # lower bounds, alpha order
    U = np.maximum(Q[:, ::-1][:, :KA], 0)        # matching upper bounds
    m = Q[:, KA]
    a = ALPHAS
    yc = y[:, None]
    width = U - L
    under = (2 / a) * np.maximum(yc - U, 0)
    over = (2 / a) * np.maximum(L - yc, 0)
    wk = a / 2
    den = KA + 0.5
    disp_row = (width @ wk) / den
    under_row = (under @ wk + 0.5 * np.maximum(y - m, 0)) / den
    over_row = (over @ wk + 0.5 * np.maximum(m - y, 0)) / den
    WISrow = disp_row + under_row + over_row

    cov95 = 100.0 * ((y >= L[:, I95]) & (y <= U[:, I95]))
    w95 = width[:, I95]
    ae = np.abs(y - m)

    f = slice(n, n + H)
    steps = np.arange(1, H + 1)

    def cm(x):
        return np.cumsum(x[f]) / steps

    return dict(levels=LEVELS, Q=Q, WISrow=WISrow,
                WISC=float(np.mean(WISrow[:n])) if n > 0 else np.nan,
                WISF=cm(WISrow), MAEF=cm(ae), CovF=cm(cov95), DispF=cm(disp_row),
                UnderF=cm(under_row), OverF=cm(over_row), WidthF=cm(w95))
