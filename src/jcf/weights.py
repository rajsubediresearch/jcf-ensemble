"""JCF weights (port of jcf_weights.m) and the selection / Akaike rules."""
import warnings

import numpy as np


def jcf_weights(lam, WISC, WISFprev=None):
    """S_i = lam*WISC_i + (1-lam)*WISFprev_i;  w_i = (1/S_i) / sum_j (1/S_j).

    WISFprev None or all-NaN -> calibration only (first window).
    Non-finite or non-positive scores fall back to equal weights, as in MATLAB.
    """
    WISC = np.asarray(WISC, dtype=float).ravel()
    K = WISC.size
    if WISFprev is None or np.all(np.isnan(WISFprev)):
        S = WISC
    else:
        WISFprev = np.asarray(WISFprev, dtype=float).ravel()
        if WISFprev.size != K:
            raise ValueError("jcf_weights:size - WISC and WISFprev must have the same length.")
        S = lam * WISC + (1 - lam) * WISFprev
    if np.any(~np.isfinite(S) | (S <= 0)):
        warnings.warn(f"jcf_weights:score - non-finite or non-positive JCF score {S}; using equal weights.")
        return np.ones(K) / K, S
    return (1 / S) / np.sum(1 / S), S


def one_hot(score):
    """All weight on the lowest finite score (first one on ties)."""
    s = np.asarray(score, dtype=float).copy()
    s[~np.isfinite(s)] = np.inf
    w = np.zeros(s.size)
    w[int(np.argmin(s))] = 1.0
    return w


def akaike(AICc):
    """ensembleWeights type 1."""
    A = np.asarray(AICc, dtype=float).ravel()
    v = np.exp(-(A - A.min()) / 2)
    return v / v.sum()
