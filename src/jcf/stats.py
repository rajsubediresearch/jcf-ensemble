"""Diebold-Mariano test (HAC, HLN-corrected), turning points, and a signed-rank test."""
import numpy as np
from scipy import stats


def dm_test(d, L):
    """Diebold-Mariano test with Bartlett (Newey-West) HAC variance and the
    Harvey-Leybourne-Newbold small-sample correction.

    d  loss differentials in time order, e.g. log(WIS_A) - log(WIS_B) (NaNs dropped)
    L  truncation lag; summaries use L = max(ceil(h/shift) - 1, floor(4 (n/100)^(2/9)))
    Returns (p, stat, L, dbar); p is two-sided, from a t distribution with n-1 df.
    Diebold & Mariano (1995) JBES 13:253-263; Harvey, Leybourne & Newbold (1997) IJF 13:281-291.
    """
    d = np.asarray(d, dtype=float).ravel()
    d = d[~np.isnan(d)]
    n = d.size
    dbar = float(d.mean()) if n else np.nan
    if n < 3 or np.all(d == d[0]):
        return np.nan, np.nan, L, dbar
    L = min(L, n - 1)
    e = d - dbar
    g0 = e @ e / n
    lrv = g0
    for j in range(1, L + 1):
        lrv += 2 * (1 - j / (L + 1)) * (e[j:] @ e[:-j]) / n
    if lrv <= 0:
        lrv = g0
    dm = dbar / np.sqrt(lrv / n)
    k = L + 1
    hln = np.sqrt((n + 1 - 2 * k + k * (k - 1) / n) / n)
    stat = hln * dm
    p = 2 * (1 - stats.t.cdf(abs(stat), n - 1))
    return float(p), float(stat), L, dbar


def dm_lag(h, shift, n):
    return max(int(np.ceil(h / shift)) - 1, int(np.floor(4 * (n / 100) ** (2 / 9))))


def signrank(x):
    """Two-sided Wilcoxon signed-rank p-value (zeros dropped, as MATLAB signrank):
    exact for n <= 15, normal approximation with continuity correction otherwise."""
    x = np.asarray(x, float)
    x = x[~np.isnan(x) & (x != 0)]
    if x.size == 0:
        return np.nan
    method = "exact" if x.size <= 15 else "approx"
    return float(stats.wilcoxon(x, zero_method="wilcox", method=method, correction=method == "approx").pvalue)


def turning_points(y, half_width=5, min_change=0.25, min_frac=0.10):
    """Peaks and troughs of an epidemic curve, as 1-based row indices (port of
    jcf_turning_points.m).

    Peak: y[i] is the maximum over i-hw..i+hw, rises from y[i-1], y[i] >= min_frac*max(y),
    and y[i] >= (1+min_change) * the higher of its two bases (lowest value between i and
    the nearest higher point on each side). Trough: minimum over the window, falls from
    y[i-1], and the series rises by a factor 1+min_change on both sides before going
    below y[i] again. Of two of the same kind closer than 2*hw, the more extreme is kept.
    """
    y = np.asarray(y, float).ravel()
    n = y.size
    ymax = y.max()
    eps = np.finfo(float).eps
    peaks, troughs = [], []

    def base(i, dirn, beyond, agg):
        j, vals = i + dirn, []
        while 0 <= j < n and not beyond(y[j], y[i]):
            vals.append(y[j])
            j += dirn
        return y[i] if not vals else agg(vals)

    hw = half_width
    for i in range(hw, n - hw):                      # 0-based; MATLAB i = hw+1 .. n-hw
        seg = y[i - hw:i + hw + 1]
        if y[i] == seg.max() and y[i] > y[i - 1] and y[i] >= min_frac * ymax:
            lb = base(i, -1, lambda a, b: a > b, min)
            rb = base(i, +1, lambda a, b: a > b, min)
            if y[i] >= (1 + min_change) * max(lb, rb, eps):
                peaks.append(i + 1)
        if y[i] == seg.min() and y[i] < y[i - 1]:
            lt = base(i, -1, lambda a, b: a < b, max)
            rt = base(i, +1, lambda a, b: a < b, max)
            if min(lt, rt) >= (1 + min_change) * max(y[i], eps):
                troughs.append(i + 1)

    def merge(idx, pick):
        idx = list(idx)
        k = 0
        while k < len(idx) - 1:
            if idx[k + 1] - idx[k] < 2 * hw:
                a, b = y[idx[k] - 1], y[idx[k + 1] - 1]
                keep_first = a >= b if pick is max else a <= b      # first index wins ties
                del idx[k + 1 if keep_first else k]
            else:
                k += 1
        return idx

    return merge(peaks, max), merge(troughs, min)
