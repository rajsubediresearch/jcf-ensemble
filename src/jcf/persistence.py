"""Does JCF gain where the members' ranking persists between windows?
(port of analyze_persistence.m)

For every window w with a previous window:
    prev_k   WIS of member k's window w-1 forecast over the s observed steps (the JCF input)
    curr_k   WIS of member k's window w forecast over the full horizon H
and records rho (Spearman of prev vs curr), whether the previous best stays best, the
epidemic phase over the forecast period ('turning' if a peak or trough lies between the
last calibration point and the end of the horizon, else 'growth'/'decline'), the
distance to the nearest peak, and the paired gain log(WIS_lam000 / WIS_lam100) at h = H
and h = s. Correlations across windows are descriptive: overlapping windows make their
p-values optimistic.
"""
import numpy as np
import pandas as pd
from scipy import stats

from .paths import DATA, results_dir
from .stats import turning_points


def analyze_persistence(D, tag="", plot=True, verbose=True):
    out = results_dir()
    T = pd.read_csv(out / f"{D['key']}{tag}_scores.csv", keep_default_na=False, na_values=[""])
    E = np.load(out / f"{D['key']}{tag}_ensembles.npz")
    members = list(E["members"])
    s, H = int(E["s"]), D["H"]
    y = np.loadtxt(DATA / D["file"], ndmin=2)[:, 1]
    hw = 21 if (D["shift"] >= 7 or H > 10) else 4          # daily vs weekly series
    pk, tr = turning_points(y, hw, 0.25, 0.10)
    tp = set(pk) | set(tr)
    wins = sorted(T.window[T.has_prev == 1].unique())

    WIS = T.set_index(["window", "method", "h"]).WIS
    rows = []
    for w in wins:
        prev = np.array([WIS.get((w - 1, m, s), np.nan) for m in members])
        curr = np.array([WIS.get((w, m, H), np.nan) for m in members])
        rho, stays, pb, cb = np.nan, False, "", ""
        if np.all(np.isfinite(prev)) and np.all(np.isfinite(curr)):
            rho = stats.spearmanr(prev, curr).statistic
            pb, cb = members[int(np.argmin(prev))], members[int(np.argmin(curr))]
            stays = pb == cb
        r0 = T[(T.window == w) & (T.method == "JCF-lam000")]
        r1 = T[(T.window == w) & (T.method == "JCF-lam100")]
        w0, w1 = r0.WIS[r0.h == H].iloc[0], r1.WIS[r1.h == H].iloc[0]
        gS = np.log(r0.WIS[r0.h == s].iloc[0] / r1.WIS[r1.h == s].iloc[0])
        origin_t = int(r0.origin_t.iloc[0])
        oRow = origin_t + 1                                   # 1-based row of the first forecast point
        span = set(range(oRow - 1, oRow + H))
        if span & tp:
            phase = "turning"
        elif y[min(oRow + H - 1, y.size) - 1] > y[oRow - 2]:
            phase = "growth"
        else:
            phase = "decline"
        dpk = np.nan
        if pk:
            j = int(np.argmin(np.abs(np.array(pk) - oRow)))
            dpk = oRow - pk[j]
        rows.append(dict(window=w, origin_t=origin_t, origin_date=r0.origin_date.iloc[0], phase=phase,
                         dist_peak=dpk, rho=rho, prev_best=pb, curr_best=cb, stays_best=stays,
                         WIS_lam000=w0, WIS_lam100=w1, gain_H=np.log(w0 / w1), gain_s=gS))
    Wt = pd.DataFrame(rows)

    groups = [("all", np.ones(len(Wt), bool))]
    groups += [(f"phase={ph}", (Wt.phase == ph).to_numpy()) for ph in ("growth", "turning", "decline")]
    groups += [("stays_best", Wt.stays_best.to_numpy().astype(bool)),
               ("best_changes", (~Wt.stays_best.astype(bool) & Wt.rho.notna()).to_numpy())]
    srows = []
    for g, (name, sel) in enumerate(groups):
        sel = sel & Wt.gain_H.notna().to_numpy()
        X = Wt[sel]
        rS = pS = np.nan
        if sel.sum() > 3 and g == 0:
            ok = X.rho.notna()
            r = stats.spearmanr(X.rho[ok], X.gain_H[ok])
            rS, pS = r.statistic, r.pvalue
        srows.append(dict(group=name, nWindows=int(sel.sum()), mean_rho=X.rho.mean(),
                          pct_stays_best=100 * X.stays_best.mean() if len(X) else np.nan,
                          gmean_ratio_lam0_vs_lam1_H=np.exp(X.gain_H.mean()),
                          pct_lam0_better_H=100 * (X.gain_H < 0).mean() if len(X) else np.nan,
                          gmean_ratio_lam0_vs_lam1_s=np.exp(X.gain_s.mean()),
                          spearman_rho_vs_gain=rS, p_rho_vs_gain=pS))
    St = pd.DataFrame(srows)
    St["dataset"] = D["key"] + tag
    Wt.to_csv(out / f"{D['key']}{tag}_persistence_windows.csv", index=False)
    St.to_csv(out / f"{D['key']}{tag}_persistence_summary.csv", index=False)
    if verbose:
        print(f"\n{D['key']}{tag}: ranking persistence and JCF gain (lambda 0 vs 1, h = {H})")
        print(St.drop(columns="dataset").round(3).to_string(index=False))
    if plot and len(Wt):
        _plot(D, T, Wt, y, pk, tr, members, wins, H, tag)
    return Wt, St


def _plot(D, T, Wt, y, pk, tr, members, wins, H, tag):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(3, 1, figsize=(10, 8.2), sharex=True)
    t = np.arange(y.size)
    ax[0].plot(t, y, "k-", lw=1)
    cols = {"growth": "#d9541a", "turning": "#7e2e8e", "decline": "#0072bd"}
    for ph, c in cols.items():
        X = Wt[Wt.phase == ph]
        if len(X):
            ax[0].plot(X.origin_t, y[X.origin_t], "o", ms=4, color=c, label=f"origin: {ph}")
    if pk:
        ax[0].plot(np.array(pk) - 1, y[np.array(pk) - 1], "kv", label="peak")
    if tr:
        ax[0].plot(np.array(tr) - 1, y[np.array(tr) - 1], "k^", mfc="none", label="trough")
    ax[0].set_ylabel(D["datatype"])
    ax[0].set_title(f"{D['disease']}: forecast origins by phase")
    ax[0].legend(loc="center left", bbox_to_anchor=(1, 0.5), fontsize=8)
    for m in members:
        X = T[(T.method == m) & (T.h == H) & T.window.isin(wins)].sort_values("window")
        ax[1].plot(X.origin_t, X.WIS, lw=1, label=m)
    ax[1].set_yscale("log")
    ax[1].set_ylabel(f"WIS (h = 1..{H})")
    ax[1].set_title("Members' forecast WIS by forecast origin")
    ax[1].legend(loc="center left", bbox_to_anchor=(1, 0.5), fontsize=8)
    c = np.where(Wt.stays_best.astype(bool), "#338033", "#bfbfbf")
    ax[2].bar(Wt.origin_t, Wt.gain_H, width=1.0 * D["shift"], color=c)
    ax[2].axhline(0, color="k", lw=1)
    ax[2].bar([np.nan], [np.nan], color="#338033", label="previous best stays best")
    ax[2].bar([np.nan], [np.nan], color="#bfbfbf", label="best changes")
    ax[2].set_xlabel("t (forecast origin)")
    ax[2].set_ylabel("log(WIS λ=0 / WIS λ=1)")
    ax[2].set_title("Paired gain of forecast-skill weighting (below 0 = better)")
    ax[2].legend(loc="center left", bbox_to_anchor=(1, 0.5), fontsize=8)
    ax[2].set_xlim(0, y.size - 1)
    fig.tight_layout()
    fig.savefig(results_dir() / f"{D['key']}{tag}_persistence.png", dpi=200)
    plt.close(fig)
