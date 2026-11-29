"""Summary tables and figures for one dataset (port of summarize_jcf.m).

Reads results/<key><tag>_scores.csv. Windows without an immediately preceding window
(has_prev = 0) are excluded, so every method is evaluated on the same windows. For each
reported horizon h and method:
    meanWIS, meanDisp, meanUnder, meanOver   mean WIS and its components
    meanWidth95, meanMAE, meanCov95          interval width, MAE of the median, coverage (%)
    gmean_relWIS   geometric mean of WIS / WIS(flat baseline)
    gmean_ratio    geometric mean of WIS / WIS(reference), paired by window
    pct_better     % of windows with WIS < reference
    p_signrank     Wilcoxon signed-rank p (treats windows as independent: optimistic)
    p_DM           Diebold-Mariano p with HAC variance and HLN correction (use this one)
    loo_ratio_min, loo_ratio_max, loo_pDM_max   leave-one-window-out influence
    rank_meanWIS   rank within the horizon (1 = best)
    best_member_hindsight   the member with the lowest meanWIS: a hindsight reference
"""
import re

import numpy as np
import pandas as pd

from .paths import results_dir
from .stats import dm_lag, dm_test, signrank

STAT_NAMES = ["meanWIS", "meanDisp", "meanUnder", "meanOver", "meanWidth95", "meanMAE", "meanCov95",
              "gmean_relWIS", "gmean_ratio", "pct_better", "p_signrank", "p_DM", "loo_ratio_min",
              "loo_ratio_max", "loo_pDM_max"]


def summarize(D, tag="", reference="JCF-lam100", plot=True, verbose=True):
    out = results_dir()
    T = pd.read_csv(out / f"{D['key']}{tag}_scores.csv", keep_default_na=False, na_values=[""])
    T = T[T.has_prev == 1]
    methods = list(dict.fromkeys(T.method))
    blocks = []
    for h in D["scoreH"]:
        Th = T[T.h == h]
        R = Th.loc[Th.method == reference, ["window", "WIS"]].rename(columns={"WIS": "WIS_ref"})
        nWin = Th.window.nunique()
        L = dm_lag(h, D["shift"], nWin)
        rows = []
        for m in methods:
            X = Th[Th.method == m].merge(R, on="window").sort_values("window")
            lr = np.log(X.WIS.to_numpy() / X.WIS_ref.to_numpy())
            p = pdm = looP = np.nan
            looR = (np.nan, np.nan)
            if np.any(lr != 0):
                p = signrank(lr)
                pdm = dm_test(lr, L)[0]
                rr, pp = [], []
                for i in range(lr.size):
                    keep = np.ones(lr.size, bool)
                    keep[i] = False
                    rr.append(np.exp(lr[keep].mean()))
                    pp.append(dm_test(lr[keep], L)[0])
                pp = np.asarray(pp, float)
                looR = (min(rr), max(rr))
                looP = np.nan if np.all(np.isnan(pp)) else float(np.nanmax(pp))
            rows.append(dict(
                dataset=D["key"], h=h, method=m, type=X.type.iloc[0], **{"lambda": X["lambda"].iloc[0]},
                meanWIS=X.WIS.mean(), meanDisp=X.WIS_disp.mean(), meanUnder=X.WIS_under.mean(),
                meanOver=X.WIS_over.mean(), meanWidth95=X.Width95.mean(), meanMAE=X.MAE.mean(),
                meanCov95=X.Cov95.mean(), gmean_relWIS=np.exp(np.mean(np.log(X.relWIS_flat))),
                gmean_ratio=np.exp(lr.mean()), pct_better=100 * np.mean(X.WIS.to_numpy() < X.WIS_ref.to_numpy()),
                p_signrank=p, p_DM=pdm, loo_ratio_min=looR[0], loo_ratio_max=looR[1], loo_pDM_max=looP,
                DM_lag=L))
        S = pd.DataFrame(rows)
        S["rank_meanWIS"] = S.meanWIS.rank(method="first").astype(int)
        member = S.type.isin(["model", "baseline"])
        S["best_member_hindsight"] = False
        S.loc[S.loc[member, "meanWIS"].idxmin(), "best_member_hindsight"] = True
        blocks.append(S)
    Sum = pd.concat(blocks, ignore_index=True)
    Sum["nWindows"] = T.window.nunique()
    Sum["reference"] = reference
    Sum.to_csv(out / f"{D['key']}{tag}_summary.csv", index=False)
    if verbose:
        print(f"\n{D['key']}{tag}: {Sum.nWindows.iloc[0]} scored windows (has_prev); reference = {reference}")
        cols = ["h", "method", "meanWIS", "gmean_relWIS", "gmean_ratio", "pct_better", "p_DM", "meanCov95",
                "best_member_hindsight"]
        with pd.option_context("display.width", 160, "display.max_rows", 500):
            print(Sum.loc[Sum.h == max(D["scoreH"]), cols].sort_values("meanWIS").round(4).to_string(index=False))
    if plot:
        plot_summary(D, T, Sum, tag)
    return Sum


def plot_summary(D, T, Sum, tag=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = results_dir()
    # (1) WIS ratio to the reference vs lambda, one line per horizon
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    J = Sum[Sum.method.str.match(r"^JCF-lam\d{3}$")]
    for h in D["scoreH"]:
        Jh = J[J.h == h].sort_values("lambda")
        ax.plot(Jh["lambda"], Jh.gmean_ratio, "-o", lw=1.5, label=f"h = {h}")
    ax.axhline(1, color="k", ls=":")
    ax.set_xlabel("λ (weight on calibration WIS)")
    ax.set_ylabel("WIS / WIS(λ = 1), geometric mean")
    ax.set_title(f"{D['disease']}: JCF vs calibration-only weighting")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / f"{D['key']}{tag}_lambda_curve.png", dpi=200)
    plt.close(fig)

    # (2) ensemble weights over windows for lam100, lam050, lam000
    E = np.load(out / f"{D['key']}{tag}_ensembles.npz")
    names = list(E["rule_names"])
    show = [r for r in ("JCF-lam100", "JCF-lam050", "JCF-lam000") if r in names]
    fig, axes = plt.subplots(len(show), 1, figsize=(9, 2 * len(show) + 0.6), sharex=True, squeeze=False)
    for ax, r in zip(axes[:, 0], show):
        Wt = E["weights"][:, :, names.index(r)]
        ax.stackplot(E["windows"], Wt.T, labels=list(E["members"]))
        ax.set_ylim(0, 1)
        ax.set_ylabel("weight")
        ax.set_title(r)
    axes[0, 0].legend(loc="center left", bbox_to_anchor=(1.0, 0.5), fontsize=8)
    axes[-1, 0].set_xlabel("window")
    fig.tight_layout()
    fig.savefig(out / f"{D['key']}{tag}_weights.png", dpi=200)
    plt.close(fig)

    # (3) WIS by window at the longest horizon
    hL = max(D["scoreH"])
    fig, ax = plt.subplots(figsize=(9, 3.6))
    for nm in ["JCF-lam100", "JCF-lam050", "JCF-lam000", "EQUAL", "BASE-FLAT"]:
        X = T[(T.method == nm) & (T.h == hL)].sort_values("window")
        if len(X):
            ax.plot(X.window, X.WIS, lw=1.2, label=nm)
    ax.set_yscale("log")
    ax.set_xlabel("window")
    ax.set_ylabel(f"WIS (mean over h = 1..{hL})")
    ax.set_title(f"{D['disease']}: WIS by window")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out / f"{D['key']}{tag}_wis_by_window.png", dpi=200)
    plt.close(fig)
