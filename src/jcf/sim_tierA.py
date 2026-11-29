"""Tier A member-skill simulation (docs/analysis_plan.md, sections 3 and 5).

Forecasts are generated directly, with no model fitting, so the drivers of JCF's gain
can be set exactly:
    phi   persistence of each member's error from one origin to the next
    tau   size of the members' errors (stationary SD of the log-bias): disagreement
    rho   correlation of a member's calibration error with its forecast error
    kNB   negative-binomial size of the observations (smaller = noisier)
Truth: weekly recurring seasons mu(t) = base + amp*exp(-((t mod 52) - 26)^2 / (2*6^2)),
observed as NegBin(mean mu, size kNB). Member k at origin o:
    b_k(o) = phi b_k(o-1) + sqrt(1-phi^2) tau e_k(o)          forecast log-bias
    c_k(o) = rho b_k(o) + sqrt(1-rho^2) tau u_k(o)            calibration log-bias
    forecast draws mu(t) exp(b_k(o) + sig_k z), calibration draws mu(t) exp(c_k(o) + sig_k z)
Scoring and weights use the pipeline's score and jcf_weights; the previous-forecast term
is the WIS of the member's origin o-1 forecast at its first step (s = 1).
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .paths import results_dir
from .score import score, score_prep
from .weights import jcf_weights

LAMBDAS = (0, 0.25, 0.5, 0.75, 1)
MULTI = ((0, 2), (0, 4), (0.5, 2), (0.5, 4))


def run_one(phi, tau, rho, kNB, seed, n_orig=200, W=12, H=4, sig=(0.15, 0.2, 0.25, 0.3), M=400,
            base=100, amp=900, lambdas=LAMBDAS, multi=MULTI):
    rng = np.random.default_rng(seed)
    sig = np.asarray(sig)
    K, lams = sig.size, np.asarray(lambdas, float)
    T = W + n_orig + H + 1
    t = np.arange(T)
    mu = base + amp * np.exp(-((t % 52) - 26) ** 2 / (2 * 6 ** 2))
    y = rng.negative_binomial(kNB, kNB / (kNB + mu)).astype(float)
    b = np.zeros((n_orig, K))
    b[0] = tau * rng.standard_normal(K)
    for o in range(1, n_orig):
        b[o] = phi * b[o - 1] + np.sqrt(1 - phi ** 2) * tau * rng.standard_normal(K)
    c = rho * b + np.sqrt(1 - rho ** 2) * tau * rng.standard_normal((n_orig, K))

    i1, i0 = int(np.argmin(np.abs(lams - 1))), int(np.argmin(np.abs(lams)))
    logR = np.full((n_orig, H, lams.size), np.nan)
    logE = np.full((n_orig, H), np.nan)
    logRm = np.full((n_orig, H, len(multi)), np.nan)
    rho_rank, stays = np.full(n_orig, np.nan), np.full(n_orig, np.nan)
    prevF1, Fhist = None, []
    for o in range(n_orig):
        r0 = W + o                                    # 0-based row of the first forecast target
        rowsC, rowsF = np.arange(r0 - W, r0), np.arange(r0, r0 + H)
        yo = y[np.r_[rowsC, rowsF]]
        Z = rng.standard_normal((W + H, M))
        draws, WISC, WISF = [], np.zeros(K), np.zeros((H, K))
        for k in range(K):
            d = np.empty((W + H, M))
            d[:W] = mu[rowsC, None] * np.exp(c[o, k] + sig[k] * Z[:W])
            d[W:] = mu[rowsF, None] * np.exp(b[o, k] + sig[k] * Z[W:])
            draws.append(d)
            R = score(score_prep(d), np.ones(M) / M, yo, W, H)
            WISC[k], WISF[:, k] = R["WISC"], R["WISF"]
        P = score_prep(np.hstack(draws))
        if prevF1 is None:
            prevF1 = WISF[0].copy()
            continue
        rho_rank[o] = spearmanr(prevF1, WISF[H - 1]).statistic
        stays[o] = float(np.argmin(prevF1) == np.argmin(WISF[H - 1]))
        Fhist.append(prevF1.copy())
        wis = np.zeros((H, lams.size))
        for j, lam in enumerate(lams):
            w, _ = jcf_weights(lam, WISC, prevF1)
            wis[:, j] = score(P, np.repeat(w / M, M), yo, W, H)["WISF"]
        Re = score(P, np.ones(K * M) / (K * M), yo, W, H)
        for j, (lam, m) in enumerate(multi):
            mm = min(m, len(Fhist))
            w, _ = jcf_weights(lam, WISC, np.mean(Fhist[-mm:], axis=0))
            logRm[o, :, j] = np.log(score(P, np.repeat(w / M, M), yo, W, H)["WISF"]) - np.log(wis[:, i1])
        logR[o] = np.log(wis) - np.log(wis[:, [i1]])
        logE[o] = np.log(wis[:, i0]) - np.log(Re["WISF"])
        prevF1 = WISF[0].copy()
    return dict(ratio_vs_lam1=np.exp(np.nanmean(logR[1:], axis=0)),          # H x nL
                ratio_lam0_vs_equal=np.exp(np.nanmean(logE[1:], axis=0)),   # H
                ratio_multi_vs_lam1=np.exp(np.nanmean(logRm[1:], axis=0)),  # H x nMulti
                mean_rho_rank=np.nanmean(rho_rank), pct_stays_best=100 * np.nanmean(stays))


def run_grid(reps=20, n_orig=200, n_jobs=-1, phis=(0, 0.5, 0.8, 0.95), taus=(0.05, 0.15, 0.30),
             rhos=(0, 0.5, 0.9), kNBs=(5, 50), tag=""):
    """72 scenarios x reps replicates; writes results/sim_tierA{tag}_raw.csv and _summary.csv."""
    from joblib import Parallel, delayed

    G = [(p, t, r, k) for k in kNBs for r in rhos for t in taus for p in phis]
    jobs = [(s, rep) for s in range(len(G)) for rep in range(1, reps + 1)]
    outs = Parallel(n_jobs=n_jobs)(
        delayed(run_one)(*G[s], seed=1000 * (s + 1) + rep, n_orig=n_orig) for s, rep in jobs)
    H, lams = 4, np.array(LAMBDAS)
    rows = []
    for (s, rep), o in zip(jobs, outs):
        p, t, r, k = G[s]
        curve = o["ratio_vs_lam1"][H - 1]
        row = dict(scenario=s + 1, rep=rep, phi=p, tau=t, rho=r, kNB=k,
                   ratio_lam0_lam1_h1=o["ratio_vs_lam1"][0, 0], ratio_lam0_lam1_h4=curve[0],
                   ratio_lam0_equal_h4=o["ratio_lam0_vs_equal"][H - 1],
                   best_lambda_h4=lams[int(np.argmin(curve))])
        row.update({f"ratio_lam{round(100 * l):03d}_lam1_h4": v for l, v in zip(lams, curve)})
        row.update({f"ratio_lam{round(100 * l):03d}_m{m}_lam1_h4": v
                    for (l, m), v in zip(MULTI, o["ratio_multi_vs_lam1"][H - 1])})
        row.update(mean_rank_rho=o["mean_rho_rank"], pct_stays_best=o["pct_stays_best"])
        rows.append(row)
    Raw = pd.DataFrame(rows)
    mcols = [c for c in Raw.columns if "_m" in c and c.startswith("ratio_lam")]
    agg = []
    for keys, X in Raw.groupby(["phi", "tau", "rho", "kNB"], sort=False):
        r4 = np.sort(X.ratio_lam0_lam1_h4.to_numpy())
        n = r4.size
        d = dict(zip(["phi", "tau", "rho", "kNB"], keys), reps=n, median_ratio_lam0_lam1_h4=np.median(r4),
                 lo95=r4[max(0, int(np.floor(0.025 * n)))], hi95=r4[min(n - 1, int(np.ceil(0.975 * n)) - 1)],
                 pct_reps_lam0_better_h4=100 * np.mean(r4 < 1),
                 median_ratio_lam0_lam1_h1=X.ratio_lam0_lam1_h1.median(),
                 median_ratio_lam0_equal_h4=X.ratio_lam0_equal_h4.median(),
                 modal_best_lambda_h4=X.best_lambda_h4.mode().iloc[0],
                 mean_rank_rho=X.mean_rank_rho.mean(), mean_pct_stays_best=X.pct_stays_best.mean())
        d.update({"median_" + c: X[c].median() for c in mcols})
        agg.append(d)
    Sum = pd.DataFrame(agg)
    out = results_dir()
    Raw.to_csv(out / f"sim_tierA{tag}_raw.csv", index=False)
    Sum.to_csv(out / f"sim_tierA{tag}_summary.csv", index=False)
    _plot(Sum, taus, rhos, kNBs, reps, tag)
    return Raw, Sum


def _plot(Sum, taus, rhos, kNBs, reps, tag):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cols = ["#4d99e6", "#e68c1a", "#a62640"]
    fig, axes = plt.subplots(len(kNBs), len(rhos), figsize=(11, 6.4), sharey=True, squeeze=False)
    for a, k in enumerate(kNBs):
        for b, r in enumerate(rhos):
            ax = axes[a, b]
            for c, t in enumerate(taus):
                X = Sum[(Sum.tau == t) & (Sum.rho == r) & (Sum.kNB == k)].sort_values("phi")
                ax.fill_between(X.phi, X.lo95, X.hi95, color=cols[c], alpha=0.15, lw=0)
                ax.plot(X.phi, X.median_ratio_lam0_lam1_h4, "-o", color=cols[c], lw=1.5, ms=4, label=f"τ = {t:.2f}")
            ax.axhline(1, color="k", ls=":")
            ax.set_yscale("log")
            ax.set_ylim(0.7, 1.4)
            ax.set_title(f"ρ = {r:.1f}, NB size {k}", fontsize=10)
            if b == 0:
                ax.set_ylabel("WIS ratio λ=0 / λ=1 (h = 4)")
            if a == len(kNBs) - 1:
                ax.set_xlabel("φ (persistence of member errors)")
    axes[0, -1].legend(fontsize=8)
    fig.suptitle(f"Tier A: median and 95% range over {reps} replicates (below 1 = forecast-skill weighting better)",
                 fontsize=11)
    fig.tight_layout()
    fig.savefig(results_dir() / f"sim_tierA{tag}.png", dpi=200)
    plt.close(fig)
