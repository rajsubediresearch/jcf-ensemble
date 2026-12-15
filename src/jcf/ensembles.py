"""Build and score JCF, benchmark and selection ensembles over all windows.

For every window the members' predictive draws (forecast2: B bootstrap refits x 20
observation-noise draws) are combined under each rule:

    EQUAL        equal weights over all members
    AKAIKE       Akaike weights from AICc (fitted models only; baselines get 0)
    SELECT-CAL   all weight on the member with the lowest calibration WIS
    SELECT-AICC  all weight on the fitted model with the lowest AICc
    SELECT-PREV  all weight on the member with the lowest observed WIS of its previous
                 forecast (no previous window: as SELECT-CAL)
    JCF-lamXXX   JCF with lambda = XXX/100 (lam100 = inverse calibration WIS,
                 lam000 = previous-window forecast WIS only)
    JCF-len      lambda = W / (W + s): every calibration and observed forecast point
                 weighted equally
    JCF-lamXXX-mM  previous-forecast term averaged over the last M windows with a
                 previous window (docs/analysis_plan.md, section 5)

s = min(shift, H) steps of the previous forecast are observed at the current origin;
only those enter JCF and SELECT-PREV. Windows without an immediately preceding window
(has_prev = 0) fall back to calibration-only weighting and are excluded from summaries.

Every member, baseline and ensemble is scored by score.score (exact linear pool, no
resampling). With add_baselines the flat and trend baselines are members too; their
calibration term is their mean one-step-ahead WIS over the calibration window.
"""
import numpy as np
import pandas as pd
import quantdiffforecast as q

from .datasets import has_previous, origin_dates
from .members import load_members
from .paths import results_dir
from .score import score, score_prep
from .weights import akaike, jcf_weights, one_hot

BASE_NAMES = ("BASE-FLAT", "BASE-TREND")
# Flat baseline variants of quantdiffforecast.baseline_forecast (toolbox >= 2.2.0):
#   "legacy"    : 'flat_legacy', last value plus sums of resampled, symmetrised past
#                 one-step changes (forecast-hub style; the pre-specified main analysis)
#   "empirical" : 'flat', last value plus symmetric historical errors of the persistence
#                 forecast at each lead (toolbox default since 2.2.0; sensitivity analysis).
#                 Needs at least 5 past errors at a lead, i.e. 6 or more calibration points.
FLAT_TYPES = {"legacy": "flat_legacy", "empirical": "flat"}
COLUMNS = ["dataset", "window", "tstart", "origin_t", "origin_date", "has_prev", "method", "type",
           "lambda", "h", "WIS", "WIS_disp", "WIS_under", "WIS_over", "MAE", "Cov95", "Width95",
           "WIS_calib", "weights"]


def base_types(flat="legacy"):
    if flat not in FLAT_TYPES:
        raise ValueError(f"flat must be one of {sorted(FLAT_TYPES)}, got {flat!r}")
    return (FLAT_TYPES[flat], "trend")


def _baseline(calib, H, kind, Nd, seed):
    """(n+H) x Nd baseline draws; rows the baseline cannot forecast are NaN."""
    if kind == "flat":
        d, _ = q.baseline_forecast(calib, H, "flat", Nd, seed, window=1)
    else:
        d, _ = q.baseline_forecast(calib, H, kind, Nd, seed)
    return d[:, :Nd]


def one_step_wis(calib, kind, seed):
    """Mean one-step-ahead WIS of a baseline over the calibration window: for every
    calibration point t >= 3 (1-based) with a baseline forecast, the baseline is built
    from points 1..t and scored on point t+1. Stands in for the calibration WIS of
    members that have no in-sample fit. Returns (mean, number of steps scored)."""
    n = calib.shape[0]
    out = []
    for t in range(3, n):
        d = _baseline(calib[:t, :], 1, kind, 1000, seed)
        row = d[t:t + 1, :]
        if not np.all(np.isfinite(row)):          # too little history for this baseline
            continue
        R = score(score_prep(row), np.ones(d.shape[1]) / d.shape[1], calib[t:t + 1, 1], 0, 1)
        out.append(R["WISF"][0])
    return (float(np.mean(out)) if out else np.nan), len(out)


def _rules(D, lambdas, length, multiweek):
    s = min(D["shift"], D["H"])
    rules = [dict(name=n, lam=np.nan, m=1) for n in
             ("EQUAL", "AKAIKE", "SELECT-CAL", "SELECT-AICC", "SELECT-PREV")]
    rules += [dict(name=f"JCF-lam{round(100 * l):03d}", lam=l, m=1) for l in lambdas]
    if length:
        rules.append(dict(name="JCF-len", lam=D["W"] / (D["W"] + s), m=1))
    rules += [dict(name=f"JCF-lam{round(100 * l):03d}-m{m}", lam=l, m=m) for l, m in multiweek]
    return rules


def _score_rows(base, name, typ, lam, R, WISC, wstr):
    return [base + [name, typ, lam, h + 1, R["WISF"][h], R["DispF"][h], R["UnderF"][h], R["OverF"][h],
                    R["MAEF"][h], R["CovF"][h], R["WidthF"][h], WISC, wstr]
            for h in range(len(R["WISF"]))]


def run_ensembles(D, members, lambdas=(0, 0.25, 0.5, 0.75, 1), length=True, seed=1,
                  add_baselines=False, multiweek=((0, 2), (0, 4), (0.5, 2), (0.5, 4)), windows=None,
                  flat="legacy", verbose=True):
    """members[w][model_key] -> member dict, for 1-based windows w. Returns (table, extras).
    flat selects the flat baseline ('legacy' or 'empirical', see FLAT_TYPES)."""
    btypes = base_types(flat)
    H, W = D["H"], D["W"]
    s = min(D["shift"], H)
    Km = len(D["models"])
    member_names = list(D["models"]) + (list(BASE_NAMES) if add_baselines else [])
    K = len(member_names)
    rules = _rules(D, lambdas, length, multiweek)
    win = list(range(1, len(D["tstarts"]) + 1)) if windows is None else list(windows)
    nW = len(win)
    WISCall = np.full((nW, K), np.nan)
    WISFobs = np.full((nW, K), np.nan)
    AICcAll = np.full((nW, Km), np.nan)
    distUsed = np.full((nW, Km), np.nan)
    weights = np.full((nW, K, len(rules)), np.nan)
    has_prev_all = np.zeros(nW, bool)
    oneStepN = np.zeros((nW, 2), int)
    rows = []
    prevR, prevW, chain = None, None, 0
    dates = origin_dates(D)

    for iw, w in enumerate(win):
        ts = D["tstarts"][w - 1]
        curves, dl, n = [], None, None
        for k, mk in enumerate(D["models"]):
            S = members[w][mk]
            curves.append(np.maximum(S["forecast2"], 0))
            AICcAll[iw, k] = S["AICc"]
            distUsed[iw, k] = S.get("dist1_boot", np.nan)
            if dl is None:
                dl, n = S["datalatest"][:, :2], S["n"]
            elif not np.array_equal(S["datalatest"][:, :2], dl):
                raise ValueError(f"window {w}: member {mk} was fitted to different data")
        calib = dl[:n, :]
        yv = dl[:n + H, 1]
        Nd = curves[0].shape[1]
        bdraws = [_baseline(calib, H, b, Nd, seed) for b in btypes]
        for b, d in zip(btypes, bdraws):
            if not np.all(np.isfinite(d[:n + H])):
                raise ValueError(f"window {w}: baseline {b!r} has no forecast from {n} calibration points")
        if add_baselines:
            curves += bdraws

        Rm = []
        for k in range(K):
            c = curves[k]
            Rm.append(score(score_prep(c[:n + H, :]), np.ones(c.shape[1]) / c.shape[1], yv, n, H))
            WISCall[iw, k] = Rm[k]["WISC"]
        Rb, bcal = [], []
        for b, kind in enumerate(btypes):
            v, nstep = one_step_wis(calib, kind, seed)
            bcal.append(v)
            oneStepN[iw, b] = nstep
            if add_baselines:
                Rb.append(Rm[Km + b])
                WISCall[iw, Km + b] = bcal[b]
            else:
                Rb.append(score(score_prep(bdraws[b][:n + H, :]), np.ones(Nd) / Nd, yv, n, H))

        have_prev = prevR is not None and prevW == w - 1 and has_previous(D, w)
        has_prev_all[iw] = have_prev
        if have_prev:
            for k in range(K):
                WISFobs[iw, k] = prevR[k]["WISF"][s - 1]
            chain += 1
        else:
            chain = 0

        origin_row = ts + W
        odate = "" if dates is None else str(dates.get(origin_row - 1, ""))
        base = [D["key"], w, ts, origin_row - 1, odate, int(have_prev)]
        for k in range(Km):
            rows += _score_rows(base, D["models"][k], "model", np.nan, Rm[k], WISCall[iw, k], "")
        for b in range(2):
            rows += _score_rows(base, BASE_NAMES[b], "baseline", np.nan, Rb[b], bcal[b], "")

        allc = np.hstack([c[:n + H, :] for c in curves])
        Pall = score_prep(allc)
        Mk = np.array([c.shape[1] for c in curves])
        for r, rule in enumerate(rules):
            nm = rule["name"]
            if nm == "EQUAL":
                wr = np.ones(K) / K
            elif nm == "AKAIKE":
                wr = np.zeros(K)
                wr[:Km] = akaike(AICcAll[iw, :Km])
            elif nm == "SELECT-CAL":
                wr = one_hot(WISCall[iw])
            elif nm == "SELECT-AICC":
                wr = np.zeros(K)
                wr[:Km] = one_hot(AICcAll[iw, :Km])
            elif nm == "SELECT-PREV":
                wr = one_hot(WISFobs[iw]) if have_prev else one_hot(WISCall[iw])
            elif have_prev:
                mm = min(rule["m"], chain)
                Fm = WISFobs[iw - mm + 1:iw + 1].mean(axis=0)
                wr, _ = jcf_weights(rule["lam"], WISCall[iw], Fm)
            else:
                wr, _ = jcf_weights(1, WISCall[iw], None)
            weights[iw, :, r] = wr
            v = np.repeat(wr / Mk, Mk)
            Re = score(Pall, v, yv, n, H)
            wstr = ";".join(f"{m}={x:.3f}" for m, x in zip(member_names, wr))
            rows += _score_rows(base, nm, "ensemble", rule["lam"], Re, Re["WISC"], wstr)

        if verbose:
            print(f"{D['key']} window {w:3d}/{len(D['tstarts'])}  WISC {np.round(WISCall[iw], 3)}  "
                  f"WISFobs {np.round(WISFobs[iw], 3)}")
        prevR, prevW = Rm, w

    T = pd.DataFrame(rows, columns=COLUMNS)
    B = T.loc[T.method == "BASE-FLAT", ["window", "h", "WIS"]].rename(columns={"WIS": "WIS_flat"})
    T = T.merge(B, on=["window", "h"], how="left")
    T["relWIS_flat"] = T.WIS / T.WIS_flat
    T = T.sort_values(["window", "type", "method", "h"], kind="stable").reset_index(drop=True)
    extras = dict(weights=weights, rule_names=np.array([r["name"] for r in rules]),
                  rule_lambda=np.array([r["lam"] for r in rules]), members=np.array(member_names),
                  windows=np.array(win), has_prev=has_prev_all, WISCall=WISCall, WISFobs=WISFobs,
                  AICcAll=AICcAll, distUsed=distUsed, s=s, lamLen=W / (W + s),
                  flat=flat, baseline_types=np.array(btypes), baseline_onestep_n=oneStepN,
                  qdf_version=q.__version__)
    return T, extras


def default_tag(add_baselines, flat="legacy"):
    return ("_withbase" if add_baselines else "") + ("_empflat" if flat == "empirical" else "")


def score_dataset(D, add_baselines=False, tag=None, windows=None, member_tag="", seed=1, flat="legacy",
                  verbose=True, **kw):
    """Load the member fits, build every ensemble and write
    results/<key><tag>_scores.csv and results/<key><tag>_ensembles.npz.
    tag defaults to '' (models only), '_withbase', or '_withbase_empflat' (empirical flat)."""
    if tag is None:
        tag = default_tag(add_baselines, flat)
    members = load_members(D, windows=windows, tag=member_tag)
    T, E = run_ensembles(D, members, add_baselines=add_baselines, windows=windows, seed=seed,
                         flat=flat, verbose=verbose, **kw)
    out = results_dir()
    T.to_csv(out / f"{D['key']}{tag}_scores.csv", index=False)
    np.savez(out / f"{D['key']}{tag}_ensembles.npz", **E)
    nfb = int(np.sum(np.any(E["distUsed"] == 1, axis=1))) if D["dist1"] == 2 else 0
    if verbose:
        if nfb:
            print(f"{nfb} window(s) used Poisson bootstrap noise for at least one model (factor <= 1).")
        print(f"Wrote {out / (D['key'] + tag + '_scores.csv')}")
    return T, E
