"""Fit and forecast every member model in every rolling window.

One quantdiffforecast.run_forecasting call per (window, model), so every window has
its own result. A (window, model) whose member file already exists is skipped, so an
interrupted run restarts where it stopped. Window w, model k (both 1-based) uses seed
seed + 1000*w + k, so results do not depend on run order or the number of workers.

Each member file members/<key>[tag]/<MODEL>-tstart-<ts>.npz holds what the
ensembles need: forecast2 ((W+H) x B*20 predictive draws, float32), AICc,
datalatest (rows tstart .. tstart+W+H-1), n (= W), the point estimate P, the
bootstrap noise actually used (dist1_boot, factor1; Poisson fallback = dist1_boot 1),
and the quantdiffforecast version and ODE profile that produced it.

A member fitted with another toolbox version is out of date: run_members refits it
and load_members refuses it, so results never mix toolbox versions silently.
"""
import time
import warnings

import numpy as np
import quantdiffforecast as q

from .datasets import options

QDF_VERSION = q.__version__
QDF_ODE_PROFILE = getattr(getattr(q, "core", None), "ODE_PROFILE_ID", "")
from .paths import logs_dir, members_dir


def member_path(D, model_key, ts, tag=""):
    return members_dir(D["key"], tag) / f"{model_key}-tstart-{ts}.npz"


def fit_one(D, model_key, w, k, B=None, numstartpoints=None, n_jobs=-1, seed=1):
    """Fit model k (1-based) in window w (1-based); return (member dict, seconds, warnings)."""
    ts = D["tstarts"][w - 1]
    opts = options(D, model_key, B=B, numstartpoints=numstartpoints,
                   output_dir=str(members_dir(D["key"]) / "_qdf"))
    t0 = time.time()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res = q.run_forecasting(opts, ts, ts, D["W"], D["H"], seed=seed + 1000 * w + k,
                                n_jobs=n_jobs, verbose=False, plot=False, save=False)
    dt = time.time() - t0
    win = res.windows[0]
    s = win.series[0]
    n, H = len(s.timevect1), D["H"]
    m = dict(forecast2=np.asarray(s.forecast2[:n + H], dtype=np.float32),
             AICc=float(win.AICc[0]), datalatest=np.asarray(s.datalatest[:n + H, :2], float), n=n,
             P=np.asarray(win.P, float), dist1_boot=int(win.noise["dist1_boot"]),
             factor1=float(win.noise["factor1"]), accepted=int(res.accepted_bootstrap),
             requested=int(res.requested_bootstrap), seconds=dt,
             qdf_version=QDF_VERSION, qdf_ode_profile=QDF_ODE_PROFILE)
    return m, dt, [str(c.message) for c in caught]


def save_member(path, m):
    np.savez_compressed(path, **m)


def member_version(path):
    """quantdiffforecast version recorded in a member file ('' if none)."""
    with np.load(path) as S:
        return str(S["qdf_version"]) if "qdf_version" in S.files else ""


def is_current(path):
    return path.exists() and member_version(path) == QDF_VERSION


def load_member(path):
    S = np.load(path)
    out = {k: S[k] for k in S.files}
    for k in ("AICc", "factor1", "seconds"):
        if k in out:
            out[k] = float(out[k])
    for k in ("n", "dist1_boot", "accepted", "requested"):
        if k in out:
            out[k] = int(out[k])
    for k in ("qdf_version", "qdf_ode_profile"):
        out[k] = str(out[k]) if k in out else ""
    out["forecast2"] = out["forecast2"].astype(float)
    return out


def run_members(D, windows=None, models=None, B=None, numstartpoints=None, n_jobs=-1, seed=1,
                overwrite=False, tag="", verbose=True):
    """Fit every (window, model) not yet on disk. windows are 1-based indices into D['tstarts']."""
    windows = range(1, len(D["tstarts"]) + 1) if windows is None else windows
    models = D["models"] if models is None else models
    windows, models = list(windows), list(models)
    log = logs_dir() / f"{D['key']}{tag}_members_warnings.log"
    if verbose:
        print(f"JCF members | {D['key']}{tag} | {len(windows)} windows x {len(models)} models | "
              f"W={D['W']} H={D['H']} shift={D['shift']} | B={D['B'] if B is None else B}")
    t_all, done, skipped, refit, secs = time.time(), 0, 0, 0, []
    for w in windows:
        ts = D["tstarts"][w - 1]
        for mk in models:
            k = D["models"].index(mk) + 1
            path = member_path(D, mk, ts, tag)
            if is_current(path) and not overwrite:
                skipped += 1
                continue
            refit += path.exists()
            m, dt, warns = fit_one(D, mk, w, k, B=B, numstartpoints=numstartpoints, n_jobs=n_jobs, seed=seed)
            save_member(path, m)
            done += 1
            secs.append(dt)
            if warns:
                with open(log, "a") as fh:
                    fh.write(f"==== {time.strftime('%Y-%m-%d %H:%M:%S')}  window {w} tstart {ts} "
                             f"model {mk}  ({len(warns)} warnings)\n")
                    fh.writelines(f"{x}\n" for x in warns)
            if verbose:
                fb = "  [Poisson fallback]" if D["dist1"] == 2 and m["dist1_boot"] == 1 else ""
                wn = f"  ({len(warns)} warnings logged)" if warns else ""
                print(f"  window {w:3d}/{len(D['tstarts'])} (tstart {ts:4d})  {mk:5s} {dt:6.1f} s"
                      f"   [elapsed {(time.time() - t_all) / 60:.1f} min]{fb}{wn}")
    total = time.time() - t_all
    if verbose:
        print(f"Done: {done} fits ({refit} replacing fits from another toolbox version), "
              f"{skipped} skipped (already on disk), {total / 60:.1f} min"
              + (f", mean {np.mean(secs):.1f} s per fit" if secs else ""))
    return dict(done=done, skipped=skipped, seconds=total)


def load_members(D, windows=None, tag=""):
    """members[w][model] for every window w (1-based) and model of the dataset."""
    windows = range(1, len(D["tstarts"]) + 1) if windows is None else windows
    out = {}
    for w in windows:
        ts = D["tstarts"][w - 1]
        out[w] = {}
        for mk in D["models"]:
            p = member_path(D, mk, ts, tag)
            if not p.exists():
                raise FileNotFoundError(f"Missing member (run the member fits first): {p}")
            v = member_version(p)
            if v != QDF_VERSION:
                raise RuntimeError(f"{p} was fitted with quantdiffforecast {v or '(unrecorded)'}, "
                                   f"but {QDF_VERSION} is installed. Refit it (run the member fits again).")
            out[w][mk] = load_member(p)
    return out
