"""Full pipeline for one dataset: member fits, then ensembles, summary and persistence
analysis for each variant. Each step is logged to results/logs/status.txt; a failing
step does not stop the others.

Variants (add_baselines, flat baseline):
    ""                    models only: primary comparison (relative WIS against the legacy flat)
    "_withbase"           legacy flat and trend baselines as members: secondary analysis
    "_withbase_empflat"   the same with the toolbox's empirical flat baseline: sensitivity
"""
import time
import traceback

from .datasets import dataset
from .ensembles import default_tag, score_dataset
from .members import run_members
from .paths import logs_dir
from .persistence import analyze_persistence
from .summarize import summarize


def _step(label, fn, status_file):
    t0 = time.time()
    print(f"\n========== [{time.strftime('%H:%M')}] {label} ==========")
    try:
        fn()
        msg = f"OK      {label:<38s} {(time.time() - t0) / 60:7.1f} min"
        ok = True
    except Exception as err:                       # keep going with the other steps
        traceback.print_exc()
        msg = f"FAILED  {label:<38s} {(time.time() - t0) / 60:7.1f} min  {err}"
        ok = False
    print(msg)
    with open(status_file, "a") as fh:
        fh.write(f"{time.strftime('%Y-%m-%d %H:%M')}  {msg}\n")
    return ok


def run_dataset(key, B=None, numstartpoints=None, windows=None, n_jobs=-1, seed=1, fit=True,
                variants=((False, "legacy"), (True, "legacy"), (True, "empirical")), plot=True,
                smoke=False):
    """Run everything for one dataset.

    smoke=True: 3 windows, B = 10, 3 start points, written under the tag '_smoke'
    (members/<key>_smoke/, results/<key>_smoke*_...), so a test never mixes with
    production results.
    """
    D = dataset(key)
    tag = ""
    if smoke:
        windows = windows or [1, 2, 3]
        B = 10 if B is None else B
        numstartpoints = 3 if numstartpoints is None else numstartpoints
        tag = "_smoke"
    status = logs_dir() / "status.txt"
    ok = True
    if fit:
        ok &= _step(f"{key}{tag}: members", lambda: run_members(
            D, windows=windows, B=B, numstartpoints=numstartpoints, n_jobs=n_jobs, seed=seed, tag=tag), status)
    for ab, flat in variants:
        t = tag + default_tag(ab, flat)
        lab = f"{key}{t}"
        ok &= _step(f"{lab}: ensembles", lambda ab=ab, t=t, flat=flat: score_dataset(
            D, add_baselines=ab, tag=t, windows=windows, member_tag=tag, seed=seed, flat=flat), status)
        ok &= _step(f"{lab}: summary", lambda t=t: summarize(D, tag=t, plot=plot), status)
        ok &= _step(f"{lab}: persistence", lambda t=t: analyze_persistence(D, tag=t, plot=plot), status)
    return ok
