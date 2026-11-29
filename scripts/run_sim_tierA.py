"""Tier A simulation grid (docs/analysis_plan.md, sections 3 and 5).

    python scripts/run_sim_tierA.py                       # 72 scenarios x 20 reps x 200 origins
    python scripts/run_sim_tierA.py --reps 3 --origins 60 --tag _quick
"""
import argparse
import time

from jcf.sim_tierA import run_grid

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--origins", type=int, default=200)
    ap.add_argument("--jobs", type=int, default=-1)
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    t0 = time.time()
    Raw, Sum = run_grid(reps=a.reps, n_orig=a.origins, n_jobs=a.jobs, tag=a.tag)
    print(Sum[["phi", "tau", "rho", "kNB", "median_ratio_lam0_lam1_h4", "lo95", "hi95"]].round(3).to_string(index=False))
    print(f"\nDone in {(time.time() - t0) / 60:.1f} min; results/sim_tierA{a.tag}_*.csv")
