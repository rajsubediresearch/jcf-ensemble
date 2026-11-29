"""Run the JCF pipeline for one or more datasets.

    python scripts/run_dataset.py ebola                  # full run (B = 300), all cores
    python scripts/run_dataset.py ebola flu --smoke      # 3 windows, B = 10, tag _smoke
    python scripts/run_dataset.py covid --jobs 10
    python scripts/run_dataset.py flu --no-fit           # re-score from the saved member fits
    python scripts/run_dataset.py all                    # every dataset in jcf.KEYS order

Member fits already on disk are skipped, so a stopped run can simply be restarted.
"""
import argparse
import time

import jcf

if __name__ == "__main__":            # required on macOS for parallel workers
    ap = argparse.ArgumentParser()
    ap.add_argument("keys", nargs="+", help=f"dataset keys or 'all' ({', '.join(jcf.KEYS)})")
    ap.add_argument("--smoke", action="store_true", help="3 windows, B = 10, 3 start points, tag _smoke")
    ap.add_argument("--B", type=int, default=None)
    ap.add_argument("--starts", type=int, default=None, help="optimizer start points (default: dataset value)")
    ap.add_argument("--windows", type=str, default=None, help="e.g. 1-20 or 1,5,9 (1-based)")
    ap.add_argument("--jobs", type=int, default=-1, help="parallel workers for the bootstrap (-1 = all cores)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--no-fit", action="store_true", help="skip the member fits; re-score only")
    ap.add_argument("--no-plot", action="store_true")
    a = ap.parse_args()

    keys = jcf.KEYS if a.keys == ["all"] else a.keys
    windows = None
    if a.windows:
        windows = []
        for part in a.windows.split(","):
            lo, _, hi = part.partition("-")
            windows += list(range(int(lo), int(hi or lo) + 1))
    t0 = time.time()
    for key in keys:
        jcf.run_dataset(key, B=a.B, numstartpoints=a.starts, windows=windows, n_jobs=a.jobs, seed=a.seed,
                        fit=not a.no_fit, plot=not a.no_plot, smoke=a.smoke)
    print(f"\nAll done in {(time.time() - t0) / 60:.1f} min. Step status: results/logs/status.txt")
