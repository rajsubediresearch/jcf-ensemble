"""Build the ILINet and outbreak input series for JCF (run once; outputs go to data/).

Usage:
    python prepare_new_datasets.py <fsn_scores_dir> <outbreak_dir> <out_dir>

<fsn_scores_dir>  scores/ folder of github.com/FluSightNetwork/cdc-flusight-ensemble
                  (needs zoltar_truths_all_seasons.csv)
<outbreak_dir>    folder holding ebola-sierraleone-2014-weekly.txt, mpox-usa-2022-weekly.txt
                  and measles-jalisco-2025-weekly.txt (JCF-project-8280 input/ folder)
<out_dir>         repository data/ folder

ILINet (weighted ILI, %): the FluSight Network truth file gives, for every forecast week
(timezero) of seasons 2010/11-2018/19 and every location, the observed wILI 1-4 weeks
ahead. The weekly series is rebuilt as value(date = timezero + 7k days) = "k wk ahead"
truth; every date reached by several (timezero, k) pairs must agree, which is checked.
Each season gives one contiguous block of weeks (epiweek 41 to 24 of the next year,
33-34 weeks). Seasons are stacked in one file whose time column is the row index
(0..N-1): rolling windows never cross a season boundary (see jcf_datasets.m), so rows
are consecutive weeks inside every window.

Outbreaks: copied unchanged (sources documented in the README).
"""
import sys, os, shutil
import numpy as np, pandas as pd

LOCS = {"US National": "nat", "HHS Region 2": "r2", "HHS Region 6": "r6", "HHS Region 10": "r10"}

def build_ili(scores_dir, out_dir):
    z = pd.read_csv(os.path.join(scores_dir, "zoltar_truths_all_seasons.csv"))
    z = z[z.target.str.endswith("wk ahead")].copy()
    z["k"] = z.target.str.extract(r"(\d)").astype(int)
    z["tz"] = pd.to_datetime(z.timezero.astype(str), format="%Y%m%d")
    z["date"] = z.tz + pd.to_timedelta(7 * z.k, unit="D")
    # season of the forecast week: weeks from October on belong to the season starting that year
    z["season"] = np.where(z.tz.dt.month >= 8, z.tz.dt.year, z.tz.dt.year - 1)
    blocks_report = []
    for loc, key in LOCS.items():
        d = z[z.location == loc]
        g = d.groupby(["season", "date"]).value
        bad = (g.max() - g.min()).abs() > 1e-9
        if bad.any():
            raise ValueError(f"{loc}: inconsistent truth values for {bad.sum()} dates")
        s = g.first().reset_index().sort_values(["season", "date"])
        # each season block must be consecutive weeks
        for se, b in s.groupby("season"):
            gaps = b.date.diff().dt.days.dropna()
            if not (gaps == 7).all():
                raise ValueError(f"{loc} {se}: non-weekly dates in block")
        s = s.reset_index(drop=True)
        s["t"] = np.arange(len(s))
        s["row"] = s.t + 1
        np.savetxt(os.path.join(out_dir, f"ili-{key}-weekly.txt"), np.c_[s.t, s.value], fmt=["%d", "%.1f"], delimiter="\t")
        s.rename(columns={"value": "wili"})[["t", "date", "season", "wili"]].to_csv(
            os.path.join(out_dir, f"ili-{key}-weekly_dates.csv"), index=False)
        blocks = s.groupby("season").row.agg(["min", "max"]).reset_index()
        blocks_report.append((key, blocks))
        print(f"{loc:13s} -> ili-{key}-weekly.txt  {len(s)} weeks, {s.season.nunique()} seasons, "
              f"wILI {s.value.min():.1f}-{s.value.max():.1f}%")
    # all locations share the same calendar, so the season blocks must coincide
    ref = blocks_report[0][1]
    for key, b in blocks_report[1:]:
        if not b.equals(ref):
            raise ValueError(f"season blocks differ for {key}")
    print("season blocks (1-based rows):", list(zip(ref["min"], ref["max"])))
    return ref

def copy_outbreaks(src, out_dir):
    for f in ["ebola-sierraleone-2014-weekly.txt", "mpox-usa-2022-weekly.txt", "measles-jalisco-2025-weekly.txt"]:
        shutil.copyfile(os.path.join(src, f), os.path.join(out_dir, f))
        y = np.loadtxt(os.path.join(out_dir, f))
        print(f"{f}: {len(y)} weeks, peak {y[:, 1].max():.0f} in week {int(y[y[:, 1].argmax(), 0])}")

if __name__ == "__main__":
    scores_dir, outbreak_dir, out_dir = sys.argv[1:4]
    build_ili(scores_dir, out_dir)
    copy_outbreaks(outbreak_dir, out_dir)
