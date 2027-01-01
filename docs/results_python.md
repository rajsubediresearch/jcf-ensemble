# JCF results, Python version (independent check)

The main results are those of the R version, in [`results.md`](results.md). This page documents the Python run with the original QuantDiffForecast toolbox. Files named here are in `../results`.

Run 24–25 Dec 2026 on a Mac mini M6 (`scripts/run_dataset.py all`). All 110 pipeline steps finished OK. The toolbox is `quantdiffforecast` 2.3.1, commit `7227b09` (22 Dec 2026), and JCF is version 0.2.0. Every member fit records the toolbox version, and the ensembles refuse fits from any other version. The Tier A simulation does not use the toolbox; its results are from the 29-Nov-2026 run.

The plan, with its datasets, comparisons and predictions, is [`analysis_plan.md`](analysis_plan.md). Its change log records every change since it was written.

**Run time.** The 5,158 member fits (B = 300 each) took 8.2 hours, about 6 s per fit:

| Dataset | Time |
|---|---|
| flu | 114 min |
| each ILI location | 58–63 min |
| covid | 49 min |
| covid42 | 44 min |
| each outbreak | 12–14 min |
| ebola | 2 min |

Building and scoring all three ensemble variants took about 15 minutes.

**Definitions.** Unless stated otherwise:
- **WIS ratio** is the geometric mean, over windows with a previous window, of WIS(JCF λ = 0) / WIS(JCF λ = 1). Below 1 means forecast-skill weighting is better.
- **p** is the Diebold–Mariano test on the log ratio, with HAC variance and the HLN correction.
- **Relative WIS** is the geometric mean of WIS / WIS(flat baseline).
- **"Models"** means the fitted models only (the primary comparison).
- **"+ baselines"** means the flat and trend baselines are ensemble members too (secondary).

**The flat baseline** is the forecast-hub style one throughout (`flat_legacy`), except in the sensitivity analysis at the end.

Full tables are in `results/<key>[_withbase[_empflat]]_summary.csv` and `_persistence_summary.csv`, with window-level scores in `_scores.csv`.

## Changes from earlier runs

**From the 15–16 Dec 2026 run (toolbox 2.2.0, `3f0dc10`): no change in any conclusion.** The one relevant change in version 2.3.1 is that a fitted value of exactly 0 is no longer replaced by 0.001 in the least-squares objective. This can change the path the optimizer takes, and so the bootstrap draws of some fits. The likelihood changes in 2.3.1 do not apply, because JCF fits by least squares. Across every horizon in the 10 datasets:

| Largest change from 2.2.0 | JCF λ = 0 | Any method |
|---|---|---|
| WIS ratio against λ = 1 | 0.002 | 0.009 |
| Relative WIS | 0.002 | 0.011 |
| Mean 95% coverage (percentage points) | 0.2 | 1.5 |

- In the main analyses, 10 of 1,752 p-values (all methods and horizons, including the Ebola scenario 1 check) cross 0.05, in both directions.
- One of them is a λ = 0 result: measles, models only, h = 2, p = 0.051 (2.2.0: 0.046).
- The hindsight-best member is the same in every dataset.

**From the 29-Nov-2026 run (toolbox `8731b0e`) to 2.2.0: no change in any conclusion.** Version 2.2.0 conditions on the fixed first observation in the fit and in the draws, and tightens the ODE tolerances. WIS ratios for JCF λ = 0 changed by at most 0.003, and for any method by at most 0.018. The hindsight-best member in measles changed from GOMK to GLM.

**From the MATLAB version (toolbox of 9-Nov-2026), for the record:**
- **Normal-noise datasets (COVID, ILI): the same results.**
- **Negative-binomial datasets (flu, Ebola Sierra Leone, mpox, measles): better-calibrated members.**
  - Reason: the toolbox now sets the NB noise from the Pearson dispersion around each fitted curve, instead of the binned variance-to-mean ratio.
  - Effect on calibration: for flu at h = 1, 95% coverage rose from 86% to 95%.
  - Effect on mpox: the models now beat the flat baseline clearly (relative WIS 0.49, was 0.88).
  - Effect on JCF: the reweighting gain is slightly smaller. Flu λ = 0 against λ = 1 is 0.92–0.93 with models (MATLAB 0.90–0.91).
- **Poisson fallback** (factor ≤ 1) is now decided per model and window:
  - flu: none (MATLAB: one window)
  - Ebola Sierra Leone: 2 windows (4 model-windows)
  - mpox: 12 windows (14 model-windows)
  - measles: 4 windows (4 model-windows)

## Round 1: flu and COVID-19

| Run | h | WIS ratio λ=0/λ=1 | λ=0 better | p (DM) | leave-one-out range | rel. WIS λ=0 | λ=1 | EQUAL | AKAIKE | SELECT-PREV | 95% cov. λ=0 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Flu, + baselines | 1 | **0.80** | 84% | <0.001 | 0.795–0.801 | 0.85 | 1.07 | 1.26 | 1.17 | 0.69 | 95% |
| Flu, + baselines | 4 | **0.84** | 82% | <0.001 | 0.842–0.848 | 0.78 | 0.92 | 1.04 | 1.06 | 0.70 | 89% |
| Flu, models | 1 | **0.92** | 70% | <0.001 | 0.918–0.923 | 1.20 | 1.31 | 1.58 | 1.17 | 1.07 | 95% |
| Flu, models | 4 | **0.93** | 69% | <0.001 | 0.926–0.931 | 0.99 | 1.06 | 1.22 | 1.06 | 0.99 | 85% |
| COVID 90-day, + baselines | 7 | 1.02 | 54% | 0.47 | 1.013–1.025 | 1.24 | 1.22 | 1.93 | 2.51 | 1.11 | 97% |
| COVID 90-day, + baselines | 30 | 0.98 | 58% | 0.40 | 0.970–0.990 | 1.02 | 1.05 | 1.26 | 1.71 | 1.11 | 93% |
| COVID 90-day, models | 7 | **0.92** | 66% | 0.007 | 0.918–0.930 | 2.39 | 2.59 | 2.89 | 2.51 | 2.08 | 90% |
| COVID 90-day, models | 30 | 0.94 | 55% | 0.073 | 0.929–0.944 | 1.44 | 1.54 | 1.59 | 1.71 | 1.46 | 82% |
| COVID 42-day, + baselines | 7 | 1.02 | 52% | 0.44 | 1.012–1.025 | 1.16 | 1.14 | 1.67 | 1.48 | 1.14 | 95% |
| COVID 42-day, + baselines | 30 | 0.99 | 47% | 0.86 | 0.989–1.005 | 0.99 | 0.99 | 1.17 | 1.16 | 1.09 | 91% |
| COVID 42-day, models | 7 | 0.98 | 53% | 0.48 | 0.977–0.989 | 1.75 | 1.78 | 2.44 | 1.48 | 1.57 | 84% |
| COVID 42-day, models | 30 | 1.02 | 44% | 0.48 | 1.010–1.021 | 1.23 | 1.21 | 1.49 | 1.16 | 1.26 | 78% |

Flu has 232 scored windows and COVID 91.

- **Flu.** Forecast-skill weighting beats calibration-skill weighting at every horizon, in 69–84% of windows (p < 0.001). No single window drives this: leave-one-out ranges are within ±0.003. With baselines as members, λ = 0 is 15–22% better than the flat baseline in geometric mean.
- **COVID, 90-day windows, models only.** λ = 0 lowers WIS by about 7% (p = 0.007 at h = 7, p = 0.073 at h = 30). Every models-only ensemble loses to the flat baseline.
- **COVID with 42-day windows, or with baselines as members.** λ makes no detectable difference.

**Arithmetic means.** For flu with baselines at h = 4, λ = 0 beats the flat baseline by 22% in geometric mean but by only 0.8% in arithmetic mean WIS (2,190 against 2,208). The gains are in low- and moderate-incidence windows; at the peaks JCF is about as good as the flat baseline.

`SELECT-PREV` has the lowest geometric relative WIS (0.70) but the worst arithmetic mean (2,641) and only 69% coverage: it is sharp but brittle.

## Round 2: pre-specified datasets

| Dataset | Windows | Models: ratio h = 1 / 2 / 3 / 4 | p at h = 1 / 4 | + baselines: ratio h = 1 / 4 | p at h = 1 / 4 |
|---|---|---|---|---|---|
| ILI national | 181 | 0.93 / 0.93 / 0.94 / 0.94 | <0.001 / <0.001 | 0.81 / 0.87 | <0.001 / <0.001 |
| ILI Region 2 | 181 | 0.94 / 0.95 / 0.97 / 0.98 | 0.001 / 0.13 | 0.87 / 0.93 | <0.001 / <0.001 |
| ILI Region 6 | 181 | 0.96 / 0.97 / 0.97 / 0.97 | 0.015 / 0.088 | 0.82 / 0.87 | <0.001 / <0.001 |
| ILI Region 10 | 181 | 0.97 / 0.97 / 0.97 / 0.97 | 0.004 / 0.004 | 0.93 / 0.94 | <0.001 / <0.001 |
| Ebola, Sierra Leone | 40 | 0.99 / 1.00 / 1.02 / 1.02 | 0.69 / 0.49 | 0.94 / 0.99 | 0.24 / 0.86 |
| Mpox, USA | 34 | 0.96 / 0.97 / 0.98 / 0.98 | 0.31 / 0.53 | 0.87 / 0.92 | 0.060 / 0.18 |
| Measles, Jalisco | 31 | 0.96 / 0.96 / 0.96 / 0.96 | 0.057 / 0.12 | 0.92 / 0.94 | 0.098 / 0.15 |

- **Leave-one-out:** dropping any one window changes the ratio by at most 0.009 for ILI and 0.033 for the outbreaks.
- **Best λ at h = 4** (geometric mean): λ = 0 in 13 of 14 analyses. The exception is Ebola, models only, where λ = 1 is best and every λ is within 2%.

### Predictions

**P1 (recurrent seasonal, ILI): supported.**
- Models only: ratios are below 1 at every horizon in all 4 locations (0.93–0.98).
- The national series is significant at every horizon (p < 0.001), and so is Region 10.
- Regions 2 and 6 are significant at short horizons only (h = 4: p = 0.13 and 0.088).
- With baselines as members, all four locations are significant at every horizon (0.81–0.94).

**P2 (single-wave outbreaks): supported, with Ebola at the edge.**
- Models-only ratios are 0.96–1.02: modest, and none significant, as predicted. The closest is measles at h = 2 (p = 0.051). With toolbox 2.2.0 it was just below 0.05 (p = 0.046), which the earlier version of this document missed when it reported none as significant. It should be read as borderline.
- Ebola at h ≥ 3 (1.02) is just above the predicted range of 0.90–1.00.
- The gains are in decline windows (0.94–1.02), not at turning points (0.99–1.11).
- With baselines the gains are larger (0.87–0.99), but none are significant.

**P3 (mechanism): first part supported; second part supported against declines but not against growth.** In all 14 round-2 analyses, and all 20 including round 1:
- The window-level persistence of the members' ranking is negatively correlated with the paired log WIS ratio (Spearman −0.20 to −0.79).
- λ = 0 gains more when the previous best member stays best (ratio 0.75–0.96) than when the best member changes (0.93–1.10).
- The gain at turning points is smaller than in decline windows.

The gain at turning points is smaller than in growth windows in 9 of 12 round-2 analyses (mpox has no growth windows); in ILI, growth windows show little gain. As planned, this is descriptive only: grouping windows by whether the best member stayed best uses the outcome.

**P4 (baselines as members): the coverage part is not supported; the ILI relative-WIS part is supported at h = 4.**
- **Coverage** of λ = 0 at h = 4, going from models only to + baselines, moved closer to 95% in 4 of 7 datasets: Region 6 (89 → 93%), Region 10 (92 → 97%), Ebola (90 → 95%) and measles (88 → 94%). It moved away in national (95 → 98%), Region 2 (94 → 97%) and mpox (99 → 100%). Adding the baselines widens the intervals, which over-covers where the models were already near nominal.
- **ILI relative WIS** of JCF λ = 0 with baselines at h = 4 is 0.85, 1.00, 0.89 and 0.89, so it matches or beats the flat baseline in all four locations. At h = 1 it is slightly worse (1.02–1.09).

## Multi-week forecast-skill term (analysis plan, section 5)

WIS ratio of λ = 0 with m = 4 to λ = 0 with m = 1 at the longest horizon (above 1 means averaging is worse); p is the DM test.

| Dataset | Models | p | + baselines | p |
|---|---|---|---|---|
| NHSN flu | 1.087 | <0.001 | 1.080 | <0.001 |
| ILI national | 1.088 | <0.001 | 1.092 | <0.001 |
| ILI Region 2 | 1.050 | <0.001 | 1.039 | <0.001 |
| ILI Region 6 | 1.045 | <0.001 | 1.066 | <0.001 |
| ILI Region 10 | 1.024 | 0.003 | 1.034 | <0.001 |
| Ebola, Sierra Leone | 1.004 | 0.91 | 1.023 | 0.50 |
| Mpox, USA | 1.031 | 0.44 | 1.057 | 0.32 |
| Measles, Jalisco | 1.025 | 0.30 | 1.040 | 0.15 |
| COVID 90-day | 1.068 | 0.002 | 1.049 | 0.044 |
| COVID 42-day | 1.027 | 0.14 | 1.023 | 0.34 |

m = 2 falls in between (1.01–1.04).

- **A1 (Tier A, noisy data, φ ≥ 0.8, τ = 0.30: m = 4 better than m = 1): supported.** Ratio 0.969, better in 98% of runs.
- **A2 (Tier A, precise data: within ±2%): supported.** 0.994–1.002.
- **E1 (averaging helps the noisiest series; within ±2% for ILI and flu): not supported.** Averaging did not help Ebola or measles (1.00–1.04, not significant), and it was significantly worse for ILI and flu (2–9%).
- **E2 (COVID, no direction pre-specified):** averaging is worse (1.02–1.07; significant for the 90-day design).

The single-week term (m = 1) is retained: the most recent week is the most informative, and older scores are stale.

## Simulation, Tier A

72 scenarios × 20 replicates × 200 forecast origins (`results/sim_tierA_summary.csv`, `sim_tierA.png`; run of 29-Nov-2026; the simulation does not use the toolbox). It uses NumPy's random numbers, so no draw is shared with the earlier MATLAB run. Even so, the 72 scenario medians agree with MATLAB's to within 0.015 (correlation 0.99).

Median ratio λ = 0 / λ = 1 at h = 4 over 20 replicates:

| ρ | τ | NB 5: φ = 0 / 0.5 / 0.8 / 0.95 | NB 50: φ = 0 / 0.5 / 0.8 / 0.95 |
|---|---|---|---|
| 0 | 0.15 | 1.01 / 1.01 / 1.01 / 1.01 | 1.00 / 0.99 / 0.99 / 0.98 |
| 0 | 0.30 | 1.03 / 1.02 / 1.01 / 1.02 | 1.01 / 0.97 / **0.93** / **0.91** |
| 0.5 | 0.15 | 1.01 / 1.01 / 1.01 / 1.01 | 1.01 / 1.00 / 1.00 / 0.99 |
| 0.5 | 0.30 | 1.04 / 1.03 / 1.03 / 1.02 | 1.06 / 1.03 / 0.96 / 0.93 |
| 0.9 | 0.15 | 1.01 / 1.01 / 1.01 / 1.01 | 1.04 / 1.03 / 1.02 / 1.01 |
| 0.9 | 0.30 | 1.05 / 1.04 / 1.04 / 1.04 | **1.17** / 1.12 / 1.06 / 1.01 |

(τ = 0.05: every median is 1.00.)

**Main effects** (geometric mean over all runs):

| Factor | Ratio by level |
|---|---|
| φ (0 / 0.5 / 0.8 / 0.95) | 1.023 → 1.013 → 1.003 → 0.996 |
| ρ (0 / 0.5 / 0.9) | 0.995 → 1.004 → 1.027 |
| noise (NB 5 / NB 50) | 1.014 / 1.003 |

**Against the prediction:**
- **φ: supported.** The gain grows with the persistence of member errors.
- **ρ: supported.** The gain shrinks as the calibration fit becomes more informative.
- **τ: an amplifier, not a main effect.** Larger disagreement strengthens the effect in whichever direction φ and ρ point.
- **Observation noise:** with NB size 5, λ = 0 never beats λ = 1 (all medians 1.00–1.05). The one-step previous-forecast score is too noisy to reveal skill.
- **Persistence measure:** across all 1,440 runs, the realised rank correlation between previous and current member skill correlates with the log WIS ratio at Spearman −0.56.

## Sensitivity: the toolbox's empirical flat baseline

This analysis was added 15-Dec-2026 (see the change log). It repeats the "+ baselines" analysis with the toolbox's new empirical flat baseline (`_withbase_empflat`): the last value plus symmetric historical errors of the persistence forecast at each lead. The member fits and the trend baseline are unchanged.

This baseline needs 6 or more calibration points. Its one-step calibration term therefore rests on:

| Windows | One-step scores |
|---|---|
| 8-week outbreak windows | 2 |
| 12-week flu and ILI windows | 6 |
| COVID windows | 36–84 |

| Dataset | λ=0/λ=1, legacy flat | λ=0/λ=1, empirical flat | empirical / legacy flat WIS | JCF λ=0 ensemble, empirical / legacy | rel. WIS λ=0 (empirical / legacy denominator) |
|---|---|---|---|---|---|
| NHSN flu (h = 4) | 0.845 (p < 0.001) | 0.859 (p < 0.001) | 1.13 | 1.025 | 0.70 / 0.78 |
| ILI national | 0.869 (p < 0.001) | 0.889 (p < 0.001) | 1.16 | 1.048 | 0.77 / 0.85 |
| ILI Region 2 | 0.929 (p < 0.001) | 0.937 (p < 0.001) | 1.08 | 1.020 | 0.94 / 1.00 |
| ILI Region 6 | 0.867 (p < 0.001) | 0.883 (p < 0.001) | 1.15 | 1.035 | 0.80 / 0.89 |
| ILI Region 10 | 0.940 (p < 0.001) | 0.947 (p < 0.001) | 1.08 | 1.016 | 0.84 / 0.89 |
| COVID 90-day (h = 30) | 0.977 (p = 0.40) | 0.957 (p = 0.097) | 1.11 | 1.044 | 0.97 / 1.02 |
| COVID 42-day (h = 30) | 0.995 (p = 0.86) | 0.980 (p = 0.47) | 1.10 | 1.030 | 0.93 / 0.99 |
| Ebola, Sierra Leone | 0.993 (p = 0.86) | 1.002 (p = 0.94) | 1.09 | 1.012 | 0.89 / 0.96 |
| Mpox, USA | 0.916 (p = 0.18) | 0.906 (p = 0.13) | 1.21 | 1.027 | 0.35 / 0.41 |
| Measles, Jalisco | 0.936 (p = 0.15) | 0.933 (p = 0.13) | 1.07 | 1.008 | 0.63 / 0.67 |

Values are at h = 4 unless stated. "Empirical / legacy flat WIS" is the geometric-mean WIS of the empirical flat baseline relative to the legacy one; above 1 means the empirical one is worse.

- **The JCF conclusions do not depend on the flat baseline.** λ = 0 against λ = 1 changes by at most 0.02, with the same significance pattern in every dataset.
- **The empirical flat baseline is the weaker forecaster here:** its WIS is 7–21% higher than the legacy flat's in every dataset. That has three consequences:
  - With the empirical flat as a member, JCF ensembles are 1–5% worse.
  - Every method looks 5–15% better in relative WIS, because the denominator is larger. Relative-WIS values from the two baselines should therefore not be compared.
  - The hindsight-best member becomes GLM rather than the flat baseline in ILI national and Region 6. It was already GLM in mpox and measles.

## Combined picture

Forecast-skill weighting (λ = 0) beats calibration-skill weighting (λ = 1) where the members' relative skill persists between forecast origins and the data are precise enough for one step to reveal it:
- **Recurrent seasonal data** (NHSN flu, ILI): consistent gains, 2–8% with models only and 6–20% with baselines.
- **Single-wave outbreaks:** small gains with models only (at most 4%, none for Ebola beyond h = 1), not significant.
- **Irregular multi-wave COVID-19:** a 7% gain with 90-day windows and models only; nothing otherwise.

The window-level persistence analysis supports this explanation in all 20 analyses, and the simulation reproduces it under control. The results hold across the toolbox updates (`8731b0e` → 2.2.0 → 2.3.1) and across the choice of flat baseline.
