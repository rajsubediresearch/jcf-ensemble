# JCF results (Python, current QuantDiffForecast)

> **Superseded on 15-Dec-2026:** these are the results of the 29-Nov-2026 run with toolbox commit `8731b0e`. The analyses are being re-run with quantdiffforecast 2.2.0 (commit `3f0dc10`); see the change log in [`analysis_plan.md`](analysis_plan.md). This file will be replaced with the new results.

Run 28–29 Nov 2026 on a Mac mini M6 (`scripts/run_dataset.py all`, then `scripts/run_sim_tierA.py`). All 77 pipeline steps finished OK. The toolbox is `quantdiffforecast` at commit `8731b0e` (27 Nov 2026). The plan, with its datasets, comparisons and predictions, is [`analysis_plan.md`](analysis_plan.md); the change-log entry of 28 Nov 2026 records the move to Python and the reason for re-running.

**Run time.** 5,158 member fits (B = 300 each) took 6.0 hours, about 4 s per fit on average: flu 84 min, each ILI location 44–47 min, covid 34 min, covid42 31 min, each outbreak 8–11 min, ebola 1.4 min. Building and scoring all ensembles took under 10 minutes; the Tier A simulation took 3 minutes. For comparison, the Ebola fits took about 30 s each in the MATLAB version on the same machine.

**Definitions.** Unless stated otherwise:
- **WIS ratio** is the geometric mean, over windows with a previous window, of WIS(JCF λ = 0) / WIS(JCF λ = 1); below 1 means forecast-skill weighting is better.
- **p** is the Diebold–Mariano test with HAC variance and HLN correction on the log ratio.
- **Relative WIS** is the geometric mean of WIS / WIS(flat baseline).
- **"Models"** means the fitted models only; **"+ baselines"** means the flat and trend baselines are ensemble members too.
- **MATLAB** values are from the earlier implementation on the 9-Nov-2026 MATLAB toolbox, for comparison only.

Full tables: `results/<key>[_withbase]_summary.csv` and `_persistence_summary.csv`; window-level scores in `_scores.csv`.

## What changed from the MATLAB results

- **Normal-noise datasets (COVID, ILI): essentially nothing.** The WIS ratios agree with the MATLAB values to within 0.004, the p-values tell the same story, and relative WIS agrees to two decimals. This also confirms the Python pipeline end to end: independent code, independent random numbers, same results.
- **Negative-binomial datasets (flu, Ebola Sierra Leone, mpox, measles): the fitted members improved.** The toolbox now sets the NB noise from the Pearson dispersion around each model's fitted curve, instead of the variance-to-mean ratio of the binned data, which a trend inflates. Prediction intervals became narrower and better calibrated: for flu at h = 1, 95% coverage of the λ = 0 ensemble rose from 86% to 95% while the interval width fell by 10%. For mpox, interval widths fell by more than half and the models now beat the flat baseline clearly (relative WIS 0.49, was 0.88).
- **Because the members are better, reweighting them gains a little less.** Flu: λ = 0 against λ = 1 is 0.92–0.93 with models (MATLAB 0.90–0.91) and 0.80–0.85 with baselines (MATLAB 0.76–0.82); still highly significant. Mpox with baselines: 0.87–0.92 (MATLAB 0.77–0.82), no longer significant.
- **Poisson fallback** (factor ≤ 1) is now decided per model, not per window: no flu windows (MATLAB: one), and 2, 12 and 4 windows in Ebola Sierra Leone, mpox and measles, each for some of the models only.
- **The hindsight-best member** is the flat baseline in 8 of 10 datasets. In mpox it is now GLM, and in measles GOMK (MATLAB: flat and GLM).

## Round 1: flu and COVID-19

| Run | h | WIS ratio λ=0/λ=1 (MATLAB) | λ=0 better | p (DM) | leave-one-out range | rel. WIS λ=0 | λ=1 | EQUAL | AKAIKE | SELECT-PREV | 95% cov. λ=0 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Flu, + baselines | 1 | **0.80** (0.76) | 84% | <0.001 | 0.795–0.801 | 0.85 | 1.07 | 1.26 | 1.17 | 0.70 | 95% |
| Flu, + baselines | 4 | **0.85** (0.82) | 83% | <0.001 | 0.842–0.848 | 0.78 | 0.92 | 1.04 | 1.06 | 0.71 | 89% |
| Flu, models | 1 | **0.92** (0.90) | 69% | <0.001 | 0.919–0.924 | 1.20 | 1.31 | 1.58 | 1.17 | 1.07 | 95% |
| Flu, models | 4 | **0.93** (0.91) | 69% | <0.001 | 0.926–0.932 | 0.99 | 1.06 | 1.22 | 1.06 | 0.99 | 85% |
| COVID 90-day, + baselines | 7 | 1.02 (1.02) | 54% | 0.47 | 1.013–1.025 | 1.24 | 1.22 | 1.93 | 2.51 | 1.11 | 97% |
| COVID 90-day, + baselines | 30 | 0.98 (0.97) | 58% | 0.40 | 0.970–0.990 | 1.02 | 1.05 | 1.26 | 1.71 | 1.11 | 93% |
| COVID 90-day, models | 7 | **0.92** (0.93) | 66% | 0.007 | 0.918–0.930 | 2.39 | 2.59 | 2.89 | 2.51 | 2.08 | 90% |
| COVID 90-day, models | 30 | 0.94 (0.93) | 55% | 0.074 | 0.929–0.944 | 1.44 | 1.54 | 1.59 | 1.71 | 1.46 | 82% |
| COVID 42-day, + baselines | 7 | 1.02 (1.02) | 52% | 0.44 | 1.011–1.025 | 1.16 | 1.14 | 1.68 | 1.48 | 1.14 | 95% |
| COVID 42-day, + baselines | 30 | 1.00 (1.00) | 47% | 0.86 | 0.989–1.005 | 0.99 | 0.99 | 1.18 | 1.16 | 1.09 | 91% |
| COVID 42-day, models | 7 | 0.98 (0.98) | 53% | 0.47 | 0.976–0.989 | 1.75 | 1.78 | 2.44 | 1.48 | 1.57 | 84% |
| COVID 42-day, models | 30 | 1.02 (1.02) | 44% | 0.48 | 1.010–1.021 | 1.23 | 1.21 | 1.49 | 1.16 | 1.26 | 78% |

Flu has 232 scored windows and COVID 91.

- **Flu.** Forecast-skill weighting beats calibration-skill weighting at every horizon, in 69–84% of windows (p < 0.001). No single window drives it (leave-one-out ranges within ±0.004). With baselines as members, λ = 0 is 15–22% better than the flat baseline in geometric mean.
- **COVID, 90-day windows, models only.** λ = 0 lowers WIS by about 7% (p = 0.007 at h = 7, 0.07 at h = 30). All model-only ensembles lose to the flat baseline.
- **COVID with 42-day windows, or with baselines as members.** λ makes no detectable difference.

**Arithmetic means.** In flu with baselines at h = 4, λ = 0 beats the flat baseline by 22% in geometric mean but only 0.7% in arithmetic mean WIS (2,194 against 2,208; MATLAB 3%). The gains are in low and moderate incidence windows; at the peaks JCF is about as good as the flat baseline. `SELECT-PREV` again has the lowest geometric relative WIS (0.71) but the worst arithmetic mean (2,655) and 69% coverage: sharp but brittle.

## Round 2: pre-specified datasets

| Dataset | Windows | Models: ratio h = 1 / 2 / 3 / 4 | p at h = 1 / 4 | + baselines: ratio h = 1 / 4 | p at h = 1 / 4 |
|---|---|---|---|---|---|
| ILI national | 181 | 0.93 / 0.93 / 0.94 / 0.94 | <0.001 / <0.001 | 0.81 / 0.87 | <0.001 / <0.001 |
| ILI Region 2 | 181 | 0.94 / 0.95 / 0.97 / 0.98 | 0.001 / 0.13 | 0.87 / 0.93 | <0.001 / <0.001 |
| ILI Region 6 | 181 | 0.96 / 0.97 / 0.97 / 0.98 | 0.015 / 0.089 | 0.82 / 0.87 | <0.001 / <0.001 |
| ILI Region 10 | 181 | 0.97 / 0.97 / 0.97 / 0.97 | 0.004 / 0.004 | 0.93 / 0.94 | <0.001 / <0.001 |
| Ebola, Sierra Leone | 40 | 0.98 / 1.00 / 1.02 / 1.02 | 0.65 / 0.51 | 0.94 / 0.99 | 0.24 / 0.86 |
| Mpox, USA | 34 | 0.96 / 0.97 / 0.98 / 0.98 | 0.30 / 0.52 | 0.87 / 0.92 | 0.056 / 0.18 |
| Measles, Jalisco | 31 | 0.96 / 0.96 / 0.96 / 0.96 | 0.065 / 0.13 | 0.92 / 0.94 | 0.097 / 0.15 |

- The ILI rows match the MATLAB run to within 0.004. The outbreak rows changed with the NB noise (see above): Ebola now shows no gain beyond h = 1, mpox gains are smaller, measles gains are slightly larger, and none are significant.
- **Leave-one-out:** dropping any one window changes the ratio by at most 0.009 for ILI and 0.033 for the outbreaks.
- **Best λ at h = 4** (geometric mean): λ = 0 in 13 of 14 analyses; the exception is Ebola, models only, where all λ are within 2%.

### Predictions

**P1 (recurrent seasonal, ILI): supported.** Ratios are below 1 at every horizon in all 4 locations (0.93–0.98), and the national series is significant at every horizon (p < 0.001). Region 10 is significant at every horizon; Regions 2 and 6 at short horizons only (h = 4: p = 0.13 and 0.089). With baselines as members, all four locations are significant at every horizon (0.81–0.94).

**P2 (single-wave outbreaks): supported, with Ebola at the edge.** Models-only ratios are 0.96–1.02: modest, and none significant, as predicted. Ebola at h ≥ 3 (1.02) is just above the predicted 0.90–1.00. The gains sit in decline windows (0.94–1.02), not at turning points (0.99–1.11). With baselines the gains are larger (0.87–0.99) but not significant.

**P3 (mechanism): first part supported; second part supported against declines, not against growth.** In all 14 round-2 analyses (and all 20 including round 1):
- The window-level persistence of the members' ranking is negatively correlated with the paired log WIS ratio (Spearman −0.20 to −0.80).
- λ = 0 gains more when the previous best member stays best (ratio 0.75–0.96) than when the best changes (0.93–1.10).
- The gain at turning points is smaller than in decline windows.

The gain at turning points is smaller than in growth windows in only 7 of 12 round-2 analyses (mpox has no growth windows): in ILI, growth windows show little gain (models only 0.94–1.01). As planned, this is descriptive: grouping windows by whether the best member stayed best uses the outcome.

**P4 (baselines as members): coverage part not supported; ILI relative-WIS part supported at h = 4.**
- **Coverage** (λ = 0, h = 4, models → + baselines) moved closer to 95% in 4 of 7 datasets: Region 6 (89 → 93%), Region 10 (92 → 97%), Ebola (89 → 95%) and measles (88 → 94%). It moved away in national (95 → 98%), Region 2 (94 → 97%) and mpox (99 → 100%). Adding the baselines widens the intervals, which over-covers where the models were already near nominal.
- **ILI relative WIS** of JCF λ = 0 with baselines at h = 4: 0.85, 1.00, 0.89 and 0.89, so it matches or beats the flat baseline in all four locations. At h = 1 it is slightly worse (1.02–1.09).

## Multi-week forecast-skill term (analysis plan, section 5)

WIS ratio of λ = 0 with m = 4 to λ = 0 with m = 1 at the longest horizon (above 1 = averaging is worse); p is the DM test.

| Dataset | Models | p | + baselines | p |
|---|---|---|---|---|
| NHSN flu | 1.087 | <0.001 | 1.080 | <0.001 |
| ILI national | 1.088 | <0.001 | 1.092 | <0.001 |
| ILI Region 2 | 1.052 | <0.001 | 1.040 | <0.001 |
| ILI Region 6 | 1.045 | <0.001 | 1.066 | <0.001 |
| ILI Region 10 | 1.025 | 0.002 | 1.034 | <0.001 |
| Ebola, Sierra Leone | 1.004 | 0.89 | 1.024 | 0.49 |
| Mpox, USA | 1.032 | 0.44 | 1.057 | 0.32 |
| Measles, Jalisco | 1.025 | 0.29 | 1.040 | 0.15 |
| COVID 90-day | 1.068 | 0.002 | 1.049 | 0.044 |
| COVID 42-day | 1.027 | 0.15 | 1.022 | 0.34 |

m = 2 falls in between (1.01–1.04).

- **A1 (Tier A, noisy data, φ ≥ 0.8, τ = 0.30: m = 4 better than m = 1): supported.** Ratio 0.969, better in 98% of runs.
- **A2 (Tier A, precise data: within ±2%): supported.** 0.994–1.002.
- **E1 (averaging helps the noisiest series; within ±2% for ILI and flu): not supported.** Averaging did not help Ebola or measles (1.00–1.04, not significant) and was significantly worse for ILI and flu (2–9%).
- **E2 (COVID, no direction pre-specified):** averaging is worse (1.02–1.07; significant for the 90-day design).

The single-week term (m = 1) is retained, as in the MATLAB analysis: the most recent week is the most informative, and older scores are stale.

## Simulation, Tier A

72 scenarios × 20 replicates × 200 forecast origins (`results/sim_tierA_summary.csv`, `sim_tierA.png`). The Python run uses NumPy's random numbers, so no draw is shared with the MATLAB run. The 72 scenario medians still agree with MATLAB's to within 0.015 (correlation 0.99), so the conclusions are unchanged.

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

**Main effects** (geometric mean over all runs): ratio by φ is 1.023 → 1.013 → 1.003 → 0.996; by ρ 0.995 → 1.004 → 1.027; by noise 1.014 (NB 5) against 1.003 (NB 50).

**Against the prediction:**
- **φ: supported.** The gain grows with the persistence of member errors.
- **ρ: supported.** The gain shrinks as calibration fit becomes more informative.
- **τ: an amplifier, not a main effect.** Larger disagreement increases the effect in whichever direction φ and ρ point.
- **Observation noise:** with NB size 5, λ = 0 never beats λ = 1 (all medians 1.00–1.05). The one-step previous-forecast score is too noisy to reveal skill.
- **Persistence measure:** across all 1,440 runs, the realised rank correlation of previous and current member skill correlates with the log WIS ratio at Spearman −0.56 (MATLAB −0.58).

## Combined picture

Forecast-skill weighting (λ = 0) beats calibration-skill weighting (λ = 1) where the members' relative skill persists between forecast origins and the data are precise enough for one step to reveal it:
- **Recurrent seasonal data** (NHSN flu, ILI): consistent gains of 2–8% with models only and 6–20% with baselines.
- **Single-wave outbreaks:** small gains with models only (at most 4%; none for Ebola beyond h = 1), not significant.
- **Irregular multi-wave COVID-19:** a 7% gain with 90-day windows and models only; nothing otherwise.

The window-level persistence analysis supports this explanation in all 20 analyses, and the simulation reproduces it under control. With the current toolbox, the members are better calibrated, especially on count data, and the size of the reweighting gain is slightly smaller than in the MATLAB analysis. The direction and the pattern across datasets are unchanged.
