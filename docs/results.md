# JCF results

Main run: 31 Dec 2026, R version ([`r/`](../r)), toolbox `quantdiffforecast-r` 0.3.0, on a Mac mini M6. The 5,158 member fits (B = 300 each) and all scoring took 25.6 minutes. Every fit converged, and so did every bootstrap refit. The run was repeated with four other random seeds and compared with the Python version, which uses the original QuantDiffForecast toolbox ([`results_python.md`](results_python.md)).

The plan, with its datasets, comparisons and predictions, is [`analysis_plan.md`](analysis_plan.md). Its change log records every change since it was written.

**Definitions.** Unless stated otherwise:
- **WIS ratio** is the geometric mean, over windows with a previous window, of WIS(JCF λ = 0) / WIS(JCF λ = 1). Below 1 means forecast-skill weighting is better.
- **p** is the Diebold–Mariano test on the log ratio, with HAC variance and the HLN correction.
- **Relative WIS** is the geometric mean of WIS / WIS(flat baseline).
- **"Models"** means the fitted models only (the primary comparison).
- **"+ baselines"** means the flat and trend baselines are ensemble members too (secondary).

The flat baseline is the forecast-hub style one, except in the sensitivity analysis. Full tables are in `r/results/<key>[_withbase[_empflat]]_summary.csv` and `_persistence_summary.csv`.

## How stable are the results?

JCF λ = 0 against λ = 1 at the longest horizon. The range is over five runs with different random numbers.

| Dataset | Models: R, main run | R, range of 5 seeds | Python | + baselines: R, main run | R, range of 5 seeds | Python |
|---|---|---|---|---|---|---|
| NHSN flu | **0.924** | 0.924–0.927 | **0.928** | **0.843** | 0.842–0.844 | **0.845** |
| ILI national | **0.943** | 0.941–0.943 | **0.942** | **0.869** | 0.868–0.869 | **0.869** |
| ILI Region 2 | 0.973 | 0.972–0.973 | 0.976 | **0.926** | 0.925–0.927 | **0.929** |
| ILI Region 6 | 0.975 | 0.974–0.975 | 0.975 | **0.867** | 0.867–0.867 | **0.867** |
| ILI Region 10 | **0.965** | 0.965–0.965 | **0.967** | **0.938** | 0.938–0.938 | **0.940** |
| COVID-19, 90-day | 0.935 | 0.935–0.936 | 0.935 | 0.976 | 0.976–0.978 | 0.977 |
| COVID-19, 42-day | 1.017 | 1.017–1.018 | 1.017 | 0.995 | 0.995–0.996 | 0.995 |
| Ebola, Sierra Leone | 1.016 | 1.015–1.017 | 1.021 | 0.990 | 0.989–0.990 | 0.993 |
| Mpox, USA | 0.983 | 0.973–0.984 | 0.977 | 0.920 | 0.917–0.923 | 0.916 |
| Measles, Jalisco | 0.956 | 0.954–0.959 | 0.963 | 0.932 | 0.928–0.933 | 0.936 |

Bold: p < 0.05. At this horizon, bold entries are significant in all five runs and the others in none.

- **At every horizon**, the ratio varies by at most 0.012 between seeds, and R and Python differ by at most 0.011.
- **One result depends on the seed: measles, models only, at h = 1–3.** The ratio is stable (0.94–0.96), but p ranges from 0.01 to 0.09: significant in all five runs at h = 1, in four at h = 2 and h = 3, and in none of the Python horizons (0.051–0.078). It should be read as borderline. With baselines as members, measles at h = 3 is at the same edge (p = 0.049–0.073).
- **Mean WIS is less stable than the ratios for mpox:** it varies by up to 3.4% between seeds, mostly through the GLM in window 2.
- **Some other rules near 0.05 also change sides between seeds,** for example SELECT-PREV for flu, SELECT-CAL and AKAIKE for ILI Region 6, and SELECT-CAL for Region 2, all against λ = 1 with models only.

## Round 1: flu and COVID-19

| Run | h | WIS ratio λ=0/λ=1 | λ=0 better | p (DM) | leave-one-out range | rel. WIS λ=0 | λ=1 | EQUAL | AKAIKE | SELECT-PREV | 95% cov. λ=0 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Flu, + baselines | 1 | **0.79** | 84% | <0.001 | 0.791–0.798 | 0.85 | 1.07 | 1.26 | 1.17 | 0.70 | 94% |
| Flu, + baselines | 4 | **0.84** | 83% | <0.001 | 0.840–0.846 | 0.78 | 0.92 | 1.04 | 1.06 | 0.70 | 89% |
| Flu, models | 1 | **0.92** | 71% | <0.001 | 0.915–0.920 | 1.21 | 1.32 | 1.60 | 1.17 | 1.06 | 95% |
| Flu, models | 4 | **0.92** | 70% | <0.001 | 0.922–0.928 | 0.99 | 1.07 | 1.23 | 1.06 | 0.98 | 85% |
| COVID 90-day, + baselines | 7 | 1.02 | 55% | 0.47 | 1.013–1.025 | 1.24 | 1.22 | 1.93 | 2.51 | 1.11 | 97% |
| COVID 90-day, + baselines | 30 | 0.98 | 58% | 0.39 | 0.970–0.989 | 1.02 | 1.05 | 1.26 | 1.71 | 1.11 | 93% |
| COVID 90-day, models | 7 | **0.92** | 65% | 0.007 | 0.918–0.931 | 2.40 | 2.59 | 2.90 | 2.51 | 2.08 | 89% |
| COVID 90-day, models | 30 | 0.93 | 55% | 0.072 | 0.929–0.943 | 1.44 | 1.54 | 1.59 | 1.71 | 1.45 | 82% |
| COVID 42-day, + baselines | 7 | 1.02 | 51% | 0.45 | 1.011–1.025 | 1.16 | 1.14 | 1.68 | 1.49 | 1.14 | 95% |
| COVID 42-day, + baselines | 30 | 1.00 | 48% | 0.87 | 0.990–1.006 | 0.99 | 0.99 | 1.18 | 1.16 | 1.09 | 91% |
| COVID 42-day, models | 7 | 0.98 | 52% | 0.46 | 0.976–0.989 | 1.76 | 1.79 | 2.45 | 1.49 | 1.58 | 84% |
| COVID 42-day, models | 30 | 1.02 | 44% | 0.47 | 1.010–1.021 | 1.23 | 1.21 | 1.50 | 1.16 | 1.26 | 78% |

Flu has 232 scored windows and COVID 91.

- **Flu.** Forecast-skill weighting beats calibration-skill weighting at every horizon, in 70–86% of windows (p < 0.001). No single window drives this: leaving any one out changes the ratio by less than 0.005. With baselines as members, λ = 0 is 15–22% better than the flat baseline in geometric mean.
- **COVID, 90-day windows, models only.** λ = 0 lowers WIS by about 7% (p = 0.007 at h = 7, p = 0.072 at h = 30). Every models-only ensemble loses to the flat baseline.
- **COVID with 42-day windows, or with baselines as members.** λ makes no detectable difference.

**Arithmetic means.** For flu with baselines at h = 4, λ = 0 beats the flat baseline by 22% in geometric mean but by only 1.7% in arithmetic mean WIS (2,170 against 2,208). The gains are in low- and moderate-incidence windows; at the peaks JCF is about as good as the flat baseline.

`SELECT-PREV` has the lowest geometric relative WIS (0.70) but a much higher arithmetic mean (2,635) and only 69% coverage: it is sharp but brittle.

## Round 2: pre-specified datasets

| Dataset | Windows | Models: ratio h = 1 / 2 / 3 / 4 | p at h = 1 / 2 / 3 / 4 | + baselines: ratio h = 1 / 4 | p at h = 1 / 4 |
|---|---|---|---|---|---|
| ILI national | 181 | 0.93 / 0.94 / 0.94 / 0.94 | all <0.001 | 0.81 / 0.87 | <0.001 / <0.001 |
| ILI Region 2 | 181 | 0.94 / 0.95 / 0.96 / 0.97 | <0.001 / <0.001 / 0.017 / 0.074 | 0.87 / 0.93 | <0.001 / <0.001 |
| ILI Region 6 | 181 | 0.96 / 0.97 / 0.97 / 0.98 | 0.016 / 0.018 / 0.059 / 0.087 | 0.82 / 0.87 | <0.001 / <0.001 |
| ILI Region 10 | 181 | 0.97 / 0.97 / 0.97 / 0.97 | 0.003 / 0.002 / 0.005 / 0.004 | 0.92 / 0.94 | <0.001 / <0.001 |
| Ebola, Sierra Leone | 40 | 0.98 / 1.00 / 1.01 / 1.02 | 0.52 / 0.86 / 0.68 / 0.60 | 0.94 / 0.99 | 0.19 / 0.79 |
| Mpox, USA | 34 | 0.97 / 0.98 / 0.98 / 0.98 | 0.39 / 0.55 / 0.65 / 0.66 | 0.87 / 0.92 | 0.072 / 0.21 |
| Measles, Jalisco | 31 | 0.95 / 0.95 / 0.95 / 0.96 | 0.022 / 0.021 / 0.035 / 0.076 | 0.91 / 0.93 | 0.074 / 0.13 |

- **Leave-one-out at h = 4:** dropping any one window changes the ratio by at most 0.005 for ILI and 0.021 for the outbreaks.
- **Best λ at h = 4** (geometric mean): λ = 0 in 13 of 14 analyses. The exception is Ebola, models only, where λ = 1 is best and every λ is within 2%.

### Predictions

**P1 (recurrent seasonal, ILI): supported.**
- Models only: ratios are below 1 at every horizon in all 4 locations (0.93–0.98).
- The national series is significant at every horizon (p < 0.001), and so is Region 10 (p < 0.01).
- Region 2 is significant up to h = 3 and Region 6 up to h = 2 (h = 4: p = 0.074 and 0.087).
- With baselines as members, all four locations are significant at every horizon (0.81–0.94).

**P2 (single-wave outbreaks): supported, with Ebola and measles at the edge.**
- Models-only ratios are 0.95–1.02: modest, and mostly not significant, as predicted. Measles is below 0.05 at h = 1–3, but this depends on the seed (see above).
- Ebola at h ≥ 3 (1.01–1.02) is just above the predicted range of 0.90–1.00.
- At h = 4, models only, the gains are in decline and growth windows (0.93–1.02), not at turning points (0.99–1.15).
- With baselines the gains are larger (0.87–0.99), but none are significant.

**P3 (mechanism): first part supported; second part supported against declines but not against growth.** In all 14 round-2 analyses, and all 20 including round 1:
- The window-level persistence of the members' ranking is negatively correlated with the paired log WIS ratio (Spearman −0.23 to −0.81).
- λ = 0 gains more when the previous best member stays best (ratio 0.75–0.96) than when the best member changes (0.91–1.13).
- The gain at turning points is smaller than in decline windows.

The gain at turning points is smaller than in growth windows in 9 of 12 round-2 analyses (mpox has no growth windows). As planned, this is descriptive only: grouping windows by whether the best member stayed best uses the outcome.

**P4 (baselines as members): the coverage part is not supported; the ILI relative-WIS part is supported at h = 4.**
- **Coverage** of λ = 0 at h = 4, going from models only to + baselines, moved closer to 95% in 4 of 7 datasets: Region 6 (89 → 93%), Region 10 (92 → 97%), Ebola (90 → 95%) and measles (88 → 94%). It moved away in national (95 → 98%), Region 2 (94 → 97%) and mpox (99 → 100%). Adding the baselines widens the intervals, which over-covers where the models were already near nominal.
- **ILI relative WIS** of JCF λ = 0 with baselines at h = 4 is 0.85, 0.99, 0.89 and 0.89, so it matches or beats the flat baseline in all four locations. At h = 1 it is slightly worse (1.02–1.09).

## Multi-week forecast-skill term (analysis plan, section 5)

WIS ratio of λ = 0 with m = 4 to λ = 0 with m = 1 at the longest horizon (above 1 means averaging is worse); p is the DM test.

| Dataset | Models | p | + baselines | p |
|---|---|---|---|---|
| NHSN flu | 1.089 | <0.001 | 1.081 | <0.001 |
| ILI national | 1.086 | <0.001 | 1.091 | <0.001 |
| ILI Region 2 | 1.052 | <0.001 | 1.040 | <0.001 |
| ILI Region 6 | 1.044 | <0.001 | 1.066 | <0.001 |
| ILI Region 10 | 1.025 | 0.003 | 1.034 | <0.001 |
| Ebola, Sierra Leone | 1.006 | 0.83 | 1.025 | 0.46 |
| Mpox, USA | 1.029 | 0.48 | 1.055 | 0.35 |
| Measles, Jalisco | 1.029 | 0.20 | 1.040 | 0.13 |
| COVID 90-day | 1.069 | 0.002 | 1.049 | 0.043 |
| COVID 42-day | 1.027 | 0.16 | 1.022 | 0.35 |

m = 2 falls in between (1.01–1.04), except for Ebola with models only, where both are within 1%.

- **A1 (Tier A, noisy data, φ ≥ 0.8, τ = 0.30: m = 4 better than m = 1): supported.** Ratio 0.968, better in 99% of runs.
- **A2 (Tier A, precise data: within ±2%): supported.** Scenario medians 0.986–1.012.
- **E1 (averaging helps the noisiest series; within ±2% for ILI and flu): not supported.** Averaging did not help Ebola or measles (1.01–1.04, not significant), and it was significantly worse for ILI and flu (2–9%).
- **E2 (COVID, no direction pre-specified):** averaging is worse (1.02–1.07; significant for the 90-day design).

The single-week term (m = 1) is retained: the most recent week is the most informative, and older scores are stale.

## Simulation, Tier A

72 scenarios × 20 replicates × 200 forecast origins (`r/results/sim_tierA_summary.csv`, `sim_tierA.pdf`). The simulation does not use the toolbox. The random numbers differ from those of the Python run, yet the 72 scenario medians agree to within 0.019 (correlation 0.99). With the same random numbers the two versions give the same results.

Median ratio λ = 0 / λ = 1 at h = 4 over 20 replicates:

| ρ | τ | NB 5: φ = 0 / 0.5 / 0.8 / 0.95 | NB 50: φ = 0 / 0.5 / 0.8 / 0.95 |
|---|---|---|---|
| 0 | 0.15 | 1.01 / 1.01 / 1.01 / 1.01 | 1.00 / 1.00 / 0.99 / 0.99 |
| 0 | 0.30 | 1.03 / 1.02 / 1.01 / 1.04 | 1.02 / 0.97 / 0.92 / 0.89 |
| 0.5 | 0.15 | 1.01 / 1.01 / 1.01 / 1.01 | 1.01 / 1.01 / 0.99 / 0.99 |
| 0.5 | 0.30 | 1.03 / 1.03 / 1.02 / 1.03 | 1.06 / 1.03 / 0.96 / 0.92 |
| 0.9 | 0.15 | 1.01 / 1.01 / 1.01 / 1.01 | 1.04 / 1.03 / 1.02 / 1.01 |
| 0.9 | 0.30 | 1.05 / 1.04 / 1.04 / 1.05 | 1.17 / 1.12 / 1.05 / 1.02 |

(τ = 0.05: every median is 1.00.)

**Main effects** (geometric mean over all runs):

| Factor | Ratio by level |
|---|---|
| φ (0 / 0.5 / 0.8 / 0.95) | 1.023 → 1.014 → 1.002 → 0.997 |
| ρ (0 / 0.5 / 0.9) | 0.995 → 1.005 → 1.028 |
| noise (NB 5 / NB 50) | 1.014 / 1.004 |

**Against the prediction:**
- **φ: supported.** The gain grows with the persistence of member errors.
- **ρ: supported.** The gain shrinks as the calibration fit becomes more informative.
- **τ: an amplifier, not a main effect.** Larger disagreement strengthens the effect in whichever direction φ and ρ point.
- **Observation noise:** with NB size 5, λ = 0 never beats λ = 1 (all medians 1.00–1.05). The one-step previous-forecast score is too noisy to reveal skill.
- **Persistence measure:** across all 1,440 runs, the realised rank correlation between previous and current member skill correlates with the log WIS ratio at Spearman −0.55.

## Sensitivity: the empirical flat baseline

The "+ baselines" analysis repeated with the empirical flat baseline of QuantDiffForecast 2.2.0 and later (`_withbase_empflat`): the last value plus symmetric historical errors of the persistence forecast at each lead. The member fits and the trend baseline are unchanged. It needs 6 or more calibration points, so its one-step calibration term rests on only 2 scores in the 8-week outbreak windows, 6 in the 12-week flu and ILI windows, and 36–84 for COVID.

| Dataset | λ=0/λ=1, hub-style flat | λ=0/λ=1, empirical flat | empirical / hub-style flat WIS | JCF λ=0 ensemble, empirical / hub-style | rel. WIS λ=0 (empirical / hub-style denominator) |
|---|---|---|---|---|---|
| NHSN flu (h = 4) | 0.843 (p < 0.001) | 0.857 (p < 0.001) | 1.13 | 1.024 | 0.70 / 0.78 |
| ILI national | 0.869 (p < 0.001) | 0.889 (p < 0.001) | 1.16 | 1.048 | 0.77 / 0.85 |
| ILI Region 2 | 0.926 (p < 0.001) | 0.935 (p < 0.001) | 1.08 | 1.020 | 0.93 / 0.99 |
| ILI Region 6 | 0.867 (p < 0.001) | 0.883 (p < 0.001) | 1.15 | 1.035 | 0.80 / 0.89 |
| ILI Region 10 | 0.938 (p < 0.001) | 0.944 (p < 0.001) | 1.08 | 1.016 | 0.84 / 0.89 |
| COVID 90-day (h = 30) | 0.976 (p = 0.39) | 0.957 (p = 0.093) | 1.11 | 1.044 | 0.97 / 1.02 |
| COVID 42-day (h = 30) | 0.995 (p = 0.87) | 0.981 (p = 0.48) | 1.10 | 1.030 | 0.93 / 0.99 |
| Ebola, Sierra Leone | 0.990 (p = 0.79) | 0.999 (p = 0.98) | 1.09 | 1.013 | 0.89 / 0.96 |
| Mpox, USA | 0.920 (p = 0.21) | 0.910 (p = 0.17) | 1.21 | 1.027 | 0.35 / 0.42 |
| Measles, Jalisco | 0.932 (p = 0.13) | 0.929 (p = 0.11) | 1.07 | 1.008 | 0.63 / 0.67 |

Values are at h = 4 unless stated.

- **The JCF conclusions do not depend on the flat baseline.** λ = 0 against λ = 1 changes by at most 0.02, with the same significance pattern in every dataset.
- **The empirical flat baseline is the weaker forecaster here:** its WIS is 7–21% higher in every dataset. JCF ensembles that include it are 1–5% worse, and relative WIS looks better because the denominator is larger. Relative-WIS values from the two baselines should therefore not be compared.

## Combined picture

Forecast-skill weighting (λ = 0) beats calibration-skill weighting (λ = 1) where the members' relative skill persists between forecast origins and the data are precise enough for one step to reveal it:
- **Recurrent seasonal data** (NHSN flu, ILI): consistent gains, 2–8% with models only and 6–21% with baselines.
- **Single-wave outbreaks:** small gains with models only (up to about 5%, none for Ebola beyond h = 1), at most borderline significant.
- **Irregular multi-wave COVID-19:** a 7% gain with 90-day windows and models only; nothing otherwise.

The window-level persistence analysis supports this explanation in all 20 analyses, and the simulation reproduces it under control. The results hold across five random seeds, two separately written programs and two flat baselines.
