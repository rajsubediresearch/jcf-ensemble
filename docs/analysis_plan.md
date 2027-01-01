# JCF analysis plan: added datasets and simulation study

Written 12-Nov-2026, **before** any fits on the datasets below. This fixes the datasets, design, primary comparison and predictions in advance. Results are reported for every dataset listed here, whatever the outcome. Datasets are not added or dropped after results are seen, and any deviation from this plan is recorded in the change log at the end.

## 1. Why these datasets

The first round (NHSN flu, COVID-19 deaths) suggested a mechanism: forecast-skill weighting (λ < 1) gains when the members' relative skill **persists** from one forecast origin to the next, and gains little when the ranking changes, as near turning points and in irregular multi-wave dynamics. The added datasets cover the regimes in which that mechanism predicts different outcomes:

| Regime | Dataset key | Series | Windows |
|---|---|---|---|
| Recurrent seasonal | `ili_nat`, `ili_r2`, `ili_r6`, `ili_r10` | Weighted ILI (%), CDC ILINet as compiled by the FluSight Network, seasons 2010/11–2018/19, weeks 41–24; national and HHS Regions 2, 6 and 10 | 190 per location (9 seasons) |
| Single-wave outbreak | `ebola_sl` | Ebola, Sierra Leone 2014–15, confirmed cases by onset, 52 weeks | 41 |
| Single-wave outbreak | `mpox_us` | Mpox, USA 2022–23, 46 weeks | 35 |
| Single-wave outbreak | `measles_jal` | Measles, Jalisco 2025–26, 43 weeks | 32 |

Regions were chosen for variety before seeing any results:
- **Region 2 (NY/NJ):** a large population with a distinct seasonal timing.
- **Region 6 (South Central):** early and intense seasons.
- **Region 10 (Pacific Northwest):** a smaller population and noisier signal.

Remaining regions and other diseases are out of scope for this round.

**Design.**
- **Shared with round 1:** the same four growth models (GGM, GLM, RICH, GOMK), the same JCF rules, benchmarks and selection rules, with and without baselines as members, and scoring as in `jcf_score`.
- **ILI:** 12-week windows, 4-week horizon, weekly origins, least squares with normal errors (wILI is not a count). Windows never cross a season boundary. The first window of each season has no previous window and is excluded from the comparisons (`has_prev`).
- **Outbreaks:** 8-week windows because the series are short, 4-week horizon, weekly origins, least squares with negative-binomial bootstrap noise (Poisson fallback as in QDF).
- **Fits:** B = 300 bootstrap refits, 10 MultiStart points.

## 2. Primary comparison and predictions

**Primary comparison:** the geometric mean of the paired WIS ratio, JCF λ = 0 against λ = 1, at the longest horizon (h = 4), over windows with a previous window. It is tested with the Diebold–Mariano test with HAC variance and HLN correction (`jcf_dm_test`) on the log ratio, at two-sided α = 0.05.

**Secondary analyses:**
- every horizon
- the same comparison with baselines as members
- arithmetic mean WIS
- relative WIS against the flat baseline
- the selection rules
- coverage and WIS components
- the persistence analysis

**Predictions:**

- **P1 (recurrent seasonal, ILI).** As for NHSN flu, λ = 0 beats λ = 1: the ratio is below 1 at every horizon in at least 3 of the 4 locations, and significantly so (DM p < 0.05) for the national series.
- **P2 (single-wave outbreaks).** Rankings persist within the growth and decline phases but change near the single peak. Gains will be modest (ratio 0.90–1.00) and mostly not significant given 32–41 windows. Any gain will be concentrated in growth and decline windows.
- **P3 (mechanism, all datasets).** The window-level rank correlation between previous and current member skill is negatively correlated with the paired log WIS ratio (Spearman < 0) in every dataset. The gain is smaller in turning-point windows than in growth or decline windows.
- **P4 (baselines as members).** Including the baselines moves 95% coverage closer to nominal in every dataset. For ILI, JCF λ = 0 with baselines matches or beats the flat baseline (geometric relative WIS ≤ 1).

If a prediction fails, it is reported as failed. The mechanism (P3) is descriptive: grouping by whether the best member stayed best uses the outcome, and overlapping windows make the p-values optimistic.

## 3. Simulation study (draft design)

The empirical datasets cannot separate the candidate drivers of JCF's gain, so the simulation varies them directly. It has two tiers.

### Tier A: member-skill simulation (mechanism, cheap)

Forecasts are generated directly, with no model fitting, so the drivers can be varied on a grid with thousands of windows:

- **Truth:** a simulated incidence curve (for example, a seasonal SIRS trajectory) with negative-binomial observations.
- **Members k = 1..K:** predictive distributions centred on truth × exp(b_k(t)) with spread σ_k. Each member's log-bias follows an AR(1) process across forecast origins, b_k(t) = φ b_k(t−1) + ε_k(t), with ε ~ N(0, τ²).
  - **Persistence of skill ranking:** φ ∈ {0, 0.5, 0.8, 0.95}.
  - **Disagreement between members:** τ ∈ {0.05, 0.15, 0.3}.
  - **Over- or under-dispersion:** σ_k relative to the bias.
- **Calibration skill** comes from the same members over the calibration window, with the correlation ρ_cf ∈ {0, 0.5, 0.9} between in-sample and out-of-sample bias. This varies how informative calibration fit is about forecast skill.
- **Outputs:** the WIS ratio λ = 0 / λ = 1 and the optimal λ, as a function of (φ, τ, ρ_cf, noise). Prediction: the gain grows with φ and τ and shrinks with ρ_cf.
- **Cost:** seconds per scenario. Implemented as a standalone function using `jcf_weights` and `jcf_score`.

### Tier B: mechanistic epidemics with full fitting (realism)

| Scenario | Truth | Members' situation |
|---|---|---|
| B1 | Single wave from GLM (r = 0.8, p = 0.8, K varied) | The true model is in the panel |
| B2 | Single wave from SEIR | No member is correct |
| B3 | Recurrent seasonal SIRS with seasonal forcing, 3 seasons | Seasonal, like flu |
| B4 | SEIR with piecewise-changing R(t), 3 waves | Irregular multi-wave, like COVID |

- Negative-binomial observation noise at two levels (dispersion 5 and 50); 5 replicates per scenario, so 4 × 2 × 5 = 40 series.
- Weekly data, the ILI design (W = 12, H = 4, shift 1), the same members and rules.
- To keep compute manageable: B = 100 and 5 MultiStart points. A subset is also run at B = 300 to check that the weights and scores do not depend on B.
- Estimated cost: about 2,000 member fits at about 10 s each, roughly 6 h.

**Primary simulation summary:** the WIS ratio λ = 0 / λ = 1 by scenario and noise level, with across-replicate intervals. These are related to the realised ranking persistence and disagreement, using the same measures as `analyze_persistence`.

## 4. Run order and compute (empirical)

| Order | Datasets | Member fits | Approx. time at ~30 s per fit |
|---|---|---|---|
| 1 | `ebola_sl`, `mpox_us`, `measles_jal` | 432 | 3.5 h |
| 2 | `ili_nat` | 760 | 6.5 h |
| 3 | `ili_r6`, `ili_r2`, `ili_r10` | 2,280 | 19 h |

`run_new_datasets.m` runs a smoke test first (`SMOKE = true`: 3 windows per dataset, B = 10, separate output folder), then everything in this order. Each dataset's ensembles, summaries and persistence analysis run as soon as its fits finish. Runs can be restarted at any point.

## 5. Addendum (13-Nov-2026, written before any run): multi-week forecast-skill term

**Motivation.** In Tier A, forecast-only weighting lost its advantage with noisy observations. The likely cause is that its previous-forecast term is the WIS of a single observed step (s = 1), which is a noisy measure of skill. This addendum tests averaging that term over the last m forecast origins.

**Definition.** For window w, let F_{k}(w) be member k's previous-forecast WIS as defined in section 1 (its window w−1 forecast scored on the s steps observed at window w's origin). The m-week term is the mean of F_{k}(w), F_{k}(w−1), …, F_{k}(w−m+1), over the consecutive windows that have a previous window. When fewer than m are available (the start of a series or season), the available ones are averaged. Every term uses only data observed by window w's origin. JCF with this term:

S = λ · WIS^{cal} + (1 − λ) · mean_m(F)

**New rules:** `JCF-lam000-m2`, `JCF-lam000-m4`, `JCF-lam050-m2`, `JCF-lam050-m4`. All existing rules are unchanged; the existing JCF rules are the m = 1 case.

**Primary comparison:** the geometric mean WIS ratio of `JCF-lam000-m4` to `JCF-lam000` (m = 1) at the longest horizon, with the DM test as before.

**Predictions:**
- **A1 (Tier A, noisy data).** With NB size 5, φ ≥ 0.8 and τ = 0.30, λ = 0 with m = 4 has a lower WIS ratio against λ = 1 than λ = 0 with m = 1.
- **A2 (Tier A, precise data).** With NB size 50 and φ ≥ 0.8, m = 4 is within ±2% of m = 1. Older scores are slightly stale, but the data are already precise, so little changes either way.
- **E1 (empirical).** m = 4 improves on m = 1 (ratio below 1) for the noisiest series, Ebola Sierra Leone and measles Jalisco. It is within ±2% of m = 1 for ILI and NHSN flu.
- **E2 (empirical).** No pre-specified direction for COVID-19, where the ranking persists little.

These are run with the existing fits (rescoring only) and the existing Tier A seeds. The m = 1 results reproduce exactly.

## 6. Change log

| Date | Change | Reason |
|---|---|---|
| 12-Nov-2026 | Plan written | Before any fits on these datasets |
| 13-Nov-2026 | All round-2 runs completed; results against this plan in `round2_results.md` (MATLAB repository) | No deviations from the plan |
| 13-Nov-2026 | Simulation Tier A run as designed; results in `simA_results.md` (MATLAB repository) | φ and ρ parts of the prediction supported; τ acts as an amplifier, not a main effect; observation noise (not anticipated) removes the gain |
| 13-Nov-2026 | Addendum (section 5): multi-week forecast-skill term, written before running it | Follows from the Tier A noise finding |
| 13-Nov-2026 | Multi-week variant run as specified; results in `variant_m_results.md` (MATLAB repository) | A1, A2 supported; E1 not supported (averaging worse on real data); m = 1 retained |
| 28-Nov-2026 | Analysis moved to Python (this repository) on the current QuantDiffForecast toolbox (Python version, commit 8731b0e). All datasets and the Tier A simulation are re-run; the MATLAB results (toolbox of 9-Nov-2026) are superseded. Datasets, design, rules and predictions are unchanged | The current toolbox estimates the negative-binomial noise factor as the Pearson dispersion around the fitted curve and uses n − 1 observations with fixI0 = 1; both change results, so the pre-specified analysis is repeated as written |
| 29-Nov-2026 | Full Python run completed (all 77 steps OK); results against this plan in [`results.md`](results.md) | No deviations from the plan. P1–P4, A1, A2 and E1 conclusions unchanged; with the current toolbox the NB datasets' members are better calibrated and the flu and mpox gains are slightly smaller |
| 15-Dec-2026 | Toolbox updated to quantdiffforecast 2.2.0 (commit 3f0dc10); all members refitted and all analyses re-run. The flat baseline is fixed explicitly to the forecast-hub style baseline used so far (`flat_legacy`, identical to the former `flat`); the toolbox's new empirical flat baseline is added as a sensitivity analysis (`_withbase_empflat`) | Version 2.2.0 conditions on the fixed first observation in the fit and in the bootstrap and predictive draws, and tightens the ODE tolerances; checks on flu and measles windows gave the same AICc to 0.01. It also redefines the toolbox's default `flat` baseline; keeping the pre-specified baseline avoids a change in the comparisons that the plan did not anticipate |
| 16-Dec-2026 | Re-run with quantdiffforecast 2.2.0 completed (all 110 steps OK); [`results.md`](results.md) replaced with the new results and the empirical-flat sensitivity analysis | Conclusions unchanged: WIS ratios within 0.003 of the 29-Nov run; with the empirical flat baseline, lambda = 0 against lambda = 1 changes by at most 0.02 |
| 25-Dec-2026 | Toolbox updated to quantdiffforecast 2.3.1 (commit 7227b09); all members refitted and all analyses re-run (all 110 steps OK); [`results.md`](results.md) updated. Datasets, design, rules and predictions are unchanged | Version 2.3.1 no longer replaces a fitted value of exactly 0 by 0.001, which can change the optimizer's path. Conclusions unchanged: lambda = 0 against lambda = 1 changes by at most 0.002. Two statements about the 2.2.0 run are corrected: measles, models only, was significant at h = 2 (p = 0.046; now 0.051), and the 0.003 agreement with the 29-Nov run applies to JCF lambda = 0, not to every method (0.018) |
| 31-Dec-2026 | The R version (`r/`, toolbox `quantdiffforecast-r` 0.3.0) becomes the main analysis and the Python version the independent check. All members refitted in R with five random seeds; [`results.md`](results.md) now reports the R run and the Python results move to [`results_python.md`](results_python.md). Datasets, design, rules and predictions are unchanged | R runs in 26 minutes instead of 8 hours, which makes repeated runs possible, and it finds better fits in 7 of the 8 members where the two differ. Conclusions unchanged: lambda = 0 against lambda = 1 differs by at most 0.011. Measles, models only, is now below 0.05 at h = 1 to 3 in the main run (Python 0.051 to 0.078), but this depends on the seed |
