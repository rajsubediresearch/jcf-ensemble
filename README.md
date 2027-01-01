# JCF: Joint Calibration–Forecast ensemble weighting

Raj Subedi and Gerardo Chowell, Georgia State University School of Public Health.

JCF weights the members of a linear-pool ensemble by combining two kinds of skill: how well each member fits the **current** calibration window, and how well it **forecast** in the previous window. This repository holds the weighting rule, the dataset designs, the scripts that fit, combine and score the members, the summaries and the simulation study.

- **Main analysis: R**, in [`r/`](r). The member models are fitted with [quantdiffforecast-r](https://github.com/rajsubediresearch/quantdiffforecast-r), an R version of [QuantDiffForecast](https://github.com/gchowell/QuantDiffForecast-Toolbox).
- **Independent check: Python**, in [`src/jcf/`](src/jcf), with the original QuantDiffForecast toolbox. Both versions share the data and the designs, and give the same conclusions in every dataset.

## Method

For member $`i`$ in window $`w`$, let $`\mathrm{WIS}^{cal}_{i,w}`$ be its mean weighted interval score over the calibration window, and $`\mathrm{WIS}^{obs}_{i,w-1}`$ the mean WIS of its window $`w-1`$ forecast over the steps that **are already observed at window $`w`$'s forecast origin**. Then

```math
S_{i,w} = \lambda\,\mathrm{WIS}^{cal}_{i,w} + (1-\lambda)\,\mathrm{WIS}^{obs}_{i,w-1}, \qquad \omega_{i,w} = \frac{1/S_{i,w}}{\sum_j 1/S_{j,w}}.
```

- **λ = 1** is inverse calibration-WIS weighting (`ensemble_weights` type 2 in QuantDiffForecast); **λ = 0** weights by recent forecast skill only.
- **No future data.** Origins are closer together than the horizon (shift $`s`$ < $`H`$), so only the first $`s`$ steps of the previous forecast are observed at the next origin; JCF scores the previous forecast over those steps only.
- **Windows without a previous window** (the first window, and the first window of each season for ILI) use calibration-only weighting and are excluded from every summary (`has_prev = 0`).
- **JCF-len** sets λ = W/(W+s), weighting every calibration point and every observed forecast point equally. **JCF-lamXXX-mM** averages the previous-forecast term over the last M windows ([`docs/analysis_plan.md`](docs/analysis_plan.md), section 5).

**Rules compared** (all use only information available at the forecast origin): `EQUAL`, `AKAIKE` (fitted models only), `SELECT-CAL`, `SELECT-AICC`, `SELECT-PREV`, `JCF-lam000` … `JCF-lam100`, `JCF-len` and the multi-week variants. The best single member in hindsight is flagged as a reference, not an operational strategy.

**Baselines as members.** In the `_withbase` runs, the flat and log-linear trend baselines (`baseline_forecast`) are ensemble members too. They have no in-sample fit, so their calibration term is their mean one-step-ahead WIS within the calibration window. Akaike weights cover the fitted models only.

**Flat baseline.** The main analyses use the forecast-hub style flat baseline: the last value plus sums of resampled, symmetrised past one-step changes (`baseline_forecast(..., "flat_legacy")`, the original toolbox's `flat` before version 2.2.0). It is also the denominator of every relative WIS. Since version 2.2.0 the toolbox's default `flat` is an empirical baseline: the last value plus symmetric historical errors of the persistence forecast at each lead. It needs at least 6 calibration points (with 8-week windows its one-step calibration term rests on 2 steps). It is reported as a sensitivity analysis (`_withbase_empflat`). The baseline type is set explicitly in the code, so a toolbox change cannot switch it silently.

**Scoring.** Members, baselines and ensembles are all scored by one routine (`r/R/score.R`, `jcf.score`) from the exact quantiles of the weighted empirical predictive distribution, $`Q(p) = \inf\{x : F(x) \ge p\}`$. For an ensemble, $`F`$ is the exact linear pool of the members' draws, so scoring adds no Monte Carlo noise. Quantile levels and weights are those of the toolbox's WIS (α = 0.02, 0.05, 0.1, …, 0.9). Each member contributes the toolbox's predictive draws: B = 300 bootstrap refits × 20 observation-noise draws = 6,000 per member and window. Reported at every horizon h as means over forecast steps 1..h: WIS and its dispersion / underprediction / overprediction components (Bracher et al. 2021), MAE of the median, 95% coverage and width, and WIS relative to the flat baseline.

**Comparisons.** Methods are compared with λ = 1 window by window on the log WIS ratio, with a Diebold–Mariano test using a HAC (Bartlett) variance and the Harvey–Leybourne–Newbold correction, lag $`L = \max(\lceil h/s \rceil - 1, \lfloor 4 (n/100)^{2/9} \rfloor)`$. The Wilcoxon signed-rank p-value is also reported but treats windows as independent. Each window is left out in turn as an influence check (`loo_*` columns).

**Ranking persistence** (`r/R/persistence.R`, `jcf.analyze_persistence`): for each window, whether the member that forecast best on the previous window's observed steps is still best, the Spearman correlation between the two, the epidemic phase (growth, turning point, decline) and the paired gain log(WIS λ=0 / WIS λ=1). Descriptive only.

## Datasets

| Key | Series | W | H | Shift | Windows | Models | Bootstrap noise |
|---|---|---|---|---|---|---|---|
| `flu` | US influenza hospital admissions (NHSN), weekly, Feb 2022 – Oct 2026 | 12 | 4 | 1 | 233 | GGM, GLM, RICH, GOMK | negative binomial* |
| `covid` | US COVID-19 deaths, daily 7-day mean, Feb 2020 – May 2022 | 90 | 30 | 7 | 92 | GGM, GLM, RICH, GOMK | normal |
| `covid42` | same, 42-day windows, same origins | 42 | 30 | 7 | 92 | GGM, GLM, RICH, GOMK | normal |
| `ebola` | simulated Ebola scenario 1, weekly (pipeline check) | 20 | 4 | 4 | 6 | GLM, RICH, GOMK | normal |
| `ili_nat`, `ili_r2`, `ili_r6`, `ili_r10` | weighted ILI (%), national and HHS Regions 2, 6, 10, seasons 2010/11–2018/19 | 12 | 4 | 1 | 190 each | GGM, GLM, RICH, GOMK | normal |
| `ebola_sl` | Ebola, Sierra Leone 2014–15, weekly | 8 | 4 | 1 | 41 | GGM, GLM, RICH, GOMK | negative binomial* |
| `mpox_us` | Mpox, USA 2022–23, weekly | 8 | 4 | 1 | 35 | GGM, GLM, RICH, GOMK | negative binomial* |
| `measles_jal` | Measles, Jalisco (Mexico) 2025–26, weekly | 8 | 4 | 1 | 32 | GGM, GLM, RICH, GOMK | negative binomial* |

All members are fitted by least squares (`method1 = 0`) to incidence (the increments of the cumulative state), with the first observation fixed as the initial value (`fixI0 = 1`), 10 start points (20 for `ebola`) and B = 300. Window w, model k uses seed `s + 1000·w + k` (s = 1 in the main run), so results do not depend on run order or the number of workers. Bounds per dataset and model are in `r/R/datasets.R` and `src/jcf/datasets.py`.

\* **Negative binomial** (`dist1 = 2`): bootstrap and predictive noise with VAR = factor × mean, where factor is the Pearson dispersion of the window's data around the fitted curve (`estimate_pearson_dispersion` in QuantDiffForecast). A window with factor ≤ 1 falls back to Poisson noise; the noise used is stored with each member.

The ILI and outbreak datasets, design and predictions were fixed before any fits ([`docs/analysis_plan.md`](docs/analysis_plan.md)); `data_prep/prepare_new_datasets.py` builds the ILI series.

## Results

Full results against the pre-specified plan: [`docs/results.md`](docs/results.md) (R, 31 Dec 2026; the Python results are in [`docs/results_python.md`](docs/results_python.md)). In brief (JCF λ = 0 against λ = 1, geometric-mean WIS ratio at the longest horizon; below 1 = forecast-skill weighting better):

| Dataset | Models only | + baselines |
|---|---|---|
| NHSN flu | 0.92 (p < 0.001) | 0.84 (p < 0.001) |
| ILI national / R2 / R6 / R10 | 0.94 (p < 0.001) / 0.97 (p = 0.07) / 0.98 (p = 0.09) / 0.97 (p = 0.004) | 0.87 / 0.93 / 0.87 / 0.94 (all p ≤ 0.001) |
| COVID-19, 90-day windows | 0.93 (p = 0.07; 0.92 at h = 7, p = 0.007) | 0.98 (p = 0.39) |
| COVID-19, 42-day windows | 1.02 (p = 0.47) | 1.00 (p = 0.87) |
| Ebola SL / mpox / measles | 1.02 / 0.98 / 0.96 (none significant) | 0.99 / 0.92 / 0.93 (none significant) |

Forecast-skill weighting helps where the members' relative skill persists between forecast origins (recurrent seasonal data), and not where rankings change quickly (multi-wave COVID-19, near single peaks). The window-level persistence analysis and the Tier A simulation support this explanation. The conclusions hold over five random seeds (ratios within 0.012), in the Python version (within 0.011) and with the empirical flat baseline instead of the forecast-hub style one (within 0.02). Measles at the shorter horizons is the one borderline case: p is between 0.01 and 0.09 depending on the seed.

## Running the main analysis (R)

Needs R 4 or later and a C compiler (on a Mac: `xcode-select --install`), and no R packages. Clone both repositories side by side:

```bash
git clone https://github.com/rajsubediresearch/quantdiffforecast-r
git clone https://github.com/rajsubediresearch/jcf-ensemble
cd jcf-ensemble/r

Rscript tests/run_tests.R                 # checks, including equality with the Python tables
Rscript scripts/run_dataset.R ebola       # one dataset
Rscript scripts/run_dataset.R all         # all 11 datasets: 26 minutes on a Mac mini M6
Rscript scripts/run_simulation.R          # Tier A simulation (72 scenarios x 20 replicates)
```

Options, files and the comparison with Python are in [`r/README.md`](r/README.md).

## Python version (independent check)

Python 3.9 or later. From the repository folder:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[test]"        # installs jcf and the pinned quantdiffforecast version
python -m pytest -q              # 19 checks, a few seconds
```

To use an existing environment that already has `quantdiffforecast` (for example the qdf-python venv), `pip install -e ".[test]"` inside it installs only what is missing.

```bash
python scripts/run_dataset.py ebola --smoke       # 3 windows, B = 10: a quick end-to-end test (tag _smoke)
python scripts/run_dataset.py ebola               # full run of one dataset
python scripts/run_dataset.py flu covid covid42   # several datasets in turn
python scripts/run_dataset.py all                 # every dataset
python scripts/run_dataset.py flu --no-fit        # re-score from saved member fits (new rules, new summaries)
python scripts/run_sim_tierA.py                   # Tier A simulation (72 scenarios x 20 replicates)
```

Options: `--windows 1-20`, `--B 100`, `--starts 5`, `--jobs 10` (bootstrap workers; default all cores), `--seed`, `--no-plot`. For each dataset the pipeline fits the members, then builds the ensembles, the summary and the persistence analysis for three variants: models only (primary), with the baselines as members (secondary) and with the empirical flat baseline (sensitivity). Member fits already on disk are skipped, so a stopped run can be restarted. Each member file records the `quantdiffforecast` version that fitted it: fits from another version are refitted automatically and are never mixed into the ensembles. One status line per step goes to `results/logs/status.txt` and toolbox warnings to `results/logs/<key>_members_warnings.log`.

From Python:

```python
import jcf
D = jcf.dataset("flu")
jcf.run_members(D, windows=range(1, 21))
T, E = jcf.score_dataset(D, add_baselines=True, windows=range(1, 21))
```

## Outputs

| R (main) | Python | Contents |
|---|---|---|
| `r/members/` | `members/` | fitted members. Not in git (large); regenerate with the scripts |
| `r/results/<key>[_withbase[_empflat]]_summary.csv` | same in `results/` | per horizon and method: means, geometric-mean ratios, DM and signed-rank p, leave-one-out range, rank |
| `..._persistence_windows.csv`, `..._persistence_summary.csv` | same | ranking persistence by window and by group |
| `..._scores.csv` (not in git, large) | same, in git | one row per window × method × horizon: WIS and components, MAE, coverage, width, calibration WIS, weights, relative WIS |
| `<key>*.pdf` | `*.png` | λ curve, WIS by window, weights over time, persistence |
| `r/results/seeds.csv` | | main result over five random seeds |
| `r/results/sim_tierA_*.csv`, `.pdf` | `sim_tierA_*.csv`, `.png` | Tier A simulation |

`_withbase` has the baselines as members, `_withbase_empflat` uses the empirical flat baseline.

## Layout

```
r/                main analysis in R (own README, tests, scripts and results)
src/jcf/          Python version
  datasets.py     dataset designs and the toolbox options for each member
  models.py       RICH and GOMK (GGM and GLM come from quantdiffforecast)
  members.py      fit and save every (window, model); load them back
  score.py        exact WIS of a weighted empirical (linear-pool) distribution
  weights.py      JCF weights, selection and Akaike rules
  ensembles.py    build and score every rule over all windows
  summarize.py    summary tables and figures
  persistence.py  ranking persistence and epidemic phase
  stats.py        Diebold-Mariano (HAC, HLN), signed-rank, turning points
  sim_tierA.py    Tier A member-skill simulation
  pipeline.py     one dataset end to end
scripts/          command-line entry points (Python)
tests/            pytest checks (Python)
results/          Python results
data/             input series and date files
docs/             analysis plan (pre-specified predictions, change log) and results
data_prep/        building the ILI series; summary forest plot
```

## Toolbox versions

**R:** the main results use `quantdiffforecast-r` 0.3.0. Each saved fit records the toolbox version, and fits from another version are refitted.

**Python:** `pyproject.toml` pins `quantdiffforecast` to a commit of the toolbox repository: currently version 2.3.1, commit `7227b09` (22-Dec-2026). To move to a newer toolbox version:

1. Change the hash in `pyproject.toml` and run `pip install -e ".[test]"`.
2. Read the toolbox's changes for anything JCF uses: the fit and noise options in `datasets.py`, `run_forecasting` and its result fields in `members.py`, and `baseline_forecast` in `ensembles.py`.
3. Run `python -m pytest -q` and `python scripts/run_dataset.py all --smoke`.
4. Re-run the datasets. Member fits from the old version are refitted automatically.
5. Record the change in the analysis plan's change log, and cite the commit used for the reported results.

| Toolbox | JCF | Notes |
|---|---|---|
| 0.1.1, `8731b0e` (27-Nov-2026) | 0.1.0 | first Python run, results of 29-Nov-2026 |
| 2.2.0, `3f0dc10` (14-Dec-2026) | 0.2.0 | results of 15–16-Dec-2026; with `fixI0 = 1` the first point is conditioned on in the fit and in the bootstrap and predictive draws; ODE tolerances 1e-8 / 1e-10; NB noise falls back to Poisson element by element; the toolbox's `flat` baseline redefined (JCF keeps `flat_legacy`, identical to the former `flat`) |
| 2.3.1, `7227b09` (22-Dec-2026) | 0.2.0 | current results, 24–25-Dec-2026; a fitted value of exactly 0 is no longer replaced by 0.001, which can change the optimizer's path; likelihood fixes that do not affect JCF's least-squares fits |

## History

JCF was first implemented in MATLAB on the MATLAB QuantDiffForecast toolbox of 9-Nov-2026 (private repository `JCF`). This repository replaces it, first in Python and since 31-Dec-2026 with R as the main version. The scoring and weighting code was checked against the MATLAB version: run on the MATLAB member draws, it reproduces every member and ensemble score and every weight of the MATLAB Ebola run to about 1e-14. The member fits now come from the current toolbox, which differs from the 9-Nov version in ways that change results: the negative-binomial noise factor (Pearson dispersion around the fitted curve, replacing the binned variance-to-mean ratio) and the effective sample size with `fixI0 = 1` (n − 1 in AICc and the normal-noise variance). All results are therefore regenerated here; the MATLAB results are not carried over.

## References

- Bracher J, Ray EL, Gneiting T, Reich NG. Evaluating epidemic forecasts in an interval format. *PLoS Comput Biol* 2021;17:e1008618.
- Chowell G, Bleichrodt A, Luo R. Parameter estimation and forecasting with quantified uncertainty for ordinary differential equation models using QuantDiffForecast. *Stat Med* 2024;43:1826–1848.
- Diebold FX, Mariano RS. Comparing predictive accuracy. *J Bus Econ Stat* 1995;13:253–263.
- Harvey D, Leybourne S, Newbold P. Testing the equality of prediction mean squared errors. *Int J Forecast* 1997;13:281–291.
- Ray EL, Reich NG. Prediction of infectious disease epidemics via weighted density ensembles. *PLoS Comput Biol* 2018;14:e1005910.
