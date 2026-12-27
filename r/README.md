# JCF in R

The JCF ensemble weighting of this repository in R. The members are fitted with
[quantdiffforecast-r](https://github.com/rajsubediresearch/quantdiffforecast-r), an R version of
[QuantDiffForecast](https://github.com/gchowell/QuantDiffForecast-Toolbox). The published results come from the Python code in `../src`; this folder
reproduces them with separate code. It uses the same data (`../data`) and designs. No R packages are needed, only a C compiler.

## Steps

```bash
git clone https://github.com/rajsubediresearch/quantdiffforecast-r
git clone https://github.com/rajsubediresearch/jcf-ensemble
cd jcf-ensemble/r

Rscript tests/run_tests.R
Rscript scripts/run_dataset.R ebola
Rscript scripts/check_against_python.R full ebola
```

Datasets: `ebola covid covid42 flu ili_nat ili_r2 ili_r6 ili_r10 ebola_sl mpox_us measles_jal`, or `all`.
Options: `--smoke` (3 windows, B = 10), `--windows=1-20 --B=100 --starts=5 --cores=10 --no-fit`. Fits go to `members/`, tables and plots to `results/`
(neither is on GitHub). Finished fits are reused if the toolbox version, B, starts and seed are the same.

`Rscript scripts/check_against_python.R layer ebola` scores the member fits saved by Python with the R code. It needs `../members` (see the main README).

| File | Contents |
| --- | --- |
| `R/datasets.R` | Designs, bounds and options of every member |
| `R/members.R` | Fits and forecasts. Also reads the Python `.npz` files |
| `R/score.R`, `R/ensembles.R` | WIS of the linear pool, JCF weights and the other rules |
| `R/summarize.R` | Diebold-Mariano test, summary tables, plots, `run_dataset()` |

To add a member, write it with `ode_model()`, add it to `JCF_MODELS` and give its bounds in `R/datasets.R`.

## Checks (27 Dec 2026)

- **Weights and scores:** on the Python member fits, R gives the published scores to about 1e-12 (Ebola, measles, flu).
- **Best fits, all 5,158:** the same in all but 8. In 5 (3 flu, 2 ILI Region 2) the published fit had stopped at a sum of squares 2 to 13 times too high,
  in 2 (ILI Region 2, measles) 19% and 3% too high. In 1 (flu) R was 2% too high.
- **Bootstrap:** on identical data for the measles Richards member (windows 10, 12 and 16), 4 to 16% of the Python refits stopped at a sum of squares
  more than 0.1% above R's. Its mean WIS is about 5% higher in R.
- **Full runs, all 11 datasets:** WIS of JCF λ = 0 divided by JCF λ = 1 (geometric mean over windows, longest horizon), as R / published:

| Dataset | Windows | Models only | With baselines | Empirical flat baseline |
| --- | --- | --- | --- | --- |
| Influenza USA | 232 | 0.924 / 0.928 * | 0.843 / 0.845 * | 0.857 / 0.859 * |
| Measles Jalisco | 31 | 0.956 / 0.963 | 0.932 / 0.936 | 0.929 / 0.933 |
| COVID-19 USA | 91 | 0.935 / 0.935 | 0.976 / 0.977 | 0.957 / 0.957 |
| COVID-19 USA, 42-day window | 91 | 1.017 / 1.017 | 0.995 / 0.995 | 0.981 / 0.980 |
| ILI national | 181 | 0.943 / 0.942 * | 0.869 / 0.869 * | 0.889 / 0.889 * |
| ILI Region 2 | 181 | 0.973 / 0.976 | 0.926 / 0.929 * | 0.935 / 0.937 * |
| ILI Region 6 | 181 | 0.975 / 0.975 | 0.867 / 0.867 * | 0.883 / 0.883 * |
| ILI Region 10 | 181 | 0.965 / 0.967 * | 0.938 / 0.940 * | 0.944 / 0.947 * |
| Ebola Scenario 1 | 5 | 1.074 / 1.076 | 1.083 / 1.085 | 1.064 / 1.066 |
| Ebola Sierra Leone | 40 | 1.016 / 1.021 | 0.990 / 0.993 | 0.999 / 1.002 |
| Mpox USA | 34 | 0.983 / 0.977 | 0.920 / 0.916 | 0.910 / 0.906 |

  \* p < 0.05 (Diebold-Mariano) in both R and Python. No other entry is below 0.05 in either. The largest difference is 0.007.
- **Random draws:** for mpox, the mean WIS of JCF λ = 0 is 4 to 5% higher in R. Most of it comes from the GLM in window 2, where the WIS depends strongly
  on the seed: 540 to 705 in R (30 seeds, mean 626) and 517 to 675 in Python (12 seeds, mean 602). The published value is 516.

Not included: ranking persistence, signed-rank and leave-one-out columns, Tier A simulation.
