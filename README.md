# Don't Default to Pointwise LOO/WAIC on Your Longitudinal Models

Code, results and manuscript for the paper *Don't Default to Pointwise LOO/WAIC on Your Longitudinal Models: Evidence and Guidance for Target-Aligned Bayesian Model Comparison* by Chi Zhang.

## Use LOGO with your own brms model

`marginal_logo()` computes leave-one-group-out cross-validation (LOGO) from a single brms fit. The random effects are integrated out exactly, and persons with an unreliable approximation (Pareto k > 0.7) can be refitted. The function is one file, [`R/marginal_logo.R`](R/marginal_logo.R), and returns a `loo` object.

```r
source("R/marginal_logo.R")

fit_a <- brm(y ~ x + (1 + x | id), data = d, backend = "cmdstanr")
fit_b <- brm(y ~ x + x_mean + (1 + x | id), data = d, backend = "cmdstanr")

logo_a <- marginal_logo(fit_a, exact_refit = TRUE)
logo_b <- marginal_logo(fit_b, exact_refit = TRUE)
loo::loo_compare(logo_a, logo_b)
```

The data `d` have one row per person and wave, with the outcome `y`, the predictor `x`, its person mean `x_mean` and the person `id`.

It covers Gaussian models with one grouping factor, random intercepts and slopes (correlated or not), independent or AR(1) residuals (`ar(time, id, cov = TRUE)`) and missing outcomes (`y | mi()`). It stops with an error for other models.

## Reproduce the paper

The tables in `data/` are included, so the figures and the manuscript can be rebuilt without fitting a model. Run everything from the root of the repository.

```sh
for f in figures/fig_*.R; do Rscript "$f"; done
quarto render paper/paper.qmd --to wjschne/apaquarto-pdf    # journal version
paper/make_arxiv.sh                                         # arXiv version and its LaTeX source
```

| In the paper | Data | Data written by |
|---|---|---|
| Tables of Studies 1 to 3, Tables D1 and D2, data figures | `picks.csv`, `contrasts.csv`, `best_candidates.csv` | `simulation/summarize.R` |
| Counts of refits and diagnostics (General Method) | `diagnostics.csv` | `simulation/summarize.R` |
| Table B1: PSIS-LFO | `psis_lfo.csv` | `simulation/psis_lfo.R` |
| Table C1: speed and accuracy of `marginal_logo()` | `benchmark.csv` | `simulation/benchmark.R` |
| Checks in the text, footnotes and table notes | raw results | printed by `simulation/robustness.R` |
| LFO with the random effects integrated out (General Method) | raw results | printed by `simulation/lfo_check.R` |

## Rerun the simulation

```sh
Rscript simulation/run_simulation.R 1 1          # condition 1, data set 1: about 10 minutes
Rscript simulation/run_simulation.R 1:12 1:50    # the core conditions of Study 1
```

Once all conditions are complete, `Rscript simulation/summarize.R` writes the tables. It **overwrites** the tables in `data/` with a summary of whatever is in `results/simulation/`, so do not run it after a partial run.

The 1,500 data sets take about 1,700 hours on four cores, between 10 minutes and 5 hours each. Each data set is a separate run, and existing results are skipped, so the work can be split over machines. Within Studies 1 and 2, conditions with the same number of people and waves share their random draws, and so do the conditions of Study 3. All seeds are fixed. The same seed gives the same draws only on the same type of machine and with the same software versions; elsewhere the results differ by Monte Carlo error.

The raw results (about 500 MB) are archived at <https://doi.org/10.5281/zenodo.25718141>. To use them, unzip all archives into `results/`. They were computed with an earlier version of the simulation code. The version here was tidied up afterwards and checked against them.

| `cell` | Condition |
|---|---|
| 1 to 12 | Study 1: effect 0, 0.4, 0.8 within autocorrelation 0, 0.6 within 4, 8 waves |
| 13 to 18 | Study 1, one feature changed: autocorrelation 0.3; autocorrelation of `z1` 0.3; reliability 0.7; half-normal prior; correlated random effects; 20% missing waves |
| 19, 35, 36 | Study 2: 400 people; effect 0.8, 0, 0.4 |
| 23, 33, 34 | Study 2: 20 waves; effect 0.8, 0, 0.4 |
| 22, 24 | Study 2: 12 waves; 20 waves with independent residuals |
| 29 to 32 | Study 3: growth levels off; growth continues; levels off, autocorrelated residuals; levels off, no person-level effect |

## Contents

```
R/marginal_logo.R    LOGO for brms models
simulation/          data generation, candidate models, criteria, summaries
data/                summary tables behind every table and figure
figures/             figure scripts and figures
paper/               manuscript (Quarto) and references
tests/               test of marginal_logo()
```

In the names of the candidate models, `raw`, `b` and `w` stand for the raw predictor, the within-between version and the within-person part only; `ri`, `x1` and `x1z1` for the random effects; `AR1` or `ar` for autoregressive residuals.

## Columns of the tables

- `picks.csv`: `set` is `main`, or `with_true` when the model with the true curve is among the candidates; `rule` is the number of standard errors; `loss_new`, `loss_future` and `loss_future2` are the losses for new people, the next wave and the average of the next two waves; `acc_*` is the accuracy of the best candidate `best_*`. All in points of elpd per 100 people.
- `contrasts.csv`: `diff` and `se` are the difference in elpd between two matched models and its standard error; `true_new` is the true difference for `N` new people.
- `best_candidates.csv`: `task` is the next wave (`next`), the wave after it (`after`) or new people (`new`).

## Software

R 4.4.1 with brms 2.22.0, cmdstanr 0.8.0 (CmdStan 2.36.0), loo 2.8.0, posterior 1.6.0 and mvtnorm. The figures also use ggplot2 4.0.1, bayesplot, patchwork and cowplot, and the manuscript uses knitr, kableExtra and Quarto 1.9 or later with XeLaTeX (arXiv version: pdfLaTeX). The figures use the font Menlo on macOS, and the manuscript needs Times New Roman.

## License

The code is released under the MIT License. The manuscript, the figures and the data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The Quarto extension in `paper/_extensions` is by W. Joel Schneider and keeps its own licenses (CC0, and CC BY-SA 3.0 for `apa.csl`).
