# DSGE Modelling in Dynare

**Consumption habits, model selection via simulated moments, and Bayesian estimation of an RBC model with taxes**

Semester project for the course *Macroeconomic Modelling* (winter semester 2026/27).
The theoretical framework and the baseline models follow
J. L. Torres, *Introduction to Dynamic Macroeconomic General Equilibrium Models*, 2nd ed., Vernon Press, 2015.

The project covers the whole workflow with a DSGE model: deriving and log-linearising a model,
analysing impulse responses, comparing simulated moments with data, and estimating the
parameters with Bayesian methods. All results can be reproduced from the MATLAB scripts and Dynare `.mod` files in this repository.

![Bayesian impulse responses](matlab/part4_estimation/figures/part4_bayesian_irfs.png)

## Documents

| File | Content |
|---|---|
| [`docs/DSGE_modelling_Dynare_project.pdf`](docs/DSGE_modelling_Dynare_project.pdf) | **Full project in one PDF** (summary, assignment, report, theoretical appendix) |
| [`docs/assignment.pdf`](docs/assignment.pdf) | Assignment overview |
| [`docs/theory_derivation.pdf`](docs/theory_derivation.pdf) | Part 1: derivation and log-linearisation of the taxes model |
| [`docs/report.pdf`](docs/report.pdf) | Parts 2–4: report with figures, tables and interpretation |

The written documents are in Czech. The code, comments and this README are in English.

## Results

### Part 1: Theory (Torres, ch. 7)
- First-order conditions of households and firms in an RBC model with consumption, labour-income and capital-income taxes.
- Intertemporal (Euler) and intratemporal (labour supply) conditions, steady state, and log-linearisation (Uhlig method).
- Implementation of the log-linearised model in Dynare: `matlab/model7_linear.mod`. The model satisfies the Blanchard–Kahn conditions and runs a stochastic simulation.

### Part 2: Consumption habits (`model3.mod`)
- IRFs to a 1% TFP shock for habit parameter φ ∈ {0, 0.5, 0.9}. Stronger habits dampen the impact response of consumption (0.57% → 0.11%), delay its peak and shift income into investment.
- Initial and peak responses of C, L and I on a grid φ ∈ [0, 0.95]. The impact response of labour changes sign at φ ≈ 0.89, and the investment response is non-monotonic in φ, peaking at φ ≈ 0.67.
- Steady states of C, L and I scale proportionally with φ. The Euler equation pins down K/L independently of φ, so all ratios per unit of labour stay constant.

### Part 3: Which model fits the data? (models 2–6)
- Each model is extended with measurement equations for output, consumption and investment growth and for the annualised interest rate.
- Each model is simulated for 20,000 periods and compared with the data on 33 moments: standard deviations, relative volatilities, correlations and autocorrelations up to lag 5.
- **The habit model (M3) is closest to the data on 14 of 33 moments.** It is the only model that matches all three of these features of consumption growth at once: low relative volatility (0.31 vs. 0.26 in the data), high persistence (AC1 0.84 vs. 0.82) and weak correlation with output (0.57 vs. 0.51).

| Moment | M2 basic | M3 habits | M4 non-Ric. | M5 adj. costs | M6 ISTC | Data |
|---|---|---|---|---|---|---|
| σ(dc)/σ(dy) | 0.46 | **0.31** | 0.57 | 1.05 | 0.59 | 0.26 |
| σ(di)/σ(dy) | 2.92 | **3.84** | 2.76 | 1.17 | 3.58 | 3.95 |
| ρ(dy, dc) | 0.95 | 0.57 | 0.98 | 0.98 | 0.58 | 0.51 |
| AC1(dc) | 0.25 | **0.84** | 0.15 | −0.08 | 0.13 | 0.82 |
| closest to data (of 33) | 11 | **14** | 1 | 2 | 5 | – |

### Part 4: Bayesian estimation of the taxes model
- **Observables:** output growth and investment growth, with a measurement error on investment. A model with a single structural shock cannot use more observables than shocks (stochastic singularity) unless measurement errors are added.
- **Sampler:** posterior mode with `mode_compute = 6`, then RWMH with 2 chains × 200,000 draws (40% burn-in). Acceptance rates are 28.3% and 27.9%, and the Brooks–Gelman diagnostics indicate convergence.
- **Leisure preference γ:** in the first specification γ was estimated, but its posterior was almost the same as its prior, so it is not identified from the chosen observables. In the final specification γ is calibrated to 0.50 (L ≈ 1/3).

| Parameter | Prior | Posterior mean | 90% HPD | σ_post/σ_prior |
|---|---|---|---|---|
| α (capital share) | Beta(0.35, 0.05) | 0.271 | 0.257–0.286 | 0.18 |
| ρ (TFP persistence) | Beta(0.80, 0.10) | 0.905 | 0.886–0.924 | 0.12 |
| σ_e (TFP shock) | InvGamma(0.01, 2) | 0.0101 | 0.0092–0.0109 | – |
| σ_di (meas. error) | InvGamma(0.01, 2) | 0.0023 | 0.0021–0.0025 | – |

## Repository structure

```
docs/                         project documents (PDF, Czech)
matlab/
  DATA_DU.mat                 dataset: dy, dc, di (quarterly growth), robs (demeaned annualised rate), 200 obs.
  model2.mod … model6.mod     baseline nonlinear models from Torres, ch. 2–6
  model7_linear.mod           Part 1: log-linearised taxes model (ch. 7)
  part2_habits/               Part 2: run_part2.m, COMPARE_HABIT_IRFs.m, model3_sensitive_analysis.mod, figures/
  part3_moments/              Part 3: run_part3.m, model*_ME.mod, functions/, figures/, tables/
  part4_estimation/           Part 4: run_part4.m, model7_linear_ME.mod, figures/, tables/
```

## Reproducing the results

Requirements: MATLAB and [Dynare](https://www.dynare.org/) 6.x on the MATLAB path. If Dynare is not
on the path, each script falls back to `C:\dynare\6.2\matlab`. Change that line to match your local installation.

```matlab
% Part 1
cd matlab
dynare model7_linear.mod

% Parts 2-4 (each script changes into its own folder, writes figures/ and tables/)
run('part2_habits/run_part2.m')
run('part3_moments/run_part3.m')
run('part4_estimation/run_part4.m')   % RWMH, 2 x 200,000 draws: takes a while
```

Dynare's output folders and the intermediate `.mat` files are not tracked. They are regenerated on every run.

## Credits

- Baseline models `model2.mod`–`model6.mod`: José L. Torres, University of Málaga, distributed with the textbook.
- The dataset `DATA_DU.mat` was provided as part of the course assignment.
