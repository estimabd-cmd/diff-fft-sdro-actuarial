# Dynamic Multicalibration and Optimal Stop-Loss Reinsurance under Concept Drift (`Diff-FFT-SDRO`)

Companion R repository for the manuscript:
> **Dynamic Multicalibration and Optimal Stop-Loss Reinsurance under Concept Drift: A CTE-Based Total-Cost Risk Minimization Framework**  
> *Abderrahim El Attar, Toufik Chaayra, Yassin Kouach, Mostafa El Hachloufi*

## Overview
This repository provides the R implementation of the **Diff-FFT-SDRO** primal–dual solver and the Monte Carlo simulation study calibrated on the French Motor Third-Party Liability portfolio (`freMTPL2`).

## Repository Structure
- `config/params_fremtpl2.R`: Calibrated parameters (Table 1: $n_0 = 50\,000$, $M = 4$ regions, $K_g = 8$ octiles, $K = 8\,192$ FFT grid, $Q = 15$ Gauss–Hermite nodes).
- `R/01_data_preprocessing.R`: Preprocessing of `freMTPL2freq` and `freMTPL2sev` from `CASdatasets`.
- `R/02_calibration_baseline.R`: Baseline frequency–severity GLM and spliced Log-Normal–Pareto severity model ($u_{0.90} = 4\,120.50\text{ EUR}$, $\alpha_P = 2.65$).
- `R/03_drift_detection.R`: Early asymmetric concept drift diagnostics (Holm–Bonferroni step-down & empirical Bernstein bounds).
- `R/04_buhlmann_straub.R`: Sequential multiplicative Bühlmann–Straub credibility updating and decaying Sinkhorn–Wasserstein radius $\varepsilon_{W,t}$.
- `R/05_mixture_fft.R`: Exponentially tilted complex FFT and exact analytical density sensitivities.
- `R/06_diff_fft_sdro_solver.R`: Linearized Chambolle–Pock primal–dual optimization (Algorithm 1).
- `scripts/run_monte_carlo.R`: Reproduces the 200 Monte Carlo replications across all 7 benchmark strategies (Table 5, Figures 2–5).
- `scripts/run_stress_tests.R`: Reproduces out-of-model misspecification stress tests (Table 6, Figure 6).

## Requirements & Execution
1. Install required R packages:
   ```r
   source("install_packages.R")
   ```
2. Run the main Monte Carlo benchmark (default `seed = 42`):
   ```r
   source("scripts/run_monte_carlo.R")
   ```
3. Generate manuscript tables and figures:
   ```r
   source("scripts/generate_figures_tables.R")
   ```
