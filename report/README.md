# Report: outline

This folder will hold the written report, due Dec 18. It explains the project's main question (can solvers get
tiny absorption probabilities right to full relative accuracy, and which stopping rules make that work) and its
supporting results. Every number in it will come from `results/*.csv` and every figure from `figures/`. The spec
for the full report is [`plan/c12_report.md`](../plan/c12_report.md): it also asks for `report/make_numbers.py`
(every number in the text as a macro read from the CSVs) and `checks/check_report.py`. This file is the planned
outline only. No prose sections are written yet.

Figures are in [`figures/`](../figures) (except `game.png`, in [`docs/`](../docs)), CSVs in
[`results/`](../results). For sections 3 to 6 and the SOR appendix the lists follow the "Where each finding lives"
table in the top-level README; for the others they follow the CSVs each figure script reads.

## 1 Introduction

The game, and the ICM motivation.

- Figures: `docs/game.png`
- CSVs: none

## 2 The linear system

States, A = I - Q, size, SPD, spectrum.

- Figures: `f01_conditioning.png`
- CSVs: `e01_conditioning.csv`

## 3 Tiny probabilities and conditioning

cond = 2 E[T | event].

- Figures: `f04_condition.png`; `f07_structured.png` (the structured condition number)
- CSVs: `e04_condition.csv`, `e04_perturbation.csv`; `e07_structured.csv`

## 4 Three sources of error

Stopping rule, storing 1/6, solver arithmetic.

- Figures: `f04_tiny_error.png` (dashed data term), `f07_baselines.png`
- CSVs: `e04_condition.csv`, `e04_errors.csv`, `e07_baselines.csv`

## 5 Why CG's stopping test fails

A residual test bounds the absolute error, not the relative one.

- Figures: `f04_tiny_error.png`, `f04_mechanism.png`
- CSVs: `e04_errors.csv`, `e04_mechanism_rhs.csv`, `e04_mechanism_states.csv`

## 6 Fixes

Refinement with the integer residual; GTH; componentwise stopping.

- Figures: `f07_accuracy.png`, `f07_baselines.png`
- CSVs: `e07_fixes.csv`, `e07_baselines.csv`, `e07_floor.csv`

## 7 Solver comparison

Direct, Krylov, stationary, FFT.

- Figures: `f02_direct.png`, `f03_iterations.png`, `f03_time.png`, `f03_convergence.png`, `f05_iterations.png`,
  `f06_fft.png`
- CSVs: `e02_direct.csv`, `e02_direct_big.csv`, `e03_krylov.csv`, `e03_convergence.csv`, `e05_iterations.csv`,
  `e06_fft.csv`, `e07_fft_check.csv`

## 8 Application: ICM poker

How far the ICM is from the exact finishing probabilities.

- Figures: `f08_icm_map.png`, `f08_limit.png`
- CSVs: `e08_icm_errors.csv`, `e08_wikipedia.csv`, `e08_limit.csv`, `e08_states_N120.csv`

## 9 Conclusions

What is proved, what is cited, what is measured, what is conjecture.

- Figures: none
- CSVs: none

## Appendices

### A SOR result

The cubic and the exponent 3/4 (proof in `notes/proofs.md`, section 10).

- Figures: `f05_omega.png`, `f05_iterations.png`
- CSVs: `e05_sor_spectra.csv`, `e05_omega_sweep.csv`, `e05_iterations.csv`

### B Four players

The 3D grid: fill, flops, and the decay of the tiny probability.

- Figures: `f09_solvers.png`, `f09_big_stack.png`
- CSVs: `e09_solvers.csv`, `e09_big_stack.csv`, `e09_identities.csv`, `e09_alpha.csv`, `e09_cone.csv`

### C Least squares

Diaconis and Ethier's sextic regression, by SVD, QR and the normal equations.

- Figures: `f10_regression.png`
- CSVs: `e10_regression.csv`, `e10_degree_sweep.csv`

### D Unequal skill

The symmetrized Bradley-Terry chain.

- Figures: `f10_bt_errors.png`
- CSVs: `e10_bt_solvers.csv`, `e10_bt_spectrum.csv`, `e10_bt_overflow.csv`, `e10_bt_states_N80.csv`
