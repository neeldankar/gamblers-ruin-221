# Gambler's ruin as a sparse linear system

**Can a sparse solver get a probability of 4 × 10⁻⁹ right to every digit?** This project answers that for the
three-player gambler's ruin, a poker-tournament model, where every probability is one solve with a sparse
symmetric positive definite matrix whose eigenvalues are known exactly.

Math 221 (Advanced Matrix Computations), UC Berkeley, Fall 2026. Neel Dankar and David Heli Collin.

## Status

- Code, experiments, results and checks are final: results commit `4ceaac1`, code commit `5a73f57`.
- Progress report: Dec 4, presented in class by David. Slides: [`docs/progress_report_dec4.pdf`](docs/progress_report_dec4.pdf).
- The in-class final presentations were cancelled. The written report is final:
  [`report/Math_221_Final_Project_Neel_Dankar_David_Heli_Collin.pdf`](report/Math_221_Final_Project_Neel_Dankar_David_Heli_Collin.pdf).

![The game and one of its answers](docs/game.png)

## The game

Three players hold x1 + x2 + x3 = N chips. Each round one of the six ordered pairs (a, b) is picked at random
and player a takes one chip from player b. A player with no chips is out, and the other two play on until one
holds everything. This is the model Diaconis and Ethier use to test the Independent Chip Model (ICM) that poker
players use to value chip stacks.

Every question about the game (who busts first, who finishes second, the full finishing order, how long it lasts)
is a linear system A x = b:

- one unknown per state still in play, n = (N-1)(N-2)/2 of them (817,281 at N = 1280; the largest run has
  5.1 million);
- A = I - Q, where Q holds the move probabilities 1/6: a 7-point Laplacian on a triangle, symmetric positive
  definite, an M-matrix, at most 7 nonzeros per row;
- b collects the known values on the boundary, where a player is out.

The running example is the **tiny entry**: the probability that the chip leader busts first from (1, 1, N-2).
It is about 9.12 / N³, so 4.2 × 10⁻⁵ at N = 60 (the circle in the figure) and 4.3 × 10⁻⁹ at N = 1280.

## Main results

1. **Tiny probabilities are not ill-conditioned.** The componentwise condition number of entry i is exactly
   2 E[T | event], twice the expected number of rounds until the first bust, given the event: 0.39 N² at the tiny
   entry, with no 1/x penalty.
2. **CG with the usual stopping test gets them wrong anyway.** Stopping at ‖r‖ ≤ rtol ‖b‖ bounds the absolute
   error, not the relative one: at N = 640 the tiny entry is off by 63% at rtol 10⁻⁶ and by 1.4 × 10⁻⁵ at
   rtol 10⁻¹⁰, while the normwise error looks fine (1.6 × 10⁻⁹). At N = 1280 and rtol 10⁻⁶ CG returns a negative
   probability (-4.18 × 10⁻⁹ for +4.35 × 10⁻⁹).
3. **A computed tiny entry can carry three separate errors:** the stopping rule (iterative solvers only), the
   rounding of 1/6 when the matrix is stored (for a first-bust probability it moves entry i by exactly
   E[(1+d)^T; event] - P(event), d = -2⁻⁵⁴, a relative change of about -0.097 N² u at the tiny entry), and the
   solver's own arithmetic (a fraction of the condition number times u that depends on the algorithm, the ordering
   and the machine). Even a direct solve carries the last two.
4. **Three fixes work.** Iterative refinement with a compensated residual of the integer (ideal) system put every
   entry within half an ulp of the true probability in every case checked, up to N = 1280 (direct inner solve;
   measured with exact integer residuals). GTH elimination (no subtractions) had a measured error of at most
   0.43 N u at every entry (N = 20 to 640; the largest, 0.424 N u, at N = 80): a measurement, not a bound.
   Stopping CG on the componentwise backward error makes preconditioned CG (MIC(0), AMG) as accurate as a direct
   solve of the stored matrix at every N up to 1280; plain CG stalls above the tolerance at N = 1280.

![CG stopping tolerance against the error of the tiny entry](figures/f04_tiny_error.png)

*The usual stopping test against the error of the tiny entry at N = 640, measured against a direct solve of the
stored matrix. The dashed line is the rounding of 1/6 (the data term): that is how far the stored matrix's own
solution is from the true probability, so no solver of the stored matrix gets below it.*

![Three fixes for the tiny probability](figures/f07_accuracy.png)

*Left: error against the true probability. Refinement (green) is correct to half an ulp at every N; GTH (red)
has a measured error of at most 0.43 N u; the direct solve and componentwise-stopped CG follow the dashed data
term. Right: error
against the exact solution of the stored matrix, which is all a float solver can reach.*

## Where each finding lives

Scripts are in [`experiments/`](experiments), CSVs in [`results/`](results), figures in [`figures/`](figures) (each
figure lists the CSVs it reads), sections in [`notes/proofs.md`](notes/proofs.md).

| Main result | Experiment scripts | CSVs | Figures | proofs.md section |
| --- | --- | --- | --- | --- |
| 1. Tiny probabilities are not ill-conditioned | `e04_condition.py`, `e04_perturbation.py` | `e04_condition.csv`, `e04_perturbation.csv` | `f04_condition.png` | 2 |
| 2. CG's usual stopping test gets them wrong | `e04_errors.py`, `e04_mechanism.py` | `e04_errors.csv`, `e04_mechanism_rhs.csv`, `e04_mechanism_states.csv` | `f04_tiny_error.png`, `f04_mechanism.png` | 4; 8 (item 1) |
| 3. Three separate errors | `e04_condition.py` (data term), `e04_errors.py`, `e07_baselines.py` (solver's own error) | `e04_condition.csv`, `e04_errors.csv`, `e07_baselines.csv` | `f04_tiny_error.png` (dashed data term), `f07_baselines.png` | 3; 8 |
| 4. Three fixes work | `e07_fixes.py`, `e07_baselines.py`, `e07_floor.py` | `e07_fixes.csv`, `e07_baselines.csv`, `e07_floor.csv` | `f07_accuracy.png`, `f07_baselines.png` | 5; 7 (GTH's measured error); 8; 9 |

## Everything else in the project

| Topic | Result | Where |
| --- | --- | --- |
| Exact spectrum | λ_kl = 1 - ⅓[cos(2π(2k+l)/3N) + cos(2π(k+2l)/3N) + cos(2π(k-l)/3N)] (Prager 2001); κ₂/N² increases to 9/(8π²) = 0.11399 | `c01`, `f01` |
| Direct solvers | Natural-order fill is n + (N-3) + (N-1)(N-2)(N-3)/3 (equal to CHOLMOD's count at N = 25 to 400); nested dissection factors N = 3200 (5.1 million unknowns) in 56 s (one run, one thread) | `c02`, `f02` |
| Krylov solvers | For a random right-hand side at rtol 10⁻¹⁰, N = 20 to 1280: CG 1.85N to 1.95N iterations, MIC(0) about N^0.55 (158 at N = 1280), AMG 7 to 21 (7 to 24 over all four right-hand sides). In exact arithmetic CG on b = 1 stops after exactly ⌊(N-1)/2⌋ steps (in float64, 3 to 8% more for N = 80 to 1280) | `c03`, `f03` |
| Stationary methods | Jacobi and Gauss-Seidel need O(N²) sweeps; SOR(ω*) 3.1N to 3.2N for b = 1 and 2.15N to 2.95N for the probability and random right-hand sides (rtol 10⁻¹⁰, N = 10 to 640). SOR obeys a cubic, not Young's quadratic: the matrix is not consistently ordered, so Young's theory does not apply, yet Young's ω* still minimizes the spectral radius, which is then exactly (ω* - 1)^(3/4) (proof in [`notes/proofs.md`](notes/proofs.md), section 10) | `c05`, `f05`; `e05_sor_spectra.py`, `e05_omega_sweep.py`, `e05_iterations.py`; `e05_sor_spectra.csv`, `e05_omega_sweep.csv`, `e05_iterations.csv` |
| FFT solver | Direct O(n log n) solver (exact in exact arithmetic) by the method of images (18 images of each state, generated by the three mirror reflections): N = 1600 in 1.3 s (one run), but only normwise accurate | `c06`, `f06` |
| Which condition number? | Entrywise 0.39N²; structured in the model parameters (the formula is Higham and Higham 1992) 1.22N; symmetric 6.2 to 17.4, about log N; random rms 0.78 to 1.14 (N = 10 to 640) | `c07b`, `f07_structured` |
| Poker application | First place is exact in the ICM (known; see Diaconis and Ethier), so every equity error is (w2 - w3) times a second-place error; the largest second-place error is 0.036 (N = 30 to 480; 0.0360 at N = 200 is on Wikipedia), and short stacks are overrated at every state of the five sizes we ran | `c08`, `f08` |
| Four players | 3D grid: about 11× the fill and over 100× the flops at equal size (157k unknowns, CHOLMOD with METIS; the three-player count at N = 561 was run once and is in no CSV); tiny probability decays like N^-5.720688 (from a cone eigenvalue) | `c09`, `f09` |
| Least squares | Diaconis and Ethier's sextic regression redone: cond(X) = 1.7 × 10⁷; against the SVD solve the normal equations lose about 5 more digits in the coefficients than QR, yet the fitted values move by about 1e-9 at most | `c10`, `f10` |
| Unequal skill | A symmetrized Bradley-Terry chain where CG on the symmetrized matrix meets its stopping test after 74 steps (P(strongest wins), N = 160 and 320) with a maximum error as large as the largest value of the solution (`e10_bt_solvers.csv`, max_err_rel 1.00): the error sits where the stationary weights are tiny | `c10`, `f10` |

`cNN` is the spec in [`plan/`](plan), `fNN` the figure in [`figures/`](figures).

## Quick start

```bash
git clone https://github.com/neeldankar/gamblers-ruin-221
cd gamblers-ruin-221
conda env create -f environment.yml        # Python 3.13, numpy, scipy, pyamg, numba, scikit-sparse, python-flint
conda activate gr221
pytest -q                                  # 521 passed, 43 skipped (opt-in pipeline tests), about 30 s
```

Solve for every finishing-order probability at N = 100:

```python
from gr.states import StateSpace
from gr.matrix import build_A, rhs_out_first, solve

S = StateSpace(100)
x = solve(build_A(S), rhs_out_first(S, 2))   # P(player 3 busts first) from every state
print(x[S.index((1, 1, 98))])                # the tiny entry, about 9.12 / 100**3
```

Reproduce the results:

```bash
PYTHONPATH=. python experiments/e07_fixes.py --quick --outdir /tmp/try   # one experiment, small sizes
python experiments/run_all.py --quick                                    # all 21 experiments, about a minute (writes to /tmp/c11quick)
python experiments/run_all.py                                            # full run, 1.3 h and 6.3 GB at peak on a 16 GB Mac (overwrites results/*.csv)
python figures/make_all.py                                               # 20 figures from the CSVs (overwrites figures/*.png)
python checks/check_all.py                                               # every check, one report (rewrites results/*_report.md)
```

The final results are commit `4ceaac1` (code `5a73f57`): 21 experiments, 34 CSVs. Every check script passes on
them; the checks are regression bands around these results, not proofs. Timings and peak memory are from one Apple
Silicon Mac. Counts, fill and probabilities are reproducible; rounding-level errors (a few u) depend on the BLAS and
the machine. Every CSV row is stamped with the commit it was run at. `check_all.py` accepts results run at any
commit whose `gr/` and `experiments/` equal the current code; in a copy without git history (a ZIP download) it
cannot check the stamps and says so (WARN).

## Repository map

| Path | What is in it |
| --- | --- |
| [`gr/`](gr) | The library: state space and matrix (`states.py`, `matrix.py`), exact rational solves (`exact.py`), the spectrum, direct, Krylov, stationary and FFT solvers, errors and condition numbers (`accuracy.py`), refinement, componentwise stopping and GTH (`refine.py`), the ICM, four players, the extras, a Monte Carlo cross-check, and the CSV logger (`runlog.py`) |
| [`experiments/`](experiments) | One script per experiment (`eNN_*.py`, 21 in all), each writing `results/eNN_*.csv`; `run_all.py` runs them all and logs each run; `peak_wrapper.py` and `worker_e09.py` are helpers |
| [`results/`](results) | The 34 CSVs of the final run, one check report per chunk (`cNN_report.md`), [`final_report.md`](results/final_report.md), and the run records (`run_all_log.csv`, `run_all_manifest.json`, `run_all_console.txt`) |
| [`figures/`](figures) | One script per figure (`fNN_*.py`, 20 in all), each reading only CSVs, the PNGs they write, and `make_all.py` |
| [`checks/`](checks) | `check_cNN.py` turns each spec's expected-results table into PASS / WARN / FAIL lines; `check_all.py` runs them all and writes `results/final_report.md` |
| [`tests/`](tests) | Acceptance tests, one folder per chunk (`c00_core` to `c11b_review3`), written and validated before the code |
| [`notes/proofs.md`](notes/proofs.md) | The derivations behind the results, sections 1 to 10 (section 10 is the SOR theorem) |
| [`notes/decisions.md`](notes/decisions.md) | The decision log: what was tried, what was decided and why, chunk by chunk |
| [`notes/references.md`](notes/references.md) | The reference list, built from the citations in this README and in `proofs.md` |
| [`plan/`](plan) | `README.md` (chunk index, the loop, conventions) and the spec of every chunk (`cNN_*.md`): goal, method, expected results with tolerances; `c12_report.md` is the spec for the report |
| [`report/`](report) | The written report (PDF) and a [`README.md`](report/README.md) |
| [`docs/`](docs) | The README figure (`game.png`), the script that draws it (`make_readme_figure.py`), and the Dec 4 progress slides (`progress_report_dec4.pdf`, as presented) |

## How it was built and checked

We (Neel Dankar and David Heli Collin) chose the project and its questions, reviewed and approved every spec,
and decided what went into the results. AI tools did most of the writing and coding, as the course allows:

- Claude Code (Anthropic) wrote the library, experiments, tests, check scripts and figures from our specs, one
  part at a time.
- A separate Claude chat wrote the specs with us, checked each part's report with its own independent code,
  and drafted the fixes. `notes/decisions.md` calls it "the Project chat".
- Four review rounds, the fourth at commit `79fe27e`, were run by fresh AI sessions that had not seen the work
  being built (Claude models; OpenAI's Codex also reviewed checkpoint 3). Each main result was recomputed by
  at least one reviewer with separate code; their corrections are in the specs, the decision log and this
  README.
- The report was drafted by Claude from the final results and our outline; every number in it was checked
  against `results/*.csv` by a script. A fresh AI session that had not seen it written reviewed the text, and we
  revised and approved the final version.

The project was built in 15 parts. Each has a written spec with expected values, tests written and validated
before the code, and a check script. Headline numbers were recomputed with separate code: exact rational solves
for small N, and an exact integer residual that measures the error of any float vector to about 10 digits, up
to N = 1280.

## Known limits

- Timings and peak memory are from one Apple Silicon Mac. Counts, fill and probabilities are reproducible;
  rounding-level errors (a few u) depend on the BLAS and the machine.
- The stationary methods (Jacobi, Gauss-Seidel, SOR) were timed, but their error at the tiny entry was not
  measured. Jacobi and Gauss-Seidel were run up to N = 160, SOR up to N = 640.
- Refinement is correctly rounded with a direct inner solve. With a CG inner solve it can be one ulp off at
  some entries for N >= 160.
- GTH's 0.43 N u is a measured maximum over the sizes run, not a bound.
- A few numbers in `notes/proofs.md` and the specs come from outside checks and not from a CSV here; they are
  marked "outside check" (for example the correction term K and its conjectured closed form).
- "Not found" for the SOR result is provisional: Young (1971, ch. 13) and Adams and Jordan (1986) are still to
  be read.
- The FFT solver's errors at tiny entries depend on the FFT implementation; only their order of magnitude is
  meaningful.
- The check scripts are regression bands around these results, not proofs.

## Prior work

The model, the ICM comparison, the sextic regression, the four-player estimate 5.72 and the conjectured N⁻⁴
convergence are from P. Diaconis and S. N. Ethier,
[*Gambler's ruin and the ICM*](https://arxiv.org/abs/2011.07610), Statistical Science 37 (2022). They also note
(arXiv version 3, end of section 2.2) that I - Q is sparse, with at most seven nonzero entries per row, and report
that Lexing Ying computed N = 3200 in about 2 minutes on a laptop with off-the-shelf sparse matrix software (they
cite Davis 2006); their section 2.3 uses Jacobi iteration, about 2N² iterations. What we add is the analysis of
the solvers (fill, orderings, spectra, the accuracy of tiny entries), not the observation that the system is
sparse. The constant
Γ(1/3)⁹/(8π⁴) is due to Sangchul Lee (in that paper), and D. Denisov and V. Wachtel,
[*Harmonic measure in a multidimensional gambler's problem*](https://arxiv.org/abs/2212.11526), Ann. Appl.
Probab. 34 (2024), proved the asymptotics. The four-player exponent is from K. O'Connor and L. Saloff-Coste,
[*The 4-player gambler's ruin problem*](https://arxiv.org/abs/2209.05264) (2022). The largest ICM error (0.0360 at
stacks 25/87/88, N = 200) is on the Wikipedia page "Independent Chip Model".

For SOR, R. S. Varga, *Orderings of the successive overrelaxation scheme*, Pacific J. Math. 9 (1959), 925-939,
treats symmetric non-negative irreducible Jacobi matrices under every ordering: the Gauss-Seidel radius is at least
ρ_J², and the SOR radius is at least ω_b - 1 for every ω, with equality only for consistent orderings. For this
lattice we get the whole spectrum instead of a bound: the cubic, the optimality of Young's ω and the exponent 3/4.
We did not find these three in the sources we read; Young's *Iterative Solution of Large Linear Systems* (1971,
ch. 13) and Adams and Jordan, *Is SOR color-blind?* (1986), are still to be read. The structured condition number
is the formula of D. J. Higham and N. J. Higham, *Backward error and condition of structured linear systems*, SIAM
J. Matrix Anal. Appl. 13 (1992), eq. (3.4), evaluated for this chain. The other numerical methods are standard:
componentwise backward error and stopping tests (Oettli and Prager 1964; Arioli, Demmel and Duff 1989; Arioli,
Duff and Ruiz 1992), GTH elimination (Grassmann, Taksar and Heyman 1985), compensated dot products (Ogita, Rump
and Oishi 2005), nested dissection (George 1973), MIC(0) (Gustafsson 1978) and AMG (Ruge and Stüben 1987;
PyAMG).

The full reference list is in [`notes/references.md`](notes/references.md).

## License

MIT; see [`LICENSE`](LICENSE).
