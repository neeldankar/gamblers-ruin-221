# Decisions log

## 2026-11-03: phase 1, core and tests
- Built gr/states.py (lexicographic live states, lookup array), gr/matrix.py (A = I - Q vectorized
  over the 6 moves; right-hand sides from boundary values), gr/exact.py (independent Fraction code),
  gr/montecarlo.py (full-game simulation).
- Tests (46, all passing): state count; <= 7 nonzeros per row; symmetry; Q row sums = (6 - busts)/6;
  positive definiteness; N = 4 hand example (1/7, 3/7) and its six orders; float vs exact rationals for
  N <= 15 to 1e-12; closed forms t = 3x1x2x3/N and P(win) = xi/N at N = 10, 50, 200 and exactly in
  rationals; six orders sum to 1; relabeling identity vs direct solves; orders ending in k sum to xk/N;
  Diaconis-Ethier values (569/9456, Table 9 at (2,3,5), Table 4 at N = 300); Monte Carlo within 4 SE.
- Order probabilities use boundary value y_k/N on the face y_i = 0 (not an indicator): the order
  depends on the stacks at the moment of the first bust.
- The only solver so far is scipy's splu as a reference. Benchmarked solvers come in phase 2.


## Scaffold: chunks, specs and acceptance tests (Nov 9)
- Split the remaining work into chunks 1-12 (plan/README.md), each with a spec and pre-written acceptance tests.
- Every test was run against an independent reference implementation written outside this repo; the reference
  code is deliberately not included, so the implementation here is a second, independent one. Tests skip until
  their module exists (pytest.importorskip).
- Expected-result tables in each spec come from measurements on the reference (Linux container). Iteration
  counts and fill counts are deterministic; times are machine-dependent and therefore WARN-level only.
- Findings made while validating, now built into the specs: natural-order fill is exactly
  n + (N-3) + (N-1)(N-2)(N-3)/3; CG on b = 1 stops after exactly floor((N-1)/2) steps; MIC(0) has smallest
  preconditioned eigenvalue exactly 1; cond of the tiny entry is 2 E[T | event] ~ 0.388 N^2; CG's tiny-entry error
  is about cond_tiny * rtol; refinement with an accurate residual is correctly rounded; GTH is accurate to ~0.3 N u;
  the structured condition number (off-diagonals, row sums, b) is O(1).
- The tiny-entry constant Gamma(1/3)^9 / (8 pi^4) = 9.1195890 is published (Diaconis and Ethier 2022, Remark 4):
  it is twice their c. It is not one of our findings (corrected in chunk 4b).


## Environment: python-flint from PyPI (Nov 9)
- environment.yml pinned `python-flint=0.9`, but conda-forge only has up to 0.8.0, so `conda env create` could
  not solve. PyPI has 0.9.0 with a cp313 macOS arm64 wheel.
- Decided: drop python-flint from the conda dependencies, add `pip`, and install `python-flint==0.9.0` through a
  pip subsection. Every other pin is unchanged and comes from conda-forge.
- Set up on Apple Silicon with Miniforge (Homebrew cask, conda 26.9.4). Versions: Python 3.13.18, numpy 2.5.4,
  scipy 1.18.1, pyamg 5.3.0, numba 0.68.1, scikit-sparse 0.5.0, python-flint 0.9.0. `pytest -q`: 46 passed, 17 skipped.


## Chunk 1 spec fix: N list (Nov 9)
- The chunk 1 check "kappa_inf_over_N2 = 2/9 when 3 divides N" had no data: none of N = 10, 20, 40, 80, 160,
  320, 640 is divisible by 3, so the check could never run.
- Sanity-checked in the Project chat. Decided: N list becomes {10, 20, 30, 40, 80, 90, 160, 300, 320, 640}
  (`--quick`: 10, 20, 30, 40), eigsh still capped at 320, and a new FAIL row: when 3 does not divide N,
  kappa_inf_over_N2 is below 2/9 and within 1% of it for N >= 40 (max x1 x2 x3 is then just under (N/3)^3;
  at N = 40 the ratio is 2366/2370.4 = 0.998).


## Chunk 1: exact spectrum (Nov 9)
- gr/spectrum.py implements the spec's formulas directly. lambda_max is attained at (k, l) = (1, N - 2)
  (checked by brute force for N = 10, 11, 12, 30, 31); the docstring derives the closed form from that mode.
- kappa_inf computes ||A||_inf from the matrix (max absolute row sum) instead of hard-coding 2: it is 5/3 at
  N = 5, where every live state has a coordinate equal to 1, and 2 for N >= 6. ||A^{-1}||_inf = max t because
  A^{-1} >= 0 and A^{-1} 1 = t = 3 x1 x2 x3 / N.
- jacobi_rate is literally 1 - lambda_min(N), so the 1e-15 check holds exactly.
- gr/runlog.py: git_hash is the short HEAD hash plus "-dirty" when gr/ or experiments/ have uncommitted or
  untracked changes. The chunk 1 CSV therefore says d67e602-dirty: it was produced by the code in the
  "chunk 1: exact spectrum" commit, run before that commit existed. Chunk 11's run_all refuses a dirty tree, so
  the final results will carry a clean hash. CSV floats are written with full repr precision.
- e01: eigsh time is the median of 3 calls with A built (and converted to CSC) outside the timer. Full run:
  eigsh at N = 320 takes 0.53 s; max relative difference from the formula 3.1e-13.
- check_c01.py: all 9 rows PASS. kappa2/N^2 at N = 640 is 2.7e-6 below 9/(8 pi^2), consistent with the
  -pi^2/(9 N^2) relative correction from expanding lambda_max/lambda_min. No red flags.
- The figure uses fixed x ticks at 10, 20, 40, ..., 640 (labels at 80/90 and 300/320 collided otherwise).
- The env has no `tabulate`, so check_c01 formats its markdown data table by hand instead of DataFrame.to_markdown.


## Chunk 2: direct solvers, fill-in and orderings (Nov 9)
- gr/direct.py follows the spec's names and calls. Column counts: dense n - j and banded min(p+1, n-j) by
  formula; splu from a copy of SuperLU's L (`np.diff(L.tocsc().indptr)`); CHOLMOD from the factor's own
  `colcount` (equal to `L.nnz` per column and to `F.nnz` in total, checked at N = 20, 100, 400). CHOLMOD chose
  simplicial factors (`is_super` False) up to N = 400, so its `nnz` has no supernodal padding.
- scikit-sparse 0.5 (CHOLMOD) is installed and used; no CHOLMOD test skipped. tests c00-c02: 161 passed.
- SuperLU never pivoted: `perm_r == perm_c` and `L.nnz == U.nnz` for all four orders at N = 100, and splu
  NATURAL is exactly 2 x cholmod natural at every N. The module docstring gives the argument (column diagonal
  dominance survives elimination).
- Fill counts match the spec's reference table exactly for every order at N = 100-1200 (deterministic orderings,
  same counts on macOS arm64 as on the Linux reference).
- e02: A is built and converted to CSC outside the timer; the previous factor is freed before each of the three
  factorizations so only one big factor lives at a time. Backward error uses ||b||_inf = 1 in the denominator.
  `np.random.default_rng(221)` is created for convention only (this chunk uses b = 1 throughout).
- The gr package is not installed in the env, so experiments run as `PYTHONPATH=. python experiments/e02_direct.py`
  (same as chunk 1). check_c02 and f02 read only the CSV.
- check_c02 conventions: an exponent is the least-squares slope of log y vs log n over every row in the stated N
  range; "natural orders" = splu NATURAL and cholmod natural (the two the envelope formula names); missing rows give
  the check's own kind, never PASS. Added an automatic "red flags" section (splu = 2 x Cholesky, no ordering worse
  than natural, forward-error growth vs N^2, backward-error growth vs sqrt(n), err_over_kappa_u <= 1).
- Results (full run, git 7cd1f96): 16 PASS, 1 WARN, 0 FAIL; no red flags. Exponents: natural fill 1.500, flops
  2.000; metis/nesdis/MMD_AT_PLUS_A fill 1.118/1.116/1.123; amd/COLAMD/MMD_ATA 1.174/1.233/1.184; flops metis/nesdis
  1.529/1.532, amd 1.681. err_over_kappa_u 0.074-0.326 (max: splu NATURAL at N = 400); backward error 1.5-23.7 u.
- The WARN: cholmod amd setup at N = 1200 is 1.95 s against the spec's 2-30 s (reference: about 11 s). This Mac is
  faster than the reference container; amd is the cheapest ordering here (metis/nesdis take 5.4-5.6 s at N = 1200
  because the ordering itself costs more). Timing only; fill and flops are exact. Left as WARN for the Project chat.
- nesdis setup-time exponent is 1.15 over N = 400-1600 (reference about 1.24), inside [1.0, 1.7].
- Figure: one PNG with three panels; color = method family (4 validated hues), marker/line style = ordering. In
  panels (a) and (b) splu NATURAL lies exactly under cholmod natural (identical Cholesky-equivalent counts).
- Optional --big run (16 GB Mac, git 7cd1f96, results/e02_direct_big.csv): cholmod nesdis at N = 2400 has
  nnz 165,657,920, setup 29.3 s; at N = 3200 nnz 310,559,935, setup 65.3 s, solve 0.96 s. err_over_kappa_u 0.127
  at both, backward error 2.7e-15 to 3.2e-15 (12-14 u). Fill exponent from N = 1600 to 3200 is 1.10, still in the
  nested-dissection range. Not used by check_c02 (the spec has no expected rows for it).


## Chunk 3: conjugate gradients and preconditioners (Nov 10)
- gr/krylov.py follows the spec's names. cg is a textbook PCG. It sets r0 = b.copy() when x0 is None, so
  residuals[0] is exactly 1, and it stops on the recurrence residual, unpreconditioned for every M.
  ic0 is IKJ ILU(0) on the sorted CSR pattern of A in a numba loop. With MIC, dropped fill goes to the row's
  diagonal. The kernel returns the first non-positive pivot and Python raises ValueError. Then
  L = L_unit diag(sqrt(d)). AMG is `smoothed_aggregation_solver(A).aspreconditioner(cycle="V").matvec` with defaults.
  tests c00-c03: 205 passed (44 new).
- Numba: `@njit(cache=True)`; the cache lands in gr/__pycache__, which is git-ignored, so git_hash stays clean.
  `krylov.warmup()` (N = 10, ic0 + mic0 + cg) runs before any timer in both experiments.
- Triangular solves, a fix made after the first full run (commit 08efc8a). The first run (git 373ba4c) had
  ic0/none time per iteration at 4.3-5.1, which was a WARN at N = 640 (5.11 > 5). The spec reads that as slow
  triangular solves. Profiling at N = 1280: matvec 4.4 ms, but M(r) took 24.9 ms; the backward sweep
  (14.6 ms) reloaded z[i] on every inner step (numba cannot rule out aliasing), and the per-row divide sits on
  the row-to-row critical path. I kept z[i] in a local and multiplied by a precomputed 1/diag(L): M(r) is now
  16.8 ms and the ratio 3.1-3.7. Results agree with the old solve to 6e-15. Experiments were re-run on the
  new commit; the CSVs come from 08efc8a.
- e03_krylov conventions:
  - Direct rows use CHOLMOD nesdis, timed like everything else (median of 3 setups, median of 3 solves per rhs;
    a single run at N = 1280).
  - forward_error is NaN on direct rows (they are the reference), and their final_relres is the true residual.
  - bound is filled only for kind none.
  - time_per_iteration = solve_time / iterations.
- e03_convergence: x* is the CHOLMOD solution. The errors are computed inside the callback, so no iterates are
  stored. `--quick` uses N = 80 (the spec gives no quick size).
- check_c03 conventions:
  - Reading of the iteration-count tolerance: within 3% PASS, 3-10% WARN, beyond 10% FAIL.
  - "Six rhs" = setup + 6 x solve_time on random b.
  - The time_per_iteration ratio checks use every rhs.
  - Missing rows get the check's own kind.
  - Red flags are automatic. "Forward error much larger than about 1e-9" is flagged above 3e-9, the top of the
    spec's expected band.
  - Extras: err_A <= the Chebyshev bound for plain CG, and the ranking without b = ones.
- Results (git 08efc8a): 14 PASS, 0 WARN, 1 FAIL.
  - Iteration counts match the reference table exactly for none, ic0 and amg at every N. mic0 matches except
    N = 1280 (158 vs 157); the old solve gave 157, so this is rounding.
  - Exponents: none 0.985, ic0 0.972, mic0 0.553, amg 0.299. iterations/N for none is 1.85-1.93, and
    iterations/bound is 0.37-0.45.
  - b = ones: ratio 1.00 at N = 20, 40 and 1.03-1.08 above.
  - At N = 1280 (random b): none 18.5 s; ic0 0.30 + 17.8 s; mic0 0.27 + 3.8 s; amg 1.26 + 2.36 s; CHOLMOD nesdis
    6.5 s setup + 0.06 s per solve. Plain CG is about 2x faster per iteration than on the reference machine
    (7.8 ms vs about 16 ms), which is why IC(0) is no faster than plain CG in wall time here.
- The FAIL is the ranking check "amg < mic0 < ic0 < none at every N >= 80, every rhs": at N = 80, b = ones,
  ic0 takes 47 iterations while plain CG takes 40. Plain CG on b = 1 terminates after floor((N-1)/2) steps,
  because b touches only that many eigenvalues. IC(0) in lexicographic order is not invariant under the
  triangle's symmetries, so the preconditioned system loses that and needs about 0.46 N steps.
  - b = ones iterations: N = 80 ic0 47 vs none 40; N = 160 84 vs 85; N = 320 157 vs 172; N = 1280 590 vs 686.
  - The margin is one iteration at N = 160.
  - On random, out_first and order321 the ranking holds at all 15 (N, rhs).
  - My reading: the expected row is wrong for b = ones (story point 2 is the reason). The check prints FAIL
    as written; it goes to the Project chat. I did not edit plan/ or loosen the check.
- Red flag: forward error max 4.85e-9 (ic0, out_first, N = 1280), above the spec's 1e-11 to 3e-9 band but below
  its 1e-8 WARN line. Every row above 1e-9 is a probability rhs (out_first or order321) at N >= 640; random b
  stays at or below 4.1e-10. The likely cause is that the smooth probability solutions sit mostly in low modes,
  where error/residual amplification is near 1/lambda_min. This is a chunk 4 topic; flagged for the Project
  chat.
- Figures: f03_iterations (two panels), f03_convergence (one panel per rhs, end labels with iteration counts),
  f03_time (legend only; end labels collided). Colors are the validated categorical slots in fixed order,
  plus a marker per kind, because three slots are below 3:1 contrast.
- Spec fix after the Project chat sanity check (Nov 10). Both chunk 3 findings were judged spec mistakes, and
  plan/c03_krylov.md was edited as agreed:
  1. The ranking row now reads "every rhs except ones". A new WARN row "b = ones: ic0 vs none" was added
     (IC(0) in lexicographic order breaks the symmetry behind plain CG's floor((N-1)/2) termination).
  2. The forward_error expected value is now "1e-11 to 3e-9 up to N = 640, about 5e-9 at N = 1280". Its
     tolerances are unchanged. The red flag is now "Forward errors above about 1e-8 at rtol 1e-10".
- check_c03 follows suit:
  - The ranking skips b = ones.
  - The new row passes if ic0 > none at every N <= 80 and the two are within 5% at N = 160. The spec says
    "about equal", and 5% is my reading of that. Observed: N = 160 84 vs 85.
  - The red-flag threshold is now 1e-8.
  - The information-only "ranking without ones" extra is dropped, since it is now the main check.
- Re-ran check_c03 on the same CSVs (git 08efc8a; experiments not re-run): 16 PASS, 0 WARN, 0 FAIL, no red
  flags.

## Chunk 4: accuracy diagnosis of the tiny probabilities (Nov 10)
- Derivation of cond_i = 2 E_x[T | event] (in my words):
  - A = I - Q, where Q >= 0 has a zero diagonal. So |A| has the same entries as A except the off-diagonals
    flip sign: |A| = I + Q = 2I - A.
  - For the exact solution, A x = b with x, b >= 0. So |A||x| + |b| = (2I - A) x + b = 2x - b + b = 2x.
  - A is an M-matrix, so A^{-1} >= 0 and |A^{-1}| = A^{-1}. The componentwise condition number
    (|A^{-1}|(|A||x| + |b|))_i / x_i is therefore 2 (A^{-1} x)_i / x_i.
  - Meaning: A^{-1} = sum_k Q^k (the chain is absorbed, so the series converges). (Q^k x)_i = E_i[1{T > k} x(X_k)]
    = P_i(T > k and the event happens), by the Markov property at time k. Here T is the number of rounds until
    the first bust.
  - Summing over k >= 0 gives E_i[T 1{event}], since T > k holds for exactly T values of k. Dividing by
    x_i = P_i(event) gives E_i[T | event]. conditional_mean_time computes that ratio, and the test checks it
    against E[T] = 3 x1 x2 x3 / N for the sure event (x = 1).
  - Consequence: the tiny entry at (1, 1, N-2) has cond about 0.388 N^2. The event "the big stack goes out
    first" forces a long game, but the tiny number is still well conditioned: about N^2 u relative accuracy is
    possible.
- gr/accuracy.py follows the spec's names exactly.
  - componentwise_backward_error counts 0/0 rows as 0 (np.divide with where=den > 0).
  - flint_solve builds a dense fmpz_mat from 6N A and 6N b. It turns each fmpq result into a Fraction and then
    a float (correctly rounded), and raises ValueError when scale * A or scale * b is more than 1e-9 from an
    integer. Timing: N = 80 takes 25 s.
- Experiments:
  - Full runs took about 4 min on 1 thread. Experiments run as `PYTHONPATH=. python experiments/...`, as in
    earlier chunks.
  - e04_condition has extra columns n, method, ordering and omega_over_u. States are written as "(x1, x2, x3)".
  - e04_errors: on direct rows, kind holds the ordering and rtol/iterations are NaN.
  - e04_errors has one added column, max_err_over_bound = max_i rel_err_i / (2 cond_i max(omega, u)). The spec
    row "max_rel_err <= 2 cond_i omega in every entry" cannot be checked from the scalar max_rel_err. The
    max(omega, u) is the same convention the acceptance test uses.
  - At N >= 160, the cholmod row is its own reference, so its errors are exactly 0. splu and banded are
    measured against it.
  - e04_perturbation: rng = default_rng(221), fresh for each (N, eps), so a --quick row equals the full-run row.
    Its columns are worst_ratio_min/max and random_max_ratio (plus eps_cond_max and draws).
- f04_tiny_error: the "direct solver's error" mark needed a choice. At N = 640 the reference is the CHOLMOD
  solve, so CHOLMOD's own error is 0. I drew two horizontal marks instead: SuperLU's tiny-entry error against
  CHOLMOD (2.0e-13, two independent direct solves), and the certified bound max_i cond_i omega_direct (2.4e-10).
- check_c04 readings:
  - The 2e-6 relative tolerance on N3_x_tiny is also applied at N <= 80.
  - "Direct methods" means every method other than cg.
  - The mic0/amg ratio row covers every rtol.
  - The backward-error row ("CG at rtol 1e-10") covers every CG kind.
  - The red flag "CG at 1e-14 with componentwise omega near u" reads "near u" as below 100 u and looks only at
    N >= 80. At N <= 40, rtol 1e-14 is itself about 90 u.
  - I set all of these readings before the full run.
- Results (git 2567b4c): 16 PASS, 1 WARN, 1 FAIL, no red flags.
  - N^3 x_tiny = 9.1195890 at N >= 320 (N = 1280 is -1.9e-11 from the Gamma(1/3)^9 / (8 pi^4) limit; the
    constant is published (Diaconis and Ethier 2022, Remark 4)).
    order_321 is exactly half.
  - argmin and argmax cond are at (1, 1, N-2) for every N and both events. cond_tiny / N^2 rises from 0.3733 to
    0.3884, and its fitted exponent over N >= 160 is 2.0001.
  - omega_direct is 1.4-20.4 u. The certified bound is 6.2e-12 (N = 160), 4.6e-11 (320), 2.4e-10 (640) and
    1.2e-9 (1280; out_first_3, measured).
  - Direct solvers against the exact rationals (N <= 80): max relative error 1.9e-15 to 9.4e-14, at 4-13% of
    the per-entry bound 2 cond_i omega.
  - CG none matches the reference numbers: rel_err_tiny at rtol 1e-10 is 2.1e-8, 3.7e-8, 2.5e-8, 6.8e-7,
    5.8e-6 and 1.4e-5 (N = 20 to 640). rtol 1e-14 converged at every N, in 1331 iterations at N = 640 and 2623
    at N = 1280. At N = 1280, rtol 1e-6, the tiny entry is off by 196%.
  - mic0's ratio to the prediction is 0.00075-0.016 and amg's is 0.019-0.2. Perturbation ratios are within
    1.5e-5 of 1 for eps <= 1e-8 and 1.0015 at eps = 1e-6, N = 80. Random perturbations give 0.24-0.39.
- WARN: CG none, ratio_tiny_to_prediction for N >= 320 and rtol <= 1e-8. The range is 0.54-6.01; N = 320 and
  N = 640 sit inside [0.5, 2] (1.01-1.63 and 0.90-1.00).
  - The misses are at N = 1280: 6.01 at rtol 1e-8 and 2.11 at rtol 1e-12.
  - The spec's 0.9-1.6 band was measured up to N = 640. It already notes that the law underestimates at loose
    rtol (ratio about 4 at rtol 1e-6, N = 640). At N = 1280, rtol 1e-8 is loose in the same sense:
    cond_tiny * rtol is 6.4e-3, and CG's error has not yet settled into the lowest modes.
  - For the Project chat.
- FAIL: componentwise / normwise backward error at rtol 1e-10, N >= 80, must be above 100.
  - Plain CG passes easily: minimum 9.8e3, up to 1.2e7 at N = 1280. amg passes too (minimum 276).
  - mic0 fails at two rows: 14.7 (N = 80) and 30.9 (N = 160). It is above 100 from N = 320 on.
  - This fits the diagnosis rather than contradicting it. MIC(0) already gets the tiny entry 60-1300x better
    than cond_tiny * rtol, so its residual is spread less unevenly against |A||x| + |b|.
  - I think the spec row means plain CG ("CG with the usual normwise stopping rule", story point 4). I applied
    it to every kind because that was the literal reading, chosen before the data. I did not edit plan/ or
    loosen the check. For the Project chat.
- Spec fix after the Project chat sanity check (Nov 10). Both chunk 4 findings were judged spec wording issues,
  and plan/c04_accuracy.md was edited as agreed:
  1. The backward-error ratio row is now two rows. "CG kind none at rtol 1e-10" keeps above 100 (FAIL) and
     records the measured 9.8e3 to 1.2e7. A new row "CG kinds mic0 and amg at rtol 1e-10" requires above 10
     (WARN): mic0 is 15-31 at N = 80-160 because its errors are already componentwise-small, and amg is 276 and up.
  2. The ratio_tiny_to_prediction row (CG none) now records "at N = 1280 up to 6 at rtol 1e-8 and 2.1 at 1e-12".
     Its tolerance is [0.5, 2] for N <= 640 and [0.3, 8] at N = 1280.
- check_c04 follows suit:
  - Both backward-error rows use N >= 80. The mic0/amg row says no N; N >= 80 is the plain-CG range and covers
    the sizes its mic0 numbers come from.
  - The per-kind breakdown is now part of each row.
- Re-ran only check_c04, on the same CSVs (git 2567b4c; experiments not re-run): 19 PASS, 0 WARN, 0 FAIL, no
  red flags.


## Chunk 4b: fixes from the external review of chunks 1-4 (Nov 10)
- Why: two referee passes found five things to change (plan/c04b_review_fixes.md). The biggest: fl(1/6) =
  (1 - 2^-54)/6, so every float solver solves the stored system (I - (1+d)Q) x = (1+d) b, d = -2^-54. Its
  solution differs from the true probability by d E_i[T | event] = -(u/4) cond_i in entry i. flint_solve
  solves the ideal system, so most of the "direct solver error" in chunks 2 and 4 is this data term.
- Kept build_A and boundary_rhs unchanged, as the spec decided. The data term is reported in its own columns.
- gr/accuracy.py: DELTA_SIXTH, data_error_term(x, solve) = DELTA_SIXTH solve(x) / x, and
  aposteriori_bound(A, b, x, solve) = (omega + 8u) cond_i. gr/matrix.py: rhs_landing(S, y). All three follow
  the spec's one-line definitions exactly. All 15 new tests pass, and nothing in chunks 0-4 regressed
  (239 passed).
- e04_condition: certified_bound is renamed to aposteriori_bound, and its value now includes the + 8u.
  New columns: data_term_tiny and data_term_over_N2u.
- e04_errors:
  - The data-term vector is computed from x_ref with the reference factor, before the factor is freed.
  - Every row now has signed_err_tiny, solver_err_tiny, max_solver_err and at_reference_accuracy. The columns
    that do not apply to a row's reference are NaN or empty, which keeps the CSV column order fixed.
- e04_mechanism (new), my readings:
  - "Plain CG" is krylov.cg with M = None, the same as kind none in e04_errors.
  - The sampled states come from one default_rng(221) per N: rng.choice(n, 4000, replace=False), joined with
    the 200 smallest-x states (duplicates removed). The same states are used for all three rtols.
  - At --quick (N = 80, n = 3081) that is every state.
- f04_tiny_error:
  - Removed the prediction line and the "SuperLU vs CHOLMOD" line.
  - Added the dashed |data_term_tiny| line. The bound line is now the a posteriori bound.
  - A hollow marker means at_reference_accuracy; a legend entry says so.
- f04_mechanism: panel (a) uses abs_err_max from the rhs CSV (the true maximum over all states) for the
  1/x guide line, and marks the corner with a star. Panel (b) inverts the x axis to match f04_tiny_error.
- check_c04 readings (fixed before the full run):
  - The data_term_tiny row applies the 1e-3 relative tolerance to the listed values literally.
  - Before writing the check I found a problem: at N = 320, 640 and 1280 the spec lists only 3 significant
    figures (-1.10e-12, -4.42e-12, -1.77e-11). The values implied by the existing cond_tiny are -1.1038e-12,
    -4.4153e-12 and -1.7661e-11, which are 3.5e-3, 1.1e-3 and 2.2e-3 away. That is rounding in the spec, not
    an error in the formula.
  - The row therefore FAILs as written. I added an information-only line comparing the column with the exact
    prediction -(u/4) cond_tiny. I did not loosen the tolerance or edit plan/. This goes to the Project chat.
  - The g_norm tolerance is 1e-3 absolute, as in the acceptance test.
  - "Mechanism vs e04_errors" matches each out_first_3 row with the CG-none e04_errors row at the same N and rtol.
- plan/ edits: exactly the approved list.
  - The c02 point-2 replacement text has no comma before "and flops", so the sentence now reads "...is a
    local slope and flops to n^{3/2}". I left it word for word.
  - c04 line 75 (spec text for e04_errors) still says "trusted to its certified bound". That phrase is not
    on the approved list, so I left it (it is the only remaining "certified" in plan/c04_accuracy.md).
  - check_c02's expected text for err_over_kappa_u still says 0.10-0.25. The spec did not list check_c02, so
    it is unchanged; its tolerance [0.02, 1] is the same either way.

- Results (git 0328a23; e04_condition 11 s, e04_errors 3.7 min, e04_mechanism 41 s on 1 thread):
  32 PASS, 0 WARN, 1 FAIL; the only red flag is the data-term flag below. (The commit message of
  083d5ab says "33 PASS": that was my miscount. There are 33 rows: 19 from chunk 4 plus 14 new, because
  the spec's aposteriori_bound row renames an existing row.)
  - data_term_tiny = -(u/4) cond_tiny to 2.2e-16 relative at every N, and data_term_over_N2u -> -0.09709.
  - The solvers' own error at the tiny entry (exact reference, N <= 80) is 8.5e-17 to 2.5e-14. At N = 80
    that is -2.5e-14 for CHOLMOD and +2.3e-14 for SuperLU, against a data term of -6.9e-14. Every solver-only
    error at N = 40 and 80 is below the data term.
  - aposteriori_bound: 1.5e-11 (160), 8.1e-11 (320), 3.8e-10 (640), 1.8e-9 (1280). Up to rounding these are
    the spec's values.
  - (N3_x_tiny - C) N^4 = 34.325, 34.374, 34.317 at N = 80, 160, 320.
  - CG none, rtol 1e-6, N = 1280 gives a negative probability: -4.18e-9.
  - e04_mechanism:
    - Its out_first_3 rows match e04_errors exactly.
    - g_norm = 1.17023 in all 40 rows; the smallest state is (1, 1, N-2) for all four right-hand sides.
    - abs_err_smallest is 4.5e-5 to 0.022 of g_norm ||r||_2. That is wider than the spec's "observed 5e-4 to
      1.5e-2", but the row's test (the bound holds) passes.
    - Ratios at N = 640 are exactly the spec's: land_mid 34-48, land_quarter 440 to 8.0, order_321 10.3 to
      0.385. The median over all states is 1.8e-4 to 4.0e-4.
    - At N = 640, rtol 1e-10, the absolute error is 5e-13 at the corner, 1.9e-10 at the median and 1.6e-9 at
      the maximum.
- FAIL (for the Project chat): the data_term_tiny row, through rounding in the spec's listed values only.
  - The measured -1.1038e-12 (320), -4.4153e-12 (640) and -1.7661e-11 (1280) sit 3.4e-3, 1.1e-3 and 2.2e-3
    from the 3-figure values -1.10e-12, -4.42e-12 and -1.77e-11.
  - N <= 160 agree to 3e-4 or better. Matching the information-only line, the column agrees with the exact
    prediction -(u/4) cond_tiny to 2.2e-16.
  - Suggested fix: list N = 320, 640, 1280 to 5 figures (-1.1038e-12, -4.4153e-12, -1.7661e-11).


## Plan: 4b cleanups and chunk 7 revision (Nov 10)
- The Project chat sanity-checked the chunk 4b report and approved these edits; I made exactly these.
  1. data_term_tiny row: N = 320, 640, 1280 are now printed as -1.1038e-12, -4.4153e-12, -1.7661e-11, with
     the tolerance unchanged (1e-3 relative). The mechanism bound row now reads "observed 4.5e-5 to 2.2e-2".
     - Both rows were edited in plan/c04b_review_fixes.md and also in plan/c04_accuracy.md, which holds copies
       of the same rows (the user confirmed this).
     - Mirrored in check_c04.py (DATA_TERM_REF and the expected-text strings).
  2. plan/c02_direct.md story point 2 now reads: "Fill-reducing orders (minimum degree, nested dissection) cut
     fill to n log n (George 1973; the fitted exponent 1.1 is a local slope) and flops to n^{3/2}." The old
     "(George's nested dissection theorem for 2D meshes)" is gone, as in the approved text.
  3. plan/c04_accuracy.md (e04_errors spec): "trusted to its certified bound" became "a direct solve of the
     stored system; its own error is about the size of the data term". No "certified" is left in that file.
  4. check_c02.py: the expected text for err_over_kappa_u is now "0.07-0.33", with tolerances unchanged.
  5. plan/c07_fixes.md was replaced by the revised spec from the Project chat (moved, no copy left behind).
     The revision reports every chunk 7 result against both the stored solution and the true probability,
     and adds data_term_tiny and err_vs_stored_* columns and rows.
     - tests/c07_fixes/ was not part of this change. Before chunk 7, check that its tests still fit the
       revised spec.
- Reran only the checks, on the same CSVs (no experiment was rerun).
  - check_c04: 33 PASS, 0 WARN, 0 FAIL, no red flags. data_term_tiny now agrees with the listed values to 3e-4
    or better at every N.
  - check_c02: unchanged except for the expected text. err_over_kappa_u is 0.074 to 0.326, PASS.



## Chunk 7: accuracy fixes (Nov 10)
- Tests first: tests/c07_fixes (18 tests) still fit the revised spec. The names and signatures match, and 18 is
  the count the spec gives. All 257 tests in c00-c04 + c07 pass. GTH max errors at N = 20, 40, 60 are 8.0 u,
  11.7 u and 24.7 u: the spec's 8, 12, 25 u.
- gr/refine.py
  - accurate_residual: Dot2 (Ogita, Rump and Oishi) over the integer system (6N A, 6N b).
    - Why TwoProduct is exact here: Dekker's split cuts each factor into a high and a low half of at most 26
      significant bits. Each of the four partial products then has at most 52 bits and is exact in float64, so
      p + e = a x exactly. That holds for any doubles without overflow. Here it is even simpler: |Ai_ij| <= 6N
      < 2^26, so the split of Ai_ij is exact with a zero low half.
    - TwoSum is exact for any doubles. So B_i - sum_j Ai_ij x_j = s + (sum of the error terms) exactly, and the
      only roundings are the compensation sum (of size u times the errors, about u^2 times the terms), s + c,
      and the division by the scale. The result is about 2u per entry.
    - The integer system is the IDEAL one: rint(6N fl(1/6)) = N. So this residual belongs to the true problem,
      and refinement removes the data term as well as the solver's own error.
  - Refinement builds (Ai, B) once and computes x = solve(b) unless x0 is given. Its steps count residual
    corrections only (the initial solve is not a step), matching the tests: "2 steps" after a direct solve.
  - gth_solve: why it is subtraction-free.
    - Off-diagonals are <= 0, row sums >= 0 and b >= 0. Every multiplier l = a_ik / pivot is <= 0. The code
      writes every update as x += (nonnegative) * (same sign as x):
      - pivot = s_k + sum(-a_kj) (all terms >= 0);
      - s_i += (-l) s_k (both >= 0);
      - a_ij += (-l) a_kj (a_ij and a_kj both <= 0);
      - y_i += (-l) y_k;
      - x_k = (y_k + sum(-a_kj) x_j) / pivot.
    - The diagonal is never updated: it is rebuilt from the row sum when its row pivots. The row sums of the
      Schur complement are s_i - l s_k, because a_k. 1 = s_k - pivot_k.
    - No cancellation means every operation has relative error u, so the error grows like the number of
      operations along a path (about N), not like N^2.
    - Storage is the upper band, row-contiguous (ub[k, d] = a_{k,k+d}), so the inner update loop is contiguous
      in both rows. Forward substitution recomputes l = a_ki / pivot_k from the final row k (the same rounding as
      in the factorization), so no L is stored.
  - cg_componentwise: the krylov.cg recurrence, with omega checked at k = 0 and at every multiple of
    check_every. It stops early (rz = 0) if the recurrence residual is exactly 0. The experiments pass maxiter
    30000, as in chunk 4: the default 10 n would run for ages if omega stalled.
- e07_fixes
  - Rows are direct and ir_direct (they share one CHOLMOD factor, so ir_direct seconds = factor time + refinement
    time), gth (N <= 640), and for each kind cg 1e-10, cg_componentwise 1e-12 and 1e-14, ir_cg_mic0 / ir_cg_amg.
  - Timings are the median of 3 runs. The accuracy columns come from the last run (every method is
    deterministic).
  - At N >= 160 the reference is refinement from x_direct with the same factor, so the ir_direct row equals the
    reference: its errors are 0 by construction. GTH is the independent check there (see the red flags).
  - Extra columns: n, converged, setup_seconds (needed for the "under 50% of the factor time" row) and
    signed_err_tiny. err_vs_stored_tiny is signed (the spec's values carry signs); rel_err_tiny is absolute, as in
    chunk 4.
- e07_fft_check: chunk 6 is not built, so the script prints a message and writes no CSV. Its code path follows
  the spec and chunk 6's API fft_solve(N, b), but it is untested until chunk 6 lands. Its two check rows WARN with
  "no CSV".
  - Nov 11, after chunk 6. Ran e07_fft_check only (git 86834dc), then reran check_c07: 23 PASS, 1 WARN, 0 FAIL.
    - The FFT is the solver that is off. splu is within 0.070-0.077 N^2 u of ir_direct and has the sign of the
      data term.
    - The FFT's rel_err_smallest at N = 800 is 4.8e-7, which equals chunk 6's p123_reldiff. That WARNs: it is
      just under the 6e-7-2e-6 two reference implementations measured, and inside chunk 6's 1e-8-1e-4.
    - Most likely, a different FFT rounding pattern (rfft2) in this implementation.
- e07_structured: "each off-diagonal entry" is read literally. Every entry gets its own factor, so A' is
  not symmetric and the solves use SuperLU (gr.matrix.solve), not GTH.
  - The base system is rebuilt the same way (diagonal = row sum + sum|a_ij|), so only eps differs between x
    and x'.
  - Solver noise in the ratio is about 2 * 0.07 N^2 u / eps, about 4e-5 at N = 160.
  - Quick run: random max 1.48, 1.96, 2.21, 2.94, 2.41 (N = 10 ... 160). N = 80 is above the spec's
    "1.5-2.4", but far below the limit of 10. It may depend on the draw order or on the symmetric vs
    nonsymmetric reading. Push 3.85, 4.30, 4.53, 4.64 match the spec's 3.9, 4.3, 4.5, 4.6.
- check_c07 readings (fixed before the full run)
  - N = 400 values: the spec's gth (120 u), direct (8018 u) and factor (67) values are quoted at N = 400, which
    is not in e07_fixes' N list. The rules are applied at the N that exist, and N = 400 is printed "not
    measured". Not changed in plan/; it goes to the Project chat.
  - "cg rtol 1e-10 as in chunk 4": chunk 4's band at N = 640 ([3e-6, 6e-5] around 1.4e-5, a factor 0.21 to
    4.3) is applied around each listed value (60, 160, 640).
  - The cg_componentwise rows cover every kind. The iteration-ratio and converged rows use tol 1e-14 at every N.
  - Figures: f07_accuracy uses kind none for both CG lines. ir_direct (error exactly 0) is drawn hollow at
    1e-17. Colors are categorical slots 1-5 of the dataviz palette (validated; the low-contrast slots get
    markers + legend).
- Results (git 522a5a2; e07_fixes 24 min, e07_structured 2 s, 1 thread): 16 PASS, 4 WARN, 0 FAIL, plus one
  real red flag.
  - Refinement:
    - Every ir_* row at N <= 80 equals the exact rationals rounded to double (0 u).
    - ir_direct takes 2 steps at every N; ir_cg_mic0 and ir_cg_amg take 3, or 4 at N >= 640.
    - At N >= 160, ir_cg_* agree with ir_direct to 0-2 u.
    - Refinement costs 0.056 s at N = 640 against a 1.34 s factorization.
  - GTH:
    - 8, 12, 25, 34, 46, 60, 200 u at N = 20 ... 640 (0.19-0.42 N). The log-log slope is 0.86.
    - At N >= 160 it sits within 2e-15 to 2e-14 of the refined reference, against a data term of 3e-13 to
      4e-12. GTH never uses refinement, so this confirms that refinement lands on the TRUE probability, not
      the stored one.
  - Direct against the true probability: 0.065-0.13 N^2 u.
    - At N = 80 that is 848 u, against the spec's 431 u. The spec number is probably SuperLU or Linux; chunk 4
      saw the same CHOLMOD-on-Mac difference.
    - That is why the GTH factor at N = 80 is 25, not 13.
  - Direct err_vs_stored_tiny: +0.032 N^2 u at N >= 160, opposite in sign to the data term, as the spec says.
    At N <= 80 it is smaller and has the same sign (-2.5e-14 at N = 80, as chunk 4 measured on this Mac).
  - cg_componentwise tol 1e-14:
    - Within N >= 160, every kind's err_vs_stored_tiny is below the direct solver's.
    - Its rel_err_tiny is the data term (at most 0.005 cond_tiny tol).
    - Iteration ratios: none 1.25-1.49, mic0 1.36-1.90, amg 1.38-1.86, except one row below.
- Red flag (for the Project chat): plain CG (kind none) at N = 1280 never reaches omega <= 1e-14.
  - It hit maxiter 30000; the run log says the smallest omega on its history was 3.46e-14 (312 u), and the final
    omega in the CSV is 4.0e-14 (360 u).
  - mic0 and amg reach it at N = 1280 (64 u each). At N = 640, none only just made it (89.2 u, against a
    threshold of 1e-14 = 90 u).
  - So plain CG's attainable omega rises with N past 90 u somewhere between N = 640 and 1280. The spec's "CG can
    reach omega of 10 to 70 u" holds for the preconditioned kinds, not for plain CG at the largest N.
  - The accuracy cost is small: rel_err_tiny is 1.6e-11, about the data term, and err_vs_stored_tiny is
    1.3e-12, still below direct's 5.7e-12.
  - This failure also causes two WARNs: the iteration ratio at N = 1280 is 13.97 (= 30000 / 2147), and
    "converged" holds in 23/24 rows.
  - The smallest omega is only in the run log, not in the CSV. A min_omega column needs a ~25 min rerun; not
    done without asking.
- The other WARNs are the two e07_fft_check rows (no CSV, chunk 6 missing).
- f07_accuracy now draws the non-converged point hollow. This is a figure-script change only; the CSVs are
  unchanged.
- Side check in a scratch script, NOT in the CSVs: perturbing the off-diagonal pairs symmetrically gives
  structured_random_max of 1.1-1.6 over three seeds. The literal nonsymmetric reading (in the CSV) gives
  1.5-2.9, closer to the spec's 1.5-2.4. Either way the ratio stays O(1) while cond_max grows like N^2.

## Chunk 7 follow-up: spec fixes and e07_floor (Nov 11)
- The Project chat approved a list of edits; I made exactly those.
  - The deleted root c07_fixes.md was identical to plan/c07_fixes.md.
  - The chunk 7 entry now says 16 PASS: the report was right, I miscounted.
  - The pushed commit 145e515 still says "17 PASS" in its message. History was not rewritten.
  - plan/c07_fixes.md: goal text for fixes 1-3, "why 3 works", the e07_floor paragraph, 12 rows replaced,
    4 e07_floor rows added, red flag and "done when". Rewrapped to the file's line width; no wording changed.
  - The g_norm sentence ("1.1702 for N >= 40 ...") is fixed in notes/proofs.md section 4 and in
    plan/c04b_review_fixes.md "Math to record".
    - The docstring of tests/c04_accuracy/test_c04b_review.py (line 196) still says "for every N". tests/ is off
      limits, so it is left for the Project chat. The test itself uses N >= 160 and passes.
- check_c07 mirrors the new rows.
  - Rows using converged runs only name what they exclude.
  - The converged row and the red flag share the rule "every mic0 and amg run, and none up to N = 640" (must_converge).
  - The "extra" CG check skips plain CG, tol 1e-14, N = 1280, and says so.
  - N = 400 is gone (GTH_REF, DIRECT_REF, strings). DIRECT_REF and STORED_REF are deleted: they were unused.
- f07_accuracy panel (b) adds "CG + AMG, stop at omega <= 1e-14" in categorical slot 7 (violet), validated
  together with the panel's other line colors.
- e07_floor (git c7eebd8, 3.0 min, 1 thread). min_omega_in_u:
  | N | none | mic0 | amg |
  |---|---|---|---|
  | 80 | 10.1 | 6.0 | 3.9 |
  | 160 | 15.5 | 9.9 | 4.6 |
  | 320 | 25.0 | 19.3 | 7.1 |
  | 640 | 50.8 | 26.0 | 15.1 |
  | 1280 | 311.8 | 62.2 | 23.9 |
  - Plain CG's minimum falls at k = 1.40-1.60 k10, matching the Linux 1.40-1.61.
  - Plain CG at N = 1280 bottoms out at 3.46e-14, the value e07_fixes' run log showed over 30000 iterations.
    The floor is reached within 1.6 k10, so maxiter did not cut it.
  - The floor is not always the final value. Plain CG at N = 640 reaches 50.8 u at k = 1680 and then drifts
    back up to 90.2 u. e07_fixes stopped at 89.2 u, just under 90 u, because it checks every 10 iterations and
    stops at the first omega below tol.
  - amg at N = 80 gave 3.9 u here and 4.3 u in the --quick smoke test (same code), and 5.0 vs 4.6 u at 160.
    pyamg's setup is not bitwise reproducible from run to run, probably through its random spectral-radius
    estimate. The effect is within the tolerances. Not fixed: it would need a pyamg seed in gr/krylov.py.
- check_c07 (only the check was rerun; e07_fixes and e07_structured are unchanged): 22 PASS, 2 WARN, 0 FAIL,
  no red flags. The two WARNs are the e07_fft_check rows (chunk 6 not built).

## Chunk 8: ICM application (Nov 11)
- gr/icm.py: `icm_orders`, `place_probabilities`, `equity`, plus `ORDERS`. Labels as in gr.matrix: "ijk" = i out
  first, k wins. The docstring carries the two-line proof of the equity identity.
  `pytest tests/c00_core tests/c08_icm`: 80 passed (34 new).
- Spec readings in experiments/e08_icm.py:
  - States in e08_icm_errors are sorted strings "a-b-c". e08_wikipedia keeps player 1 first ("198-1-1").
  - max_rel_err_p3 is unsigned, |P_ICM(3rd) - P(3rd)| / P(3rd). The ICM overrates it, so the sign is +.
  - Maxima are over all three players: `np.argmax` on (3, n) arrays. Ties would go to the first in C order.
    The spec gives runner-up gaps of at least 1.3e-6, so this does not matter.
  - frac_middle_overrated: the denominator is the number of states with three distinct stacks.
  - `seconds` in e08_icm_errors covers the solve plus the analysis. In e08_limit it is the solve only.
  - e08_states_N120 is also written under --quick, so the chunk 11 pipeline can draw f08_icm_map from quick
    results.
  - PUBLISHED is copied into the experiment from the test file, not imported (experiments do not import tests).
- check_c08: a row whose listed N is missing gets the row's kind, never PASS. So a --quick results folder
  shows FAIL on the per-N rows; that is the intended behaviour.
- f08_limit: orders with the same winner k sum to x_k/N, the same at every N, so their |P(N) - P(N/2)| are
  equal and the lines coincide. The second order of each pair is drawn dashed with hollow markers and labelled
  "same as". The six colors are categorical slots 1-6. They pass the validator's adjacent-pair gates; three are
  below 3:1 contrast, so each series also gets its own marker shape and the data is in the report.
- f08_icm_map: barycentric triangle, `tripcolor` (gouraud) on the lattice. Blue-gray-red diverging, symmetric
  about 0. The zero contour is dashed, and the extreme over- and underrate states are marked.
- Full run (git b9c10ec, 7 s in total, 1 thread): check_c08 gives 18 PASS, 0 WARN, 0 FAIL, no red flags.
  - Every value matches the spec to well inside its tolerance. max_abs_err_p2 rises 0.035889 -> 0.036050.
  - obs_order is 3.998-4.000 at N = 320 and 3.979-4.030 at N = 640 (rounding shows there, as the spec says).
  - The N = 640 solve took 3.8 s.
  - identity_max_dev grows about 4x per doubling of N: 2.3e-13 (30) to 3.8e-11 (480). It is a rounding residue
    of differences of O(1) sums, still under the 1e-10 limit at 480, but would pass it near N = 960. Fine for
    the spec's N list; worth knowing if chunk 10 reuses it at larger N.

## Chunk 8 follow-up: prior work (Nov 11)
- The Project chat found prior work: Diaconis and Ethier, arXiv:2011.07610v2.
  - Conjecture 4.2(b) is the N^-4 rate at fixed proportions. Their Table 9 uses the same 2:3:5 stacks.
  - Section 2.7, Remark 2 says the exact P(leader busts first) at (1, 1, N-2) is of order 1/N^3, against the
    ICM's 1/N^2.
- Not found in their paper, so ours:
  - the largest second-place error, 0.036, and where it sits;
  - the sign pattern at every state (short stacks overrated, big stacks underrated);
  - the equity identity (equity error = (w2 - w3) times the 2nd-place error).
- plan/c08_icm.md now cites them in fact 3, fact 4 and the "Why fourth order" paragraph (approved wording,
  wording only). The isotropy argument is labelled our heuristic, not a proof. No code, check, experiment or
  figure changed.

## Chunk 6: FFT fast solver (Nov 11)
- gr/fft_solver.py: `fft_solve(N, b)`, plus the cached helpers `_group(N)` and `_symbol(N)`.
  - The group is a breadth-first closure of {identity} under R1, R2, R3. Keys are (L, t mod 3N).
    The 18-element size and the 9/9 sign split are asserted.
  - Odd extension by fancy-index `+=`. Each group element is one-to-one, so no index repeats within one g.
  - Then `scipy.fft.rfft2` / `irfft2` with workers=1. sigma[0, 0] is set to 1 and the (0, 0) coefficient is
    zeroed, so there is no division by zero.
  - `_symbol` cache has maxsize 2. The experiment clears it between N to keep the N = 1600 peak down.
  - Link to chunk 1 checked by hand: sigma at (2k + l, k + 2l) matches `gr.spectrum.eigenvalues(9)` to 2.2e-16.
  - `pytest tests/c00_core tests/c06_fft`: 66 passed (20 new). Full `pytest -q`: 311 passed, 34 skipped.
- experiments/e06_fft.py, spec readings:
  - The splu timing is `splu(A.tocsc()).solve(ones)` (setup + solve). A is built once, outside the timing.
  - min_p123 is the argmin of the splu solution. The added column `min_state` (player 1 first) records where
    it sits, so the check can confirm it is (N-2, 1, 1).
  - Each random b comes from a fresh `default_rng(221)` (the spec's definition), so err_vs_splu and
    resid_random use the same b.
  - Run as `PYTHONPATH=. python experiments/e06_fft.py` (gr is not installed), as in earlier chunks.
- check_c06:
  - A row whose N is missing gets its kind, never PASS. "For every N" rows need 50 ... 1600; splu rows need
    50 ... 800.
  - min_p123 x N^3 uses an absolute tolerance of 0.001 at every N. A read-only look before writing the check
    gave 4.559797 at N = 50 and 4.559795 at 100-400.
  - The timing slope is a least-squares fit of log seconds_fft on log n over N = 200 ... 1600.
- Results (full run, git 84eec92, 63 s wall, peak RSS 1.4 GB): check_c06 gives 10 PASS, 0 WARN, 0 FAIL, and no
  red flags.
  - fwd_err_over_eps_kappa 0.017-0.37. resid_random up to 3.1e-12 at N = 1600. err_vs_splu 0.08-0.16 eps k2.
  - FFT 1.89 s at N = 1600, timing slope 1.17. Speedup over splu 10x at N = 400 and 22x at N = 800 (rfft2).
  - p123_reldiff rises from 1.9e-12 (N = 50) to 4.8e-7 (N = 800), a ratio of 2.4e5. It dips slightly from
    N = 100 to 200, as the spec allows.

## Chunk 7b: fixes from the external review of chunks 4b and 7 (Nov 11)
- Why: review 2 found four things.
  - The structured sensitivity grows like 1.22 N. Chunk 7 never tried the worst direction, so its "2-5 eps at
    every N" was the random-perturbation level only.
  - "Direct has an N^2 u error" was measured on one solver (supernodal CHOLMOD).
  - The error has three sources (stopping rule, stored data, the solver's own arithmetic), not two.
  - Wording: the stored solution is an exact identity, not first order; Dot2 is not "about 2u" in general; the
    4u test is not a proof.
- Files: the spec and test came from ~/Downloads, moved to plan/c07b_review_fixes.md and
  tests/c07_fixes/test_c07b_review.py. Identical copies (checked with cmp) also sat untracked in the repo root;
  those were deleted.
- Code:
  - `gr.accuracy.structured_condition` and `gr.refine.exact_residual` (with `_scaled_ints`) are the spec's
    reference code, unchanged apart from docstrings.
  - Docstring-only edits: refine module item 2, `accurate_residual`, `iterative_refinement`, and accuracy's
    `data_error_term`. `build_A`, `gth_solve`, `accurate_residual` and `iterative_refinement` keep their code.
  - `pytest tests/c00_core tests/c04_accuracy tests/c07_fixes`: 118 passed (20 new). Full suite: 331 passed,
    34 skipped.
- Approved text edits, made exactly as listed:
  - plan/c07_fixes.md edits 1-13, rewrapped to the file's width. The structured rows replace the old three in
    place, and the baselines rows go at the end of the Expected table.
  - notes/proofs.md: sections 7-9, verbatim.
  - The test_c04b_review.py docstring now reads "for N >= 40" (the item left open in chunk 7's follow-up).
- e07_structured:
  - The old computations keep their order, so the old columns do not change for N <= 160. The new ones come
    after `cond_max`.
  - kappa and g use one splu of the base structured matrix. coherent_tiny uses build_A and x0 = solve(A, b), as
    in the spec.
  - The attaining, coherent and drift ratios are signed.
  - structured_argmax_state is stored as the string "(x1, x2, x3)".
- e07_baselines:
  - One CHOLMOD nesdis factor F per N applies A^-1 in the error formulas.
  - `seconds` is one run from A to xhat, factorization included. cholmod_default and ir_direct reuse F, so F's
    setup time is added to them. This is not a benchmark.
  - banded_int is `direct.factorize(A6, "banded_cholesky", "natural")` on `integer_system(A, b, 6)`.
  - This scikit-sparse has the `supernodal_mode` keyword, so no row is skipped.
- check_c07:
  - Mirrors edits 10-12 and adds the 26 rows. A row with a list of values needs every listed N present. The
    ir_direct ulp row needs N = 1280. "Equals simplicial/supernodal" compares at the N where both rows exist.
  - The structured red flag also requires coherent_tiny = N - 3 (1e-4).
  - The report gains a table of the new e07_structured columns and an e07_baselines table.
- Regression checks vs independent confirmations: the rows quoting Mac values (direct err_vs_stored, gth beats
  direct, cg_componentwise err_vs_stored, the FFT value at N = 800, and so on) were rewritten from the Mac run,
  so passing them is a regression result. The independent confirmations are:
  - the exact-rational rows (N <= 80);
  - GTH against refinement;
  - the exact-integer rows of e07_baselines;
  - the 7b rows taken from the Project chat's Linux code (structured values, data term, ulp).
- Figures:
  - f07_structured: five series (slots 1-5 of the validated palette; chunk 7's three keep their colors) and
    guides 0.39 N^2 and 1.22 N. The legend sits outside the plot.
  - f07_baselines: each method keeps one color in both panels. Panel (a) uses slots 1, 3, 4, 5, 6, 7 and
    panel (b) slots 1, 2, 7, 8; each set was validated in its order (all checks pass, contrast WARN is relieved
    by the legend and the CSV table).
  - cholmod_int has no slot left, so it is drawn in ink with its own marker and dash. cholmod_default has hollow
    markers because it coincides with simplicial or supernodal.
- Results:
  - Runs from git 3ccfc4e, 1 thread: e07_structured 1:48, e07_baselines 1:17, peak RSS 2.4 GB.
  - check_c07: 46 PASS, 1 WARN, 0 FAIL, no red flags.
  - Every structured value matches the Project chat's Linux numbers to the printed digits. kappa_tiny =
    779.2398 at N = 640 (1.2176 N), and the attaining perturbation reaches it to 2.3e-6. coherent_tiny =
    637.0017 (N - 3).
  - ir_direct is within half an ulp at every N up to 1280 (0.499999 at 1280).
  - cholmod_default equals simplicial for N <= 80 and supernodal for N >= 160, to the bit. It also matches
    e07_fixes' err_vs_stored to 0.2%.
  - The WARN: simplicial CHOLMOD's own error on the Mac is -0.018, -0.021, -0.022 N^2 u (N = 160, 320, 640),
    against -0.006 on Linux, so the |.| < 0.02 bound is crossed at 320 and 640. Machine-dependent, like
    supernodal's +0.032 here vs +0.05 on Linux. Left as WARN for the Project chat; the range is not changed.

## Chunk 5: stationary methods and the SOR 3/4 law (Nov 11)
- gr/stationary.py: `jacobi`, `gauss_seidel` (= `sor` with omega = 1), `sor`, `young_omega`, `iteration_matrix`,
  `spectral_radius`, plus `warmup()`.
  - Three numba kernels over the CSR arrays: a Jacobi sweep into a second buffer (buffers swapped each sweep),
    an in-place forward SOR sweep in StateSpace order, and ||b - A x||_2. The diagonal is precomputed and the
    sweeps skip j == i inside the row loop, so the CSR index order does not matter.
  - One Python driver loop for all three methods. It records the residual of x_k, stops if it is <= rtol or if
    k == maxiter, and otherwise sweeps. A Python loop per sweep costs about a microsecond; that is negligible
    next to the kernels and easier to read than a fully compiled loop.
  - `iteration_matrix`: Jacobi is I - D^-1 A. SOR is `np.linalg.solve(D + omega L, (1 - omega) D - omega U)` from
    np.tril/np.triu of the dense A.
  - `pytest tests/c00_core tests/c05_stationary`: 113 passed (67 new). Full `pytest -q`: 398 passed, 39 skipped.
- Experiments, spec readings:
  - rho_J comes from the formula in every script. `gr.spectrum.jacobi_rate` is the same number, but the spec
    gives the cosine form.
  - e05_iterations: `seconds` is one run of the solver call. The direct solve and the rhs are outside it.
  - e05_omega_sweep: `seconds` is the two SOR runs of the row. The dense rho is not included.
  - e05_sor_spectra: `seconds_dense` is the wall time of all three dense iteration matrices and eigenvalue
    problems of that N (build + eigvals). The WARN row (under 5 min at N = 100) is read as the total.
  - Each random b comes from a fresh `default_rng(221)` per N.
- check_c05, readings:
  - A row with a missing N gets its kind, never PASS.
  - "jacobi: rate / rho_J" uses every b kind. So does "GS rate / rho_gs_dense" at N = 10, 20, 40, 80.
  - The two count rows use the tolerance max(1% of the count, 1 sweep).
  - Fine-grid "best": the fewest sweeps on the fine grid, with ties going to the smallest |offset|.
    "Fewer" is 1 - best / (count at offset 0).
  - "omega = 1.00 rows" compares both iterations_ones and iterations_random with the gauss_seidel rows.
  - The SOR out_first values are printed in their own table without a range, as the spec says.
  - The report shows the omega sweep as summary rows per N (omega = 1.00, omega*, best ones, best random).
    All 273 rows are in the CSV.
- Quick run (scratch): every value the spec quotes for N <= 40 is reproduced. Examples:
  - SOR 31, 64, 129 sweeps;
  - rho_SOR(N = 6) - (sqrt 5 - 2) = -8e-17;
  - gap x N^4 = 10.133 ... 18.792;
  - best fine ones offset +0.0175 (14%) at N = 20.
- Results (full runs from git a9b0187, 1 thread): e05_iterations 90 s, e05_omega_sweep 50 s, e05_sor_spectra
  199 s (seconds_dense 148 s at N = 100). check_c05 gives 28 PASS, 0 WARN, 0 FAIL, and no red flags.
  - Every reference count matches exactly: Jacobi 169 ... 44322, GS 86 ... 22163, SOR 31 ... 2062.
  - SOR b = ones: exponent_ratio 0.7485-0.7502, iterations / 3/4-law prediction 1.076-1.080, iterations / Young
    1.434-1.441, iterations / N 3.20-3.23.
  - law_relerr is at most 1.5e-14 at all 13 N. rho_SOR(6) - (sqrt 5 - 2) = -8e-17. gap x N^4 rises from 10.133 to
    19.201. sor_over_young falls from 1.6180 to 1.0260.
  - Omega sweep: rho_dense is smallest exactly at omega* (N = 20, 40). The best b = ones counts sit at +0.0175,
    +0.0125 and +0.0075, with 14%, 16% and 17% fewer sweeps. These are the spec's measured values.
  - SOR b = out_first (no range): exponent_ratio 0.750, 0.751, 0.758, 0.784, 0.845, 0.917, 0.970 for N = 10 ... 640.
    The count falls below Young's prediction at N = 320 (713 vs 718.1) and N = 640 (1377 vs 1436.2), as the
    spec describes. This is the run stopping before the slowest mode takes over, not evidence for Young's law.

## Chunk 9: four players (Nov 11)

- Build:
  - `gr/four.py` holds FourStateSpace and LumpedSpace, as the spec and the tests require. This is an exception to the
    CLAUDE.md rule that state indexing lives only in gr/states.py. That rule stays true for the three-player chain.
  - Lookup: states are stored in lexicographic order of (x1, x2, x3), so the integer key
    (x1 (N+1) + x2) (N+1) + x3 is sorted and `np.searchsorted` finds an index. This needs O(n) memory, where a dense
    (N+1)^3 lookup would not. The enumeration loops over x1 and vectorizes (x2, x3).
  - build_lumped counts the moves between sorted states as integers and divides by 12 once. So diag(weights) A_L is
    symmetric to the last bit. Self-loops (a, a+1) -> (a+1, a) lower the diagonal.
  - solve_lumped solves S v = W^(1/2) b with S = W^(1/2) A_L W^(-1/2), symmetrized as (S + S^T)/2 against rounding.
    It uses CHOLMOD (METIS ordering) and falls back to SuperLU without scikit-sparse.
  - `pytest tests/c00_core tests/c09_four`: 83 passed (37 new). Full `pytest -q`: 435 passed, 42 skipped.
- Experiment readings:
  - The `cholmod` method uses the METIS ordering. A pre-check at N = 60 gave nnz(L) = 7,999,881 with
    `order="default"` and with `"metis"`. AMD gave 13,489,047 and NESDIS gave 7,527,941. The spec's 8.0e6 is
    therefore METIS, which is also what CHOLMOD's default picks here. `gr.direct.factorize(A, "cholmod", "metis")`.
  - `splu` is SuperLU COLAMD, `splu_mmd` is MMD_AT_PLUS_A, both through `gr.direct`. `amg_cg` is pyamg
    `smoothed_aggregation_solver(A).solve(e2, tol=1e-12, accel="cg", maxiter=500)`, and iters is the number of
    residuals minus 1. The right-hand side is e2 (not b = 1), so the exact answer 6 e4 is known.
  - rel_err = max|x - 6 e4| / max(6 e4).
  - Timings: a worker repeats setup and solve 3 times (median) unless the first setup + solve takes 60 s or more.
  - e2_identity_relerr is the larger of max|A (6 e4) - e2| / max e2 and max|A^{-1} e2 - 6 e4| / max(6 e4).
  - e09_identities uses one CHOLMOD factor for its 10 right-hand sides.
- Memory safety:
  - Every e09_solvers run and every four-player lumped solve runs in its own worker process, and peak_rss_mb is
    that process's ru_maxrss.
  - The parent polls the worker's RSS (`ps`) every 0.5 s. It kills the worker above 60% of the free memory at
    the start of the run (the red flag's "60% of free memory"). Free memory = free + inactive + speculative pages
    from vm_stat, which is conservative on macOS.
  - A direct method skips a size when its projected factor memory exceeds 3 GB, and then skips every larger size.
    The projection is 8 bytes x nnz_factor, the e02 memory_MB_est convention, with nnz fitted log-log against n
    on the sizes already done (slope 1.5 assumed from a single point).
- f09_big_stack draws its slope guides a factor 4 below each curve, so both curves and both guides stay visible.
- check_c09, readings decided before the full run:
  - A run stopped by the memory rules is listed but does not count as missing. Every other planned (method, N)
    must be ok.
  - amg_cg iters "growing slowly": every N = 40 ... 150 in [9, 14], and iters(150) >= iters(40).
  - The amg_cg time slope uses all its sizes. The cholmod nnz and setup slopes use N = 60, 80, 100.
  - "splu several times larger" means the peak_rss ratio is at least 3 at N = 60.
  - "Ratio tends to 1/6" means the three exact fractions, plus |n_lumped / n_full - 1/6| decreasing in N.
  - alpha_extrapolated is the intercept of a least-squares line slope = a + c / N_mid through the last four local
    slopes, with N_mid = sqrt(N_prev N).
  - The red flag "AMG iterations growing like N" fires if iters(200) / iters(20) exceeds sqrt(200 / 20).
- Quick run (scratch): every four-player P for N = 8 ... 40 matches the spec to within 2.3e-13 relative.
  T ranges at N = 20 are within 4e-7 of the spec. P N^3 (three players) = 9.119590 at N = 80.
- First full run (git 86005db), measurement problem found and fixed before any results were committed:
  - The worker ran its 3 timing repeats inside one process. scikit-sparse 0.5 does not give a CHOLMOD factor's
    memory back. At N = 60, RSS went 241 -> 374 -> 488 MB over three METIS factorizations, even with `del` and
    gc.collect between them, so peak_rss_mb counted three factors.
    - That run reported cholmod at 497 MB (N = 60) and 1452 MB (N = 80), against 0.2 and 0.65 GB in the spec's
      reference.
    - It killed cholmod at N = 100 at the 2.05 GB guard, 16 s in, most likely during a repeat.
  - Fix: each repeat is its own worker process (the spec's "each solver run happens in a fresh subprocess").
    The parent takes the median of setup_s and solve_s, and the largest peak_rss_mb and rel_err.
  - Every worker now warms up on N = 8 before timing, so a fresh process does not count the scikit-sparse import
    or the library's first-call setup. Without it, the cholmod setup at N = 20 read 0.019 s instead of 0.005 s.
  - That run's other numbers agree with the spec: all P values, slopes 5.72055 (last) and 5.72098
    (extrapolated), and amg_cg 7 ... 14 iterations. It was replaced by the run below.
- Results: full run from git e2f4ae7, 1 thread, about 10 min. check_c09 gives 20 PASS, 1 WARN, 0 FAIL, and no red flags.
  - Free memory at the start was 4915 MB, so workers were killed above 2949 MB. None was killed.
  - Skipped for memory: only splu (COLAMD) at N = 100. Its projected factor was 3.5 GB > 3 GB, from nnz 3.65e7
    and 1.54e8 at N = 60 and 80. At N = 80 it took one 76 s run and peaked at 1828 MB (from the Nov 11 run).
  - splu_mmd at N = 100 ran (205 s, one run): its projected factor was under 3 GB (nnz 2.81e8, 2.2 GB of values).
    But its peak, 2944 MB (from the Nov 11 run), came within 5 MB of the kill line. On a machine with less free memory the guard would
    have stopped it. This run is the reason the guard exists.
  - cholmod (METIS) nnz(L) is 8.0e6, 2.76e7 and 7.45e7 at N = 60, 80 and 100 (within 0.2% of the spec), with
    slope 1.42. Peak memory is 240, 616 and 1463 MB (from the Nov 11 run), close to the reference's 0.2 / 0.65 / 1.7 GB now that each
    run has its own process.
  - WARN: the cholmod setup_s slope is 1.663 (setup 0.56, 2.24 and 7.75 s at N = 60, 80, 100), against
    [1.7, 2.6]. This is a timing row. This Mac factors N = 100 in 7.8 s against 73 s on the validation container,
    and a fixed per-factor cost (ordering, symbolic analysis) flattens the slope over a range this short.
    Read as machine speed, not a theory miss. nnz grows like n^1.42, as the theory says.
  - amg_cg: 7, 9, 10, 11, 12, 13, 13, 14 iterations for N = 20 ... 200, time slope 0.976, rel_err at most 8.1e-14.
    N = 200 (n = 1.29M) takes 3.2 s setup + 4.0 s solve and 1.39 GB.
  - Lumped chain: every P is within 3.1e-13 relative of the spec. Local slopes rise from 5.6762 to 5.7205.
    alpha_extrapolated is 5.7210 (last slope 5.72055). N = 200 takes 10.2 s and 1.9 GB with CHOLMOD.
  - Three players: slope 3.00000 and P N^3 = 9.119589.

## Chunk 9 review fixes (Nov 11)
The Project chat accepted chunk 9 after rechecking it on Linux with its own code: its own builder, its own
lumping, and exact rationals at N = 5-8. Every P matches to 4e-14, and nnz(L) matches entry for entry. It
approved the edits below to plan/c09_four_players.md and CLAUDE.md. tests/ is unchanged.
- The WARN explanation in the chunk 9 entry was wrong. The low cholmod setup_s slope (1.66) is not a fixed
  per-factor overhead. The flop count, sum colcount^2 of the METIS factor, grows like n^2.09, as theory says:
  5.2907e9, 3.1766e10 and 1.4145e11 at N = 60, 80, 100. On Linux, setup time tracks flops at a constant
  3.0 GFLOP/s, a slope of 2.1. On this Mac the flop rate rises with supernode size, from 9.4 to 14.2 to
  18.2 GFLOP/s, so the time slope is lower. Changes:
  - The check now tests flops as a FAIL row (slope in [1.9, 2.3], each value within 1%). Flops do not
    depend on the machine.
  - setup_s keeps a WARN row with a band, [1.4, 2.6], that covers both machines.
  - e09_solvers gains a `flops` column, computed for cholmod only and NaN for the other methods.
- The memory growth between CHOLMOD factorizations, recorded in the chunk 9 entry, is a Mac observation.
  The Project chat did not reproduce it on Linux with scikit-sparse 0.5.1: ru_maxrss stayed flat at 166 MB
  over 3 METIS factorizations at N = 60. Keeping one process per timing repeat costs nothing either way.
- Exponent credit. O'Connor and Saloff-Coste (arXiv:2209.05264, 2022, Theorem 1.1) prove that P is of order
  N^-alpha, with alpha = sqrt(1/4 + lambda) - 1/2, where lambda (about 38.447) is the first Dirichlet
  eigenvalue of the tetrahedron's spherical vertex triangle. The paper prints alpha ~ 5.68, which does not
  follow from its own lambda and formula; those give 5.7207. The Project chat computed lambda = 38.446962
  independently, with P1 finite elements and Richardson extrapolation, so alpha = 5.720688.
- 1/N^2 fit. The local slopes approach alpha like alpha - 4.4 / N^2, not like 1/N. alpha_rows now fits
  slope = a + c / N_mid^2 over the last four slopes. On the earlier slopes this fit gives 5.720687; the old
  1/N fit gave 5.72098. The alpha row is now a FAIL row: 5.720688, tolerance 1e-4.
- CLAUDE.md: the indexing rule now says that the four-player spaces of chunk 9 live in gr/four.py, so a
  later session does not "fix" it.
- Commits: the code, check, spec and notes go first ("chunk 9: review fixes"), then the rerun's results.
  CLAUDE.md requires that order.
- Rerun results. The full run used git e27cb2e and 1 thread, on AC power with ChatGPT and Chrome closed
  and Cursor still open; it took about 10 min.
  - Free memory at the start was 4946 MB (free + inactive + speculative pages from vm_stat), so the kill
    limit was 2968 MB. Swap use was 8.7 GB before the run.
  - No run was killed. splu (COLAMD) at N = 100 was skipped again, because its projected factor was
    3.5 GB, over the 3 GB limit. splu_mmd at N = 100 ran with a peak of 2922 MB, only 46 MB under the kill
    limit. Chunk 11 reruns everything on a freshly restarted machine, and only its CSVs go in the final
    report.
  - check_c09 gives 22 PASS, 0 WARN, 0 FAIL, and no red flags.
  - cholmod flops are 5.2907e9, 3.1766e10 and 1.4145e11 at N = 60, 80, 100, which match the Linux
    values to all printed digits; the slope is 2.085. Setup times are 0.55, 2.21 and 7.71 s, a slope of
    1.677 and a flop rate of 9.7, 14.4 and 18.4 GFLOP/s.
  - alpha_extrapolated is 5.720687 (1/N^2 fit), 1.2e-6 below the cone value 5.720688. The last local
    slope is 5.72055.

## Chunk 10: extras, least squares by QR and unequal skill (Nov 12)
- gr/extras.py has the names the spec lists. All 35 chunk 10 tests passed on the first run, and so does the
  full suite.
- Part A fits:
  - fit_normal_equations forms X^T X and uses scipy cho_factor / cho_solve.
  - fit_qr uses np.linalg.qr (LAPACK Householder, reduced) and solve_triangular.
  - fit_svd uses the thin SVD.
  - ne_column_scaled lives in the experiment script, not in gr/: divide each column by its 2-norm, solve the
    normal equations, divide the coefficients by the same norms.
- Part B:
  - build_A_bt writes the move probability as s_a / (3 (s_a + s_b)). With equal skills that is exactly
    1/6, so it equals build_A bit for bit.
  - p2_win uses l = log(s_j / s_k). It takes expm1(y l) / expm1(N l) when k is stronger, and
    exp((y - N) l) expm1(-y l) / expm1(-N l) when k is weaker, so no factor above 1 is ever formed.
  - symmetrize_bt scales each COO entry by exp((lp_row - lp_col) / 2).
- e10_bt_solvers:
  - CG on S is our gr.krylov.cg, the chunk 3 convention: stop at ||r_k|| <= rtol ||b|| on the recurrence
    residual.
  - GMRES is scipy's, called exactly as the spec writes it. iters counts inner iterations
    (callback_type="pr_norm").
  - seconds is the median of 3 solves. Building A and S is setup and is not timed. For splu_S the
    factorization counts as part of the solve.
  - lowpi is the ceil(0.1 n) states with the smallest log pi.
- The extra CSV e10_bt_states_N80 holds per-state errors at N = 80 for P(strongest wins). The figure needs
  them, and figures may read only CSVs; this follows the e08_states_N120 precedent.
- Overflow:
  - "naive pi" is prod s_i^x_i at (1, 1, N-2). It is inf from N = 1026 (1.5 * 2^1024).
  - "naive sqrt(pi)" is prod sqrt(s_i)^x_i, inf from N = 2050. Taking sqrt of the naive pi would
    overflow at 1026 too, so this is the only reading that gives the spec's 2050.
  - The naive S at N = 1030 is sqrt(pi_x) A_xy / sqrt(pi_y) from the naive pi, computed entry by entry. A
    first attempt built it from prod sqrt(s_i)^x_i, which is still finite at 1030, and had no non-finite
    entries. A second attempt used the sparse product diags(sqrt pi) @ A @ diags(1/sqrt pi), which reported
    only 24 non-finite entries where the entry-wise formula finds 204, so I used the entry-wise formula.
    204 non-finite entries is about 34 inf-pi states times 6 neighbours.
- check_c10 readings for rows that list only observed values:
  - ne_column_scaled (WARN): at least 10x qr and inside [1e-8, 1e-4].
  - Degree sweep: degrees 2-6 within 1e-3 relative (FAIL), degree 8 within 10% (WARN), and 213 must stay
    >= 0.02 (FAIL).
  - gmres iters (WARN): 59 exactly for P(weakest wins). P(strongest wins) within 2% of 122, 291 and 512,
    and within 5% of "about 820".
  - cg iters (WARN): in [61, 80] for every N and right-hand side.
  - cg P(strongest wins) (FAIL): below 1e-3 at N = 40 and above 1e-3 at N >= 80.
  - cg E[rounds] (WARN): within a factor of 10 of 2.4e-8, 1.3e-2 and 0.45.
  - A row is never PASS when an N or order it lists is missing.
- QR coefficient error. On this Mac, QR's coefficients differ from the SVD's by 1.6e-10 (321), 1.8e-11
  (312) and 1.9e-13 (213), against the spec's observed 7e-14 to 2e-11. Both QR and SVD carry a coefficient
  error of order cond(X) eps = 2e-9, so the difference between them depends on the LAPACK build. The FAIL
  row (below 1e-7) passes easily.
- Not checked: Diaconis and Ethier's exact regression design (degree, state set, targets). Nothing here
  is compared with their published coefficients.
- Full run: git 818b38a, 1 thread, 28 s in total. check_c10 gives 30 PASS, 0 WARN, 0 FAIL, and no red
  flags.
  - GMRES(30) on A: 59 iterations for P(weakest wins) at every N. For P(strongest wins) it takes 122, 291,
    512 and 819 at N = 40 ... 320. Its largest error is 2.5e-9.
  - CG on S: 61 to 80 iterations. Its P(strongest wins) error is 7.3e-7, 0.33, 1.0 and 1.0 at
    N = 40 ... 320.
  - Tightening CG to rtol 1e-15 does not rescue it at N >= 160: the error is still 0.98 and 1.0 after 115
    iterations, because the S-residual cannot see states whose sqrt(pi) is 2^-78 below the top.
  - splu_S stays within 2.1e-14.

## Pre-chunk-11 fixes (Nov 12)

Approved in the Project chat. Code, spec and check changes only: no experiment was rerun and nothing in results/
or figures/ was regenerated, because chunk 11 regenerates everything from one commit.

1. Seeded pyamg. Its setup estimates a spectral radius from an unseeded np.random.rand, so two identical AMG
   runs differed by 3e-11 at N = 320 (Project chat check). With `np.random.seed(221)` on the line before each
   `smoothed_aggregation_solver(...)` call (gr/krylov.py make_preconditioner, experiments/worker_e09.py amg_cg)
   the runs are bit-identical, as pyamg's own docstring recommends.
2. Renamed experiments/e09_worker.py to experiments/worker_e09.py. tests/c11_pipeline globs
   experiments/e[0-9][0-9]*.py and run_all.py will run every eNN_*.py; the worker is not an experiment and exits
   with an error without --method/--N. Updated WORKER and the docstring in e09_four.py, the worker's usage line,
   and plan/c09_four_players.md.
3. The cholmod_simplicial own_err_over_N2u band (N >= 160) was set from Linux values only (about -0.006); the
   Mac gives -0.018 to -0.022. The band is now "absolute value below 0.05" (WARN) in plan/c07_fixes.md,
   plan/c07b_review_fixes.md and checks/check_c07.py.
4. The GTH vs band Cholesky ratios in the spec text are now the same-machine (Mac) values, 10.8 and 20.5:
   "about 11 at N = 320 and 20 at N = 640 on the Mac" (was 13 and 19).
5. e07_fixes gets a `corrections` column: for ir_* rows the size of each refinement correction relative to x
   (max_i |d_i| / |x_i|), one %.3e value per step joined with ";"; empty otherwise. Review 2, question 5: how fast
   refinement converges. No check row; check_c07 prints them under "Information".
6. e07_floor gets `max_x_corner_ratio` and `max_x_inf_ratio` from a second plain gr.krylov.cg run (rtol 0, the
   same maxiter 4 k10, x0 = 0) whose callback records |x_k[tiny]| and max |x_k| for every iterate, against the
   CHOLMOD nesdis solve. Greenbaum (1997): rounding in the recursively updated residual grows with the largest
   iterate, so an overshooting iterate at the corner could explain plain CG's componentwise floor (review 2,
   question 4). No check row; check_c07 prints them under "Information".
7. check_c07 treats a missing new column as "not measured" (the committed CSVs predate them); every check script
   was run on a copy of the committed results/ to confirm none crashes.
8. Chunk 10 rows that had no stated tolerance (check_c10 used my readings, listed in the chunk 10 entry above)
   now state it in plan/c10_extras.md, and one-machine "observed" values now give both machines: qr and the
   normal equations (LAPACK dependent), ne_column_scaled (at least 10x qr and in [1e-8, 1e-4]), gmres30_A iters
   (within 2%, 5% for the N = 320 value; Mac 819), cg_S_1e-10 E[rounds] (each within a factor 10; Mac 0.75 at 320).
   check_c10's Expected text copies the new rows; its behavior is unchanged.

## Chunk 11: pipeline (Nov 12)

Built gr/runlog.py `repeats()`, experiments/run_all.py, experiments/peak_wrapper.py, figures/make_all.py and
checks/check_all.py, with the four additions approved in the Project chat and two answers given this session.

- Quick runs never touch results/. run_all passes `--outdir` to every experiment. With `--quick` the outdir
  defaults to /tmp/c11quick, and run_all refuses an outdir that resolves to results/. The log goes to
  `<outdir>/run_all_log.csv`.
- Resume rule: without `--force`, a script is skipped only if the log has a row for it with exit_code 0,
  quick False and the current git hash. Quick runs therefore never skip. Log columns: script, start, end,
  seconds, exit_code, peak_mb, free_mem_mb_start, quick, repeats, git_hash. A row is appended as soon as each
  experiment ends, so an interrupted run keeps what finished.
- A full run refuses to start if `git status --porcelain -- gr experiments` is not empty (as the spec says).
  `--quick` only warns, because its output goes to a scratch folder; that is what let the quick run come before
  the pipeline commit.
- Peak memory: each experiment runs under experiments/peak_wrapper.py, whose only child is that experiment, so
  its `getrusage(RUSAGE_CHILDREN).ru_maxrss` is that experiment's own peak, including the e09 worker processes
  it waits for. ru_maxrss is in bytes on macOS (/2**20) and in kilobytes on Linux (/2**10). The name
  peak_wrapper.py does not match the eNN_* glob.
- free_memory_mb() moved from experiments/e09_four.py to gr/runlog.py (code unchanged), so run_all measures free
  memory at the start of each experiment exactly as e09 does.
- repeats() (GR_REPEATS, default 3; run_all sets 5, or --repeats) replaces the hard-coded medians only: REPEATS
  in e01, e02, e07_fixes, e09_four (one process per repeat; its status reads "median of 5 processes") and e10;
  e03_krylov's repeats_for; e06's median_seconds. The single-run rules stay: e03 at N = 1280, e09 runs over
  60 s, e02 --big. Timings documented as single runs (e05_*, e07_baselines, e08, e09 big_stack) stay single
  runs (your answer, Nov 12): turning them into medians would add 1 to 1.5 h and change what their seconds
  columns mean.
- e02_direct_big.csv (the optional 6 GB --big run, git 7cd1f96, read by no check or figure): the overnight run
  leaves it out to stay under 4 GB. After the full run, `run_all.py --e02-big` reruns only `e02_direct.py --big`
  at the same commit. It writes only e02_direct_big.csv and is logged as e02_direct_big. check_all exempts the
  file from the one-hash check only if its hash differs from the run's, and then says that the rerun was
  skipped. The e02_direct_big log row is not counted in the 4 GB peak row.
- check_all.py runs every check_cNN.py with `--results`, so the cNN_report.md files are regenerated. It counts
  their PASS/WARN/FAIL/FLAG stdout lines, evaluates the chunk 11 Expected results table (latest log row per
  script), and writes results/final_report.md.
  - The "results equal to the per-chunk runs" row is PASS when nothing changed by more than 1e-12, and WARN
    "for review in the Project chat" otherwise. It does not judge individual changes.
  - A check script that exits nonzero without printing FAIL lines (a crash) counts as FAIL.
- Changes table (against `git show 5de66f4:results/<name>.csv`):
  - Rows are matched by N, the text columns that name a row (not *_state, status, solver, corrections or
    at_reference_accuracy), and the occurrence number within that key.
  - Timing and memory columns (names with time, second, speedup, rss, mem, _mb, MB, or a _s suffix) are left
    out, and so are the metadata columns.
  - Numbers: the largest |new - old| / |old|. Text and booleans: the count of differing rows.
  - Tested on a copy of results/: 0 changes against itself, and a planted 1e-9 change and a deleted row were
    both reported. pandas 3 str columns keep NaN through astype(str), so NaN is filled with "" before text
    comparisons.

## Checkpoint 3 review (Nov 14)

Two outside reviews of the final run (results ee2db14, code 2ef9083), plus an independent re-check in the Project
chat, found no wrong number in the CSVs. Every fix this round is to wording, citations, checks, figures and
robustness. The approved spec is plan/c11b_review3_fixes.md (a verbatim copy of the fix prompt). Part A changes no
file under gr/ or experiments/ (`git diff --stat ee2db14 -- gr experiments` is empty).

Corrections to earlier entries:
1. The scaffold entry (Nov 9, lines 26-28) listed three "findings": "CG's tiny-entry error is about cond_tiny *
   rtol", "refinement with an accurate residual is correctly rounded", and "the structured condition number is
   O(1)". All three are superseded. Chunk 4b showed that a residual test bounds the absolute error, not
   cond_tiny * rtol. Correct rounding is a measurement (chunk 7b), not a finding of the scaffold. The structured
   number grows like 1.22 N, and random perturbations give an rms that still creeps up (0.78 to 1.14 eps) rather
   than O(1) (this entry; notes/proofs.md section 7).
2. "Not found in their paper, so ours: the largest second-place error" (chunk 8) is wrong. The Wikipedia page
   "Independent Chip Model" (section "Comparison to gambler's ruin") already gives 25/87/88 at N = 200 as the
   largest difference. Ours is the scan over N, the sign pattern and the equity identity.
3. Exponent credit: Diaconis and Ethier's Table 11 already has the four-player values (divided by 6) and the
   estimate 5.72. Ours is the cone-eigenvalue refinement to 5.720688, N up to 200, and the 1/N^2 rate.
4. The chunk 10 regression is Diaconis and Ethier's section 3 (Table 6), reproduced, not a fit of our own design.
5. The expansion of b = 1 in the sine eigenvectors behind CG's finite termination is Bruss, Louchard and Turner
   (2003). The CG statement is our corollary of it.
6. The constant C = Gamma(1/3)^9/(8 pi^4) is now a theorem (Denisov and Wachtel 2024, Corollary 4), not just
   Lee's unpublished derivation. The N^-4 rate and its coefficient K stay measured or conjectured.
7. The memory guard cannot prevent swapping: under memory pressure peak RSS levels off. SuperLU-MMD at N = 100
   "finished" at 2922 MB on Nov 11 and passed 4.7 GB on Nov 14. Memory is therefore reported as factor nonzeros
   (f09 panel (b)), and the Nov 11 time of 203 s for that run is not quoted.
8. "nnz grows like n^1.42, as the theory says" (chunk 9) becomes "near the 3D order 4/3": the measured local
   slopes are 1.39 to 1.47 and do not converge on this range. The orders are Lipton, Rose and Tarjan's (3D);
   George 1973 is the 2D result, and it applies to nested dissection only.
9. The SOR 3/4 law is a theorem (notes/proofs.md section 10), no longer a computational finding. Wording: "not
   found in the literature", never "new".

Part A choices made in this session:
- check_all.py takes the code hash from `git log -1 --format=%h -- gr experiments` (plus "-dirty" by the
  gr.runlog.git_hash rule), because at a results commit HEAD is no longer the hash the CSVs carry. The old code
  gave 2 FAIL at ee2db14. The c11 spec table now has both "one git hash across all CSVs" and "CSV hashes equal the
  code hash", so check_all emits both rows: the first needs a single hash that is not dirty, the second needs it
  to equal the code hash. "No row missing against the baseline run" also counts a baseline CSV that is gone
  entirely (`git ls-tree <baseline>:results`).
- The check scripts' Expected strings were synced to the edited spec rows (user's choice): check_c05 law_relerr,
  check_c09 nnz/flops wording, and check_all's "results equal" text. No logic changed. The opposite mismatch is
  left as it is: check_c07 rows 1 and 12 now differ from plan/c07_fixes.md's table rows, which the fix spec did
  not change. That goes to the Project chat.
- f09 panel (b): amg_cg has no factor, so the n guide anchored on its peak RSS is replaced by an n^(4/3) guide
  through CHOLMOD's largest run. The "stopped by the memory guard" note is built from the CSV's `killed:` rows.
- f07_accuracy: refinement is drawn from e07_baselines' max_true_err_in_u. That is the largest error over all
  entries, so it is a bound at the tiny state.
- f05: Young's dashed prediction is the same count for every b, so it already serves as the guide for the two new
  thin SOR lines. Long labels in f02 (c) and f06 are wrapped onto two lines; the text is the spec's.
- tests/c05_stationary/test_c05_theorem.py (43 tests) moved in unchanged. `pytest -q`: 513 passed, 42 skipped.
- `python checks/check_all.py` (baseline 5de66f4, unchanged default): 0 FAIL. The c11 rows are 5 PASS and 4 WARN
  (WARN lines, total time, peak memory, results equal). Code at git 2ef9083; HEAD ee2db14.

## Checkpoint 3 fixes, part B: code (Nov 14)

Spec: plan/c11b_review3_fixes.md, part B. The full rerun is Neel's (never `run_all.py` without `--quick` here).

- B1 experiments/e09_cone.py: lam1 and alpha are byte-identical to review3_inputs/c09-cone-fem.py (checked by
  extracting both function texts). --quick (m = 16, 32, 64): octant 11.99999995, tetrahedron vertex
  38.44696165, alpha 5.72068820. The full meshes (m = 64 ... 512), run alone into a scratch folder to preview B6:
  octant 12.000000000 (-1.3e-13), tetrahedron vertex 38.446962018, alpha 5.720688227. All three B6 rows pass,
  and e09_alpha players 4 (5.7206868) is 1.4e-6 from it. check_c09 reads alpha from that CSV (no typed constant;
  NaN, so FAIL, if the file is missing) and has the three e09_cone rows.
- B2 rms_random_tiny is computed after everything else and goes last in the row. A quick run gives 0.7761, 0.8348
  at N = 10, 20, and every existing column at those N is bit-identical to results/e07_structured.csv.
- B3 alpha_rows fits in 1/N_mid^4 for three players and 1/N_mid^2 for four. Recomputed from the committed
  big_stack slopes: players 3 gives 3.0000000171 (the Project chat's value), and players 4 is bit-identical
  (5.72068677760647; x**1.0 is exact).
- B4 run_all writes run_all_manifest.json after every successful experiment (the CSVs whose mtime is at or after
  the experiment's start), and already_done needs the last log row, the manifest hash and every CSV's sha256.
  Exercised on a synthetic log and manifest: match, other hash, last row failed or quick, CSV edited, deleted or
  restored, and no manifest all behave as intended. check_all has "CSVs match the run manifest" (SKIP without a
  manifest). results/run_all_log.csv is deleted (git rm; it stays in history) so the rerun's log starts clean.
- B5 as specified, and the eight tests in tests/c11b_review3 pass (seven failed before the fix).
- cg_componentwise's extra final omega and e07_floor (Neel's decision this session). e07_floor calls it with
  maxiter = 4 k10, which is not a multiple of check_every in 9 of 15 rows. So e07_floor now keeps only the
  check-point omegas, `info["omegas"][: iterations // c + 1]`, exactly the old array, and its k_at_min = j c stays
  right. The B6 changes row now says e07_floor.csv must be bit-identical. Measured: the extra entry would not
  have moved anything on this Mac. With the experiment's thread settings, the omega of the returned x equals the
  last check point's bit for bit at N = 320 (none, mic0), 640 (none) and 1280 (none, mic0), and the quick run
  (N = 80, 160) is bit-identical with and without the trim. CG has stagnated by then. So the trim is a safeguard
  that makes bit-identity and k_at_min hold whatever the rounding, not a fix of a measured change. Other callers:
  e07_fixes always stops on a check point (all 48 cg_componentwise rows; the unconverged N = 1280 run stops at
  30000, a multiple of 10, 5 and 1), and the two tests in tests/c07_fixes converge on a check point.
- `pytest -q`: 521 passed, 43 skipped. B6 says 42 skipped, but the opt-in pipeline test is parametrized over the
  experiments, so e09_cone adds one skipped case (20 to 21). All 43 skips are that pipeline test.

## Checkpoint 4 review fixes: texts and check_all (Nov 26)

A fourth outside review (six reviewers, a synthesis, then a second check of the synthesis) read everything at
79fe27e: 0 Critical, 8 Major, no headline number wrong. This commit applies the text fixes as one patch, written
and tested in the Project chat. Nothing under gr/ or experiments/ changes, so the code hash stays 5a73f57 and the
committed CSVs stay valid: no rerun.

- M1. Refinement with a CG inner solve is not always correctly rounded for N >= 160: in 4 of the 8 runs it differs
  from the direct-refined vector by one ulp at some entries. The texts now restrict "correctly rounded" to the
  direct inner solve, and the check row is renamed "ir_cg_* within 1 ulp of ir_direct".
- M2. check_all compared the stamped hash (HEAD at the run) with the code hash (last commit that touched gr/ or
  experiments/), so a rerun at any later commit failed three rows. check_all now maps every stamp to its code hash
  (code_hash_at). Without git history the hash rows and the two baseline rows are WARN. gr/runlog.py is unchanged
  on purpose: changing it would change the code hash and force a full rerun. Tested in the Project chat: a clone
  one commit past the results (exit 0), a rerun of e01 at that commit (exit 0; the old script exits 1 there), a
  copy without .git (exit 0, WARN rows), a dirty gr/ and a new commit in gr/ (both exit 1, as they should).
- M3. "Twice the expected game length" is now "twice the expected number of rounds until the first bust".
- M4. GTH's "below 0.42 N u" is now "at most 0.43 N u (the largest, 0.424 N u, at N = 80): a measurement, not a
  bound". The check and test limits are unchanged.
- M5. Diaconis and Ethier (arXiv version 3, section 2.2) already note the sparsity and report a direct solve at
  N = 3200 by L. Ying: credited in the README.
- M6. The local argument for the N^-4 rate is Denisov and Wachtel's Lemma 7: credited in c08.
- M7. Varga 1959 covers the SOR inequalities for every ordering: credited in the README, c05 and proofs.md. "Not
  found" now names what was not found (the cubic, the optimality of Young's omega, the exponent 3/4) and where.
- M8. The structured condition number formula is Higham and Higham 1992, eq. (3.4): credited.
- SOR proof (notes/proofs.md, section 10): three gaps closed (normality shown directly, irreducibility of M, the
  simplicity of +q^(3/2) and -q^(3/2)); part 6 lists all six colour orders; the theorem is stated for N >= 4.
- Numbers that exist only in reviewers' runs are marked "outside check" in place of new CSV columns.
- README: ranges in place of single numbers for CG, SOR and the condition numbers; what the reproduce commands
  overwrite; "every check passes" in place of "0 failed checks".

Not done, still open: the expected-results tables with stale timings (c02, c03, c06, c11), test renames, figure
label fixes, a reference list, and new CSV columns for the outside-check numbers (the true N^3 x_tiny, the
three-player N = 561 fill, an exact least-squares solve, an ICM scan over every N). Still to read: Young 1971
ch. 13, Adams and Jordan 1986, Rohn 1989, the Alfa-Xue-Ye papers.

## Repo cleanup before the report (Dec 7)

The in-class final presentations were cancelled, so the only deliverable is the written report (one PDF, due
Dec 18), and no code is submitted. The repository is public and is the source the report is written from, so it
got a public-facing cleanup: its figures go into the report as they are.

- Figures: the label fixes from the checkpoint 4 review (f02, f03_iterations, f04_tiny_error, f06, f07_accuracy,
  f07_structured, f08_limit, f09_solvers, f10_bt_errors, f10_regression). The 12 report figures (f01, f02,
  f03_iterations, f04_condition, f04_tiny_error, f04_mechanism, f05_iterations, f07_baselines, f07_accuracy,
  f08_icm_map, f08_limit, docs/game.png) are about 7 in wide at 200 dpi, with every text at least 7.5 pt when
  scaled to 6.5 in (mathtext sub- and superscripts excepted). Only presentation changed. f09_solvers adds hollow
  markers for its single runs and a second SuperLU colour. docs/make_readme_figure.py matched the font name
  "Inter" as a substring (it hit ".Hiragino Kaku Gothic Interface"), so it now matches the exact name and game.png
  is drawn in DejaVu Sans on this Mac; the inline "10^-3" contour label no longer fits and is not drawn.
- Checks: names and texts only, plus the two run-cost rows of check_all.py, which now describe the final run on
  one Mac (1.33 h, band 0.67 to 2 h; 6292 MB in e04_errors, limit 8 GB). check_all's default baseline is ee2db14;
  the changes row is named "values changed against the baseline (ee2db14)"; a missing run manifest is FAIL.
  is_timing_or_memory now matches whole "_"-separated name parts, so cond_times_rtol, gs_gap_times_N4,
  p1_second and icm_p1_second are compared (none changed). Rows that compare a column with the formula it was
  computed from now say so (c01 jacobi_rate, c04 data term, c05 omega = 1, c07 true - own); the c04 K row says it
  is a weak check.
- Tests: names and texts only. Two refinement tests are named for the tolerance they assert (within 2u of exact;
  within half an ulp of exact at N = 160), test_banded_fill_is_the_full_band is test_band_storage_count, and the
  docstrings no longer name the Project chat or Codex. Still 521 passed, 43 skipped.
- plan/: the private study-guide pointers ("Learn first") are removed, every Time line is marked as a planning
  estimate, the stale timing and memory values in c02, c03, c06, c11 and c11b carry the final-run value beside
  them, and c11b says where the review3_inputs files now live.
- notes/references.md: rebuilt from the checked list; Malmuth-Harville (plan/c08) and Kershaw's matrix (plan/c03)
  are added as "(details to confirm)".
- README: status (presentations cancelled), result 5 (SOR) moved into the Stationary methods row, "How it was
  built and checked", "Known limits", the other standard methods cited by name, and an MIT license.
- Nothing under gr/, experiments/ or results/*.csv changed; the code hash is still 5a73f57.

## Chunk 12: the report (Dec 10)

- The in-class final presentations were cancelled, so no slides were made; the written report is the only
  deliverable.
- The report was written in LaTeX in a Claude Project chat; the source is kept outside the repo. Its numbers are
  typed in the text and were checked against `results/*.csv` with a numbers-ledger script, in place of the
  `make_numbers.py` macros and `checks/check_report.py` that plan/c12_report.md asked for. The spec now says so
  at the top.
- One external review by a fresh AI session that had not seen the report written, before the final edits by
  Neel and David.
- The submitted PDF (15 pages) is in `report/`; report/README.md, the top-level README and plan/README.md no
  longer say the report is coming.
- Nothing under gr/, experiments/ or results/*.csv changed; the code hash is still 5a73f57.
