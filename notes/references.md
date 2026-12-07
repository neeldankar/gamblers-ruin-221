# References

Every entry is cited somewhere in this repository (the README, `proofs.md`, the specs) or in the report.
Entries marked [checked] were matched against the publisher's or an index's page on Dec 7, 2026. The others are
standard references whose details were not re-checked. "Not opened" means we know the work only through another
source.

## The model, the ICM and the asymptotics

1. P. Diaconis and S. N. Ethier. Gambler's ruin and the ICM. *Statistical Science* 37 (2022).
   arXiv:2011.07610, version 3 cited. Cited for the model, the ICM comparison, the sextic regression, the
   four-player estimate 5.72 and the conjectured N⁻⁴ convergence; end of section 2.2 (I - Q is sparse; L. Ying's
   solve at N = 3200), section 2.3 (Jacobi iteration), section 2.6, Theorem 2.5 and Remark 4 (the constant).
2. Sangchul Lee. The constant Γ(1/3)⁹/(8π⁴). Unpublished; reported in item 1, Remark 4.
3. T. S. Ferguson. A Brownian approximation for the three-player problem. Unpublished; reported in items 1 and 4.
   Not opened.
4. F. T. Bruss, G. Louchard and J. W. Turner. On the N-tower problem and related problems. *Adv. Appl. Probab.*
   35(1) (2003), 278-294. [checked] Cited for eq. (2.1) and Theorem 2.1 (the expansion of the constant vector in
   the eigenvectors of this chain) and section 2 (the spectrum of this chain).
5. A. Engel. The computer solves the three tower problem. *Amer. Math. Monthly* 100(1) (1993), 62-64. [checked]
   Cited for the closed forms P(win) = x_i / N and E[T] = 3 x1 x2 x3 / N.
6. D. Denisov and V. Wachtel. Harmonic measure in a multidimensional gambler's problem. *Ann. Appl. Probab.* 34
   (2024), 4387-4407. arXiv:2212.11526. Cited for Corollary 4 (the asymptotics), Proposition 5 (the rate N⁻³)
   and Lemma 7.
7. K. O'Connor and L. Saloff-Coste. The 4-player gambler's ruin problem. arXiv:2209.05264 (2022). [checked]
   Cited for the four-player exponent.
8. Wikipedia, "Independent Chip Model", https://en.wikipedia.org/wiki/Independent_Chip_Model. Cited for the
   largest ICM error (0.0360 at stacks 25/87/88, N = 200).

- Malmuth and Harville. The ICM formula, named "Malmuth-Harville" in `plan/c08_icm.md`. (details to confirm)

## Spectrum

9. M. Práger. Eigenvalues and eigenfunctions of the Laplace operator on an equilateral triangle for the discrete
   case. *Applications of Mathematics* 46(3) (2001), 231-239. doi:10.1023/A:1013744008028. [checked] Cited for
   the exact spectrum and the completeness of the eigenvectors.
10. M. Práger. Eigenvalues and eigenfunctions of the Laplace operator on an equilateral triangle. *Applications
    of Mathematics* 43(4) (1998), 311-320. doi:10.1023/A:1023269922178. [checked] The continuous problem.

## Conditioning, backward error and stopping rules

11. W. Oettli and W. Prager. Compatibility of approximate solution of linear equations with given error bounds
    for coefficients and right-hand sides. *Numer. Math.* 6 (1964), 405-409.
12. R. D. Skeel. Scaling for numerical stability in Gaussian elimination. *J. ACM* 26(3) (1979), 494-526.
13. J. Rohn. New condition numbers for matrices and linear systems. *Computing* 41 (1989), 167-169.
    doi:10.1007/BF02238741. [checked] Not opened: the entrywise condition number with the b term is attributed to
    Rohn through item 14.
14. N. J. Higham. *Accuracy and Stability of Numerical Algorithms*, 2nd ed. SIAM, 2002. Section 7.5, Problems
    7.1 and 7.9, Lemma 8.9.
15. D. J. Higham and N. J. Higham. Backward error and condition of structured linear systems. *SIAM J. Matrix
    Anal. Appl.* 13 (1992), 162-175. Cited for eq. (3.4), the structured condition number.
16. M. Arioli, J. W. Demmel and I. S. Duff. Solving sparse linear systems with sparse backward error. *SIAM J.
    Matrix Anal. Appl.* 10(2) (1989), 165-190. doi:10.1137/0610013. [checked] The componentwise backward error
    as the stopping test of iterative refinement.
17. M. Arioli, I. S. Duff and D. Ruiz. Stopping criteria for iterative solvers. *SIAM J. Matrix Anal. Appl.*
    13(1) (1992), 138-144. doi:10.1137/0613012. [checked] Stopping tests for iterative methods derived from
    backward error, the idea behind stopping CG on the componentwise backward error.
18. A. Greenbaum. *Iterative Methods for Solving Linear Systems*. SIAM, 1997.
19. J. W. Demmel. *Applied Numerical Linear Algebra*. SIAM, 1997.

## Markov chains and M-matrices

20. W. K. Grassmann, M. I. Taksar and D. P. Heyman. Regenerative analysis and steady state distributions for
    Markov chains. *Operations Research* 33(5) (1985), 1107-1116. doi:10.1287/opre.33.5.1107. [checked] The GTH
    algorithm.
21. C. A. O'Cinneide. Entrywise perturbation theory and error analysis for Markov chains. *Numer. Math.* 65
    (1993), 109-120. doi:10.1007/BF01385743. [checked]
22. A. S. Alfa, J. Xue and Q. Ye. Entrywise perturbation theory for diagonally dominant M-matrices with
    applications. *Numer. Math.* 90 (2002), 401-414. doi:10.1007/s002110100289. [checked] The parametrization by
    off-diagonal entries and row sums, and an entrywise bound for GTH-type elimination.
23. A. S. Alfa, J. Xue and Q. Ye. Accurate computation of the smallest eigenvalue of a diagonally dominant
    M-matrix. *Math. Comp.* 71 (2002), 217-236. [checked]

## Accurate arithmetic

24. T. Ogita, S. M. Rump and S. Oishi. Accurate sum and dot product. *SIAM J. Sci. Comput.* 26(6) (2005),
    1955-1988. doi:10.1137/030601818. [checked] Cited for Dot2 (the compensated dot product).

## Sparse direct and iterative solvers

25. A. George. Nested dissection of a regular finite element mesh. *SIAM J. Numer. Anal.* 10(2) (1973), 345-363.
26. R. J. Lipton, D. J. Rose and R. E. Tarjan. Generalized nested dissection. *SIAM J. Numer. Anal.* 16(2)
    (1979), 346-358. Not opened.
27. P. R. Amestoy, T. A. Davis and I. S. Duff. An approximate minimum degree ordering algorithm. *SIAM J. Matrix
    Anal. Appl.* 17(4) (1996), 886-905.
28. G. Karypis and V. Kumar. A fast and high quality multilevel scheme for partitioning irregular graphs. *SIAM
    J. Sci. Comput.* 20(1) (1998), 359-392. (METIS)
29. Y. Chen, T. A. Davis, W. W. Hager and S. Rajamanickam. Algorithm 887: CHOLMOD, supernodal sparse Cholesky
    factorization and update/downdate. *ACM Trans. Math. Softw.* 35(3) (2008), Article 22.
30. J. W. Demmel, S. C. Eisenstat, J. R. Gilbert, X. S. Li and J. W. H. Liu. A supernodal approach to sparse
    partial pivoting. *SIAM J. Matrix Anal. Appl.* 20(3) (1999), 720-755. (SuperLU)
31. T. A. Davis. *Direct Methods for Sparse Linear Systems*. SIAM, 2006. Also cited by item 1 for L. Ying's
    N = 3200 solve.
32. M. R. Hestenes and E. Stiefel. Methods of conjugate gradients for solving linear systems. *J. Res. Nat.
    Bur. Standards* 49(6) (1952), 409-436.
33. J. A. Meijerink and H. A. van der Vorst. An iterative solution method for linear systems of which the
    coefficient matrix is a symmetric M-matrix. *Math. Comp.* 31(137) (1977), 148-162. (IC(0))
34. I. Gustafsson. A class of first order factorization methods. *BIT* 18(2) (1978), 142-156.
    doi:10.1007/BF01931691. [checked] (MIC(0); cited for the method only)
35. J. W. Ruge and K. Stüben. Algebraic multigrid. In S. F. McCormick (ed.), *Multigrid Methods*, Frontiers in
    Applied Mathematics 3, SIAM, 1987, 73-130.
36. N. Bell, L. N. Olson and J. Schroder. PyAMG: Algebraic multigrid solvers in Python. *J. Open Source Softw.*
    7(72) (2022), 4142.

- Kershaw. "Kershaw's matrix", on which IC(0) breaks down, used in the chunk 3 tests (`plan/c03_krylov.md`).
  (details to confirm)

## SOR

37. R. S. Varga. Orderings of the successive overrelaxation scheme. *Pacific J. Math.* 9 (1959), 925-939. Read
    by us. Cited for Theorems 1 to 4, Lemma 3 and the corollaries used in `proofs.md` section 10.
38. R. S. Varga. *Matrix Iterative Analysis*. Prentice-Hall, 1962. Not opened.
39. D. M. Young. *Iterative Solution of Large Linear Systems*. Academic Press, 1971. Chapter 13 not opened.
40. L. Adams and H. Jordan. Is SOR color-blind? *SIAM J. Sci. Stat. Comput.* 7(2) (1986), 490-506.
    doi:10.1137/0907033. Not opened.
41. W. Kahan. Gauss-Seidel methods of solving large systems of linear equations. PhD thesis, University of
    Toronto, 1958. Known to us only as quoted in item 42.
42. D. P. O'Leary. Ordering schemes for parallel processing of certain mesh problems. *SIAM J. Sci. Stat.
    Comput.* 5(3) (1984), 620-632. doi:10.1137/0905044. [checked] Quotes the Kahan bracket.
43. R. J. LeVeque and L. N. Trefethen. Fourier analysis of the SOR iteration. *IMA J. Numer. Anal.* 8(3) (1988),
    273-279. doi:10.1093/imanum/8.3.273. [checked] The tilted grid of `proofs.md` section 10, step 2, for the
    5-point stencil.
44. L. M. Adams, R. J. LeVeque and D. M. Young. Analysis of the SOR iteration for the 9-point Laplacian. *SIAM
    J. Numer. Anal.* 25(5) (1988), 1156-1180. doi:10.1137/0725066. [checked] Another matrix that is not
    consistently ordered.
45. L. Adams. PhD thesis, 1982. Reported by a reviewer; not opened. (title and institution to confirm)
46. The Ostrowski-Reich theorem (SOR converges for a symmetric positive definite matrix when 0 < ω < 2), used in
    `proofs.md` section 10, step 9; see items 38 and 39.
