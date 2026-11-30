# References

Built only from the citations in the README (Prior work) and in [`proofs.md`](proofs.md). Nothing is added from
memory. Where the repo does not give a detail, the entry says "(details to confirm)". Check every entry against
the source before the report.

## The model, the ICM and the asymptotics

1. P. Diaconis and S. N. Ethier. *Gambler's ruin and the ICM*. Statistical Science 37, 2022.
   https://arxiv.org/abs/2011.07610. Cited for the model, the ICM comparison, the sextic regression, the
   four-player estimate 5.72 and the conjectured N⁻⁴ convergence; arXiv version 3, end of section 2.2 (I - Q is
   sparse) and section 2.3 (Jacobi iteration); section 2.6, Theorem 2.5 and Remark 4 (the constant).
2. Sangchul Lee. The constant Γ(1/3)⁹/(8π⁴), unpublished work reported in Diaconis and Ethier (item 1), Remark 4.
   (details to confirm)
3. Ferguson. The Brownian approximation used by Lee, as reported in Diaconis and Ethier (item 1). (details to
   confirm)
4. Davis, 2006. Sparse matrix software, cited by Diaconis and Ethier (item 1) for Lexing Ying's N = 3200
   computation. (details to confirm)
5. D. Denisov and V. Wachtel. *Harmonic measure in a multidimensional gambler's problem*. Ann. Appl. Probab. 34,
   2024, 4387-4407. https://arxiv.org/abs/2212.11526. Cited for Corollary 4 (the asymptotics) and Proposition 5.
6. K. O'Connor and L. Saloff-Coste. *The 4-player gambler's ruin problem*. 2022.
   https://arxiv.org/abs/2209.05264. Cited for the four-player exponent. (venue to confirm)
7. F. T. Bruss, G. Louchard and J. W. Turner. Adv. Appl. Probab. 35, 2003, 278-294. Cited for eq. (2.1) and
   Theorem 2.1 (the expansion of the constant vector in the eigenvectors of this chain). (title and first names to
   confirm)
8. Wikipedia, "Independent Chip Model". Cited for the largest ICM error (0.0360 at stacks 25/87/88, N = 200).
   (link and access date to confirm)

## Spectrum

9. Prager, 2001. Cited for the exact spectrum and the completeness theorem for the eigenvectors. (details to
   confirm)

## Conditioning and error analysis

10. Skeel, 1979. Componentwise condition numbers. (details to confirm)
11. N. J. Higham. *Accuracy and Stability* (of Numerical Algorithms), ch. 7; section 7.5 and Problem 7.1.
    (full title, edition and year to confirm)
12. Rohn, 1989. A reviewer attributes the entrywise condition number with the b term to Rohn, via Higham (item 11),
    section 7.5 and Problem 7.1. (to confirm before the report, as `proofs.md` section 2 says)
13. D. J. Higham and N. J. Higham. *Backward error and condition of structured linear systems*. SIAM J. Matrix
    Anal. Appl. 13, 1992, 162-175. Cited for eq. (3.4), the structured condition number.
14. Alfa, Xue and Ye, 2002. An entrywise bound for this parametrization, known to us only as quoted in later
    papers. (details to confirm)
15. Ogita, Rump and Oishi, 2005. Cited for Proposition 5.5 (Dot2, the compensated dot product). (title and venue to
    confirm)

## SOR

16. R. S. Varga. *Orderings of the successive overrelaxation scheme*. Pacific J. Math. 9, 1959, 925-939. Read by
    us. Cited for Theorems 1 to 4, Lemma 3 and the corollaries used in `proofs.md` section 10.
17. Varga's book. Cited for p-cyclic theory and as a source of the Kahan bracket. Not opened. (title and year to
    confirm)
18. Young. *Iterative Solution of Large Linear Systems*. 1971, ch. 13. Not opened; reported to contain a passage on
    the Dirichlet problem on an equilateral triangle with a triangular mesh. (first name and publisher to confirm)
19. Adams and Jordan. *Is SOR color-blind?* 1986. Full text not opened. (first names and venue to confirm)
20. Kahan, 1958. The bracket ω_b - 1 <= ρ(S_ω_b) <= (ω_b - 1)^(1/2) for irreducible Stieltjes matrices, known to us
    only as quoted in O'Leary (item 21). (details to confirm)
21. O'Leary, 1984. Quotes the Kahan bracket. (details to confirm)
22. LeVeque and Trefethen, 1988. The diagonal "tilt" of `proofs.md` section 10, step 2, for the 5-point stencil.
    (details to confirm)
23. Adams, LeVeque and Young, 1988. The 9-point stencil, another matrix that is not consistently ordered.
    (details to confirm)
24. L. Adams. PhD thesis, 1982. Reported by a reviewer; not opened by us. (title and institution to confirm)
25. Ostrowski-Reich theorem: SOR converges for a symmetric positive definite matrix when 0 < ω < 2. Used in
    `proofs.md` section 10, step 9. (source to confirm)
