# The determinant of the orbit matrix of a collineation of prime order

> **Status.** Not peer reviewed.
> *Known results.* Lemma 1 of the paper (A*A = nI) is Hughes (1957, Theorem 3.1). The argument of Theorem 2 (an automorphism that fixes all prime ideals above n fixes the element up to a root of unity) is that of Schmidt (1999, proof of Theorem 3.5), here applied to the determinant. Taking the determinant and using a norm condition, as in Corollary 3, is known for generalized Hadamard and Butson matrices: de Launey (1984), Brock (1988, Theorems 2.5, 3.1 and 4.2), Winterhof (2000, Theorem 4 and Lemma 1). Their conditions concern matrices, not collineations with several orbits. Of de Launey we read only the abstract, and of Winterhof only the introduction and the statements of the theorems.
> We did not find the application to collineations with r > 1 orbits, or the list of 23 pairs, in the literature we searched. Lander's book (1983) was read in part (pp. 95–99 and 102–103 of Chapter 3): its Theorems 3.21–3.23 use the determinant of the integral orbit matrix (contraction) of an arbitrary automorphism group, not the matrix over Z[ζ_p].
> Most derivations and programs were made by AI (Claude, Anthropic) under the author's direction.

**Result.** Let a projective plane of order n have a collineation of odd prime order p ∤ n with r point orbits of length p, and let G0 be the intersection of the subgroups ⟨q mod p⟩ over the primes q | n. If |G0| is odd, the determinant of the orbit matrix over Z[ζ_p] lies, up to a root of unity, in the fixed field of G0. If moreover G0 has index 2, then x² + p y² = 4 n^r must be solvable.

For non-prime-power orders n ≤ 1000 and collineations of prime order p > n + 1, this excludes 23 pairs (n, p) not excluded by the norm-parity argument, 15 of them with r > 1 (the smallest is n = 91, p = 2791).

- Paper: [`paper/main.pdf`](paper/main.pdf) (source `paper/main.tex`; build: `make -C paper`).
- Code: [`code/`](code/) — `classcrit.py` (exact decision, n ≤ 1000), `verify_search.py` (direct search, r ≤ 3), `dettest.py` (test on PG(2,q), q ≤ 32), `detscan.py` with `fixed_configs.py` (collineations with fixed points, n ≤ 100).
- Licence: paper and documents CC BY 4.0 (`LICENSE`), source code MIT (`code/LICENSE`). Citation: `CITATION.cff`.

## References

- B. W. Brock, Hermitian congruence and the existence and completion of generalized Hadamard matrices, *J. Combin. Theory Ser. A* 49 (1988), 233–261 (read in part).
- D. R. Hughes, Generalized incidence matrices over group algebras, *Illinois J. Math.* 1 (1957), 545–551.
- E. S. Lander, *Symmetric Designs: An Algebraic Approach*, Cambridge University Press, 1983 (read in part).
- W. de Launey, On the non-existence of generalised Hadamard matrices, *J. Statist. Plann. Inference* 10 (1984), 385–396 (abstract only).
- G. Nuñez Ponasso, Combinatorics of complex maximal determinant matrices, dissertation, arXiv:2404.09040 (Lemma 3.3.1 and Theorem 3.3.1 report Winterhof's result).
- B. Schmidt, Cyclotomic integers and finite geometry, *J. Amer. Math. Soc.* 12 (1999), 929–952.
- B. Schmidt, The field descent and class groups of CM-fields, 2005 (Theorem 3.2 and Corollary 3.3 are of the same type).
- A. Winterhof, On the non-existence of generalized Hadamard matrices, *J. Statist. Plann. Inference* 84 (2000), 337–342 (introduction and statements read).
- A. Winterhof, O. Yayla and V. Ziegler, Non-existence of some nearly perfect sequences, near Butson–Hadamard matrices, and near conference matrices, arXiv:1407.6548 (Theorem 4.1).
