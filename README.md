# The determinant of the orbit matrix of a collineation of prime order

> **Status.** Not peer reviewed; novelty not verified against the literature (Lander's book not read).
> Most derivations and programs were made by AI (Claude, Anthropic) under the author's direction.

**Result.** Let a projective plane of order n have a collineation of odd prime order p ∤ n with r point orbits of length p, and let G0 be the intersection of the subgroups ⟨q mod p⟩ over the primes q | n. If |G0| is odd, the determinant of the orbit matrix over Z[ζ_p] lies, up to a root of unity, in the fixed field of G0. If moreover G0 has index 2, then x² + p y² = 4 n^r must be solvable.

For non-prime-power orders n ≤ 1000 and collineations of prime order p > n + 1, this excludes 23 pairs (n, p) not excluded by the norm-parity argument, 15 of them with r > 1 (the smallest is n = 91, p = 2791).

- Paper: [`paper/main.pdf`](paper/main.pdf) (source `paper/main.tex`; build: `make -C paper`).
- Code: [`code/`](code/) — `classcrit.py` (exact decision, n ≤ 1000), `verify_search.py` (direct search, r ≤ 3), `dettest.py` (test on PG(2,q), q ≤ 32), `detscan.py` with `fixed_configs.py` (collineations with fixed points, n ≤ 100).
- Licence: paper and documents CC BY 4.0 (`LICENSE`), source code MIT (`code/LICENSE`). Citation: `CITATION.cff`.
