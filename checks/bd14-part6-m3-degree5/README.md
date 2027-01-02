# BD-14 part 6: exact verification suite for supports of size at least 60

Let $F$ be any field. Let $P_5(F)$ be the space of degree-5 multilinear
noncommutative polynomials in $x_0,\dots,x_4$ on $M_3(F)$, with word basis
$w_\sigma$, $\sigma\in S_5$. For $f,g\in P_5(F)$ write
$Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$ when $f(A)=0$ implies $g(A)=0$ on
$M_3(F)^5$. Write $S=\operatorname{supp}(f)$.

## Result

For every field $F$, if $|S|\ge 60$ and
$Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$, then $g=\lambda f$ for some
$\lambda\in F$. This settles all supports of sizes $60$ through $78$; sizes
at least $79$ were already settled in part 3. Combined with parts 1--4,
degree-5 rigidity on $M_3(F)$ holds over every field for all supports of size
at most $9$ and at least $60$, plus the classes $\mathcal C_{9,16}$ and
$\mathcal E_{10,16}$ of sizes $9$--$16$. No counterexample was found.

## Exact wall

The remaining frontier is the disconnected supports of sizes $10$--$16$
outside $\mathcal C_{9,16}\cup\mathcal E_{10,16}$ and the disconnected
supports of sizes $17$--$59$. At size $59$, the integer mixing and boundary
census leaves only $c=1$ or $c=2$. In the $c=1$ branch, deleting the
15-element forced singleton closure leaves one partner-closed 58-word core
per vertex (120 supports), so singleton-fibre linkage alone stops there. The
size-59 $c=2$ branch was not enumerated. Sizes $17$--$58$ are outside the
proved tail bound.

## Contents

- `research/bd14/part6/proof.md` -- complete proof over every field.
- `research/bd14/part6/verify_part6.py` -- orchestrates the exact checks.
- `research/bd14/part6/boundary5.cpp` -- exhaustive external-neighbourhood
  census for subsets of sizes 1--5.
- `research/bd14/part6/low_boundary.cpp` -- bounded leaf-removal recursions
  proving $e_6=74$, $e_7=78$, $e_8=80$, $e_9=82$.
- `research/bd14/part6/connectivity23.cpp` -- exact integer max-flow
  certificate that the 73-vertex common non-neighbour graph has vertex
  connectivity 23.
- `research/bd14/part6/c2_branches.cpp` -- exhaustive singleton-link
  certificate for all 71,934,180 two-component supports of sizes 60--64.
- `research/bd14/part6/data/` -- four new pair templates and 15 dual anchor
  vectors.
- `research/bd14/templates_m3_d5.tsv` and
  `research/bd14/part3/ge79/adjacency.txt` -- the 42-delta graph inputs.
- `outputs/bd14-part6-exact-output.txt` -- exact reference output.

## Reproduction

From this directory:

```bash
bash run_checks.sh
```

It verifies `SHA256SUMS`, runs `research/bd14/part6/reproduce.sh`, compares
the output byte for byte with `outputs/bd14-part6-exact-output.txt`, and
prints `ALL BD14 PART6 CHECKS PASSED`. The exact arithmetic uses only
integer/rational operations and g++ (C++17) plus Python 3 with SymPy.
The checker was verified locally on 2027-01-02: output SHA-256
`d0073ea9afade8fc74e58d6d6867dcc607850ca04ab598bd99f7e2a35fd660f5`.
