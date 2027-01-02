# BD-14 part 10: exact verification suite for supports of sizes 38--40

Let $F$ be any field, and let $P_5(F)$ be the space of degree-5 multilinear
noncommutative polynomials on $M_3(F)$ in five variables. For $f,g\in P_5(F)$
write $Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$ when $f=0$ implies $g=0$ on
$M_3(F)^5$. Write $S=\operatorname{supp}(f)$.

## Result

For every field $F$, if $38\le |S|\le 40$ and
$Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$, then $g=\lambda f$ for some
$\lambda\in F$. Together with parts 1--9 this settles every support of size
at most $9$ and every support of size at least $38$ (sizes $38$--$40$ here,
$41$--$44$ in part 9, $45$--$55$ in part 8, and sizes at least $56$ in
parts 6--7). It also covers the classes $\mathcal C_{9,16}$ (2,785,950
supports) and $\mathcal E_{10,16}$ (2,193,360 supports) of sizes $9$--$16$.
No counterexample was found.

## Exact wall

The remaining open supports are the disconnected supports of sizes $10$--$16$
outside $\mathcal C_{9,16}\cup\mathcal E_{10,16}$ and of sizes $17$--$37$.
At the first uncovered frontier, size $37$, the refined boundary and mixing
criteria leave survivor component sizes $c\in\{1,\dots,10\}$.

## Method

The proof uses the 46-delta graph $G_{46}$, the refined boundary certificate
$e_{14}\ge 88$ (giving $|N(C)|\ge 102-c$ for $c\ge 14$), the exact Boolean SAT
component bound, 27 common-line bridge records, the one-sided
affine/common-line matrix-unit bridge (102 independently rechecked templates),
all 31 edge orbits with exact Dinic connectivity and 18 minimum-cut
certificates, complete connected low-boundary censuses for components of
sizes $3$--$10$ through boundary $82$ (2,296 orbits, 659,521 pair checks),
and exhaustive residual bridging with zero failures. Exact rooted and
distinct support counts are recomputed.

## Contents

- `research/bd14/part10/verify_part10.py` -- exact checker.
- `research/bd14/part10/*.cpp` -- exact boundary, connectivity, orbit,
  census and bridge helpers.
- `research/bd14/part10/data/` -- template data and bridge records.
- `research/bd14/part10/reproduce.sh` -- one-command reproduction.
- `research/bd14/templates_m3_d5.tsv` -- shared graph input.
- `outputs/bd14-part10-exact-output.txt` -- exact reference output.

## Reproduction

From this directory:

```bash
bash run_checks.sh
```

It verifies `SHA256SUMS`, runs `research/bd14/part10/reproduce.sh` (about
four minutes), compares the output byte for byte with
`outputs/bd14-part10-exact-output.txt`, and prints
`ALL BD14 PART10 CHECKS PASSED`. It needs Python 3 with `sympy` and
`python-sat` (`pysat`), g++ (C++17), and `sha256sum`. It was verified locally
on 2027-01-02: the output SHA-256 is
`5f085c897bb6bd38210573eb768adaa92a73b60a233cd119207488844cf64cb7`.
