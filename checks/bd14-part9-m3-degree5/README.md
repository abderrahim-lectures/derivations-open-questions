# BD-14 part 9: exact verification suite for supports of sizes 41--44

Let $F$ be any field, and let $P_5(F)$ be the space of degree-5 multilinear
noncommutative polynomials on $M_3(F)$ in five variables. For $f,g\in P_5(F)$
write $Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$ when $f=0$ implies $g=0$ on
$M_3(F)^5$. Write $S=\operatorname{supp}(f)$.

## Result

For every field $F$, if $41\le |S|\le 44$ and
$Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$, then $g=\lambda f$ for some
$\lambda\in F$. Together with parts 1--8 this settles every support of size
at most $9$ and every support of size at least $41$ (sizes $41$--$44$ here
and sizes at least $45$ in parts 6--8). It also covers the classes
$\mathcal C_{9,16}$ (2,785,950 supports) and $\mathcal E_{10,16}$ (2,193,360
supports) of sizes $9$--$16$. No counterexample was found.

## Exact wall

The remaining open supports are the disconnected supports of sizes $10$--$16$
outside $\mathcal C_{9,16}\cup\mathcal E_{10,16}$ and of sizes $17$--$40$.
The first uncovered frontier is size $40$. The refined boundary bound
$e_{14}\ge 87$ leaves survivors $c\in\{1,\dots,8\}$ at size $40$. In the $c=2$
branch four residual families have no simple-cross record:
$C=(0,2)$ and $(0,6)$ with core size $54$, and $C=(0,1)$ and $(0,24)$ with
core size $46$. The report and output list their deletion tuples.

## Method

The proof uses the 46-delta graph $G_{46}$, the boundary minima through
$e_{14}\ge 87$ (giving $|N(C)|\ge 101-c$ for $c\ge 14$), the exact Boolean
SAT component bound, 27 common-line bridge records, 4,615 residual
simple-cross bridge records, all 31 edge orbits with exact Dinic connectivity
and six minimum-cut certificates, and complete connected censuses for
components of sizes $3$--$7$ through boundary $79$. Exact rooted and distinct
support counts are recomputed.

## Contents

- `research/bd14/part9/verify_part9.py` -- exact checker.
- `research/bd14/part9/*.cpp` -- exact boundary, connectivity, orbit, census
  and bridge helpers.
- `research/bd14/part9/data/bridges.json` -- exact bridge records.
- `research/bd14/part9/reproduce.sh` -- one-command reproduction.
- `research/bd14/templates_m3_d5.tsv` and
  `research/bd14/part6/data/new_templates.json` -- shared graph inputs.
- `outputs/bd14-part9-exact-output.txt` -- exact reference output.

## Reproduction

From this directory:

```bash
bash run_checks.sh
```

It verifies `SHA256SUMS`, runs `research/bd14/part9/reproduce.sh` (about three
minutes), compares the output byte for byte with
`outputs/bd14-part9-exact-output.txt`, and prints
`ALL BD14 PART9 CHECKS PASSED`. It needs Python 3 with `sympy` and
`python-sat` (`pysat`), g++ (C++17), and `sha256sum`. It was verified locally
on 2027-01-02: the output SHA-256 is
`917eb8a670d6d826d3493d549f300157aa5936877f8bd182bc3801166432c5b8`.
