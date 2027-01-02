# BD-14 part 8: exact verification suite for supports of sizes 45--55

Let $F$ be any field, and let $P_5(F)$ be the space of degree-5 multilinear
noncommutative polynomials on $M_3(F)$ in five variables. For $f,g\in P_5(F)$
write $Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$ when $f=0$ implies $g=0$ on
$M_3(F)^5$. Write $S=\operatorname{supp}(f)$.

## Result

For every field $F$, if $45\le |S|\le 55$ and
$Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$, then $g=\lambda f$ for some
$\lambda\in F$. Together with parts 1--7 this settles every support of size
at most $9$ and every support of size at least $45$ (sizes $45$--$55$ here
and sizes at least $56$ in parts 6--7). It also covers the classes
$\mathcal C_{9,16}$ (2,785,950 supports) and $\mathcal E_{10,16}$ (2,193,360
supports) of sizes $9$--$16$. No counterexample was found.

## Exact wall

The remaining open supports are the disconnected supports of sizes $10$--$16$
outside $\mathcal C_{9,16}\cup\mathcal E_{10,16}$ and of sizes $17$--$44$.
At size $44$ the survivors have smallest component size $c=1,2,3,4,5,6$.

## Method

The proof uses the 46-delta strong-pair graph $G_{46}$, the sharpened boundary
minima $e_{11}=e_{12}=84$ and $e_{13}=87$ (hence $|N(C)|\ge 100-c$ for
$c\ge 13$), and the sharpened survivor table for sizes $45$--$55$. For
$c=1$ it uses an exact Boolean SAT certificate and 27 common-line bridge
words. For $c=2$ it uses all 31 edge orbits with exact Dinic connectivity and
63 simple-cross bridge endpoints. For $c=3,4$ it uses an independent exact
orbit, closure and connectivity checker. Connected 5-set and 6-set
low-boundary censuses cover $c=5,6$. All 120 partner-closed cores and the
size-55 $c=1$ deletion census are recomputed.

## Contents

- `research/bd14/part8/verify_part8.py` -- main exact checker.
- `research/bd14/part8/verify_c34.py` -- exact checker for $c=3,4$.
- `research/bd14/part8/*.cpp` -- exact boundary, connectivity, orbit, census
  and bridge helpers.
- `research/bd14/part8/data/bridges.json` -- exact bridge records.
- `research/bd14/part8/reproduce.sh` -- one-command reproduction.
- `research/bd14/templates_m3_d5.tsv` and
  `research/bd14/part6/data/new_templates.json` -- shared graph inputs.
- `outputs/bd14-part8-exact-output.txt` -- exact reference output.

## Reproduction

From this directory:

```bash
bash run_checks.sh
```

It verifies `SHA256SUMS`, runs `research/bd14/part8/reproduce.sh` (about two
and a half minutes), compares the output byte for byte with
`outputs/bd14-part8-exact-output.txt`, and prints
`ALL BD14 PART8 CHECKS PASSED`. It needs Python 3 with `sympy` and
`python-sat` (`pysat`), g++ (C++17), and `sha256sum`. It was verified locally
on 2027-01-02: the output SHA-256 is
`44deb59b49126113f5edda2043e86a93e36f729c138b360b174b668962a79766`.
