# BD-14 part 7: exact verification suite for supports of size at least 56

Let $F$ be any field. Let $P_5(F)$ be the space of degree-5 multilinear
noncommutative polynomials on $M_3(F)$ in five variables. For
$f,g\in P_5(F)$ write $Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$ when $f=0$
implies $g=0$ on $M_3(F)^5$. Write $S=\operatorname{supp}(f)$.

## Result

For every field $F$, if $|S|\ge 56$ and
$Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$, then $g=\lambda f$ for some
$\lambda\in F$. This settles sizes $56$ through $59$; part 6 settled all
sizes at least $60$, and parts 1--4 settled sizes at most $9$ and the
classes $\mathcal C_{9,16}$ and $\mathcal E_{10,16}$ of sizes $9$--$16$.
No counterexample was found.

## Exact wall

The remaining supports are the disconnected supports of sizes $10$--$16$
outside $\mathcal C_{9,16}\cup\mathcal E_{10,16}$ and of sizes $17$--$55$.
At size $55$ the boundary and mixing bounds leave smallest component sizes
$c=1,2,3,4$. The report lists the survivor component sizes for each size
$17$--$55$.

## Method

The proof uses the sharpened boundary bound $|N(C)|\ge 93-c$ for connected
$C$ with $c\ge11$ (from $e_{10}=82$ and empty drop-capable sets), a pair of
matrix-unit bridge mechanisms, three core-wide line bridges for the 120
partner-closed size-59 $c=1$ supports, an exhaustive size-59 $c=2$ census of
780,637,200 supports with zero failures, and the size-58, 57 and 56 component
cases.

## Contents

- `research/bd14/part7/verify_part7.py` -- orchestrates every exact check.
- `research/bd14/part7/boundary_levels.cpp`, `boundary5.cpp`,
  `low_boundary.cpp` -- external-boundary census, $e_1,\dots,e_{10}$ and the
  $S^*$ check.
- `research/bd14/part7/connectivity23.cpp` -- vertex connectivity of the
  73-vertex common non-neighbour graph.
- `research/bd14/part7/edge_cores.cpp` -- edge cores and capped
  connectivity for the $c=2$ branches.
- `research/bd14/part7/c2_size59.cpp` -- exhaustive size-59 $c=2$ census.
- `research/bd14/part7/data/bridges.json` -- exact bridge records.
- `research/bd14/part6/data/` and the graph inputs -- shared certificates.
- `outputs/bd14-part7-exact-output.txt` -- exact reference output.

## Reproduction

From this directory:

```bash
bash run_checks.sh
```

It verifies `SHA256SUMS`, runs `research/bd14/part7/reproduce.sh`, compares
the output byte for byte with `outputs/bd14-part7-exact-output.txt`, and
prints `ALL BD14 PART7 CHECKS PASSED`. The checker uses Python 3 and g++
(C++17). It was verified locally on 2027-01-02: output SHA-256
`d4e280ad0cc41558bce3f794ad8add18ee185ef864bfe2807c69ea3a7afa895f`.
