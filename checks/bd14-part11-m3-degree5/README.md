# BD-14 part 11: exact verification suite for supports of sizes 35--37 and partial sizes 34--33

Let $F$ be any field, and let $P_5(F)$ be the space of degree-5 multilinear
noncommutative polynomials on $M_3(F)$ in five variables. For $f,g\in P_5(F)$
write $Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$ when $f=0$ implies $g=0$ on
$M_3(F)^5$. Write $S=\operatorname{supp}(f)$.

## Result

For every field $F$:

- if $35\le |S|\le 37$ and $Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$, then
  $g=\lambda f$ for some $\lambda\in F$;
- if $|S|=34$ and the smallest connected component of the 46-regular
  strong-pair graph $G_{46}[S]$ has size $c\in\{3,\dots,12\}$, then
  $g=\lambda f$;
- if $|S|=33$ and $G_{46}[S]$ has an isolated vertex ($c=1$, inherited from
  m11), or smallest component size $c\in\{3,\dots,13\}$, then $g=\lambda f$.

Together with parts 1--10 this settles every support of size at most $9$ and
every support of size at least $35$ (sizes $35$--$37$ here, $38$--$40$ in
part 10, $41$--$44$ in part 9, $45$--$55$ in part 8, and sizes at least $56$
in parts 6--7). It also covers the classes $\mathcal C_{9,16}$ (2,785,950
supports) and $\mathcal E_{10,16}$ (2,193,360 supports) of sizes $9$--$16$,
and the partial classes at sizes $34$ and $33$ above. No counterexample was
found.

## Exact wall

- Sizes $17$--$32$ remain open (at size $32$ the refined boundary criteria
  leave $c\in\{1,\dots,16\}$; $c=1,2$ at size $32$ are not proved by the
  current SAT controls).
- At size $34$ the remaining classes are $c=1$ and $c=2$.
- At size $33$ the remaining class is $c=2$.
- Sizes $10$--$16$ outside $\mathcal C_{9,16}\cup\mathcal E_{10,16}$ remain
  open.

## Method

The proof uses the 46-delta graph $G_{46}$ and the sharpened boundary minima
$e_{11}=e_{12}=84$, $e_{13}=87$, $e_{14}=e_{15}=88$, and $e_{16}\ge 88$
(exact leaf-removal extension runs T6=94, 96, 97), hence the tail bound
$|N(C)|\ge 104-c$ for $c\ge 16$. The survivor tables are $s=37$:
$c\in\{1,\dots,10\}$; $s=36,35,34$: $c\in\{1,\dots,12\}$; $s=33$:
$c\in\{1,\dots,13\}$.

Complete connected low-boundary censuses through external boundary 87 give
127,800 sets containing word 0, 21,642 left-$S_5$ orbits and 2,573,530
components. Exact integer Dinic connectivity runs at cap $88-\mathrm{ext}$ on
all 21,642 orbits (3,863,202 nonadjacent pairs). Exact residual-SCC minimum-cut
certificates cover all special orbits (7,14,28,56,110 at sizes 37--33). An
exact CaDiCaL enumeration finds exactly two disconnected no-isolated
remainders, at size 33, $C=(0,1,24)$, both with component sizes $3+28+2$;
singleton linkage connects their components, so they are rigid. All other
disconnected remainders have an isolated vertex and belong to the $c=1$
class.

Exact fibre-class residual enumeration and exact matrix-unit
affine/common-line bridge matching cover 92,314 / 232,369 / 563,900 /
1,317,562 / 2,910,501 base residuals at sizes 37/36/35/34/33. The inherited
accepted m11 certificates cover $c=1,2$ at sizes 35--37 and $c=1$ at size 33;
a trimmed gzip copy of their exact verifier and data is included under `m11/`.

## Contents

- `research/bd14/part11/verify_part11.py` -- main exact checker.
- `research/bd14/part11/*.cpp` -- exact boundary, census, connectivity,
  enumeration and bridge helpers.
- `research/bd14/part11/data/` -- template data and bridge records.
- `research/bd14/part11/m11/` -- trimmed m11 verifier and gzip certificates.
- `research/bd14/part11/reproduce.sh` -- one-command reproduction.
- `research/bd14/templates_m3_d5.tsv` -- shared graph input.
- `outputs/bd14-part11-exact-output.txt` -- exact reference output.

## Reproduction

From this directory:

```bash
bash run_checks.sh
```

It verifies `SHA256SUMS`, runs `research/bd14/part11/reproduce.sh` (about
six minutes), compares the output byte for byte with
`outputs/bd14-part11-exact-output.txt`, and prints
`ALL BD14 PART11 CHECKS PASSED`. It needs Python 3 with `sympy` and
`python-sat` (`pysat`), g++ (C++17), and `sha256sum`. It was verified locally
on 2027-01-02: the output SHA-256 is
`1e0f51a08e761842992c1a2bb9d652273b06097dcd09f8c9f8caf6c4a9cce63b`.
