# BD-14 part 3: exact verification suite for degree-5 multilinear polynomials on M_3(F)

Let $F$ be any field, including $\mathbb F_2$, $\mathbb F_3$ and fields of
any positive characteristic. Let $P_5(F)$ be the space of multilinear
noncommutative polynomials of degree $5$ in $x_0,\dots,x_4$. For
$f,g\in P_5(F)$ write $Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$ when
$f(A_0,\dots,A_4)=0$ implies $g(A_0,\dots,A_4)=0$ for all $A_i\in M_3(F)$.
Write $S=\operatorname{supp}(f)$.

## Accepted scope

Every statement below holds over every field, with exact integer
arithmetic in the certificates. No characteristic condition or field-size
condition occurs.

1. **All-field rigidity for $|S|\le 8$.** If $|S|\le 8$ and
   $Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$, then $g=\lambda f$ for some
   $\lambda\in F$. Parts 1 and 2 settle $|S|\le5$. The certificates in
   `research/bd14/part3/size67/` and `research/bd14/part3/size8/` settle the
   6,240 residual size-6 supports, all size-7 supports, and all size-8
   supports.

2. **All-field rigidity for $|S|\ge 79$.** If $|S|\ge 79$ and
   $Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$, then $g=\lambda f$ for some
   $\lambda\in F$. The proof uses the 42-delta pair graph on $S_5$ and its
   connectedness threshold; see `research/bd14/part3/ge79/`.

3. **The 2,785,950 minimum-kernel/bridge supports of sizes 9 through 16.**
   The class $\mathcal C_{9,16}$ has exact support counts
   $2{,}280$, $8{,}940$, $88{,}800$, $382{,}380$, $880{,}200$, $896{,}040$,
   $441{,}840$ and $85{,}470$ for sizes $9,\dots,16$, with total
   $2{,}785{,}950$. Every support in this class is rigid over every field.
   The size-9 part is the kernel/pair-conflict class of 2,280 supports;
   sizes $10,\dots,16$ are new in part 3. See
   `research/bd14/part3/size9_kernel/` and
   `research/bd14/part3/size9_16/`.

4. **Sharp pair-graph threshold 78/79.** The largest disconnected induced
   support of the 42-delta pair graph has size exactly 78. Sharpness holds
   at size 78: one vertex together with its 77 non-neighbours is
   disconnected. Every support of size at least 79 has a connected pair
   graph.

5. **Exact rational kernel dimension.** For the contraction maps
   $D_j$ ($x_j=I$), the common kernel $K=\bigcap_{j=0}^4\ker D_j$ in
   $P_5(\mathbb Q)$ has dimension $44$ and the 120-column system has rank
   $76$. Nonzero elements of $K$ first occur at support size 8.

6. **Remaining residue stays open.** Supports of sizes 6 through 78 that
   are not in the classes above remain open after all general criteria.
   That residue includes most size-9 supports with $K\cap P[S]=0$ and
   disconnected contraction graph, remaining supports of sizes $10,\dots,16$
   outside $\mathcal C_{9,16}$, and all supports of sizes $17,\dots,78$ not
   covered by the general criteria. No counterexample was found.

## Dependencies

Python 3 with SymPy, `g++` with C++17 and OpenMP support, and `sha256sum`.
The verification uses exact integer, rational and algebraic arithmetic. It
uses no floating point and no randomness.

## Reproduction

From this directory run one command:

```bash
bash run_checks.sh
```

The script first verifies `SHA256SUMS`. It then copies `research/bd14/` to a
scratch root, runs `research/bd14/part3/reproduce.sh`, and requires the
final marker

```text
=== ALL BD-14 PART-3 CONSOLIDATED CHECKS PASSED ===
```

It also requires the sharp threshold marker (`MAXIMUM DISCONNECTED SUPPORT
SIZE = 78`) and the support count (`total distinct supports covered:
2785950`). It removes the scratch root, verifies `SHA256SUMS` again, and
prints `ALL BD14 PART3 CHECKS PASSED`. The reproduction runs the exact
C++ scans over all 547,812,364 size-7 candidates and all 6,207,536,148
size-8 candidates, then the exact Python certificate verifiers.

The captured exact output from a successful run is stored at
`outputs/bd14-part3-exact-output.txt`.

## Files

- `run_checks.sh` — checksum verification and one-command reproduction.
- `SHA256SUMS` — checksums of every published file except this manifest.
- `outputs/bd14-part3-exact-output.txt` — captured exact run output.
- `research/bd14/templates_m3_d5.tsv` — shared 38-template input.
- `research/bd14/part2/templates_m3_d5.tsv` — part 2 template input.
- `research/bd14/part2/wall/` — size-6 wall census source (`census6.cpp`),
  residual support list (`bad6.txt`) and orbit representatives
  (`orbit6_reps.txt`).
- `research/bd14/part3/reproduce.sh` — consolidated reproduction script.
- `research/bd14/part3/verify_kernel_rank.py` — exact rational rank 76 and kernel dimension 44; compared with `outputs/bd14-kernel-rank-output.txt`.
- `research/bd14/part3/size67/` — size-6 and size-7 verifiers, scanner and
  certificates.
- `research/bd14/part3/size8/` — size-8 scanner, verifier, helper and cut
  certificate.
- `research/bd14/part3/size9_kernel/` — size-9 kernel/pair-conflict
  generator, verifier and certificates.
- `research/bd14/part3/size9_16/` — sizes 9 through 16 class verifier and
  certificate.
- `research/bd14/part3/ge79/` — pair-graph connectedness verifier and
  adjacency data.
