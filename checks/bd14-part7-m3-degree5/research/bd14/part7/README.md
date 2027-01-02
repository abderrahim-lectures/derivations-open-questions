# BD-14 part 7 — rigidity for every support of size at least 56

**Result (every field, all characteristics).** For degree-5 multilinear
noncommutative polynomials $f,g\in P_5(F)$ on $M_3(F)$, if
$S=\operatorname{supp}(f)$ has $|S|\ge 56$ and
$Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$, then $g=\lambda f$ for some
$\lambda\in F$.  Together with parts 1–4 this covers every support of size
at most 9 and at least 56, plus the classes $\mathcal C_{9,16}$ and
$\mathcal E_{10,16}$ in sizes 9–16.  No counterexample is known; the exact
remaining wall is disconnected supports of sizes 17–55 outside those classes
(survivors at size 55: $c=1,2,3,4$).

New certificates in this package settle:
- the 120 size-59 $c=1$ partner-closed supports (three matrix-unit line
  bridges, plus a 55-word residual bridge);
- the size-59 $c=2$ branch: 540 edges, 8 $S_5$ orbits, 13,010,619
  representative supports, 780,637,200 transported supports, 0 failures
  (also closed without enumeration by singleton closure + connectivity);
- sizes 58, 57 and 56 completely: branch-by-branch closure, singleton-link
  and explicit bridge certificates;
- the sharpened boundary bound: $e_1,\dots,e_{10}=(46,56,63,64,71,74,78,
  80,82,82)$ and $|N(C)|\ge 93-c$ for every connected $c$-set with $c\ge 11$;
- the exact survivor wall for sizes 17–55.

## One reproduction command

From the project root:

```bash
bash research/bd14/part7/reproduce.sh
```

It exits 0 in about 25 s and ends with
`=== ALL BD-14 PART-7 EXACT CHECKS PASSED ===`.  All arithmetic is exact
integer, rational or integer-polynomial arithmetic; no floating point,
randomness, network access or finite-field sampling is used.

## Files

- `verify_part7.py` — full checker (rebuilds templates and $G_{46}$, exact
  characteristic polynomial and root bound, boundary levels, cores, bridge
  transports, edge cores/connectivity caps, size-59 $c=2$ enumeration, and
  the survivor table).
- `c2_size59.cpp` — exhaustive $S_5$-orbit size-59 $c=2$ enumeration.
- `edge_cores.cpp` — singleton-closure cores and capped vertex-connectivity
  certificates for all edge orbits with $|N(C)|\le64$.
- `boundary_levels.cpp` — exact connected 6/7/8/9/10-set low-boundary census,
  $e_9=e_{10}=82$, and the $S^*=\varnothing$ certificates proving
  $|N(C)|\ge 93-c$ for $c\ge11$.
- `boundary5.cpp`, `low_boundary.cpp`, `connectivity23.cpp` — part-6 exact
  checkers for $e_1,\dots,e_9$ and $\kappa(Q)=23$ (copied unchanged from
  `research/bd14/part6/`).
- `data/bridges.json` — exact matrix-unit line/cross bridge records.
- `reproduce.sh` — one-command reproduction.
- `SHA256SUMS` — SHA-256 pins for code, data and this README.

The complete proof, wall table and attribution are in
`results/bd14-part7.md` (kept outside the published checker package).
