# BD-14 part 8 -- exact checker for sizes 45..55

This package certifies over every field, in every characteristic and for every
cardinality, that every disconnected support of size 45 through 55 of a
degree-5 multilinear noncommutative polynomial on M_3(F) is rigid:
`Z(f) subset Z(g)` implies `g = lambda f`.  The proof uses the 46-delta
strong-pair graph G_46, exact boundary minima through e_13, singleton-fibre
closure, matrix-unit line and simple-cross bridges, exact integer max-flow
connectivity, an exact Boolean SAT component bound, and exhaustive orbit
censuses for component sizes 3, 4, 5 and 6.

## One reproduction command

From the project root:

```bash
bash research/bd14/part8/reproduce.sh
```

It runs in about two minutes, writes the complete exact output to
`results/bd14-part8-exact-output.txt`, ends with
`=== ALL BD-14 PART-8 EXACT CHECKS PASSED ===` and
`=== ALL BD-14 PART-8 C=3,4 EXACT CHECKS PASSED (SIZES 45--55) ===`, and
verifies all SHA-256 pins.  All arithmetic is exact integer/rational or exact
Boolean SAT; no floating point, randomness, network access or finite-field
sampling is used.

## Files

- `verify_part8.py` -- main checker: rebuilds G_46 and its exact spectrum,
  boundary minima e_1..e_13, cores and closures, all bridge certificates, the
  size-55 c=1 deletion census, the exact SAT component bound, the edge-orbit
  table with exact Dinic connectivity, the low-boundary 5/6-set orbit tables,
  the sharpened survivor table and exact counts for sizes 45..55.
- `verify_c34.py` -- exact checker for smallest components c=3 and c=4 at
  sizes 45..55 (orbit/closure/max-flow/bridge certificates).
- `boundary5.cpp`, `low_boundary.cpp`, `boundary_levels.cpp`,
  `connectivity23.cpp` -- exact boundary minima e_1..e_10 and kappa(Q_0)>=23.
- `boundary_extend.cpp` -- exact extension census proving e_11=e_12=84,
  e_13=87.
- `edge_orbits.cpp` -- all 31 edge orbits of G_46 with exact integer Dinic
  node-connectivity and closure cores.
- `low56_census.cpp` -- exact low-boundary connected 5-set and 6-set census.
- `c34_connectivity.cpp`, `search_bridges.cpp` -- exact Dinic and simple-cross
  bridge search helpers used by `verify_c34.py`.
- `data/bridges.json` -- exact matrix-unit line and simple-cross records.
- `reproduce.sh` -- one-command reproduction.
- `SHA256SUMS` -- SHA-256 pins for code, data and this README.

The complete proof narrative, tables and remaining wall are in
`results/bd14-part8.md` (outside the published checker package).
