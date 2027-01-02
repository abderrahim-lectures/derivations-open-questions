# BD-14 part 9 -- exact checker for sizes 41..44

This package certifies over every field, in every characteristic and for every
cardinality, that every disconnected support of size 41, 42, 43 or 44 of a
degree-5 multilinear noncommutative polynomial on `M_3(F)` is rigid:
`Z(f) subset Z(g)` implies `g = lambda f`.

It also certifies the boundary minimum `e_14 >= 87`, sharpening the connected
boundary tail to `|N(C)| >= 101-c` for `c >= 14`, and records the exact
size-40 c=2 residual families where the matrix-unit simple-cross method stops.

## One reproduction command

From the project root:

```bash
bash research/bd14/part9/reproduce.sh
```

It runs in about two minutes, writes the full exact output to
`results/bd14-part9-exact-output.txt`, ends with
`=== ALL BD-14 PART-9 EXACT CHECKS PASSED (SIZES 41--44) ===`, and verifies
every SHA-256 pin.  All arithmetic is exact integer/rational or exact Boolean
SAT; there is no floating point, randomness, network access, or finite-field
sampling.

## Files

- `verify_part9.py` -- main checker: rebuilds G46 and its exact spectrum,
  boundary minima and censuses, c=1 SAT exclusion and 27 common-line bridges,
  c=2 edge orbits with exact Dinic connectivity and six special cut
  certificates, c=3..7 low-boundary censuses, connectivity caps, closure
  reductions, all residual simple-cross bridges, exact rooted counts, c=1
  distinct-support counts, and the size-40 wall witnesses.
- `boundary5.cpp`, `low_boundary.cpp`, `boundary_levels.cpp`,
  `boundary_extend.cpp` -- exact boundary minima `e_1..e_14` and low 7-set
  census.
- `edge_orbits.cpp` -- all 31 edge orbits of G46 with exact integer Dinic
  vertex connectivity and closure cores.
- `low56_census.cpp` -- exact connected 5-set and 6-set censuses through
  boundary <= 79.
- `c34_connectivity.cpp`, `search_bridges.cpp` -- exact capped Dinic
  connectivity and matrix-unit simple-cross search.
- `data/bridges.json` -- copied part-8 endpoint/line records and 4,615
  residual simple-cross records generated for sizes 41..44.
- `reproduce.sh` -- one-command reproduction.
- `SHA256SUMS` -- SHA-256 pins for code, data and this README.

The complete proof narrative, tables and exact remaining wall are in
`results/bd14-part9.md` (outside the published checker package).
