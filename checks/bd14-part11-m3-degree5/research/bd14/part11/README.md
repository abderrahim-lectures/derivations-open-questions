# BD-14 part 11 -- exact checker for sizes 37..33 (new c>=3 branches)

This package certifies over every field, in every characteristic and for every
cardinality:

- every disconnected support of size 37, 36 or 35 of a degree-5 multilinear
  noncommutative polynomial on `M_3(F)` is rigid (`Z(f) subset Z(g)` implies
  `g = lambda f`);
- at size 34, every disconnected support whose smallest connected component
  in the 46-regular strong-pair graph `G_46` has size `c in {3,...,12}` is
  rigid;
- at size 33, every support with smallest component `c = 1` (from m11) or
  `c in {3,...,13}` is rigid.

It extends the accepted part-10 package (`research/bd14/part10/`) by:

- sharpening the boundary minima to `e_14 = 88`, `e_15 = 88`, `e_16 >= 88`
  (exact leaf-removal extension runs T6=94,96,97), hence the tail bound
  `|N(C)| >= 104-c` for `c >= 16`, with `e_11 = e_12 = 84` and `e_13 = 87`
  recomputed as well; the survivor tables are `s=37: c in 1..10`,
  `s=36,35,34: c in 1..12`, `s=33: c in 1..13`;
- recomputing the complete low-boundary connected-component censuses through
  external boundary 87 for sizes 3..13 (21,642 left-S5 orbits; exact integer
  bitmask C++);
- exact integer Dinic connectivity at cap `88-ext` for all 21,642 orbits
  (3,863,202 nonadjacent pairs), plus exact residual-SCC minimum-cut
  certificates for every orbit whose connectivity is at most the relevant
  branch deficit (7, 14, 28, 56, 110 special orbits at sizes 37..33), plus
  exact CaDiCaL enumeration of disconnected no-isolated remainders (exactly
  two base models at s=33, c=3, C=(0,1,24), component sizes 3+28+2, both
  verified by singleton linkage; all other special branches have only
  isolated-vertex disconnected remainders);
- exact fibre-class residual enumeration (`enum_class.cpp`, enumerating
  connected no-singleton remainders and proving zero disconnected ones), and
  exact matrix-unit affine/common-line bridge matching
  (`global_wide.cpp` + `match_bridge.cpp` + direct integer 3x3 unit-matrix
  re-evaluation of every selected candidate record), covering 92,314 /
  232,369 / 563,900 / 1,317,562 / 2,910,501 base residuals at sizes
  37/36/35/34/33;
- the inherited accepted m11 certificates for `c=1,2` at sizes 35..37 and
  `c=1` at size 33, stored in `m11/` as a trimmed gzip copy of the exact m11
  verifier and data (sizes 35..37; sizes 38,39 are already in part 10).

## One reproduction command

From the project root:

```bash
bash research/bd14/part11/reproduce.sh
```

It first verifies the trimmed m11 certificates, then rebuilds `G46`, its exact
characteristic polynomial and root bound, recomputes all boundary minima
including `e_14=88`, `e_15=88`, `e_16>=88`, the exact censuses through
boundary 87, the 21,642 exact Dinic connectivity caps, all special min-cut
certificates, all residual censuses and all selected affine/common-line bridge
records, and finally checks every SHA-256 pin.  It writes the full output to
`results/bd14-part11-exact-output.txt` and ends with

```text
=== ALL BD-14 PART-11 EXACT CHECKS PASSED (SIZES 37,36,35 COMPLETE; 34,33 c>=3) ===
```

All arithmetic is exact integer/rational, exact algebraic root isolation, or
exact Boolean SAT.  There is no floating point, randomness, network access, or
finite-field sampling.

## Files

- `verify_part11.py` -- main exact checker.
- `boundary5.cpp`, `low_boundary.cpp`, `boundary_levels_print.cpp`,
  `boundary_extend.cpp` -- boundary minima and exact extension runs.
- `low_small.cpp`, `census_low.cpp` -- exact connected low-boundary censuses
  through boundary 87 for sizes 3..5 and 6..13.
- `c34_connectivity.cpp`, `connectivity_all.cpp` -- exact integer Dinic
  vertex-connectivity certificates.
- `enum_class.cpp` -- exact connected fibre-class residual enumerator.
- `global_wide.cpp`, `match_bridge.cpp` -- exhaustive exact matrix-unit slice
  search and exact bridge matcher.
- `enum_residuals_base.cpp` -- reference brute-force residual enumerator
  (not on the main path).
- `data/templates_m3_d5.tsv`, `data/new_templates.json` -- accepted
  determinant-`+/-1` templates defining `G46`.
- `data/bridges.json` -- part-10 endpoint/common-line records (the 12 c=4
  endpoint records are verified on the full 52-word core).
- `m11/` -- trimmed accepted m11 exact verifier and gzip certificates for
  `c=1,2` at sizes 35..37 and `c=1` at size 33.
- `reproduce.sh`, `SHA256SUMS`.

The theorem narrative, exact counts and remaining wall are in
`results/bd14-part11.md` outside this public checker package.
