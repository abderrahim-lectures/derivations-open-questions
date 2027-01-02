# BD-14 part 10 -- exact checker for sizes 38..40

This package certifies over every field, in every characteristic and for every
cardinality, that every disconnected support of size 38, 39 or 40 of a
degree-5 multilinear noncommutative polynomial on `M_3(F)` is rigid:
`Z(f) subset Z(g)` implies `g = lambda f`.

It extends the accepted part-9 package (`research/bd14/part9/`) by:

- refining the boundary certificate to `e_14 >= 88` (empty level 14 at cutoff
  87 in `boundary_extend T6=95`), hence `|N(C)| >= 102-c` for `c >= 14`;
- proving the refined survivor tables `s=40,39 -> c in 1..8` and
  `s=38 -> c in 1..10` (`c=19` is removed);
- certifying all `c=1` branches by exact Boolean SAT and the 27 common-line
  bridges, all `c=2` branches by stepwise exact Dinic/min-cut certificates and
  a wider one-sided affine/common-line matrix-unit bridge, and all `c=3..10`
  branches by exhaustive low-boundary censuses, exact integer Dinic
  connectivity, singleton closure, and the same affine bridge.

The new affine bridge uses two matrix-unit slices on which every support word
evaluates to zero or a scalar multiple of one unit `E`.  Substituting
`x_j = H_1 U - H_0 V` gives `f=0` and
`g = (lambda_T - lambda_C)(c_1 t_0 - c_0 t_1) E`.  Every residual is matched
to an exact integer slice certificate whose difference is a monomial
`+/- alpha_a alpha_b` with `a in C`, `b in T`, which is nonzero in every
field.

## One reproduction command

From the project root:

```bash
bash research/bd14/part10/reproduce.sh
```

It rebuilds `G46`, recomputes its exact characteristic polynomial and root
bound, recomputes all boundary minima/censuses, exact SAT exclusions, edge
orbits and min-cut certificates, low-boundary component censuses through
boundary 82, all 2296 exact Dinic connectivity caps, all residual deletion
sets, and all selected affine/common-line bridge certificates.  It writes the
full output to `results/bd14-part10-exact-output.txt`, verifies every SHA-256
pin, and ends with

```text
=== ALL BD-14 PART-10 EXACT CHECKS PASSED (SIZES 38..40) ===
```

All arithmetic is exact integer/rational, exact algebraic root isolation, or
exact Boolean SAT.  There is no floating point, randomness, network access, or
finite-field sampling.

## Files

- `verify_part10.py` -- main exact checker.
- `boundary5.cpp`, `low_boundary.cpp`, `boundary_levels_print.cpp`,
  `boundary_extend.cpp` -- boundary minima and level censuses, including the
  `e_14 >= 88` certificate.
- `edge_orbits.cpp`, `c34_connectivity.cpp` -- 31 edge orbits and exact
  integer Dinic connectivity certificates.
- `low56_census82.cpp`, `c8_census82.cpp` -- exact low-boundary censuses for
  sizes 5,6,7,8 through boundary 82.
- `enum_residuals_base.cpp` -- exact no-singleton residual enumerator.
- `global_wide.cpp` -- exhaustive exact matrix-unit slice search for the
  one-sided affine/common-line bridge.
- `data/templates_m3_d5.tsv`, `data/new_templates.json` -- accepted
  determinant-`+/-1` templates defining `G46`.
- `data/bridges.json` -- copied part-8/9 common-line and endpoint
  simple-cross records.
- `reproduce.sh`, `SHA256SUMS`.

The complete theorem narrative, counts and exact remaining wall are in
`results/bd14-part10.md` outside this public checker package.
