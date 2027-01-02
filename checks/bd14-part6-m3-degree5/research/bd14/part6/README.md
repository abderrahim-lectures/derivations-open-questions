# BD-14 part 6 — exact certificate for all supports of size at least 60

**Result (every field).** For degree-5 multilinear $f,g$ on $M_3(F)$, if
$|S|=\operatorname{supp}(f)|\ge60$ and $Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$,
then $g=\lambda f$ for some $\lambda\in F$. All four extra pair templates,
all characteristic polynomials, all boundary minima through size 9, the
vertex-connectivity certificate, the 15 dual anchors, the 15-element forced
singleton closure, and all $71{,}934{,}180$ size-$60$–$64$ two-component
supports are verified with exact integer/rational arithmetic.

**One reproduction command** from the project root:

```bash
bash research/bd14/part6/reproduce.sh
```

It exits 0 in about 40 s and ends with
`=== ALL BD-14 PART-6 EXACT CHECKS PASSED ===`.
Captured output is in `results/bd14-part6-exact-output.txt`.

## Files

- `proof.md` — complete proof and exact remaining wall (sizes $17$–$59$).
- `verify_part6.py` — orchestrates exact graph/template/SymPy/root/dual checks
  and compiles/runs the C++ certificates.
- `boundary5.cpp` — exhaustive external-neighbourhood census for subsets of
  sizes 1–5.
- `low_boundary.cpp` — connected-6 census and complete low-boundary
  recursions proving $e_6=74$, $e_7=78$, $e_8=80$, $e_9=82$.
- `connectivity23.cpp` — exact integer max-flow proof that the 73-vertex
  common non-neighbour graph has vertex connectivity 23.
- `c2_branches.cpp` — exhaustive singleton-link certificate for all size
  60–64 supports with a two-word pair component.
- `data/new_templates.json` — four exact determinant-$\pm1$ slice templates.
- `data/dual_anchors.json` — 15 integral dual anchor vectors over the old
  77-vertex common non-neighbour set.

No floating point, numerical eigensolver, random testing, network access or
Lean claim is used. The public-package candidate contains checker code, data,
this README, `proof.md` and `SHA256SUMS` only.
