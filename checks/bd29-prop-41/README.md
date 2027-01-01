# BD-29 counterexample certificate

This check publishes the BD-29 counterexample to removing the hypothesis
`f(1,...,1) != 0` from Proposition 4.1 of Bajuk--Bresar--Fagundes--Ioppolo
(2024) (arXiv:2310.15038v1, p. 609).

## Result

On `A = M_2(F_4)`, with `f = [x1,x2][x3,x4]` and
`g = [x3,x4][x1,x2]`:

- `f(1,1,1,1) = g(1,1,1,1) = 0`, so the source hypothesis
  `f(1,...,1) != 0` does not hold.
- `f` and `g` have equal zero sets: `Z_A(f) = Z_A(g)`.
- `A` is `f`-zpd. The 252 zero pure tensors in
  `research/bd29/zero_tuples_F4_M2.txt` are linearly independent, and
  their span equals `ker(F_f)` (dimension 252).
- `g = lambda f + h` is impossible: at the matrix-unit witness
  `w = (E11,E12,E22,E21)`, `f(w) = E11` and `g(w) = E22`, and no scalar
  `lambda` in `F_4` gives `E22 = lambda E11`.

## Files

- `research/bd29/verify_counterexample.py`: cleaned independent exact
  verifier (duplicate witness print removed).
- `research/bd29/zero_tuples_F4_M2.txt`: the 252 tuple certificate.
- `research/bd29/reproduction-clean.log`: cleaned output of a successful run.
- `run_checks.sh`: checks hashes, runs the verifier, and checks its final
  marker.
- `SHA256SUMS`: hashes of all published files except itself.

## Dependencies

Python 3 standard library only (`itertools`, `sys`, `pathlib`); no
third-party packages.

## Verification

Run from this directory:

```bash
bash run_checks.sh
```

Or run the verifier directly:

```bash
python3 research/bd29/verify_counterexample.py
```
