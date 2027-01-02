# BD-01: BD-01 (noncommutative Singer-Wermer) stays open; reduction/equivalence and positive classes proved; exact checks match OMM.

Register item **BD-01**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Register item/status.** BD-01: every (possibly discontinuous) derivation of a Banach algebra leaves every primitive ideal invariant. Current OMM register state: open. Verification: Read OMM reports/conjectures.md row BD-01; report matches and states OPEN in full.
- **Theorem 3.1.** For a complex Banach algebra A, derivation D, R=Rad(A): D(P)⊆P for every primitive P iff D(R)⊆R. Verification: Proof read; forward direction immediate, reverse uses Johnson-Sinclair continuity on A/R and Sinclair invariance; no gap admitted.
- **Theorem 3.2.** Assertions (i)-(v) of Bresar-Villena Theorem 5.2 are equivalent; (iv)=>(i) uses the inner normal form Δ(x)=D(x)b for φ_b(x)=b⁻¹xb. Verification: Proof read; inner normal form algebra checked; remaining implications cited from Bresar-Villena 2002 Theorem 5.2; no gap admitted.
- **Theorems 4.1-4.2.** Obstruction map δ_D:R/R²→A/R is an A-bimodule homomorphism, zero iff D(R)⊆R; on R¹ derivations correspond to (f,d) with f(R²)=0 and d(xy)=d(x)y+x d(y)+f(x)y+f(y)x. Verification: Proof read; Leibniz computation checked; exact remaining wall identified.
- **Theorem 5.1, Corollary 5.2.** Power-invariance collapse D^m(P)⊆P for prime P implies D(P)⊆P; corollaries cover globally nilpotent, algebraic and finite-rank derivations and nil/algebraic radical. Verification: Proof read; iterated Leibniz identity and finite word checks reproduced by verify_bd01.py; minor s-sum compression in Cor 5.2(3) noted.
- **Theorems 5.3-5.7.** Positive classes: R²=R or bounded approximate identity, closed quotient criterion, infinite-dimensional noncommutative example (S×N₃)¹, nilpotent radical with sharp characteristic threshold p>N. Verification: Proofs read; N₃ commutator, weight identity and nilpotent descent patterns N=2..10 checked by verify_bd01.py; no gap admitted.
- **Exact certificates.** verify_bd01.py checks characteristic-p boundary, exact Q-derivation census, word identities and norm certificate; BD01Algebraic.lean certifies algebraic unitization/inner-φ identities only. Verification: Ran both: Python output and Lean output byte-identical to OMM; Lean needs shared Mathlib on LEAN_PATH. Lean does not formalize BD-01.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `bash research/bd01-banach-derivations-primitive/reproduce.sh (with LEAN_PATH set to shared Mathlib .lake/build/lib/lean dirs)`. Local run: exit code 0, about 18 s, outputs match the Open Math OS run: True.

Notes: Ran from mock root /tmp/verify-g0-bd01-banach-derivations-primitive/root. Python verify_bd01.py exited 0 in 4 s; full reproduce.sh with LEAN_PATH exited 0 in 18 s. Python exact output matches OMM exact-output.txt byte-for-byte (SHA-256 4d3ef924... matches report); Lean output matches OMM lean-output.txt. Bare reproduce.sh (no LEAN_PATH) exits 1 because lean cannot find Mathlib. Downloaded only reproduce.sh, verify_bd01.py, BD01Algebraic.lean, lean-output.txt; skipped reference PDFs/texts/HTML/ultramath-brief (~3.0 MB research dir; none >40 MB).

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
