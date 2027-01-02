# BD-39: Unqualified removal of the invertible-range hypothesis is false over every field; explicit 2-to-3-dimensional and matrix counterexamples; exact unital-generated-subalgebra theorem survives; general nonunital B0 classification open.

Register item **BD-39**, status after local verification: **refuted** (2027-01-02).

## Main verified claims

- **Counterexample C1 (every field).** A=F×F, B=F[t]/(t³), T(a,b)=at+bt² is linear and zero-product preserving, T(A) has no units, T(1)=t+t² is not invertible, and T≠dΦ for every d∈B and algebra homomorphism Φ:A→B. Verification: Algebraic proof read, including characteristic 2; exact checker ran over F2,F3,F5 (all pairs) and matched OMM output.
- **Matrix counterexample C2.** T:M₂(F)→M₄(F), a(E₁₂+E₂₄)+bE₁₃+cE₃₄, is zero-product preserving with T(X)T(Y)=(XY)₁₁E₁₄, no range units, and no factorization T=dΦ for any d and homomorphism Φ (rank argument). Verification: Proof read; checker verifies (4) exhaustively over F2 (256 pairs), F3 (6,561 pairs), and on 16 basis pairs over F5; arbitrary-field claim follows by bilinearity.
- **Theorem 5.1 (unital generated subalgebra).** If B₀=alg(T(A)) has an identity e, then c=T(1) is invertible in B₀ (not necessarily in B) and T(x)=cΦ(x)=Φ(x)c for an algebra homomorphism Φ:A→B₀. Verification: Proof read (Lemma 2.1 + induction on products); no finite checker for the general theorem.
- **Degenerate cases and UFD targets.** c=0 forces image square-zero; central idempotent c splits into a unital homomorphism into cB plus a square-zero defect; commutative UFD targets admit T=cΦ for c≠0. Verification: Proofs read; examples (7) and (9) checked exactly over F2,F3,F5.
- **Regular central c counterexample C3.** In A=M₂(F), B=M₂(F[t]), T(X)=diag(1,t)Xdiag(t,1) is zero-product preserving with c=tI₂ a two-sided non-zero-divisor, yet T≠cΦ. Verification: Proof read; checker verifies identity (11) over F2, F3 and basis pairs over F5.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g9-bd39/proj && timeout 540 bash research/bd39-invertible-range/reproduce.sh`. Local run: exit code 0, about 2 s, outputs match the Open Math OS run: True.

Notes: verify_bd39.py uses exact arithmetic over F2,F3,F5 only; output 21 lines, ends 'ALL BD39 CHECKS PASSED'. reproduce.sh writes results/bd39-invertible-range-exact-output.txt and stdout; both are byte-identical to OMM bd39-invertible-range-exact-output.txt.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
