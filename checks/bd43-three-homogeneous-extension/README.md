# BD-43: BD-43 (open problem): proves standard form for n=2,3 and several classes, reduces n=4 to a bilinear obstruction R; arbitrary n remains open.

Register item **BD-43**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Theorem A.** A finite-dimensional commutative unital zpd Banach algebra over any field is F^k, and every continuous orthogonally additive n-homogeneous polynomial is standard P(x)=T(x^n) for all n>=2. Verification: Proof in report section 2; exact checker confirms OA_dim=standard_dim=k for Q^k (k=2,3,4) and n=2..6, defect 0.
- **Theorem B.** Every commutative Banach algebra with property A and bounded approximate identity, and all quotients of these unital algebras, satisfies the standard form for every n>=2. Verification: Quoted from Alaminos-Bresar-Extremera-Spenko-Villena 2016 Theorem 2.2 with quotient argument in report section 2; not re-proved or machine-checked.
- **Theorem C.** For every commutative unital zpd Banach algebra over C, the standard form holds for n=2 and n=3; the n=3 proof uses Bresar's identity (9.7). Verification: Proof in report section 2; checker verifies the anchored identity phi(1,u,v)=phi(1,1,uv) on the (9.6)-space for Q^2 and Q^3.
- **Theorem D.** For n=4, with L(w)=phi(w,1,1,1), Q(u,v)=phi(u,v,1,1) and R(u,v)=Q(u,v)-L(uv): phi is standard iff R=0 iff every continuous symmetric bilinear R with R(.,1)=0 and (C1) vanishes; explicit formula (6). Verification: Derivation from (9.7) in report section 2; checker verifies equations (A) and (6) on the (9.6)-space for Q^2 and Q^3, and C1 solution dim 0 for Q^2,Q^3,Q^4.
- **Corollary (OFP).** Every commutative unital zpd Banach algebra with the orthogonal factorization property, in particular C(K), has the standard form at n=4. Verification: Proof in report section 2; no separate computational check.
- **Dual-number boundary.** The non-zpd dual numbers admit a nonzero R with R(.,1)=0 and (C1) (solution space dim 1, values (0,0,1)); P(a+b*eps)=a*b^2 is an orthogonally additive 3-homogeneous polynomial that is not standard. Verification: Exact checker sections 5-6; symbolic branch checks, F_5 65 pairs and F_7 133 pairs pass; output matches OMM.
- **Wall at n=4.** For an arbitrary commutative unital zpd Banach algebra, whether R=0 under (C1) is open; a positive answer equals BD-43 at n=4, and a nonzero R gives a nonstandard 4-homogeneous P via (6). Verification: Stated in report section 3; no counterexample found; not resolved.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g11-bd43 && timeout 540 bash research/bd43-three-homogeneous-extension/reproduce.sh`. Local run: exit code 0, about 1 s, outputs match the Open Math OS run: True.

Notes: Exact rational/finite-field Python checker; wall 0.47 s; output byte-identical to /tmp/omm-loop-derivations-open-questions/bd43-three-homogeneous-extension-exact-output.txt (diff exit 0); ends ALL BD43 CHECKS PASSED. All 3 research-dir files (~17 KB) downloaded; none skipped.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
