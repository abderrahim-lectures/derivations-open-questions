# BD-26: BD-26 (register question: is the closure unnecessary in Theorem 4.2?; ledger gate REFUTED): explicit separable Banach-zJpd algebra with a commutator outside the algebraic span S(A), so the closure is necessary.

Register item **BD-26**, status after local verification: **refuted** (2027-01-02).

## Main verified claims

- **Counterexample refutes closure removal.** The separable complex Banach algebra A=c_0(N) + c_0(N) + K(l^2), with product (x,p,S)(y,q,R)=(0,xy,a(x,y)), a(x,y)=D_x T D_y - D_y T D_x, T_ij=2^{-i-j} for i!=j, T_ii=0, and weighted norm lambda=2, is Banach-zJpd, yet X=((1/n),0,0) and Y=((1/n^2),0,0) satisfy [X,Y]=(0,0,2a(x,y)) not in the algebraic span S(A)=span{UV: U o V=0}. Verification: Complete proof in report and proof.md, read step by step: submultiplicativity 1+2||T|| <= 13/6 <= 4=lambda^2, associativity A^3=0, A o A factorization, finite bit-pattern entry obstruction. Ran verify_counterexample.py: exit 0, 26 PASS lines byte-identical to OMM exact-output file. Checker covers identities, constants and finite truncations, not the analytic proof.
- **A is Banach-zJpd.** Every continuous scalar bilinear form phi on A vanishing on zero Jordan products factors as phi(X,Y)=tau(X o Y); by Proposition 2.1 of arXiv:1902.04846 this makes A zero Jordan product determined in the Banach sense. Verification: Proof read: reduction to scalar forms via cited Proposition 2.1, density in c_0, l^1 summability of a_n=psi(delta_n,delta_n), tau(0,z,0)=sigma(z/2). No gap found; source proposition is a located citation.
- **Positive boundary.** The closure-free equality [A,A]=S(A) holds for finite-dimensional Banach-zJpd algebras, unital C*-algebras with no one-dimensional representations, M_n(B) for n>=2 and any C*-algebra B, von Neumann algebras, idempotent-generated unital Banach algebras, and skew C_2-extensions over commutative unital Banach algebras. Verification: Literature-located in report Section 3: Robert arXiv:1505.04503 Theorem 4.2; Gardella-Thiel arXiv:2306.16510 Theorem 4.2; 2016 Quart. J. Math. identities (Theorem 4.4, 4.13). Not independently recomputed here; the skew-extension formula is cited to swarm file ultramath:smycsvisl/m5/proof.md.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g5-bd26 && bash research/bd26-closure-removed/reproduce.sh`. Local run: exit code 0, about 3 s, outputs match the Open Math OS run: True.

Notes: Ran reproduce.sh: 26-line output byte-identical (md5 07fd9c4a...) to /tmp/omm-loop-derivations-open-questions/bd26-closure-removed-exact-output.txt and to the generated results file. Downloaded proof.md, ledger.md, reproduce.sh, verify_counterexample.py; skipped .ledger.sha256 (metadata); no large files. Exact Fraction/SymPy arithmetic; checker tests identities and constants, not the analytic Banach-zJpd and bit-pattern argument.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
