# BD-66: Literal degree-free strengthening of Theorem 4.3 is false for all n>=1 with sharp bound 2(n+1); positive degree-free theorem proved for orthogonal symmetric elements; reproduction exits 0 and output matches OMM byte-identically.

Register item **BD-66**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **C1.** For symplectic M_2(F), S(A)=FI, t(aI)=a^n E_12 is the trace of an F-multilinear n-additive commuting map, refuting the degree-free standard and pointwise polynomial conclusions for every n>=1 and every allowed field. Verification: Proof in report section 3.1; checker section 3 verifies involution formula, symmetric space, commutation and noncentrality symbolically and over F_3,F_5,F_7; output matches OMM.
- **C3/C4.** Pfaffian-cofactor P(X) yields a commuting F-multilinear trace on skew M_{2r}(F) for n>=r-1; at r=n+1, deg(A)=2(n+1), showing the degree constant 2(n+1) is sharp for every n. Verification: Proof in report section 3.3 (Lemma 3.1, Claim 3.2); checker verifies XP=PX=pf(X)I, skewness, homogeneity, and rank gaps dim Std_1=7/rank 8 at (4,1,3) and dim Std_2=136/rank 137 at (6,2,3); matches OMM.
- **C2.** Over a quadratic extension F/k, t(aJ)=v^n J on skew M_2(F) is a commuting trace that is pointwise standard but has no standard multiadditive coefficient representation. Verification: Proof in report section 3.2; checker verifies polynomial remainder v^n not divisible by u+v*delta for n=1..7 and inconsistent F_{p^2} linear systems for p=3,5,7, n=1,2 (rank pairs 6/7 and 10/11); matches OMM.
- **C5.** For symplectic S(A) on M_4 and M_6, exact linear systems show the commuting trace space is strictly larger than the standard space, giving finite counterexamples (e.g. M_4 at n=1,2; M_6 at n=2). Verification: Exact finite-field census (47 registered cases) in check_bd66.py; output matches OMM.
- **P1 (Theorem P1).** For orthogonal (transpose) symmetric elements S(M_m(F)), char 0 or p>n (and p!=2 if n=1), every commuting trace of an n-additive map has the full standard form with lambda_0 in F and lambda_i traces of i-additive maps into F, with no restriction on m=deg(A). Verification: Proof in report section 4 (Theorem P1, Lemma 4.1); checker census confirms orthogonal symmetric cases up to M_6 and degree 5; output matches OMM. Proof uses two internal BD-04 lemmas and standard commutative algebra facts.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g17-bd66 && bash research/bd66-commuting-theorem-strengthen/reproduce.sh`. Local run: exit code 0, about 26 s, outputs match the Open Math OS run: True.

Notes: Exit 0 in 26.4 s; 78-line output byte-identical to /tmp/omm-loop-derivations-open-questions/bd66-commuting-theorem-strengthen-exact-output.txt (no timing lines).

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
