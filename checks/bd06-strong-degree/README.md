# BD-06: Partly settled: strong-degree equality proved for semilocal, simple, commutative-image, directed-union and product rings; general wall isolated.

Register item **BD-06**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Evaluation and simple-module criteria.** Lemmas 1-2 equate s-deg_Q(t) > k with surjectivity of the evaluation map and give the simple-module criterion and minimax formula (4); Lemmas 3-5 give monotonicity, equal-degree transfer and Jacobson-radical invariance. Verification: Proofs in Sections 2-3 read; complete as written.
- **Simple-ring theorem.** For every simple unital ring S and n>=2, s-deg(M_n(S)) = s-deg([M_n(S),M_n(S)]) = n s-deg(S). Verification: Theorem 7 proof read: uses s-deg_S(x)=deg_C(x) (BBC Lemma 4.2), Kaplansky bounded-degree theorem, Lemma 6 regular element, and reduced Cayley-Hamilton; complete modulo cited facts.
- **Semilocal, Artinian, finite, finite-dimensional algebras.** The equality holds for every semilocal unital ring, hence every Artinian ring, finite ring, and finite-dimensional algebra over any field in any characteristic. Verification: Theorem 9 and Corollary 10 proofs via Lemmas 5, 8, Theorem 7; complete.
- **Commutative image, directed unions, products.** The equality holds for rings with a nonzero commutative image, directed unions of covered same-identity subrings, and arbitrary direct products of semilocal rings. Verification: Theorems 11-13 proofs read; Theorem 13 relies on Bresar-Martindale 2006 product theorem cited via zbMATH review.
- **Remaining wall.** The general bound s-deg(M_n(A)) <= n s-deg(A) is unproved; a finite-degree counterexample reduces to a semiprimitive ring with no commutative image satisfying obstruction (5)-(6). Verification: Section 9; no proof and no counterexample claimed; Section 10 explicitly states not proved.
- **Commutator lemmas.** Lemma 14: [M_n(A),M_n(A)] = {X : tr(X) in [A,A]}; Lemma 15 and Corollary 16 give central affine invariance and trace-class reduction. Verification: Elementary proofs in Section 7 read; complete.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g1-bd06-strong-degree && timeout 540 bash root/research/bd06-strong-degree/reproduce.sh`. Local run: exit code 0, about 165 s, outputs match the Open Math OS run: True.

Notes: Exact wall 165.35 s under shared CPU load (command auto-backgrounded at 120 s, completed exit 0). root/results/bd06-strong-degree-exact-output.txt is byte-identical to OMM bd06-strong-degree-exact-output.txt; stdout adds BD06 REPRODUCTION OK after tee. Research dir: reproduce.sh 331 B, strong_degree.py 11.2 KB, verify_bd06.py 13.4 KB; skipped __pycache__ only.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
