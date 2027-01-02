1. OPEN [goal]: Settle concrete functional-identity subproblems of BD-24 in graded associative superalgebras and document the remaining wall — problem.md
2. PROVED: For unital graded-prime A, 2*1_A != 0 implies Z_s(A)=Z(A) cap A_0 and char 2 implies Z_s(A)=Z(A); centers are graded and agree on even parts — checks/centers-proof.md
3. PROVED: Classification of two-sided identities E(x)yF(z) in Z_s(A) and =0 for homogeneous-valued maps on graded-prime A and arbitrary maps on ungraded-prime A, with characteristic-2 cases — checks/two-sided-proof.md
4. PROVED [case]: Exact solution spaces for linear k-supercommuting maps on M_{1,1} over char 0 and F_2,F_3,F_5 in the certified k ranges — matrix_m11_supercommuting/certificates.json
5. PROVED: On a prime Clifford field F[t]/(t^2-d), char F != 2, 1-supercommuting linear maps are exactly maps into the supercenter F, and every linear map is k-supercommuting for k>=2 — checks/clifford-proof.md
6. CHECK #2 [self]: PASS: self-read the center proof, including regularity, graded ideals, parity, and characteristic 2 — checks/centers-proof.md
7. CHECK #3 [self]: PASS: self-read the two-sided classification and boundary examples against the proof — checks/two-sided-proof.md
8. CHECK #3 [compute]: PASS: ran verify.py with exact Fraction arithmetic for Q(1), Q(2), dual numbers, F_2[t], trivial grading — two_sided_fi/verify.py
9. CHECK #4 [compute]: PASS: ran verify.py with formal polynomial coefficients over Q and exhaustive F_2,F_3,F_5 systems; exit 0 — matrix_m11_supercommuting/verify.py
10. CHECK #5 [compute]: PASS: ran verify.py with exact SymPy DomainMatrix ranks over QQ, F_2, Q(sqrt2), F_2(u) and symbolic bracket expansion; exit 0 — centers_clifford/verify.py
