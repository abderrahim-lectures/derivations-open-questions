# BD-52: Intermediate cuts of Theorem 9.11 are classified on finite-dimensional split zpd algebras with a universal conditional transfer identity, while the general infinite-dimensional Banach problem stays open.

Register item **BD-52**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Read ledger/projects/bresar-derivations/conjectures.md line 66; source passage Bresar 2021, pp. 165-166. Report status line: partly settled; the full Banach-algebra problem is not settled.
- **Proof completeness.** Each stated theorem (3.1, 4.2, 5.1, 6.1 and the boundary cases) has a complete proof in the report; no gap is claimed in those proofs. The report explicitly admits that the general infinite-dimensional Banach-algebra problem and an unconditional intermediate-cut formula remain open (Section 9.2). Verification: Read the proofs and Section 9.2; no missing step found in the stated theorems. The wall matches the report's own partly-settled status.
- **Theorem 3.1 (conditional transfer identity R_ij).** For a commutative unital zpd algebra or Banach algebra and n-linear phi satisfying C_k, if a_1,...,a_n have all cross products zero except possibly a_i a_j for i<=k<j, then phi(...,u a_i,...,a_j,...) = phi(...,a_i,...,u a_j,...) for every u. Verification: Proof read and complete: B(s,t)=phi(...,s a_i,...,t a_j,...) vanishes on zero products, zpd gives B(s,1)=B(1,s). Exact finite check (15,876 pairs on F_3^2) passed in reproduce.sh.
- **Theorem 4.2 and Corollary 4.3 (support criterion on F^r).** On A=F^r over any field, phi satisfies C_k iff c_{a_1...a_n}=0 whenever the coordinate set of the first k choices and that of the last n-k choices are disjoint; formula (4.4) is the complete normal form. For symmetric phi, the coefficient at multiplicity vector (m_1,...,m_r) vanishes iff some subset of multiplicities sums to k. Verification: Proof read (elementary idempotent basis argument, both directions). Exact dimension tables for r=2,3,4 and n=2..6 were recomputed by verify_bd52.py and matched OMM exactly.
- **Theorem 5.1 and n=3 dichotomy (no fixed cut forces standard form).** For n>=4 and every 1<=k<=n-1, on C^2 there is a symmetric continuous n-linear phi satisfying C_k with diagonal not of the form T(x^n); for n=3 every single cut gives phi(x,y,z)=tau(xyz). Verification: Proof read: choose m not in {k,n-k} and phi=phi_m; P_m(e)=P_m(f)=0 while P_m(e+f)=C(n,m)!=0. Exact witnesses and table reproduced.
- **Theorem 6.1 (diagonal-polynomial characterization).** For symmetric n-linear phi over C, C_k is equivalent to uv=0 => phi(u^[k],v^[n-k])=0, and to [t^{n-k}]P(u+tv)=0 for all uv=0; also C_k iff C_{n-k}. The mixed finite difference D_P equals n! phi. Verification: Proof read; polarization coefficient k!(n-k)! phi is nonzero in characteristic 0 and (6.3) gives the binary coefficient. Symbolic checks for n=2..6 passed in reproduce.sh.
- **Section 7 (split-model intermediate identities).** On F^r, every phi satisfying C_1, C_2, or C_3 satisfies the 24-term identity Alt_{2,3,4}(E_1 phi)=0; for n=4, k=2 there is a 16-term identity specific to C_2 that fails under C_1 and C_3 on F^4. Exact ranks (single-carrier 8 vs 7; two-carrier 4 vs 3) rule out those natural (9.7)-type ansaetze. Verification: Exact checks for r=2,3,4,5 and k=1,2,3 passed; exact modular ranks over F_1000003 reproduced identically.
- **Book four-linear example (Section 5.3).** For Phi_omega(x_1,x_2,x_3,x_4)=omega(x_1x_2,x_3x_4)+omega(x_1x_3,x_2x_4)+omega(x_2x_3,x_1x_4) on C^2 with omega((a,b),(c,d))=ad+bc, coefficients are (0,0,1,0,0); C_1 and C_3 hold, C_2 fails at (e,e,f,f), and P(a,b)=6a^2b^2 is not T(x^4). Verification: Exact coefficients, witnesses, and C_k statuses reproduced by verify_bd52.py.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g14-bd52-intermediate-k && timeout 540 bash research/bd52-intermediate-k/reproduce.sh`. Local run: exit code 0, about 116 s, outputs match the Open Math OS run: True.

Notes: Run in a /tmp project-root mirror (research/ + results/). reproduce.sh runs verify_bd52.py and writes results/bd52-intermediate-k-exact-output.txt (220 lines, sha256 9103d0e716ee79465025560728ea04e9c52c6e846151a9e842c4099cf702877a), byte-identical to OMM exact output (cmp rc 0). SymPy 1.14.0 used; both research files downloaded, none skipped.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
