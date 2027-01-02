# BD-02: BD-02 is equivalent to BD-01 (noncommutative Singer-Wermer); normal forms and positive classes proved; full question open.

Register item **BD-02**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Register item/status.** BD-02: for unital Banach A, inner φ, φ-derivation Δ, a∈Rad(A), Δ²(a)=0, is Δ(a) quasinilpotent? Current OMM register state: partly settled. Verification: Read OMM reports/conjectures.md row BD-02; report matches and states the full question is open and equivalent to BD-01.
- **Theorem A.** For φ_b(x)=b⁻¹xb, Δ↦(x↦Δ(x)b) is a bijection from derivations to φ_b-derivations, with E(x)=Δ(x)b⁻¹; [Δ,φ_b]=0 iff E(b)b⁻¹∈Z(A). Verification: Proof read; identities verified exactly on M₂(Q) by verify_bd02.py; no gap admitted.
- **Theorem B.** BD-02 (assertion ii) is equivalent to the noncommutative Singer-Wermer conjecture (assertion iv); all five assertions (i)-(v) of Bresar-Villena Theorem 5.2 are equivalent. Verification: Proof read; (iv)=>(i) and (ii)=>(iii) checked; (iii)=>(iv) uses Thomas 2009 reduction; no gap admitted.
- **Corollaries B1-B2.** Counterexample dictionary: any BD-02 counterexample yields an NC SW counterexample on the same algebra and conversely via Δ(x)=D(x)D(r)⁻¹; σ(Δ(a)) is finite for a∈Rad(A). Verification: Proof read; relies on Bresar-Villena Theorem 5.1(i) finite-exception theorem; no gap admitted.
- **Theorems C-J and classes.** Proved classes: continuous Δ, nil radical, fixed-point algebra, central logarithmic normalization, range criterion, central inputs/commutative radical, matrix algebras over commutative Banach algebras, exponential control, spectrally bounded Δ, infinite-codimension primitive ideals. Verification: Proofs read; finite-field enumeration confirms Theorem A and radical invariance for M₂(F₃), T₂(F₃), T₃(F₂), F₃[x]/(x²); no gap admitted.
- **Exact certificates.** verify_bd02.py performs exact rational checks in M₂(Q) and finite-field enumeration of inner φ-derivations and radicals. Verification: Ran reproduce.sh: exit 0 in <1 s; output byte-identical to OMM exact-output.txt.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `bash research/bd02-phi-derivations-radical/reproduce.sh`. Local run: exit code 0, about 0 s, outputs match the Open Math OS run: True.

Notes: Ran from mock root /tmp/verify-g0-bd02-phi-derivations-radical/root; exit 0 in <1 s. Output matches OMM exact-output.txt byte-for-byte (SHA-256 a87a2c72...). Downloaded only reproduce.sh and verify_bd02.py; skipped refs/ and literature/ (~2.0 MB research dir; none >40 MB).

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
