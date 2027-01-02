# BD-38: Universal claim refuted for 1/2<α<1; sharp threshold α=1/2 on T and [0,1]; positive for all compact metric K when α<1/2; α=1/2 general K remains open.

Register item **BD-38**, status after local verification: **refuted** (2027-01-02).

## Main verified claims

- **Theorem 1.1 (negative, α>1/2).** For 1/2<α<1, lip_α([0,1]) and Lip_α([0,1]) and the periodic versions on T are not zpd: the dyadic Young-area functional ψ=I−Iᵀ is continuous, alternating, vanishes on zero products, and ψ(t,t²)=1/3. Verification: Proof read; exact dyadic sums n=0..12 and symbolic identities checked by verify.py; run exit 0 and output matched OMM byte-for-byte. Analytic convergence argument not machine-checked.
- **Theorem 2.1 + Corollary 2.2 (sharp threshold).** For K=T or [0,1] and 0<α<1, lip_α(K) is zpd iff 0<α≤1/2. Verification: Fourier/distribution proof outline read, including lacunary contradiction at α=1/2; checker covers only algebraic identities, not the analytic distribution/density steps.
- **Theorem 2.5 (all compact metric K, α<1/2).** For every compact metric K and 0<α<1/2, lip_α(K) is zpd over C, via Johnson's weak amenability and the associated-derivation lemmas. Verification: Proof read; rests on cited Johnson 1997 and symmetric identity (0.1) from Alaminos et al. 2010, quoted via zbMATH review because full text was not downloaded.
- **Further positive classes.** zpd holds for all 0<α<1 for ultrametric/uniformly separated clopen-partition spaces and spaces with finitely many non-isolated points; and at α=1/2 for compact R-trees and compact subsets of R. Verification: Proof outlines read; no machine check.
- **Upper-case Lip_α classification.** Lip_α(K) is zpd iff K is finite; for infinite compact K a free-ultrafilter point derivation refutes zpd for every 0<α<1. Verification: Prop. 4.1 proof read; symbolic expansion checked in verify.py.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g9-bd38/proj && timeout 540 bash research/bd38-lipschitz-zpd/reproduce.sh`. Local run: exit code 0, about 5 s, outputs match the Open Math OS run: True.

Notes: verify.py uses exact Fraction/SymPy only, no floats or randomization; prints '=== ALL BD-38 CHECKS PASSED ==='. reproduce.sh writes to stdout only (no results file); stdout diff against bd38-lipschitz-zpd-exact-output.txt is empty.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
