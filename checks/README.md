# Checks

This folder holds the exact certificates and standalone checkers for the
derivations programme. Each checker lives in `checks/<slug>/` with a `README.md`
that lists its dependencies and one reproduction command.

- `bd04-bd08-bd10-finite-checks/` — finite matrix and subring checks for BD-04
  (commuting traces), BD-08 (nilpotent-product derivations) and BD-10 (the
  $S_4$ hypothesis), and the characteristic-two counterexample to BD-71
  (Herstein's Problem 3: $M_2(\mathbb F_2)$ has a Lie derivation that is not a
  derivation plus a central map), with a native Lean 4 certificate.
  Dependencies: Python 3, g++, Lean 4.37.0 (`lean`, `leanc`) and `sha256sum`.
  Reproduction from the directory: `bash run_checks.sh`.
- `r26-m2-lie-triple-derivations/` — exact certificate for the positive answer
  to R-26 (Benkovič 2015): the exterior algebra on two generators over
  $\mathbb F_3$ has a nonstandard Lie triple derivation on $M_2(A)$ (dimension
  25 against 24 standard forms). Dependencies: Python 3 (NumPy for one
  checker), g++ (C++17) and `sha256sum`. Reproduction from the directory:
  `bash run_checks.sh`.
- `bd92-bd93-nonstandard-lie-derivations/` — exact certificate for the positive
  answer to BD-92 and BD-93 (Benkovič 2015, p. 164): the 10-dimensional
  algebra $A_{10}$ over $\mathbb F_3$ satisfies (2), (D), (i), (ii) and fails
  all of (1)--(4), and the map $\delta$ is a Lie derivation outside
  $\operatorname{Der}+\Gamma_1$ and a Lie triple derivation outside
  $\operatorname{Der}+\operatorname{SingJordanDer}+\Gamma_2$ (dimensions 24
  against 23 and 25 against 24); over $R=\mathbb F_3[x,y]/(x,y)^2$ all of
  (A)--(D) hold. Dependencies: Python 3 (standard library only) and
  `sha256sum`. Reproduction from the directory: `bash run_checks.sh`.
- `bd96-incidence-strong-commutativity/` — proof and exact finite checks for
  the partial answer to BD-96 (Fornaroli--Khrypchenko--Santulo 2022, p. 19):
  the conjecture holds for every finite connected height-one poset, every
  finite chain, and the height-two four-point posets $T4a$ and $T4b$ over every
  field; a height-two normalization criterion holds under (H1) and (H2); all
  connected four-point posets are settled over $\mathbb F_2$ and
  $\mathbb F_3$ by exact censuses. Dependencies: Python 3 (standard library
  only) and `sha256sum`. Reproduction from the directory: `bash run_checks.sh`
  (core, about 3.5 minutes), `bash run_height_two.sh` (part 2, about 20
  minutes) or `bash run_full.sh` (all scans, about 35--60 minutes).
- `bd72-f-derivations-triangular/` — exact checkers and finite data for the
  partial answer to BD-72 (Benkovic 2014, Problem 1.2): universal standard
  form fails on $T_2(R)$ for the degree-3 polynomial $x_3[x_1,x_2]$; the
  exact criterion for $\delta+\gamma$ and the degree-4 collapse are proved;
  degree-3 scans cover $T_2(\mathbb F_p)$ for $p=2,3,5,7$ and nine small
  triangular algebras over $\mathbb F_2,\mathbb F_3$. Dependencies: Python 3,
  SymPy, Lean 4.37.0 (`lean`, `leanc`) and `sha256sum`. Reproduction from the
  directory: `bash run_checks.sh` (about 20 minutes).
- `bd41-square-zero-sums/` — exact values of $N(A)$ on 64 small algebras over
  $\mathbb F_2$ and $\mathbb F_3$, the 10-dimensional monomial algebra with
  $N(A)=\infty$ over every field, the rank-bit bounds and the $T_n$ and poset
  scans for BD-41 (Brešar 2021, p. 160). Dependencies: Python 3 (NumPy), g++
  and `sha256sum`. Reproduction from the directory: `bash run_checks.sh`.
- `bd41-part2-minimal-dimension/` — exact minimum dimension 6 over
  $\mathbb F_2$ and $\mathbb F_3$ (unital and arbitrary algebras), the
  skew-polynomial certificates, the monomial scan and the dimension-6
  character lemma for BD-41 part 2. Dependencies: Python 3 with NumPy and
  `python-sat` (`kissat404`), SymPy for the optional characteristic audit,
  and `sha256sum`. Reproduction from the directory: `bash run_checks.sh`
  (`FULL_SAT=1` adds the optional dimension-5 SAT checks).
- `bd41-part3-strict-nonunital/` — strictly nonunital minimum 7 over
  $\mathbb F_2$ and $\mathbb F_3$, the dimension-7 character lemma, exact
  filtered and Peirce CNF certificates, and the strict minimum 5 over
  quaternion-division fields for BD-41 part 3. Dependencies: Python 3 with
  `python-sat` (`kissat404`, `cadical195`) and `sha256sum`. Reproduction from
  the directory: `bash run_checks.sh`.
- `bd14-multilinear-nullstellensatz/` — exact proofs and certificates for
  BD-14 (Bajuk--Brešar--Fagundes--Ioppolo 2024, p. 618): $N_F(2)=4$ over every
  field, $N_F(d)\ge4$ for all $d\ge2$, $N_F(3)\ge5$ over every field,
  $5\le N_F(3)\le9$ for $\lvert F\rvert>3$ via an explicit degree-8 central
  polynomial, and degree-5 $M_3$ results for supports of size at most 4.
  Dependencies: Python 3 with SymPy and NumPy, `g++` (C++17) and `sha256sum`.
  Reproduction from the directory: `bash run_checks.sh`.
- `bd14-part2-m3-degree5/` — exact census and proof for BD-14 part 2: degree-5
  $M_3(F)$ holds over every field for supports of size at most 5 (all
  190,578,024 five-supports checked, 241,800 component-wise contraction
  certificates), with the size-6 wall recorded. Dependencies: Python 3
  (standard library), `g++` (C++17) and `sha256sum`. Reproduction from the
  directory: `bash run_checks.sh`.
- `bd14-part3-m3-degree5/` — all-field rigidity through size 8 and at least
  79, the explicit 2,785,950-support class of sizes 9--16, and exact kernel
  dimension 44. Dependencies: Python 3 with SymPy, `g++` with C++17 and
  OpenMP, and `sha256sum`. Reproduction from the directory: `bash run_checks.sh`.
- `bd29-prop-41/` — the counterexample on $M_2(\mathbb F_4)$ to Proposition
  4.1 without its nonzero hypothesis, with 252 independent zero pure tensors.
  Dependencies: Python 3 (standard library only) and `sha256sum`.
  Reproduction from the directory: `bash run_checks.sh`.
- `bd36-zpd-zjpd/` — exact zpd/zJpd separations and labeled small-algebra
  tables, including $B_4$, $\mathbb F_4$ and $M_2(R_5)$. Dependencies: Bash,
  Python 3 (standard library only), `gcc`, `diff` and `sha256sum`.
  Reproduction from the directory: `bash run_checks.sh`.
- `bd84-lvov-kaplansky/` — the degree-two classification, degree-three trace
  criteria and exact finite-field distributions for the L'vov--Kaplansky
  problem. Dependencies: Python 3 (standard library only), `gcc`, `g++`,
  `diff` and `sha256sum`. Reproduction from the directory: `bash run_checks.sh`.

## Batch of 2027-01-02

Exact check suites for the 63 OMM reports of the 2027-01-01 batch, verified locally on 2027-01-02. Each directory holds the checker scripts, data and captured outputs, a README, `run_checks.sh` and `SHA256SUMS`; run `bash run_checks.sh` from the directory.

- `bd01-banach-derivations-primitive/` — BD-01 (partly settled): BD-01 (noncommutative Singer-Wermer) stays open; reduction/equivalence and positive classes proved; exact checks match OMM. Reproduction: `bash run_checks.sh`.
- `bd02-phi-derivations-radical/` — BD-02 (partly settled): BD-02 is equivalent to BD-01 (noncommutative Singer-Wermer); normal forms and positive classes proved; full question open. Reproduction: `bash run_checks.sh`.
- `bd04-commuting-trace/` — BD-04 (settled): BD-04 degree exclusion removed for all prime rings (char 0 or >n); proof presented complete and exact checks match OMM. Reproduction: `bash run_checks.sh`.
- `bd05-dfree-conditions/` — BD-05 (refuted): Refuted: prime-domain counterexample at d=2 separates (a) from (a'), (b), (b'). Reproduction: `bash run_checks.sh`.
- `bd06-strong-degree/` — BD-06 (partly settled): Partly settled: strong-degree equality proved for semilocal, simple, commutative-image, directed-union and product rings; general wall isolated. Reproduction: `bash run_checks.sh`.
- `bd07-3-free-theorem/` — BD-07 (partly settled): Partly settled: 5-freeness improved to 4-freeness for field centers; 3-free splitting and non-field center remain open. Reproduction: `bash run_checks.sh`.
- `bd08-nilpotent-derivations/` — BD-08 (partly settled): Dense-algebra classification of noncommuting nilpotent-product derivation pairs remains open; general reading refuted, many exact cases (M_5(C), finite fields, rank-one, quadratic, diagonalizable) proved and checked. Reproduction: `bash run_checks.sh`.
- `bd13-group-algebra-zjpd/` — BD-13 (partly settled): Question 3.7 solved affirmatively for all discrete groups and for new non-discrete classes (totally disconnected compact-element groups, products with abelian locally compact groups); general locally compact non-amenable case r... Reproduction: `bash run_checks.sh`.
- `bd14-part4-m3-degree5/` — BD-14 (part 4) (partly settled): Degree-5 multilinear Nullstellensatz on M_3(F): all size-9 supports proved rigid over every field and 2,193,360 size 10-16 supports added as an all-field class; the rest of sizes 10-78 stays open. Reproduction: `bash run_checks.sh`.
- `bd14-part5-nf3/` — BD-14 part 5 (partly settled): N_F(3) <= 8 over every field proved; exact N_F(3) remains open in {5,6,7,8} Reproduction: `bash run_checks.sh`.
- `bd14-part6-m3-degree5/` — BD-14 part 6 (partly settled): degree-5 $M_3(F)$ rigidity over every field for every support of size at least 60 (sizes 60--78; sizes at least 79 were settled in part 3), using the enlarged 46-delta pair graph, exact spectra, external-neighbourhood minima $e_1,\dots,e_9$, vertex connectivity 23, the 15-element forced singleton closure and exhaustive certificates for 71,934,180 two-component supports; supports of sizes 10--16 outside $\mathcal C_{9,16}\cup\mathcal E_{10,16}$ and of sizes 17--59 remain open. Reproduction: `bash run_checks.sh`.
- `bd14-part7-m3-degree5/` — BD-14 part 7 (partly settled): degree-5 $M_3(F)$ rigidity over every field for every support of size at least 56 (sizes 56--59; part 6 gave at least 60), using the sharpened boundary bound $|N(C)|\ge93-c$ ($c\ge11$), exact bridge certificates, three core-wide line bridges for the 120 partner-closed size-59 $c=1$ supports, an exhaustive size-59 $c=2$ census of 780,637,200 supports and the size-58, 57 and 56 cases; supports of sizes 10--16 outside $\mathcal C_{9,16}\cup\mathcal E_{10,16}$ and of sizes 17--55 remain open. Reproduction: `bash run_checks.sh`.
- `bd14-part8-m3-degree5/` — BD-14 part 8 (partly settled): degree-5 $M_3(F)$ rigidity over every field for every support of sizes 45--55, using the sharpened boundary minima $e_{11}=e_{12}=84$ and $e_{13}=87$, a Boolean SAT component bound, 27 common-line and 63 simple-cross bridge records, all 31 edge orbits with exact Dinic connectivity, connected 5- and 6-set low-boundary censuses and an independent $c=3,4$ checker; supports of sizes 10--16 outside $\mathcal C_{9,16}\cup\mathcal E_{10,16}$ and of sizes 17--44 remain open. Reproduction: `bash run_checks.sh`.
- `bd14-part9-m3-degree5/` — BD-14 part 9 (partly settled): degree-5 $M_3(F)$ rigidity over every field for every support of sizes 41--44, using the boundary bound $e_{14}\ge87$, a Boolean SAT component bound, 27 common-line and 4,615 residual simple-cross bridge records, exact Dinic connectivity with six minimum-cut certificates and complete connected censuses for components of sizes 3--7; supports of sizes 10--16 outside $\mathcal C_{9,16}\cup\mathcal E_{10,16}$ and of sizes 17--40 remain open, with size-40 survivors $c=1,\dots,8$ and four $c=2$ residual obstructions. Reproduction: `bash run_checks.sh`.
- `bd14-part10-m3-degree5/` — BD-14 part 10 (partly settled): degree-5 $M_3(F)$ rigidity over every field for every support of sizes 38--40, using the refined boundary certificate $e_{14}\ge88$, a Boolean SAT component bound, 27 common-line bridge records, the one-sided affine/common-line matrix-unit bridge with 102 rechecked templates, all 31 edge orbits with exact Dinic connectivity and 18 minimum-cut certificates, complete low-boundary censuses for components of sizes 3--10 (2,296 orbits, 659,521 pair checks) and exhaustive residual bridging; supports of sizes 10--16 outside $\mathcal C_{9,16}\cup\mathcal E_{10,16}$ and of sizes 17--37 remain open. Reproduction: `bash run_checks.sh`.
- `bd14-part11-m3-degree5/` — BD-14 part 11 (partly settled): degree-5 $M_3(F)$ rigidity over every field for every support of sizes 35--37, and partial classes at sizes 34 and 33, using the sharpened boundary minima $e_{13}=87$, $e_{14}=e_{15}=88$ and $e_{16}\ge88$, the inherited m11 certificates for $c=1,2$ at sizes 35--37 and $c=1$ at size 33, complete low-boundary lists through boundary 87 (21,642 orbits), exact Dinic connectivity and minimum-cut certificates, exact Boolean SAT enumeration of two no-isolated disconnected remainders at size 33 and residual bridge matching; remaining open: some supports of sizes 10--16 outside $\mathcal C_{9,16}\cup\mathcal E_{10,16}$, sizes 17--32, size 33 with $c=2$, and size 34 with $c=1,2$. Reproduction: `bash run_checks.sh`.
- `bd16-three-free-lie/` — BD-16 (partly settled): New 3-free families and exact counterexamples proved; general BD-16 conjecture remains open Reproduction: `bash run_checks.sh`.
- `bd17-local-derivations-l1g/` — BD-17 (partly settled): Unimodular proof and non-unimodular reductions/obstructions recorded; general BD-17 remains open Reproduction: `bash run_checks.sh`.
- `bd18-symmetric-biderivation-lie/` — BD-18 (partly settled): Proved a skew-adjoint derivation criterion, extended zero symmetric biderivations to Hamiltonian simple algebras H_N' and Laurent Witt W_1, and certified 23 finite-field algebras; the general simple-Lie question stays open. Reproduction: `bash run_checks.sh`.
- `bd22-idempotent-generation/` — BD-22 (settled): BD-22 is answered YES: for F=R or C and n≥2, A_n=M_n(R_F)^# is unital, infinite-dimensional, both zpd and zJpd, with only idempotents 0 and 1; this also refutes ZPD-A05 in infinite dimension. Reproduction: `bash run_checks.sh`.
- `bd24-superalgebras-fi/` — BD-24 (partly settled): Proved a center/supercenter reduction, complete two-sided functional-identity classification with boundary counterexamples, exact linear k-supercommuting tables on M_{1,1}, and the prime Clifford-field classification; the full... Reproduction: `bash run_checks.sh`.
- `bd25-two-results-common/` — BD-25 (partly settled): BD-25 (register meta-conjecture 'a common theorem yields both as corollaries'; report status partly settled): scalar pencil and coupled identity formalize the common phenomenon; pencil classification proved on M_2(F) for every... Reproduction: `bash run_checks.sh`.
- `bd26-closure-removed/` — BD-26 (refuted): BD-26 (register question: is the closure unnecessary in Theorem 4.2?; ledger gate REFUTED): explicit separable Banach-zJpd algebra with a commutator outside the algebraic span S(A), so the closure is necessary. Reproduction: `bash run_checks.sh`.
- `bd27-nonsymmetric-bilinear/` — BD-27 (partly settled): BD-27 (non-symmetric bilinear maps vanishing on two-sided zero products; report status partly settled): defect space Def(A)=K/J characterizes 2-zpd; new exact counterexamples (F_3[S_3], minimal dimension 6 over F_3; M_n(F[eps]/... Reproduction: `bash run_checks.sh`.
- `bd28-other-classes-theorem-37/` — BD-28 (partly settled): Theorem 3.7 characterization proved for commutative unital and semiperfect unital algebras; refuted over R/C for all unital algebras and for nonunital finite-dimensional algebras; several classes stay open. Reproduction: `bash run_checks.sh`.
- `bd30-fi-unknown-products/` — BD-30 (partly settled): Full problem stays open; complete classifications of m=2 on prime rings, m=3/m=4 on division rings and several low cases, all-m torus syzygy rank theorem, and exact finite censuses with a matching reproduction script. Reproduction: `bash run_checks.sh`.
- `bd31-skew-symmetry-theorem-86/` — BD-31 (partly settled): Skew-symmetry removed for n=2 (published Ke-Chebotar 2003 plus independent proof and integer certificate); n=3 alternating and symmetric components proved quasi-polynomial; n=3 standard component and n>=4 open. Reproduction: `bash run_checks.sh`.
- `bd32-fi-unseparated-maps/` — BD-32 (partly settled): BD-32 (register row open; report status 'partly settled, with a documented wall'): r<=3 classified in prime rings, r=4 reduced with cycle/path counterexamples, general r>=4 open. Reproduction: `bash run_checks.sh`.
- `bd33-locally-linearly-dependent/` — BD-33 (partly settled): BD-33 (register row open; report status 'documented wall with exact certified cases'): n<=3 complete, reduced minimal n=4 classified modulo block family, n>=5 open. Reproduction: `bash run_checks.sh`.
- `bd34-which-lie-algebras-zpd/` — BD-34 (partly settled): BD-34 (register row open direction): settles dimension 4, low-dimensional nilpotent, semidirect, classical matrix, and Witt/Virasoro classes; general classification open. Reproduction: `bash run_checks.sh`.
- `bd35-infinite-lie-zpd/` — BD-35 (partly settled): Extends zpd Lie algebra theory with new infinite-dimensional classes, a complete positive-characteristic Witt classification, field-dependent examples, and counterexamples; the full classification remains open. Reproduction: `bash run_checks.sh`.
- `bd36-part2-zpd-zjpd-small/` — BD-36 part 2 (partly settled): Exact censuses settle the three part-2 finite zpd/zJpd questions: no unital F_2 separation in dims 4-6, a certified dim-13 example (so 7<=d_min<=13), and complete dim-3 results over F_2, F_3, F_5; dims 7-12 and full nonunital d... Reproduction: `bash run_checks.sh`.
- `bd37-jordan-derivation-l1g/` — BD-37 (partly settled): Proves universal necessary conditions for continuous Jordan derivations L^1(G)->L^1(G)* and exact finite countermodels; no proof or counterexample on any group algebra, so the full locally compact group question remains open. Reproduction: `bash run_checks.sh`.
- `bd38-lipschitz-zpd/` — BD-38 (refuted): Universal claim refuted for 1/2<α<1; sharp threshold α=1/2 on T and [0,1]; positive for all compact metric K when α<1/2; α=1/2 general K remains open. Reproduction: `bash run_checks.sh`.
- `bd39-invertible-range/` — BD-39 (refuted): Unqualified removal of the invertible-range hypothesis is false over every field; explicit 2-to-3-dimensional and matrix counterexamples; exact unital-generated-subalgebra theorem survives; general nonunital B0 classification o... Reproduction: `bash run_checks.sh`.
- `bd40-range-pairs/` — BD-40 (partly settled): Complete classifications for commutative complex Banach algebras, finite-dimensional complex algebras, B(X), and invertible b; located C*-algebra and socle results; counterexamples to natural guesses; general semisimple noncomm... Reproduction: `bash run_checks.sh`.
- `bd41-part4-algebraically-closed/` — BD-41 part 4 (partly settled): BD-41 part 4: exact minima sit in {8,9} unital and {7,8} strictly nonunital; two 7-dimensional nilpotent profiles remain open Reproduction: `bash run_checks.sh`.
- `bd41-part5-bounds/` — BD-41 part 5 (partly settled): BD-41 part 5: N(T_n(F)) <= 4 proved for every field and n; branching-quiver theorem; incidence bound remains open Reproduction: `bash run_checks.sh`.
- `bd42-orthogonally-additive/` — BD-42 (refuted): BD-42 refuted as stated: 2-dimensional commutative zpd algebra gives nonstandard orthogonally additive n-homogeneous polynomials for every n >= 3 Reproduction: `bash run_checks.sh`.
- `bd43-three-homogeneous-extension/` — BD-43 (partly settled): BD-43 (open problem): proves standard form for n=2,3 and several classes, reduces n=4 to a bilinear obstruction R; arbitrary n remains open. Reproduction: `bash run_checks.sh`.
- `bd44-d-condition-general-ring/` — BD-44 (settled): BD-44 (open direction): literal question settled - (a) at d=1 iff unital; unital rings with no d>=2 exist (product M_n(F)); classification at fixed d>=2 remains open. Reproduction: `bash run_checks.sh`.
- `bd45-banning-mathieu/` — BD-45 (partly settled): BD-45 (open question): improved Banning-Mathieu proved for 2-torsion-free direct products of prime rings; char-2 counterexample on M_2(F_2); S4 non-product case open. Reproduction: `bash run_checks.sh`.
- `bd46-fi-unseparated-variables/` — BD-46 (partly settled): BD-46 partly settled: bilinear, central and SCP functional-identity families classified with exact censuses; the general unseparated FI direction remains open. Reproduction: `bash run_checks.sh`.
- `bd47-symmetric-n-linear/` — BD-47 (partly settled): BD-47 partly settled: exact power-relation and polarization criteria, orthosymmetry theorem, sharp counterexamples and finite-field tables; the general property-B condition (9.5) for n>=4 stays open. Reproduction: `bash run_checks.sh`.
- `bd48-cyclic-jordan-derivation/` — BD-48 (refuted): BD-48 refuted: explicit 4-dimensional (and unital 5-dimensional) Banach-algebra counterexample to the continuous cyclic Jordan derivation question. Reproduction: `bash run_checks.sh`.
- `bd49-cyclic-derivation-inner/` — BD-49 (refuted): BD-49 refuted: zero-product algebra Z2 already gives a non-inner cyclic derivation; minimal dimensions and exact tables verified. Reproduction: `bash run_checks.sh`.
- `bd50-span-square-zero-method/` — BD-50 (refuted): BD-50 refuted: separable complex zpd Banach algebra has a commutator in the closed but not algebraic square-zero span; three exact checkers pass. Reproduction: `bash run_checks.sh`.
- `bd51-jordan-maps-t1/` — BD-51 (partly settled): BD-51 partly settled: published weighted-Jordan theorem plus complete classifications for F^n, T_2(F), M_2(F) and exact finite-field tables; general zpd case open. Reproduction: `bash run_checks.sh`.
- `bd52-intermediate-k/` — BD-52 (partly settled): Intermediate cuts of Theorem 9.11 are classified on finite-dimensional split zpd algebras with a universal conditional transfer identity, while the general infinite-dimensional Banach problem stays open. Reproduction: `bash run_checks.sh`.
- `bd53-nonassociative-extension/` — BD-53 (partly settled): Section 9.3 extends to natural zLpd and centroid-valued classes but fails for arbitrary algebras via an exact 8-dimensional Q counterexample; several walls remain. Reproduction: `bash run_checks.sh`.
- `bd54-zpd-local-automorphisms/` — BD-54 (partly settled): Unrestricted zpd implies local automorphism is false (M_n(F) transpose), while zpd gives precise positive theorems (zero-product coherence, 2-locality, commutative idempotent-generated algebras). Reproduction: `bash run_checks.sh`.
- `bd55-lie-derivations-cstar/` — BD-55 (partly settled): BD-55: partial results proved for finite-dimensional C*-algebras and bounded-lift commutative cases; general C*-algebra question remains open. Reproduction: `bash run_checks.sh`.
- `bd56-beidar-fong-polynomials/` — BD-56 (partly settled): BD-56: arbitrary-polynomial Beidar-Fong theorems proved for three map classes with exact finite certificates; literal general methodological direction remains open. Reproduction: `bash run_checks.sh`.
- `bd57-span-cl-kl-ml/` — BD-57 (partly settled): BD-57: complete structural description and comparison of span C_L, span K_L and M_L; residual classification questions stay open. Reproduction: `bash run_checks.sh`.
- `bd59-graded-lie-subalgebra/` — BD-59 (refuted): BD-59 refuted: Z/2 Lie gradings of Lie subalgebras need not come from associative gradings; robust sl_n(F) counterexample for n>=3, char F!=2. Reproduction: `bash run_checks.sh`.
- `bd63-singular-matrix-spaces/` — BD-63 (partly settled): BD-63 partly settled: complete n<=3 classifications, n=4 ten classes and 8+2|F*/F*^2| descent, exact F2 census, and documented n>=5 wall. Reproduction: `bash run_checks.sh`.
- `bd64-anticommutativity-preservers/` — BD-64 (partly settled): BD-64 partly settled: published CKLZ matrix theorem verified and sharpened; complete matrix, triangular, chain-ring, quaternion and exterior-family classifications; unrestricted arbitrary-map problem open. Reproduction: `bash run_checks.sh`.
- `bd65-strong-degree/` — BD-65 (partly settled): Strong degree computed for semilocal/finite-dimensional algebras, subsets and classical classes; primitive-quotient minimax obstruction stays open; reproduction exits 0 and output matches OMM byte-identically. Reproduction: `bash run_checks.sh`.
- `bd66-commuting-theorem-strengthen/` — BD-66 (partly settled): Literal degree-free strengthening of Theorem 4.3 is false for all n>=1 with sharp bound 2(n+1); positive degree-free theorem proved for orthogonal symmetric elements; reproduction exits 0 and output matches OMM byte-identically. Reproduction: `bash run_checks.sh`.
- `bd72-part2-general/` — BD-72 part 2 (partly settled): Degree-3 f-derivations settled for characteristic 2, scalar block-upper algebras and T_n(K) n>=3, plus alternating cubic; 12/13 Python checkers match OMM, Sage minor-ideal step skipped because sage is absent. Reproduction: `bash run_checks.sh`.
- `bd73-vukman-conjecture/` — BD-73 (settled): Vukman's conjecture is true (indeed D = 0 without any trace hypothesis for noncommutative prime rings of characteristic not 2); exact checker passed and matched. Reproduction: `bash run_checks.sh`.
- `bd74-larson-reflexive/` — BD-74 (partly settled): Partial answer: truncated polynomials classified over all fields, F[x,y]/(x^2,y^2) fails over all fields, unital dim <= 3 classified; the general Larson question remains open. Reproduction: `bash run_checks.sh`.
- `bd75-semrl-2-local/` — BD-75 (refuted): Semrl's literal question is refuted over every field by the thin Lie algebra; char-0 classification and Tang corrections proved; general classification remains open. Reproduction: `bash run_checks.sh`.
- `bd76-lee-question/` — BD-76 (partly settled): Lee's one-sided-ideal Conjecture partially settled; new Theorem A (prime subrings of M_2(F), char 2), Theorem B semiprime counterexample, and exact censuses... Reproduction: `bash run_checks.sh`.
- `bd84-part2-lvov-kaplansky/` — BD-84 part 2 (partly settled): complete degree-3 classification for M_3(F_4) and M_4(F_2) with exact certificates and structural proofs; general L'vov-Kaplansky conjecture remains open. Reproduction: `bash run_checks.sh`.
- `bd85-central-polynomial-degree/` — BD-85 (partly settled): proves m_d(F)>=2d for all fields, m_2(F)=4 for all fields, m_3(F)<=8 for all fields, and m_3(F_2)=7 (field dependence); exact m_d for d>=4 remains open. Reproduction: `bash run_checks.sh`.
- `bd86-kissin-shulman/` — BD-86 (partly settled): Full-algebra prime C*-algebra range-inclusion proof conditional on the unread Kissin-Shulman 2002 abstract; subspace version open. Reproduction: `bash run_checks.sh`.
- `bd88-mathieu-norm/` — BD-88 (partly settled): Sharp orthogonal constant 1/4 and exact rational examples; general constant remains in [1/6,1/4]. Reproduction: `bash run_checks.sh`.
- `bd96-part3-height-two/` — BD-96 (partly settled): Arbitrary-field proofs for D9a-D9c and P1-P5 plus exact height-two criterion and F2/F3 censuses; general height-two open. Reproduction: `bash run_checks.sh`.
