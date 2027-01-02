# Special-algebra proof strategy

Owner directive (2026-12-29): when a proof or a disproof of a general item is stuck, start with these algebras and families:

- path algebras $kQ$ and bound quiver algebras $kQ/I$;
- Leavitt path algebras $L_K(E)$;
- matrix algebras $M_n(B)$ and their variants: upper triangular and block upper triangular matrix algebras, generalized matrix algebras, full matrix-unit models;
- incidence algebras $I(P,k)$ and their variants;
- trivial extension algebras $T(A,M)$ and their variants (one-point extensions);
- the other algebras the field works on: triangular algebras, group algebras $L^1(G)$ and Banach algebras, $C^*$-algebras and von Neumann algebras, Weyl and polynomial algebras, free algebras, finite-dimensional algebras, Lie algebras and Jordan algebras.

Where possible, link the argument to representation theory: quiver representations, Auslander--Reiten theory, torsion pairs, simple modules, the radical, projective covers, derived and Morita invariants.

A result proved on one family is a lead until it is verified locally. A counterexample on one member settles the general statement in the negative. Record every test and its outcome in the ledger.

## Order of attack

1. State the item for the family. The general class is the later step.
2. Take the smallest nontrivial members first:
   - matrix algebras: $M_2(F)$, $M_3(F)$, upper triangular $T_2(F)$, $T_3(F)$;
   - path algebras: $kA_2$, $kA_3$, the Kronecker quiver;
   - incidence algebras: posets with 2, 3 and 4 elements, the two 4-element posets with a diamond;
   - trivial extensions: $T(k, k)$ and $T(kQ, kQ)$;
   - Leavitt path algebras: $L_K(E)$ for a graph with one vertex and one loop, and the line graph of two edges.
3. If the item fails on a member, write down the exact counterexample and check it with a finite Lean computation (`#eval`/`decide`) where the data are finite. That settles the general item.
4. If the item holds on a member, record it as a lemma for that family and look for the proof. The proof may transfer to a larger family.
5. Record every test in the ledger: family, member, statement, outcome, exact data, Lean declaration.

## Mapping from the register to the families

The following table names the families to try first for each open item. The IDs are those of `conjectures.md`.

| Item | First families to test |
|---|---|
| BD-01 noncommutative Singer--Wermer | group algebras $L^1(G)$, commutative and radical Banach algebras, $C^*$-algebras |
| BD-02 $\varphi$-derivation quasinilpotent | group algebras, $C^*$-algebras, finite-dimensional Banach algebras |
| BD-03 Jordan derivation on a $C^*$-algebra | $C^*$-algebras, $M_n$, von Neumann algebras |
| BD-04 degree hypothesis in commuting traces | $M_n(F)$, upper triangular $T_n(F)$, path algebras $kQ$ |
| BD-05 $d$-free conditions in prime rings | $M_n(F)$, free algebras, path algebras of connected quivers, Weyl algebra $A_1$ |
| BD-06 strong-degree equality | matrix algebras $M_n(A)$ (this is the question), prime rings |
| BD-07 $5$-freeness improvement | matrix algebras $M_n(F)$, prime rings |
| BD-08 locally linearly dependent derivations | $M_n(F)$ (n = 2, 3, 4 are known), triangular algebras, standard operator algebras |
| BD-09 subring $U$ contains a two-sided ideal | $M_n(F)$, prime rings |
| BD-10 remove the $S_4$ hypothesis | $M_2(F)$ and its subrings; the $S_4$ rings are commutative or subrings of $M_2(F)$ (Brešar 1993, Lemma 1, p. 530) |
| BD-11 Jordan $*$-derivations in the real case | compact operators on a real Hilbert space, $C^*$-algebras |
| BD-12 the $1/6$ constant | prime $C^*$-algebras, $M_n(\mathbb C)$ for $n=2,3$ |
| BD-13 $L^1(G)$ is zJpd | group algebras of finite, abelian and discrete groups, $C^*$-algebras |
| BD-14 the $N(d)$ bound | $M_d(F)$ (the main setting of the paper) |
| BD-15 range-kernel inclusion conjecture | $M_n(F)$, upper triangular and incidence algebras, prime rings with idempotents |
| BD-16 $3$-free Lie algebras | $\mathfrak{sl}_n(F)$, $\mathfrak{gl}_n(F)$, Lie algebras of skew elements, Lie algebras from path and incidence algebras |
| BD-17 local derivations of $L^1(G)$ | $L^1(G)$ for unimodular and non-unimodular groups, commutative Banach algebras |
| BD-18 symmetric biderivations on simple Lie algebras | $\mathfrak{sl}_2$, $\mathfrak{sl}_n$, simple Lie algebras of matrix type |
| BD-24 functional identities in superalgebras | matrix superalgebras $M_{m,n}(F)$, exterior and Grassmann algebras |
| BD-25 one general phenomenon behind two commuting results | $M_n(F)$, upper triangular algebras, path algebras |
| BD-72 Benkovič $f$-derivations | triangular algebras (the setting), incidence algebras, $M_n(F)$ |
| BD-73 Vukman symmetric biderivation | prime rings $M_n(F)$, polynomial algebra |
| BD-74 Larson reflexivity | $M_n(F)$, nest algebras, von Neumann algebras |
| BD-75 Šemrl 2-local question | Witt algebras, $\mathfrak{sl}_n$, finite-dimensional Lie algebras, Lie algebras from quivers |
| BD-76 Lee $n$-commuting maps | $M_n(F)$, triangular and incidence algebras, path algebras |
| BD-77 Dixmier | $A_1(k)$, $A_n(k)$ (the setting) |
| BD-78, BD-79 Zariski--Lipman | polynomial local rings, hypersurfaces, invariant rings |
| BD-80, BD-81, BD-82 | $k[x_1,\dots,x_n]$ for small $n$ |
| BD-84, BD-85 | $M_d(F)$ for $d=2,3,4$ |
| BD-86 Kissin--Shulman | $M_n$, $C^*$-algebras, group algebras |
| BD-88 Mathieu norm question | prime $C^*$-algebras, $M_n(\mathbb C)$ |
| BD-90 Kaplansky--Aupetit | $M_n$, $C^*$-algebras, commutative semisimple Banach algebras |
| BD-91 Benkovič--Eremita conjecture | triangular rings $T_n(R)$, matrix algebras $M_m(R)$, trivial nests |
| BD-92 nonstandard Lie triple derivation under (A)--(D) | $T_2(F)$, $M_2(F)$, exterior algebra, small finite-dimensional algebras with an idempotent |
| BD-93 nonstandard Lie derivation under (i), (ii) | small finite-dimensional algebras with an idempotent |
| BD-94 nonstandard Lie triple derivation of $M_2(A)$ | $M_2(A)$ for the exterior algebra on two generators over $\mathbb F_3$, truncated free algebras, triangular and incidence algebras |
| BD-95 multiplicative Lie-type derivations of finitary incidence algebras | finitary incidence algebras $I(X)$ for finite posets of 2, 3 and 4 elements |
| BD-96 strong commutativity preservers of incidence algebras | incidence algebras $I(X,K)$ for finite connected posets of 2, 3 and 4 elements |

## Existing Lean machinery in the repository

These layers exist in the shared layer `lean/Research/` (paths relative to the repository root):

- `lean/Research/PathAlgebra/Basic.lean`, `Convolution.lean` -- path algebras and convolution.
- `lean/Research/Incidence/` -- 10 files, including `Basic.lean`, `JordanDerivation.lean`, `JordanProduct.lean`, `Graph.lean`, `Subalgebra.lean`.
- `lean/Research/TrivialExt/` -- 8 files, including `Basic.lean`, `DiagLift.lean`, `Primitive.lean`, `StarInvolution.lean`.
- `lean/Research/Derivations/` -- 4 files: `DerInnder.lean`, `DerivableAtZero.lean`, `LieDerivations.lean`, `TrivialExtDerivation.lean`.
- `lean/Research/Zpd/` -- the zero-product-determined layer, including matrix and nonunital matrix files.
- `lean/Research/JordanLieSymmetrized/Triangular.lean` -- triangular algebras.
- `lean/Research/TwistedMatrix/` -- twisted matrix algebras.

No Leavitt path algebra layer was found under `lean/Research/` on 2026-12-29 (a text search for "leavitt" returned no file). Matrix algebras use Mathlib `Matrix`. A first test on one of the families above records the family, the member and the exact data.

## The first candidate and its test outcome

**BD-10 ($S_4$ hypothesis).** Brešar leaves the $S_4$ case of the Lie derivation form open (Brešar 1993, p. 528). By his Lemma 1 (p. 530) a prime $S_4$-ring is commutative or a subring of $M_2(F)$. The test family is therefore $M_2(F)$ and its subrings.

The test was run with exact finite arithmetic; the checkers and data are in `checks/bd04-bd08-bd10-finite-checks/`. Over $M_2(\mathbb F_3)$, $M_2(\mathbb F_5)$, $M_2(\mathbb F_7)$ and every subring of $M_2(\mathbb F_3)$ and $M_2(\mathbb F_5)$, the space of Lie derivations is the sum of the derivations and the additive central maps that vanish on commutators. The full $M_2(\mathbb F_2)$ fails in characteristic $2$: the map with $D(E_{21})=E_{12}$ and $D(E_{11})=D(E_{12})=D(E_{22})=0$ is a Lie derivation and not a derivation. So the $S_4$ test gives supporting evidence in characteristic not $2$ and no counterexample within the hypothesis; a general proof stays open.

The same finite run tested **BD-04** and **BD-08**. For BD-04, every commuting trace on the tested $M_2(\mathbb F_p)$ and $M_3(\mathbb F_p)$ decomposes as in Theorem 4.2(ii) when $\operatorname{char}>n$; the literal formula fails when $\operatorname{char}\le n$. For BD-08, every solution in the tested full matrix algebras is of base type, and $T_2(F)$ gives a new non-base example with $A=E_{11}$ and $B=E_{11}+E_{12}$.

The previous candidate was **BD-94** (Benkovič 2015, p. 164): a nonstandard Lie triple derivation of $M_2(A)$ for a $2$-torsion free noncommutative algebra $A$ that is not generated by idempotents and commutators. It is settled in the affirmative: with $B=\Lambda(x,y)=\mathbb F_3\langle x,y\rangle/(x^2,y^2,xy+yx)$ (dimension 4, idempotents $0,1$, center $\operatorname{span}\{1,xy\}$, commutator subspace $\operatorname{span}\{xy\}$) and $A=M_2(B)$ (dimension 16), the Lie triple derivations have dimension 25 and the standard forms $d+\gamma$ dimension 24 over $\mathbb F_3$ (and over $\mathbb F_5$, $\mathbb F_7$). The exact witness, dimensions and checkers are in `checks/r26-m2-lie-triple-derivations/`.

The next candidate was **BD-92/BD-93** (Benkovič 2015, p. 164): the two sibling existence questions on the sharpness of assumptions (A)--(D) of Theorem 5.1 and (i), (ii) of Theorem 5.3. Both are now settled in the affirmative by the 10-dimensional algebra $A_{10}$ over $\mathbb F_3$ (a generalized matrix algebra with Peirce dimensions $(3,3,1,3)$); over $R=\mathbb F_3[x,y]/(x,y)^2$ it satisfies all four (A)--(D). The exact certificate is in `checks/bd92-bd93-nonstandard-lie-derivations/`.

BD-91 and BD-95 were settled by the literature search: Wang--Wang 2013, Corollary 2 (full matrix algebra $M_m(R)$, $m\ge3$, full text read) and Ashraf et al. 2023 (standard operator algebras, abstract) settle BD-91; Yang--Wei 2021 (arXiv:2105.10685, Theorem 4.3, full text read) answers BD-95 with a necessary and sufficient condition.

The next candidate is **BD-96** (Fornaroli--Khrypchenko--Santulo 2022, p. 19): a bijective strong commutativity preserver of a finite connected incidence algebra $I(X,K)$ becomes diagonal-preserving after composing with a shift-type strong commutativity preserver $S_\alpha$ and an inner automorphism. The test families are incidence algebras of finite connected posets of 2, 3 and 4 points over $\mathbb F_2$ and $\mathbb F_3$, using the finite-algebra machinery of `checks/bd92-bd93-nonstandard-lie-derivations/`.

BD-96 is partly settled by two chats: the conjecture holds for every finite connected height-one poset, every finite chain, and the two height-two four-point posets $T4a$ and $T4b$, over every field. A height-two normalization criterion is proved under (H1) no bad non-bridge cover projection and (H2) $t_{xv}(E)\ne0$ for every non-cover pair. All connected four-point posets are settled over $\mathbb F_2$ and $\mathbb F_3$ by exact censuses; for $D9a$--$D9c$ over $\mathbb F_3$ the 243 spectrum candidates equal the 243 inner conjugates of $D$. The general height-two case is open: (H1) and (H2) are unproved over arbitrary fields, and the $T4$ rank-stratum argument does not extend to $D9a$--$D9c$ (the diagonal rank-$\le2$ locus has only two rank-two lines and no diagonal rank-one point). The exact checkers and finite data are in `checks/bd96-incidence-strong-commutativity/`.

The test on **BD-71** (Herstein's Problem 3) used the same finite-matrix machinery: on the simple ring $M_2(\mathbb F_2)$ the map $D(E_{21})=E_{12}$ is a Lie derivation, the Lie derivations have dimension $7$, and the derivations plus central maps have dimension $4$; hence BD-71 is refuted in characteristic $2$ (checkers in `checks/bd04-bd08-bd10-finite-checks/`). The characteristic not $2$ case is the literature result of Beidar--Brešar--Chebotar--Martindale I--III.

The next candidate was **BD-72** (Benkovič 2014, Problem 1.2): an $f$-derivation of a triangular algebra with coefficient sum $\alpha=0$, and the conditions on $A$ and $f$ under which $d=\delta+\gamma$ with $\delta$ a derivation and $\gamma:A\to Z(A)$ linear with $\gamma(f(A,\dots,A))=0$. The test families were the triangular algebras $T_2(K)$, $T_3(K)$, the block upper triangular algebras and the incidence algebras of small connected posets, over $\mathbb F_2$ and $\mathbb F_3$, for multilinear polynomials of degree $2$ and $3$ with $\alpha=0$.

BD-72 is partly settled. Universal standard form fails on $T_2(R)$ over every nonzero commutative unital ring $R$ for the degree-3 polynomial $f=x_3[x_1,x_2]$, with the explicit $f$-derivation $D(E_{11})=-E_{11}-2E_{22}$, $D(E_{12})=0$, $D(E_{22})=E_{22}$ outside $\operatorname{Der}+\operatorname{Hom}(A,Z(A))$. The exact criterion for $\delta+\gamma$ is proved, and a nonzero multilinear $f$ with $\alpha=0$ that vanishes identically on a triangular algebra with $eAf\ne0$ makes every linear map an $f$-derivation while $\mathrm{id}$ is not standard (the degree-4 polynomial $[x_1,x_2][x_3,x_4]$ collapses on $T_2(K)$, block-upper algebras and the 4-point star). Exact projective degree-3 scans cover $T_2(\mathbb F_p)$ for $p=2,3,5,7$ and nine small triangular algebras over $\mathbb F_2,\mathbb F_3$. The general case is open: degree 3 on arbitrary triangular algebras, degree $\ge4$ without collapse, and characteristic 2. The exact checkers are in `checks/bd72-f-derivations-triangular/`.

The candidate **BD-41** (Brešar 2021, p. 160) asked whether, for a given associative algebra $A$, there is a positive integer $N$ such that every commutator in $A$ is a sum of at most $N$ square-zero elements. It is partly settled. The test families were the small matrix and triangular algebras, the incidence algebras of the 3- and 4-point posets, the path algebras of the small acyclic quivers and the trivial extension algebras over $\mathbb F_2$ and $\mathbb F_3$. All 64 algebras have $[A,A]=\operatorname{span}S(A)$ and exact $N\in\{0,1,2,3,4\}$; $M_3(\mathbb F_3)$ has $N=4$ with witness $I_3$. A counterexample outside the special list is the 10-dimensional monomial algebra $F\langle x,y\rangle/I$ with basis $[1,x,y,xx,xy,yx,yy,xyx,yxy,xyxy]$: $[x,y]=xy-yx\notin\operatorname{span}S(A)$ over every field, so $N(A)=\infty$. The rank-bit decomposition proves $N(I(P,F))\le\lceil\log_2 h(P)\rceil$ and $N(FQ)\le\lceil\log_2 h(Q)\rceil$; in particular $N=2$ for height $3,4$ posets and longest-path $3,4$-vertex quivers. Exact FWT/DFT scans cover $T_n$ through $T_8(\mathbb F_2)$ and $T_6(\mathbb F_3)$, and the poset scans cover all 5- and 6-point posets over $\mathbb F_2,\mathbb F_3$ and all 207 seven-point 5-chain posets over $\mathbb F_2$. The parabolic algebra $P(3,1)(\mathbb F_3)$ has $N=4$. Open walls: a constant bound (2 or 4) for all $T_n(F)$; the bound $N(I(P,F))\le2$ for all finite posets. The exact checkers are in `checks/bd41-square-zero-sums/`.

The next candidate was **BD-41 part 2**: the smallest dimension of a finite-dimensional algebra with a commutator outside the linear span of the square-zero elements over $\mathbb F_2$, $\mathbb F_3$ and arbitrary fields. It is partly settled. The exact minimum is 6 over $\mathbb F_2$ and $\mathbb F_3$, for unital algebras and for all associative algebras, attained by the skew-polynomial algebra $K[t;\sigma]/(t^3)$ with $K=\mathbb F_4,\mathbb F_9$; the lower bound comes from a Peirce and local case analysis and a filtered split-local CNF check for the dimension-6 character lemma. Over a field with a 4-dimensional noncommutative division algebra the minimum is 4. Strictly nonunital algebras satisfy $6\le\dim\le7$ over $\mathbb F_2$ (7 attained) and $6\le\dim\le9$ over $\mathbb F_3$ (9 attained). The exact monomial scan through dimension 9 finds no counterexample over $\mathbb F_2,\mathbb F_3$, so the minimal unital monomial dimension is 10. The exact value over algebraically closed fields stays open. The checkers are in `checks/bd41-part2-minimal-dimension/`.

The candidate **BD-41 part 3** was the strictly nonunital minimum over $\mathbb F_2$ and $\mathbb F_3$ (dimension 6 over $\mathbb F_2$; dimensions 6 to 8 over $\mathbb F_3$), equivalently the dimension-7 (respectively 7 to 9) unital algebra with a character. It is settled: the exact strictly nonunital minimum is 7 over both $\mathbb F_2$ and $\mathbb F_3$, attained by $D\times Z$ with $D=K[t;\sigma]/(t^3)$, $K=\mathbb F_4,\mathbb F_9$, and $Z$ a one-dimensional zero-multiplication algebra (dimension 8 over $\mathbb F_3$ by $D\times Z^2$). The dimension-7 character lemma over $\mathbb F_2,\mathbb F_3$ says a unital dimension-7 algebra with a character $\chi$ has $N=\infty$ iff $\ker\chi$ has a two-sided identity and $N(\ker\chi)=\infty$ (equivalently $A\cong F\times\ker\chi$); the strict-kernel statement fails from unital dimension 8. The lower bound 6 is excluded by the two-generation reduction, the four filtered split-local CNF profiles over both fields and the 20 positive Peirce quadruples over $\mathbb F_2$ and 18 over $\mathbb F_3$ plus the structural exclusion of the opposite pair $(4,1,1,1)/(1,4,1,1)$. Over $\mathbb R$ and $\mathbb Q$ the strict minimum is 5 via $\mathbb H\times Z$. The algebraically closed field minimum stays open (unital in $[6,10]$, strictly nonunital in $[6,9]$). The test families were the filtered split-local and Peirce algebras of the stated dimensions, with exact CNF search and a structural argument. The checkers are in `checks/bd41-part3-strict-nonunital/`.

The candidate **BD-14** (Bajuk--Brešar--Fagundes--Ioppolo 2024, p. 618) asked for the maximal $N(d)$ such that for multilinear polynomials $f,g$ of degree $m$ on $M_d(F)$, if every zero of $f$ in $M_d(F)^m$ is a zero of $g$ and $m<N(d)$, then $g$ is a linear combination of $f$ and a polynomial identity. It is partly settled. Over every field $F$, $N_F(2)=4$ (degrees 1--3 force $g=\lambda f$; in degree 4, $f_4=[x_1,x_2][x_3,x_4]$ and $g_4=[x_3,x_4][x_1,x_2]$ have equal zero sets and $\mathrm{PI}_{2,4}=Fs_4$). The $M_2$ block embedding gives $N_F(d)\ge4$ for every $d\ge2$. On $M_3$, $N_F(3)\ge5$ over every field by degree-3 and degree-4 proofs using 17 exact integer pair templates and the complete $S_4$ support-graph census; an explicit degree-8 central polynomial built from a 360-term 3-weak identity and the Razmyslov transform gives $5\le N_F(3)\le9$ for every $\lvert F\rvert>3$. In degree 5 on $M_3$, 38 strong pair templates and an exhaustive census of all 280,840 size-3 and 8,214,570 size-4 supports prove the statement for supports of size at most 4; 241,800 five-element supports remain uncovered, the first being $\{01234,01243,01324,03412,10234\}$. The full degree-5 statement, the exact $N_F(3)$ in $[5,9]$, and the general $N(d)$ stay open. The test families were $M_2(F)$ and $M_3(F)$ with exact linear algebra on the coefficient space of multilinear polynomials. The checkers are in `checks/bd14-multilinear-nullstellensatz/`.

The candidate **BD-14 part 2** was the full degree-5 statement on $M_3(F)$ for all supports, especially the 241,800 uncovered five-element supports. It is partly settled: the component-wise contraction lemma proves $g=\lambda f$ over every field whenever each connected component of the 42-delta pair graph on the support has a singleton deletion fibre in one contraction $D_j$; the exhaustive C++ census covers all 190,578,024 five-supports, writes 241,800 certificates, and leaves zero. Hence degree-5 $M_3(F)$ holds for every support of size at most 5 over every field. The first former wall support $\{01234,01243,01324,03412,10234\}$ is covered by $D_0$. The test families were the support graphs on $S_5$, the 38 strong pair templates, the contractions $D_j$ and the exact five-support census. The checkers are in `checks/bd14-part2-m3-degree5/`.

The candidate **BD-14 part 3** is partly settled. Every support of size at most 8 is rigid over every field. Every support of size at least 79 is also rigid, and a disconnected support of size 78 makes the threshold sharp. The minimum-kernel/bridge class contributes 2,785,950 rigid supports of sizes 9--16. The exact contraction matrix has rank 76, so $\dim_{\mathbb Q}K=44$. The 6,240 residual size-6 supports were regenerated from all 3,652,745,460 size-6 supports and certified in 28 orbits. The next finite target is the residue of size-9 supports after all general criteria, especially those with disconnected pair and contraction graphs. The checkers are in `checks/bd14-part3-m3-degree5/`.

The candidate **BD-14 part 6** is partly settled. Every support of size at least 60 is rigid over every field (sizes 60--78; sizes at least 79 were proved in part 3). The proof uses the enlarged 46-delta pair graph, exact spectra with spectral norm below $\sqrt{405}$, exact external-neighbourhood minima $e_1,\dots,e_9=(46,56,63,64,71,74,78,80,82)$, vertex connectivity $\kappa(Q)=23$, a 15-element forced singleton closure with core 58, and exhaustive singleton-link certificates for all 71,934,180 two-component supports of sizes 60--64 with zero failures. The exact wall begins at size 59: the $c=1$ branch leaves 120 partner-closed supports and the size-59 $c=2$ branch was not enumerated; sizes 17--58 lie outside the tail bound. The checkers are in `checks/bd14-part6-m3-degree5/`.

The candidate **BD-14 part 7** is partly settled. Every support of size at least 56 is rigid over every field (sizes 56--59; part 6 gave sizes at least 60). The proof uses the sharpened boundary bound $|N(C)|\ge93-c$ for $c\ge11$, the matrix-unit bridge lemma, the three core-wide line bridges for the 120 partner-closed size-59 $c=1$ supports, an exhaustive size-59 $c=2$ census of 780,637,200 supports with zero failures, and the size-58, 57 and 56 component cases. The exact wall is disconnected supports of sizes 10--16 outside $\mathcal C_{9,16}\cup\mathcal E_{10,16}$ and of sizes 17--55. The checkers are in `checks/bd14-part7-m3-degree5/`.

The candidate **BD-14 part 8** is partly settled. Every support of sizes 45--55 is rigid over every field. The proof uses the sharpened boundary minima $e_{11}=e_{12}=84$ and $e_{13}=87$, the exact Boolean SAT component bound, 27 common-line and 63 simple-cross bridge records, all 31 edge orbits with exact Dinic connectivity, connected 5-set and 6-set low-boundary censuses, and an independent $c=3,4$ checker. The exact wall is disconnected supports of sizes 10--16 outside $\mathcal C_{9,16}\cup\mathcal E_{10,16}$ and of sizes 17--44; at size 44 the survivors are $c=1,\dots,6$. The checkers are in `checks/bd14-part8-m3-degree5/`.

The candidate **BD-14 part 10** is partly settled. Every support of sizes 38--40 is rigid over every field. The proof uses the refined boundary certificate $e_{14}\ge88$ (giving $\lvert N(C)\rvert\ge102-c$ for $c\ge14$), the exact Boolean SAT component bound, 27 common-line bridge records, the one-sided affine/common-line matrix-unit bridge with 102 rechecked templates, all 31 edge orbits with exact Dinic connectivity and 18 minimum-cut certificates, complete low-boundary censuses for components of sizes 3--10 through boundary 82 (2,296 orbits, 659,521 pair checks), and exhaustive residual bridging with zero failures. The exact wall is disconnected supports of sizes 10--16 outside $\mathcal C_{9,16}\cup\mathcal E_{10,16}$ and of sizes 17--37; at size 37 the survivors are $c=1,\dots,10$. The checkers are in `checks/bd14-part10-m3-degree5/`.

The candidate **BD-29** is refuted on $M_2(\mathbb F_4)$. The reversed commutator-product pair has equal zero sets, 252 independent zero pure tensors prove the $f$-zpd property, and a matrix-unit witness rules out $g=\lambda f+h$. The published source assumes $f(1,\dots,1)\ne0$; the earlier extraction lost the inequality glyph. The checker is in `checks/bd29-prop-41/`.

The candidate **BD-36** is partly settled by a literature result and tests on special algebras. Finite-dimensional unital zpd and zJpd agree in characteristic not 2. The nonunital $A_2,B_4$ give both separations. In characteristic 2, $\mathbb F_4$ and $M_2(R_5)$ give both separations among finite-dimensional unital algebras. Exact censuses cover labeled dimension-2 structures and unital dimension-3 structures over $\mathbb F_2,\mathbb F_3$, plus matrix, path, incidence and trivial-extension families. The general infinite-dimensional unital relation remains open. The checkers are in `checks/bd36-zpd-zjpd/`.

The candidate **BD-84** is partly settled. Degree 2 is classified over every field. The degree-3 trace criterion and elementary full-image case hold over every field. Exact scans confirm the literal finite-field analogue for the listed cases through $M_2(\mathbb F_2)$ degree 4 and $M_3(\mathbb F_3)$ degree 3. The next active chat tests $M_3(\mathbb F_4)$ and $M_4(\mathbb F_2)$ in degree 3. The general infinite-field conjecture remains open. The checkers are in `checks/bd84-lvov-kaplansky/`.

## The 2027-01-02 batch

The batch of 2027-01-02 tested the remaining open directions on the special algebras. The tests settled four questions and refuted ten.

- **Settled.** BD-04: the degree restriction in the commuting-trace conjecture is unnecessary for every prime ring, proved through Posner's theorem and the central closure; the checks cover the finite prime fields (`checks/bd04-commuting-trace/`). BD-22: the unitization of $M_n(R_F)$ over $\mathbb R$ and $\mathbb C$ is unital, zpd and zJpd with only the idempotents $0$ and $1$ (`checks/bd22-idempotent-generation/`). BD-44: condition $(a)$ at $d=1$ holds iff the ring is unital; the unital semiprime ring $\prod M_n(F)$ has no $d\ge2$ (`checks/bd44-d-condition-general-ring/`). BD-73: every symmetric biderivation of a noncommutative prime ring of characteristic not $2$ is zero, a consequence of the Brešar--Martindale--Miers classification (`checks/bd73-vukman-conjecture/`).
- **Refuted.** BD-05 at $d=2$ on a prime domain; BD-26 on $c_0(\mathbb N)\oplus c_0(\mathbb N)\oplus\mathcal K(\ell^2)$; BD-38 for $1/2<\alpha<1$ on $\mathbb T$ and $[0,1]$; BD-39 over every field; BD-42 on a two-dimensional commutative zpd algebra; BD-48 by a four-dimensional Banach algebra; BD-49 by the zero-product algebra $Z_2$; BD-50 by a separable complex Banach-zJpd algebra; BD-59 by a one-dimensional Lie algebra; BD-75 by the thin Lie algebra. Each has its checker under `checks/<slug>/`.
- **Special-algebra advances.** BD-41 parts 4--5: the algebraically closed minimum sits in $\{8,9\}$ (unital) and $\{7,8\}$ (strictly nonunital), with an explicit dimension-9 unital example over every field; the constant bound $N(T_n(F))\le4$ is proved for every field and every $n$. BD-14 parts 4--10: every size-9 support is rigid over every field, $N_F(3)\le8$ over every field, and every support of size at least 38 is rigid over every field (part 10 gives sizes 38--40; part 9 gives sizes 41--44; part 8 gives sizes 45--55; parts 6--7 give sizes at least 56). BD-96 part 3: $D9a$--$D9c$ and the $P1$--$P5$ families are proved over every field. BD-72 part 2: degree 3 is settled in characteristic 2, on scalar block-upper algebras and on $T_n(K)$ for $n\ge3$. BD-36 part 2: no unital $\mathbb F_2$ separation in dimensions 4--6; exact small censuses. BD-84 part 2: $M_3(\mathbb F_4)$ and $M_4(\mathbb F_2)$ are completely classified in degree 3. BD-53: the nonassociative results extend to natural zLpd and centroid-valued classes. BD-57: the spaces $\operatorname{span}C_L$, $\operatorname{span}K_L$ and $M_L$ are described and compared. BD-34 and BD-35: new infinite-dimensional zpd Lie classes and the exact dimension-4 classification. BD-85: the central-polynomial degree lower bounds $m_d(F)\ge2d$ and exact small cases.

## Claude sessions

- 2026-12-29 `bb946285-2882-4e1e-8b60-860a82316234` (resume: `claude --resume bb946285-2882-4e1e-8b60-860a82316234`)
- 2026-12-30 `d6bc2c2d-b01d-4dbd-ae33-93b2a4182a53` (resume: `claude --resume d6bc2c2d-b01d-4dbd-ae33-93b2a4182a53`)
- 2026-12-30 `a212bb02-21a4-4b45-90f9-a41478066e74` (resume: `claude --resume a212bb02-21a4-4b45-90f9-a41478066e74`)
- 2026-12-30 `e1a735f3-3ec0-40b6-94cf-b16bde1a1d6d` (resume: `claude --resume e1a735f3-3ec0-40b6-94cf-b16bde1a1d6d`)
