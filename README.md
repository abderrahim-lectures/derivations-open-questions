# Open Questions and Conjectures on Derivations

Author: Abderrahim Adrabi.
Year: 2026.

Website: <https://abderrahim-lectures.github.io/derivations-open-questions/>

Site development: see [DEVELOPMENT.md](DEVELOPMENT.md) for the generator modules, build commands, and tests.

Supported by the Open Math Model (OMM) platform, team 1337_M4th.

The program uses the Open Math OS project `derivations-open-questions` and a question register built from the literature on derivations.

## Problem and notation

This program searches and registers the open questions and conjectures on derivations and related topics from the research literature: derivations of rings and algebras, Lie and Jordan derivations, local and 2-local derivations, biderivations, higher and generalized derivations, functional identities, $d$-free sets, commuting maps and zero product determined algebras. Everything rests on located sources: every item carries a source, its state and what is needed to close it.

The deepest live question of the register is the noncommutative Singer--Wermer conjecture (BD-01): every (possibly discontinuous) derivation of a Banach algebra leaves every primitive ideal invariant.

### The objects

- **Derivation.** A linear map $D\colon A\to A$ on an associative algebra with $D(xy)=D(x)y+xD(y)$. The product rule is Leibniz's rule (Leibniz 1684, p. 467). The definition on an abstract algebra appears in Jacobson 1937, p. 206. In the handbook: Chapter 1, Section 1.1.
- **Jordan derivation.** An additive map $d$ with $d(x\circ y)=d(x)\circ y+x\circ d(y)$, where $x\circ y=xy+yx$ (Herstein 1957, p. 1104). Every derivation is a Jordan derivation (same page).
- **Lie derivation.** A map $d$ with $d([x,y])=[d(x),y]+[x,d(y)]$ (Martindale 1964, p. 183).
- **Local derivation.** A linear map $D$ with the property that for each $x$ there is a derivation $D_x$ with $D(x)=D_x(x)$ (Kadison 1990, p. 494; the term is also in Brešar--Šemrl 1993, p. 483).
- **2-local derivation.** A map $D$ (not assumed linear) such that for each pair $x,y$ there is a derivation $D_{x,y}$ with $D(x)=D_{x,y}(x)$ and $D(y)=D_{x,y}(y)$. The notion is Šemrl's (quoted in Ayupov--Kudaybergenov 2012, p. 15).
- **Biderivation.** A biadditive map $B$ that is a derivation in each argument when the other is fixed. In the Lie setting: $B([x,y],z)=[B(x,z),y]+[x,B(y,z)]$. Vukman 1989 starts the ring-theoretic theory (p. 245).
- **Generalized derivation.** A map of the form $F(x)=d(x)+T(x)$ with $d$ a derivation and $T$ a multiplier, in one of several inequivalent conventions. Brešar 1995, *On generalized biderivations and related maps*.
- **Higher derivation.** A sequence $d_0,d_1,\dots$ with $d_n(xy)=\sum_{i+j=n}d_i(x)d_j(y)$ (Hasse--Schmidt; handbook Chapter 7).
- **Functional identity (FI).** An identity on a ring of the form $\sum_i E_i(x_1,\dots,\hat x_i,\dots,x_m)x_i+\sum_j x_jF_j(\dots)=0$, or the same with the sum in the center, where the $E_i,F_j$ are unknown functions. The theory is set out in Brešar--Chebotar--Martindale 2007, p. 9.
- **$d$-free set.** A subset $S$ of a ring such that the two families of FIs of degree at most $d$ have only the standard solutions. Introduced by Beidar and Chebotar (Beidar--Chebotar 2000, I and II). Brešar 2003, Definition 2.1 (p. 2290) gives the ring version.
- **Commuting map.** A map $f$ with $[f(x),x]=0$ for all $x$. Brešar's survey (2004) covers the theory.
- **Zero product determined (zpd) algebra.** Every bilinear functional that vanishes on pairs with $xy=0$ has the form $\varphi(x,y)=\tau(xy)$. The term starts in Brešar--Grašič--Sánchez Ortega 2009 (p. 1486). The Lie and Jordan variants are zLpd and zJpd. Brešar's book *Zero Product Determined Algebras* (2021) is the monograph.

### Main known results

- **Posner's theorem.** Let $R$ be a prime ring of characteristic not $2$. If $d_1d_2$ is a derivation, then $d_1=0$ or $d_2=0$ (Posner 1957). Brešar 1991 extends the result to $C^*$-algebras and to distances from inner derivations.
- **Jordan derivations.** Herstein 1957 proves that every Jordan derivation of a prime ring of characteristic not $2$ is a derivation (p. 1104). Brešar 1988 extends this to semiprime rings (p. 1003). Brešar 2005 studies Jordan derivations into a module and leaves the $C^*$-algebra case open (Section 5, p. 421).
- **Lie derivations and Herstein's conjectures.** Martindale 1964 classifies Lie derivations of primitive rings with a nontrivial idempotent (p. 183). Brešar 1993 extends this to prime rings of characteristic not $2$ that do not satisfy $S_4$ (p. 529). The full series *On Herstein's Lie map conjectures* I--III (Beidar--Brešar--Chebotar--Martindale 2001, 2001, 2002) solves the Lie map conjectures of Herstein. The 2023 survey reports that all of them are settled (p. 1). In characteristic $2$ the decomposition fails: on the simple ring $M_2(\mathbb F_2)$ the map $D(E_{21})=E_{12}$ is a Lie derivation that is not a derivation plus a central map (BD-71, refuted).
- **Functional identities.** The general theory is in Brešar--Chebotar--Martindale 2007. The survey *Functional identities and their applications* (2023) covers the theory of $d$-free sets (Section 3) and its applications (Section 4). The fundamental theorem says that a prime ring $R$ with $\deg(R)\ge d$ is a $d$-free subset of its maximal left ring of quotients (Brešar 2016, Abstract).
- **Singer--Wermer.** Singer and Wermer (1955) prove that a continuous derivation on a commutative Banach algebra maps into the radical, and conjecture that continuity is not needed. Thomas (1988) proves the conjecture for all commutative Banach algebras. Sinclair (1969) shows that a continuous derivation of any Banach algebra leaves primitive ideals invariant. The noncommutative form without continuity is the noncommutative Singer--Wermer conjecture (Brešar--Villena 2002, p. 710).
- **2-local derivations.** Ayupov and Kudaybergenov 2012: every 2-local derivation of $B(H)$ is a derivation (Theorem 2.3, p. 16). Ayupov and Arzikulov 2014 extend this to semi-finite von Neumann algebras. Ayupov and Kudaybergenov 2015 cover all von Neumann algebras. Ayupov and Yusupov 2020 show that the Witt algebra and the positive Witt algebra satisfy the property, but a thin Lie algebra does not (Theorems 4.1, 4.4, 4.8).
- **Range-inclusive maps.** Brešar 2009 proves that in a prime ring with a nontrivial idempotent every range-inclusive additive map into itself is commuting (Corollary, p. 154). Wang 2009 removes the unitality condition.
- **Zero product determined algebras.** Brešar 2016: a finite-dimensional unital algebra is zpd if and only if it is generated by idempotents (p. 130). Jia--Xiao 2026, Theorem 1.2, gives the zJpd analogue in characteristic not 2, so finite-dimensional unital zpd and zJpd agree there. Outside that class the two classes are incomparable (BD-36). Brešar--Grašič--Sánchez Ortega 2009: matrix algebras $M_n(B)$ are zpd for $n\ge 2$; the case $n=2$ over a field is left open there (p. 1492). The Lie analog holds for $M_n(B)$ for every $n\ge 2$ (Theorem 4.1 of the same paper).
- **Commutator-simple algebras.** Alaminos--Brešar--Extremera--Godoy--Villena 2023 define commutator-simple algebras and prove that every continuous local derivation of $L^1(G)$ is a derivation for a unimodular locally compact group $G$ (Theorem 3.3).

## Timeline of discoveries

- **1684.** Leibniz: the product rule. The product rule for differentiation appears in Leibniz 1684, p. 467.
- **1937.** Jacobson: derivations on an abstract algebra. The definition of a derivation on an abstract algebra appears in Jacobson 1937, p. 206.
- **1957.** Herstein: Jordan derivations of prime rings. Herstein 1957 proves that every Jordan derivation of a prime ring of characteristic not 2 is a derivation (p. 1104).
- **1964.** Martindale: Lie derivations of primitive rings. Martindale 1964 classifies the Lie derivations of primitive rings with a nontrivial idempotent (p. 183).
- **1988.** Brešar: Jordan derivations on semiprime rings. Brešar 1988 extends Herstein's theorem to semiprime rings (p. 1003).
- **1990.** Kadison: local derivations. Kadison 1990 introduces local derivations (p. 494); Brešar and Šemrl 1993 study local automorphisms and local derivations (p. 483).
- **1991.** Brešar: the distance of a product of two derivations. Brešar 1991 extends Posner's theorem to $C^*$-algebras and proves the $1/6$ bound for the composition of two derivations (p. 92).
- **1993.** Brešar: commuting traces and the $S_4$ hypothesis. Brešar 1993 classifies commuting traces of biadditive mappings and extends the Lie derivation classification to prime rings that do not satisfy $S_4$ (p. 528).
- **2001–2002.** Herstein's Lie map conjectures solved. Beidar, Brešar, Chebotar and Martindale solve Herstein's Lie map conjectures in three papers (2001, 2001, 2002).
- **2002.** Brešar and Villena: the noncommutative Singer–Wermer conjecture. Brešar and Villena 2002 state the noncommutative form of the Singer–Wermer conjecture without a continuity assumption (p. 710) and prove it equivalent to a statement about invertible values (Theorem 5.2, pp. 719–720).
- **2007.** Functional Identities (book). Brešar, Chebotar and Martindale, Functional Identities, Birkhäuser, 2007.
- **2009.** Zero product determined algebras. Brešar, Grašič and Sánchez Ortega define zero product determined algebras and prove the matrix algebra results (p. 1486, p. 1492).
- **2016.** Finite-dimensional zpd algebras are generated by idempotents. Brešar 2016 proves that a finite-dimensional unital algebra is zero product determined if and only if it is generated by idempotents (p. 130).
- **2021.** Zero Product Determined Algebras (monograph). Brešar's monograph Zero Product Determined Algebras, Birkhäuser/Springer, 2021.
- **2023.** Functional identities and their applications (survey). Brešar's survey, Bulletin of Mathematical Sciences 13 (2023), 2330002.
- **2024.** f-zpd algebras and a multilinear Nullstellensatz. Bajuk, Brešar, Fagundes and Ioppolo introduce $f$-zpd algebras and prove a multilinear Nullstellensatz (p. 618).
- **2025–2026.** Recent answers to questions of the register. Bajo et al. 2025 answer the symmetric biderivation question for finite-dimensional perfect Lie algebras; Nam 2026 removes the surjectivity hypothesis of Brešar and Zelmanov; Jia and Xiao 2026 prove the finite-dimensional zJpd converse; Gogić et al. 2026 and Aznay et al. 2026 give partial answers to Kaplansky's question.
- **2026-12-28.** The program starts. The question register is built from Brešar's papers and the books: 25 questions and 22 hub items, with SD-01 to SD-12 settled.
- **2026-12-29.** Hub, strategy and author graph. The related-author hub, the special-algebra strategy and the full author graph (1,100 authors and 1,308 edges) are added. The Open Math OS project opens with three Ultramath chats.

## Results in simple terms

The program is a search program: its current result is the question register. No new theorem is proved yet. The boards below list every register item by its state; the SD list holds the questions that later work settles, with the paper that settles each one.

| Board | Items |
|---|---|
| Settled in the literature | 25 |
| Refuted | 2 |
| Partly settled | 17 |
| Still open | 66 |

### Settled in the literature

- **SD-01. Range-inclusive maps.** Question: do range-inclusive additive maps into a prime ring with a nontrivial idempotent coincide with commuting maps? (Brešar 2004, p. 375). Answer: yes. Brešar 2009, Corollary, p. 154 (read in full); Wang 2009 removes unitality (read in full).
- **SD-02. Herstein's Lie map conjectures.** Answer: Beidar--Brešar--Chebotar--Martindale, *On Herstein's Lie map conjectures* I (2001), II (2001), III (2002). Part III states that it removes the high-dimension restriction and solves the problems in full generality under char $\ne 2$ (read in full, p. 59). The handbook still records the char 2 and $S_4$ cases as open (BD-71).
- **SD-03. The $n$-commuting problem.** Question (Lee 1997, p. 334; Beidar 1998). Answer: Liu 2019 for semiprime rings (abstract), Liu--Pu 2021 for Lie ideals of prime rings (abstract). The one-sided-ideal form stays open (BD-76).
- **SD-04. The zJpd converse.** Question: is every finite-dimensional zJpd algebra generated by idempotents? Answer: yes, Jia--Xiao 2026 (abstract). The paper also states related open problems at the end.
- **SD-05. Brešar--Zhao symmetric biderivations.** Question BD-18. Answer for finite-dimensional perfect Lie algebras: no nonzero symmetric biderivations (Bajo et al. 2025, abstract). The infinite-dimensional case is open.
- **SD-06. Brešar--Zelmanov surjectivity.** Question BD-19. Answer: Nam 2026 (abstract; arXiv).
- **SD-07. The $n=2$ case of the zJpd matrix theorem.** Question BD-20. Answer: An--Li--He 2015 (abstract), for $n\ge 2$ over a field of characteristic not $2$.
- **SD-08. Infinite-dimensional zpd algebra.** Question BD-21. Answer: the zpd program's paper `zpd-infinite-unital` (2026-12-24) over $\mathbb R$ and $\mathbb C$.
- **SD-09. Kaplansky's invertibility-preserving question.** Question BD-23. Partial answers: Gogić et al. 2026 (the $C^*$-algebra case) and Aznay et al. 2026 (spectrum-preserving form), both abstracts.
- **SD-10. Local derivations on $L^1(G)$ for unimodular $G$.** Question BD-17. Answer: Alaminos--Brešar--Extremera--Godoy--Villena 2023, Theorem 3.3 (read in full).
- **SD-11. Local Jordan automorphisms of finite-dimensional simple algebras.** Answer: Brešar 2022, Theorem 3.11 (read in full): every local Jordan automorphism of a finite-dimensional simple algebra over a field with char $\ne 2,3$ is a Jordan automorphism.
- **SD-12. Functional identities for symmetric rings of quotients.** Question in Brešar 2016 (Algebr. Represent. Theory): does the fundamental theorem hold for symmetric rings of quotients? Answer: yes for $Q_{ms}(R)$, no for $Q_s(R)$; the paper proves it (read in full, Abstract).
- **SD-13. Jordan derivations from a $C^*$-algebra into a Banach bimodule.** Question BD-03. Answer: yes. Peralta--Russo 2014, *Automatic continuity of derivations on $C^*$-algebras and $JB^*$-triples*, J. Algebra, prove that every Jordan derivation from a $C^*$-algebra into a Banach bimodule is a derivation (abstract); the continuous case is Johnson (Theorem 6.3).
- **SD-14. Jordan $*$-derivations of standard operator algebras.** Question BD-11. Answer: Šemrl 1994, Proc. Amer. Math. Soc. 120 (2), 515--518, proves that every additive Jordan $*$-derivation of a standard operator algebra on a real or complex Hilbert space is $J(A)=AT-TA^*$ (abstract); the compact operators on a real Hilbert space are a standard operator algebra.

- **BD-03** (settled (abstract)). Is every Jordan derivation from a $C^*$-algebra $A$ into a Banach $A$-bimodule a derivation? Equivalently, is it continuous? Source: Brešar 2005, Section 5, p. 421--422; Alaminos--Brešar--Villena 2004, p. 442. Needed: Peralta--Russo 2014 prove that every Jordan derivation from a $C^*$-algebra into a Banach bimodule is a derivation (abstract). The continuous case is Johnson (Theorem 6.3).
- **BD-11** (settled (abstract)). Does Corollary 2.4 of the 1992 paper (every Jordan $*$-derivation of the compact operators on a complex Hilbert space is $x\mapsto ax^*-xa$) hold for a real Hilbert space? Source: Brešar--Zalar 1992, p. 166. Needed: Šemrl 1994, Proc. Amer. Math. Soc. 120, proves that every additive Jordan $*$-derivation of a standard operator algebra on a real or complex Hilbert space is $J(A)=AT-TA^*$ (abstract); the compact operators are a standard operator algebra.
- **BD-15** (settled (see SD-01)). In a prime ring with sufficiently many nontrivial idempotents, the range-inclusion condition (i) and the commuting condition (iii) of Theorem 5.1 are equivalent. Source: Brešar 2005 (Quart. J. Math.), p. 39. Needed: Solved by Brešar 2009, Corollary, p. 154 (SD-01); Wang 2009 removes unitality.
- **BD-19** (settled (abstract)). Is the assumption that $\varphi$ is surjective necessary in Theorem 2.10 of Brešar--Zelmanov? Source: Brešar--Zelmanov 2025, Section 2, p. 9. Needed: Nam 2026 removes the surjectivity hypothesis. Full text not read.
- **BD-21** (settled). Does an infinite-dimensional unital zero product determined algebra exist that is not generated by idempotents? Source: Brešar 2016, p. 131. Needed: The zpd program proves a positive answer over $\mathbb R$ and $\mathbb C$ (paper `zpd-infinite-unital`, 2026-12-24).
- **BD-87** (settled (abstract)). Beidar's 1998 problem: describe additive maps of a prime ring satisfying a functional identity of degree $m$. Source: Beidar 1998, abstract and introduction. Needed: Liu--Pu 2021 answer the Lie-ideal form; Liu 2019 answers the semiprime ring form.
- **BD-91** (settled). Benkovič--Eremita conjecture: Corollary 6.3 of the 2012 paper holds also in the case $B_m^k(R)=M_m(R)$, and Corollary 6.4 holds also when $N$ is a trivial nest. Source: Benkovič--Eremita 2012, p. 4236. Needed: Yes for both parts. (a) Wang--Wang 2013, Corollary 2 (full text read), prove standard form for $M_m(R)$ with $m\ge3$ and $R$ $(n-1)$-torsion free; the authors state this solves the conjecture. (b) Ashraf et al. 2023 (abstract) prove standard form for nonlinear Lie $n$-derivations of a standard operator algebra on a complex Banach space of dimension $>1$, which covers $T(\{0,H\})=B(H)$.
- **BD-92** (settled). Does there exist a unital 2-torsion free algebra $A$ with a nontrivial idempotent $e$ satisfying (2), which satisfies assumptions (A)--(D) of Theorem 5.1 and has a Lie triple derivation of the nonstandard form from Theorem 5.1? Source: Benkovič 2015, p. 164. Needed: Yes. The 10-dimensional algebra $A_{10}$ over $\mathbb F_3$ satisfies (2), (D) and (i), (ii), fails all of (1)--(4), and has a Lie triple derivation outside $\operatorname{Der}+\operatorname{SingJordanDer}+\Gamma_2$ (dimensions 25 against 24). As an algebra over $R=\mathbb F_3[x,y]/(x,y)^2$ it satisfies all four (A)--(D). Exact checkers: `checks/bd92-bd93-nonstandard-lie-derivations/`.
- **BD-93** (settled). Does there exist a unital 2-torsion free algebra $A$ satisfying assumptions (i), (ii) of Theorem 5.3 that admits a Lie derivation of nonstandard form? Source: Benkovič 2015, p. 164. Needed: Yes. The same $A_{10}$ over $\mathbb F_3$ satisfies (2) and (i), (ii), and the same map $\delta$ is a Lie derivation outside $\operatorname{Der}+\Gamma_1$ (dimensions 24 against 23). Exact checkers: `checks/bd92-bd93-nonstandard-lie-derivations/`.
- **BD-94** (settled). Does there exist a unital 2-torsion free algebra $A$ with a nonstandard-form Lie triple derivation of $M_2(A)$? Source: Benkovič 2015, p. 164. Needed: Yes. For $B=\Lambda(x,y)=\mathbb F_3\langle x,y\rangle/(x^2,y^2,xy+yx)$ (the exterior algebra on two generators, dimension 4) and $A=M_2(B)$, there is a Lie triple derivation not of the form $d+\gamma$: $\dim L=25$ against $\dim S=24$ over $\mathbb F_3$ (also over $\mathbb F_5,\mathbb F_7$). The witness and exact checkers are in `checks/r26-m2-lie-triple-derivations/`. Formalized in Lean: `lean-omm/lean/BresarDerivations/PaperBD94.lean` (`lem_centre`, `prop_b_properties`, `thm_ltd`, `thm_nonstandard`, `cor_answer`; no sorry, clean `#print axioms`).
- **BD-95** (settled). Khrypchenko--Wei Problem 2.15: does Theorem 2.13 (standard form of Lie-type derivations of finitary incidence algebras) hold without the additivity assumption, for multiplicative Lie-type derivations? Source: Khrypchenko--Wei 2020, p. 173--174. Needed: Not in general, and exactly when: Yang--Wei 2021 (arXiv:2105.10685, Theorem 4.3, full text read) prove every nonlinear (multiplicative) Lie $n$-derivation of $FI(X,R)$ is proper if and only if each connected component contains at most one equivalence class of edges. They also assume $R$ is 2-torsion free.

### Refuted

- **BD-29** (refuted). Can the assumption $f(1,\dots,1)\ne0$ in Proposition 4.1 be removed? Source: Bajuk--Brešar--Fagundes--Ioppolo 2024, p. 609. Needed: No. On $M_2(\mathbb F_4)$, the degree-4 polynomials $f=[x_1,x_2][x_3,x_4]$ and $g=[x_3,x_4][x_1,x_2]$ have the same zero set, and $M_2(\mathbb F_4)$ is $f$-zpd. A certificate gives 252 independent zero pure tensors, equal to $\dim\ker F_f$. At $w=(E_{11},E_{12},E_{22},E_{21})$, $f(w)=E_{11}$ and $g(w)=E_{22}$, so $g=\lambda f+h$ is impossible for every polynomial identity $h$. The published text assumes $f(1,\dots,1)\ne0$; the earlier extracted text had lost the inequality glyph. Exact checker: `checks/bd29-prop-41/`.
- **BD-71** (refuted). Herstein's Problem 3: is every Lie derivation of a simple ring a derivation plus an additive map into the center? Source: Herstein 1961, Problem 3, p. 529; handbook `prob:open:herstein`. Needed: Refuted in characteristic $2$: the simple ring $M_2(\mathbb F_2)$ has the Lie derivation $D(E_{21})=E_{12}$ with $D(E_{11})=D(E_{12})=D(E_{22})=0$, which is not a derivation plus an additive map into the center (the Lie derivations have dimension $7$, the derivations plus central maps dimension $4$). The characteristic $\ne2$ case is settled by Beidar--Brešar--Chebotar--Martindale I--III. Exact checkers: `checks/bd04-bd08-bd10-finite-checks/`.

### Partly settled

- **BD-09** (partly settled (abstract)). Does the subring $U$ generated by all $[D(x),x]$ ($x\in R$) contain a nonzero two-sided ideal? Source: Brešar--Vukman 1993, p. 133 (definition of $U$), p. 141 (question). Needed: Chebotar 1998 (Comm. Algebra) proves a related statement: under conditions on the characteristic and on $D$, the subring contains a nonzero ideal (abstract); the general form stays open.
- **BD-10** (partly settled). Can the assumption that the rings do not satisfy $S_4$ be removed from Theorem 3 and from other results of the 1993 paper? Source: Brešar 1993 (TAMS), p. 528. Needed: The $S_4$ assumption in Theorem 5.1 was removed by Blau and a shorter proof was given later (Brešar 2004, p. 381); some other results of the 1993 paper may remain open.
- **BD-14** (partly settled). The bound $2d-3$ in the multilinear Nullstellensatz may not be optimal. Find the maximal $N(d)$ such that $m<N(d)$ forces $g$ to be a linear combination of $f$ and a polynomial identity. Source: Bajuk--Brešar--Fagundes--Ioppolo 2024, p. 618. Needed: Remaining: the exact value of $N(d)$, especially $N_F(3)$ in $[5,9]$ for $\lvert F\rvert>3$, the residue of degree-5 supports after all general criteria, and the general endpoint. Over every field, $N_F(2)=4$, $N_F(d)\ge4$ for $d\ge2$, $N_F(3)\ge5$, and $5\le N_F(3)\le9$ for $\lvert F\rvert>3$. Degree-5 rigidity on $M_3(F)$ holds for every support of size at most 8 and every support of size at least 79. It also holds for the 2,785,950 supports in the minimum-kernel/bridge class of sizes 9--16. The threshold 79 is sharp. The exact contraction kernel has dimension 44 over $\mathbb Q$. Proposition 4.1 (p. 609) assumes $f(1,\dots,1)\ne0$, with $g=\lambda f+h$; the printed sentence on p. 618 reverses the roles of $f$ and $g$. Checkers: `checks/bd14-multilinear-nullstellensatz/`, `checks/bd14-part2-m3-degree5/`, and `checks/bd14-part3-m3-degree5/`.
- **BD-17** (partly settled). Is every continuous local derivation of $L^1(G)$ a derivation for every locally compact group $G$? Source: Alaminos--Brešar--Extremera--Godoy--Villena 2023, Section 1, p. 1. Needed: The unimodular case is Theorem 3.3. The general case is open.
- **BD-18** (partly settled). Does there exist a simple Lie algebra $L$ over a field of characteristic not $2$ with a nonzero symmetric biderivation $L\times L\to L$? Source: Brešar--Zhao 2018, p. 895. Needed: Bajo et al. 2025 answer no for finite-dimensional perfect Lie algebras. The infinite-dimensional case is open.
- **BD-20** (partly settled (abstract)). Does Theorem 3.1 of the 2009 paper (if $B$ is a unital algebra containing $1/2$, i.e. $2$ is invertible, then $M_n(B)$ is zero Jordan product determined for $n\ge 3$) hold also for $n=2$? Source: Brešar--Grašič--Sánchez Ortega 2009, p. 1492. Needed: An--Li--He 2015 prove $M_n(B)$ is zJpd for $n\ge 2$ when $B$ is unital over a field of characteristic not $2$; the 2009 paper works over a commutative unital ring $C$.
- **BD-22** (partly settled). Does a unital algebra that is zJpd or zpd exist without being generated by idempotents? (The 2021 paper records that no such example is known.) Source: Alaminos--Brešar--Extremera--Villena 2021, p. 156. Needed: The zpd example over $\mathbb R$ and $\mathbb C$ answers the zpd part. The zJpd part is open.
- **BD-23** (partly settled). Kaplansky's question: must a unital surjective linear invertibility preserving map between semisimple Banach algebras be a Jordan homomorphism? Source: Brešar--Šemrl 1998, p. 483. Needed: Gogić et al. 2026 and Aznay et al. 2026 settle the $C^*$-algebra case and the spectrum-preserving form (abstracts). The general semisimple case is open.
- **BD-36** (partly settled). Is there some direct connection between the classes of zpd and zJpd algebras? Source: Brešar 2021, p. 55. Needed: For finite-dimensional unital algebras over a field of characteristic not 2, zpd $\iff$ generated by idempotents $\iff$ zJpd, by Brešar's Theorem 2.27 and Jia--Xiao's Theorem 1.2. Outside that class the classes are incomparable. The nonunital $A_2$ is zpd and not zJpd in characteristic not 2, and the 4-dimensional $B_4$ is zJpd and not zpd over every field. In characteristic 2, $\mathbb F_4$ over $\mathbb F_2$ is unital zJpd and not zpd, while $M_2(R_5)$ over $\mathbb F_2$ has dimension 220 and is unital zpd and not zJpd. Exact tables cover labeled associative structures of dimension 2 over $\mathbb F_2,\mathbb F_3$, unital structures of dimension 3 over those fields, and special matrix, path, incidence and trivial-extension algebras. The general infinite-dimensional unital relation is open; BD-21 already gives zpd examples without idempotent generation over $\mathbb R,\mathbb C$. Checkers: `checks/bd36-zpd-zjpd/`.
- **BD-41** (partly settled). Does there exist a positive integer $N$ such that every commutator in $A$ is a sum of at most $N$ square-zero elements? Source: Brešar 2021, p. 160. Needed: No in general: the 10-dimensional monomial algebra $A=F\langle x,y\rangle/I$ with basis $[1,x,y,xx,xy,yx,yy,xyx,yxy,xyxy]$ has $S(A)=\operatorname{span}\{xx,yx,yy,xyx,yxy,xyxy\}$ over every field and $[x,y]=xy-yx\notin\operatorname{span}S(A)$, so $N(A)=\infty$; $A$ is not zpd. Exact values on 64 special algebras over $\mathbb F_2,\mathbb F_3$ ($M_2,M_3,T_2,T_3$, all 3- and 4-point incidence algebras, $kA_2,kA_3$, Kronecker, trivial extensions): $N\in\{0,1,2,3,4\}$; $[A,A]=\operatorname{span}S(A)$ in each and every commutator is a single commutator. Rank-bit bound: $N(I(P,F))\le\lceil\log_2 h(P)\rceil$ and $N(FQ)\le\lceil\log_2 h(Q)\rceil$ for the height $h$ (longest path in vertices), so $N=2$ exactly for height $3,4$ posets and longest-path $3,4$-vertex quivers; trivial extension $N(A)\le N(A[\varepsilon])\le N(A)+1$. Remaining: constant bound (2 or 4) for all $T_n(F)$ and all finite posets (checked through $T_8(\mathbb F_2)$, $T_6(\mathbb F_3)$, all 5-point posets over $\mathbb F_2,\mathbb F_3$, all 318 six-point posets and 207 seven-point 5-chain posets over $\mathbb F_2$); the exact minimum over algebraically closed fields (unital between 6 and 10, strictly nonunital between 6 and 9); the general classification. Minimal dimension (part 2): exactly 6 over $\mathbb F_2$ and $\mathbb F_3$ for unital algebras and for all associative algebras, attained by the skew-polynomial algebra $K[t;\sigma]/(t^3)$ with $K=\mathbb F_4,\mathbb F_9$; the same construction gives dimension 6 over every field with a quadratic Galois extension; over a field with a 4-dimensional noncommutative division algebra the minimum is 4; the strict nonunital minimum is 7 over $\mathbb F_2$ and $\mathbb F_3$, attained by $D\times Z$ with $Z$ a one-dimensional zero-multiplication algebra (and dimension 8 over $\mathbb F_3$ by $D\times Z^2$), and is 5 over a field with a 4-dimensional noncommutative division algebra; the dimension-7 character lemma over $\mathbb F_2,\mathbb F_3$ says a unital dimension-7 algebra with a character $\chi$ has $N=\infty$ iff $\ker\chi$ has a two-sided identity and $N(\ker\chi)=\infty$ (equivalently $A\cong F\times\ker\chi$); the minimal dimension of a unital monomial algebra is 10 over $\mathbb F_2,\mathbb F_3$ (exact scan through dimension 9: 0 counterexamples among 271 two-generator and 2627 three-generator word sets). Checkers: `checks/bd41-square-zero-sums/`, `checks/bd41-part2-minimal-dimension/` and `checks/bd41-part3-strict-nonunital/`.
- **BD-72** (partly settled). Benkovič's Problem 1.2: classify the $f$-derivations of a triangular algebra when the coefficients of $f$ sum to $0$. Source: Benkovič 2014, Problem 1.2; handbook `prob:open:fderiv`. Needed: Universal standard form fails: on $T_2(R)$ over every nonzero commutative unital ring $R$ the degree-3 polynomial $f=x_3[x_1,x_2]$ has the $f$-derivation $D(E_{11})=-E_{11}-2E_{22}$, $D(E_{12})=0$, $D(E_{22})=E_{22}$ outside $\operatorname{Der}+\operatorname{Hom}(A,Z(A))$. For $\delta+\gamma$ the exact condition is $\gamma(f(\mathbf x))=S_\gamma(\mathbf x)$ with $S_\gamma=\sum_i f(\dots,\gamma(x_i),\dots)$. A nonzero multilinear $f$ with $\alpha=0$ that vanishes identically on a triangular algebra with $eAf\ne0$ makes every linear map an $f$-derivation while $\mathrm{id}$ is not standard ($f_4=[x_1,x_2][x_3,x_4]$ on $T_2(K)$, block-upper and the 4-point star). Exact degree-3 scans on $T_2(\mathbb F_p)$, $p=2,3,5,7$, and on nine small triangular algebras over $\mathbb F_2,\mathbb F_3$; Kim--Lee 2016 is a partial degree-3 answer and leaves Case 3 open. Remaining: degree 3 on arbitrary triangular algebras, degree $\ge4$ without collapse, and characteristic $2$. Checkers: `checks/bd72-f-derivations-triangular/`.
- **BD-76** (partly settled). Lee's question: in a semiprime ring, is an additive map with $[f(x),x]_n=0$ of the form $\lambda x+\mu(x)$? Source: Lee 1997, p. 334; handbook `prob:open:commuting`. Needed: Liu 2019 answers the whole-ring form; Liu--Pu 2021 answer the Lie-ideal form. The one-sided-ideal form of Lee's Conjecture (p. 334) stays open.
- **BD-84** (partly settled). L'vov--Kaplansky conjecture: over an infinite field $F$, the image of a multilinear polynomial on $M_d(F)$ is a vector space. Source: Bajuk--Brešar--Fagundes--Ioppolo 2024, p. 591 (statement); partial solutions p. 592. Needed: Degree 2 is classified over every field and every $d\ge2$. For degree 3, the trace criterion and the elementary full-image case hold over every field, and Mesyan's theorem covers trace-vanishing forms when $\lvert F\rvert\ge d$. Exact finite-field scans, which test the literal analogue outside the infinite-field hypothesis, confirm closure for $M_2(\mathbb F_2)$ in degrees 2--4, $M_2(\mathbb F_3)$ in degrees 2--3, $M_2(\mathbb F_4),M_2(\mathbb F_5),M_2(\mathbb F_7)$ in degree 3, and $M_3(\mathbb F_2),M_3(\mathbb F_3)$ in degrees 2--3. The general infinite-field conjecture, other finite fields, $d\ge4$ in degree 3, and degree $\ge4$ remain open. Checkers: `checks/bd84-lvov-kaplansky/`.
- **BD-88** (partly settled). Mathieu's question: what is the norm of the composition of two derivations of a prime $C^*$-algebra? Source: Mathieu 1990; Brešar 1991, p. 92. Needed: Brešar proves the $1/6$ bound and leaves its sharpness open (BD-12).
- **BD-89** (settled for finite-dimensional central simple algebras). Shulman--Shulman's question: does every $T$ of the form $Tx=\sum a_kxb_k$ with $\sum a_kb_k=\sum b_ka_k=0$ lie in the algebra generated by inner derivations? Source: Brešar 2012, p. 7 (Corollary 3.6). Needed: Corollary 3.6 for finite-dimensional central simple $F$-algebras with char $F=0$.
- **BD-90** (partly settled). Kaplansky--Aupetit conjecture: every unital invertibility-preserving linear surjection between semisimple Banach algebras is a Jordan homomorphism. Source: Gogić et al. 2026, abstract; Aznay et al. 2026, abstract. Needed: Settled when either algebra is a $C^*$-algebra (Gogić et al. 2026) and in the spectrum-preserving form (Aznay et al. 2026).
- **BD-96** (partly settled). Fornaroli--Khrypchenko--Santulo conjecture: if $X$ is a finite connected poset and $\varphi:I(X,K)\to I(X,K)$ is a bijective strong commutativity preserver, then there are a bijective strong commutativity preserver of shift type $S_\alpha$ and an inner automorphism $\psi$ such that $\psi\circ S_\alpha\circ\varphi$ preserves $D(X,K)$. Source: Fornaroli--Khrypchenko--Santulo 2022, p. 19. Needed: Proved for every finite connected height-one poset, every finite chain, and the two height-two four-point types $T4a$ and $T4b$, over every field. A height-two normalization criterion holds under (H1) no bad non-bridge cover projection and (H2) $t_{xv}(E)\ne0$ for every non-cover pair. All connected four-point posets are settled over $\mathbb F_2$ and $\mathbb F_3$ (exact censuses; for $D9a$--$D9c$ over $\mathbb F_3$ the 243 spectrum candidates equal the 243 inner conjugates of $D$). General height-two ($J^2\ne0$) remains open: prove (H1) and (H2), or find a counterexample. Exact checkers: `checks/bd96-incidence-strong-commutativity/`.

### Still open

- **BD-01** (open). Every (possibly discontinuous) derivation of a Banach algebra leaves every primitive ideal invariant. Source: Brešar--Villena 2002, p. 710 and Theorem 5.2, pp. 719--720; Brešar 2004, pp. 367--368. Needed: A proof for all Banach algebras, or a counterexample: a radical Banach algebra $R$ and a discontinuous derivation on $R^1$ with $D(a)\notin R$ for some $a\in R$.
- **BD-02** (open). Let $A$ be a unital Banach algebra, $\varphi$ an inner automorphism and $\Delta$ a $\varphi$-derivation. If $a$ is in the radical and $\Delta^2(a)=0$, is $\Delta(a)$ quasinilpotent? Source: Brešar--Villena 2002, Remark 5.3, p. 720. Needed: A proof for $\varphi$-derivations, or a counterexample. The case of derivations is Thomas 1993.
- **BD-04** (open). The exclusion of rings with $\deg(A)\le n$ in Theorem 4.2(ii) of the 2004 survey is not necessary: the coefficients $\lambda_i$ of a commuting trace should be traces of $i$-additive maps with no degree restriction. Source: Brešar 2004, p. 377. Needed: A proof for $n\ge 3$, or a counterexample. The $n=2$ case is the result of Brešar [49] that the theorem generalises.
- **BD-05** (open). The four conditions $(a)$, $(b)$, $(a')$, $(b')$ of $d$-freeness are equivalent in every prime ring, and probably in every semiprime ring. Source: Brešar 2003, p. 2296. Needed: A proof for prime rings, or a counterexample to one implication.
- **BD-06** (open). The inequalities in Lemma 4.4 of the 2002 paper are equalities: $s\text{-}\deg(M_n(A))=s\text{-}\deg([M_n(A),M_n(A)])=n\,s\text{-}\deg(A)$. Source: Beidar--Brešar--Chebotar 2002, Lemma 4.4 p. 950; open question p. 951; repeated in Alaminos--Brešar--Villena 2004, p. 447. Needed: A proof of the equality in general, or a counterexample.
- **BD-07** (open). The $5$-freeness hypothesis in Theorem 6.7 of the 2002 paper can be improved to $3$-freeness. The authors say they used $5$-freeness at one point only. Source: Beidar--Brešar--Chebotar 2002, p. 965. Needed: A proof that $3$-free is enough, or a counterexample.
- **BD-08** (open). On dense algebras of linear operators, is the $2\times2$ example the only possible noncommutative example of two derivations whose product has nilpotent range? Source: Brešar--Šemrl 1999, p. 1274. Needed: A classification for general (or dense) algebras, or a new example.
- **BD-12** (open). Can the constant $1/6$ in the lower bound $\frac16\|d_1\|\,\|d_2\|\le\|d_1d_2\|$ for two derivations of a prime $C^*$-algebra be improved? Source: Brešar 1991, p. 92. Needed: A sharp bound or a counterexample.
- **BD-13** (open). Is the group algebra $L^1(G)$ a zero Jordan product determined Banach algebra for every locally compact group $G$? Source: Alaminos--Brešar--Extremera--Villena 2021, Question 3.7, p. 152. Needed: A proof for all $G$, or a counterexample. The amenable groups and all $C^*$-algebras are known (Theorem 3.6).
- **BD-16** (open (conjectural)). Many other types of Lie algebras are $3$-free subsets of their associative envelopes. Source: Brešar--Guo--Liu--Lü--Zhao 2019, Section 9, p. 22 (arXiv preprint). Needed: New families of $3$-free Lie algebras, or a proof for a class.
- **BD-24** (open (partly developed)). The study of more general functional identities in superalgebras is a problem that now appears. Source: Brešar 2004, p. 374. Needed: A theory of $d$-free sets in superalgebras and its applications; Wang's $d$-superfree subsets of superalgebras are recorded in Brešar 2023, p. 2330002-41.
- **BD-25** (open (meta-conjecture)). The two results $[f(x),d(x)]=0\Rightarrow f=\lambda d+\mu$ and $d([f(x),x])=0\Rightarrow f$ commuting are special cases of one more general phenomenon. Source: Brešar 2004, p. 374. Needed: A common theorem that yields both as corollaries.
- **BD-26** (open (concrete question)). Is the closure unnecessary in Theorem 4.2? The purely algebraic version of zero Jordan product determination is a natural route. Source: Alaminos--Brešar--Extremera--Villena 2021, p. 10. Needed: A proof without the closure assumption, or a counterexample.
- **BD-27** (open (problem)). Without assuming that $f$ is symmetric the problem is much more complicated; solutions are known only in some special cases (bilinear maps $f$ with $f(x,y)=0$ whenever $xy=0$ on a zpd algebra). Source: Brešar 2016, p. 139. Needed: A classification of the non-symmetric bilinear maps $f$ with $f(x,y)=0$ whenever $xy=0$ on a zpd algebra; the symmetric case is Proposition 2.21.
- **BD-28** (open (direction)). Which other classes of algebras satisfy the characterization of Theorem 3.7? Source: Brešar 2016, p. 142. Needed: A proof for another class of algebras.
- **BD-30** (open (direction)). Study functional identities with summands such as $E(x_1,\dots,x_{i-1})x_iF(x_{i+1},\dots,x_m)$, where $E$ and $F$ are unknown functions. Source: Brešar--Chebotar--Martindale 2007, p. 144. Needed: A general theorem for functional identities of this type (see also BD-32).
- **BD-31** (open (concrete question)). Can the skew-symmetry assumption on $f$ in Theorem 8.6 be removed? Source: Brešar--Chebotar--Martindale 2007, p. 233. Needed: A proof without skew-symmetry, or a counterexample.
- **BD-32** (open (direction)). Treat functional identities with summands such as $E(x_1,\dots,x_{i-1})x_iF(x_{i+1},\dots,x_r)$. Source: Brešar 2000, p. 8. Needed: A very general result on functional identities of this type.
- **BD-33** (open (concrete question)). Describe the locally linearly dependent operators for $n>3$. Source: Brešar--Šemrl 1999, p. 1258. Needed: A characterization for larger $n$ (complete for $n=2$ and $n=3$, Theorems 2.3 and 2.4).
- **BD-34** (open (direction)). Determine which Lie algebras are zpd and which are not. Source: Brešar 2021, p. 34. Needed: A method to decide zpd for a Lie algebra; finite-dimensional semisimple complex Lie algebras are zpd.
- **BD-35** (open (direction)). For infinite-dimensional Lie algebras, as well as for other finite-dimensional Lie algebras, the question (which are zpd) is largely open. Source: Brešar--Guo--Liu--Lü--Zhao 2019, p. 2. Needed: A proof for a class of Lie algebras, or a counterexample.
- **BD-37** (open (concrete question)). Is every continuous Jordan derivation from $L^1(G)$ to $L^1(G)^*$ a derivation for any locally compact group $G$ (the general case of Corollary 6.13)? Source: Brešar 2021, p. 104. Needed: A proof for all locally compact groups; Corollary 6.13 assumes amenable $G$.
- **BD-38** (open (concrete question)). Is the algebra of Lipschitz functions $\mathrm{lip}_\alpha(K)$, $0<\alpha<1$, zpd for every $0<\alpha<1$? Source: Brešar 2021, p. 105. Needed: A proof that it is zpd for every $0<\alpha<1$, or a counterexample; it is a commutative symmetrically zpd Banach algebra (Remark 6.21).
- **BD-39** (open (problem)). Can the assumption in Theorem 7.2 that the range of $T$ contains an invertible element be removed? Source: Brešar 2021, p. 116. Needed: A proof without the invertible-range assumption; the book later treats concrete algebras only (Theorem 7.5 and following).
- **BD-40** (open (problem)). Find connections between elements $a,b\in A$ satisfying $r(ax)\le r(bx)$ for all $x\in A$. Source: Brešar 2021, p. 154. Needed: A description of the pairs with $r(ax)\le r(bx)$; the text notes it was studied only when $A$ is a $C^*$-algebra.
- **BD-42** (open (problem)). Does every continuous orthogonally additive $n$-homogeneous polynomial on a zpd Banach algebra have the form $P(x)=T(x^n)$? Source: Brešar 2021, p. 163. Needed: A proof or a counterexample.
- **BD-43** (open (problem)). Can the description of continuous orthogonally additive 3-homogeneous polynomials on a commutative unital zpd Banach algebra be extended to an arbitrary $n$? Source: Brešar 2021, p. 166. Needed: A proof for arbitrary $n$.
- **BD-44** (open (direction)). For a given ring $A$, can one show for an appropriate $d\in\mathbb N$ that condition (a) of the functional identity theory holds? Source: Brešar--Chebotar--Martindale 2007, p. 20. Needed: A proof for a general ring, or an example where no such $d$ exists.
- **BD-45** (open (question)). Can the Banning--Mathieu theorem on semiprime rings, read with the later results, be improved? Source: Brešar 2004, p. 378. Needed: A stronger semiprime version of the commuting-trace theorem; related to BD-04.
- **BD-46** (open (direction)). Treat functional identities in which the maps are not separated by a variable (for instance, expressions such as $f(x)g(y)$ appear in the identity). Source: Brešar 2000, p. 8. Needed: A general result for functional identities of this type.
- **BD-47** (open (question)). Which other conditions on a symmetric $n$-linear functional $\varphi$ imply that the $n$-homogeneous polynomial $P(x)=\varphi(x,\dots,x)$ is of the form (9.2)? Source: Brešar 2021, p. 167. Needed: A characterization; the text studies one such condition (orthosymmetry).
- **BD-48** (open (concrete question)). Is every continuous cyclic Jordan derivation from $A$ to $A^*$ a derivation? Source: Brešar 2021, p. 103. Needed: A proof or a counterexample (Question (1) after Theorem 6.16).
- **BD-49** (open (concrete question)). Is every continuous cyclic derivation from $A$ to $A^*$ inner? Source: Brešar 2021, p. 103. Needed: A proof or a counterexample (Question (2) after Theorem 6.16).
- **BD-50** (open (problem)). Does the connection between commutators and the (non-closed) linear span of square-zero elements follow from another method than the proof of Theorem 9.4? Source: Brešar 2021, p. 160. Needed: A different approach; the proof of Theorem 9.4 gives no information on the linear span.
- **BD-51** (open (direction)). Extend the description of Jordan maps from zero Jordan product preserving maps to the case where $T(1)$ is not $1$. Source: Brešar 2021, p. 121. Needed: A proof without the assumption $T(1)=1$.
- **BD-52** (open (direction)). Compute the intermediate cases $k$ of Theorem 9.11. Source: Brešar 2021, p. 166. Needed: Explicit formulas for the intermediate $k$; the text calls them messy and gives a sample.
- **BD-53** (open (direction)). Extend the nonassociative product results of Section 9.3 to more general algebras. Source: Brešar 2021, p. 174. Needed: An extension of the results of Section 9.3 to more general algebras.
- **BD-54** (open (speculative)). Can the zpd condition be useful in the treatment of local automorphisms? Source: Brešar 2021, p. 150. Needed: A proof of a usable link; the book states this as a speculation, not a conjecture.
- **BD-55** (open (concrete question)). Is every Lie derivation from a $C^*$-algebra into its Banach bimodule standard without the continuity assumption? Source: Brešar--Chebotar--Martindale 2007, p. 188. Needed: A proof or a counterexample; the Jordan companion is BD-03 (settled by Peralta--Russo 2014) and the $W^*$-algebra case is known.
- **BD-56** (open (direction)). Do the Beidar--Fong ideas extend to arbitrary polynomials? Source: Brešar--Chebotar--Martindale 2007, p. 188. Needed: A proof for arbitrary polynomials; the authors give an illustration.
- **BD-57** (open (direction)). Describe and compare the spaces $\operatorname{span} C_L$, $\operatorname{span} K_L$ and $M_L$ for a Lie algebra $L$. Source: Brešar--Guo--Liu--Lü--Zhao 2019, p. 4. Needed: A description and comparison of the three spaces (defined in Remark 2.4).
- **BD-58** (open (direction)). Can the result of [1] (no proper Jordan derivations from a commutative $C^*$-algebra into a Banach bimodule) be generalized to more general algebras? Source: Brešar 2005, p. 422. Needed: A proof for more general algebras; the paper explains that the question needs care.
- **BD-59** (open (concrete question)). Let $L$ be a Lie subalgebra of an associative algebra $A$ and suppose that $L$ is graded (as a Lie algebra) by a group $G$. Is this grading induced from a grading of $A$, i.e. is $A$ graded by $G$ and $L_g=A_g\cap L$? Source: Brešar 2023, p. 2330002-52. Needed: A proof or a counterexample; the text solves some cases (for example $[K,K]$).
- **BD-60** (open (program)). Discover the functional identities hidden behind mathematical problems; the main problem of the FI theory. Source: Brešar 2023, p. 2330002-67. Needed: A method or examples; an open-ended research program.
- **BD-61** (open (informal conjecture)). Conjecture: an algebra should have plenty of zero divisors in order to be zero product determined. Source: Brešar 2016, p. 131. Needed: A precise statement and proof; the heuristic precedes the finite-dimensional theorem and a field is an edge case.
- **BD-62** (open (classification problem)). For which more general algebras $A$ are the conditions (a)--(d) of the 2009 paper equivalent? Source: Brešar--Grašič--Sánchez Ortega 2009, p. 1495. Needed: A characterization of the algebras that admit the equivalence; Example 4.3 shows the natural extension to $M_2(\mathbb C[x,y])$ fails.
- **BD-63** (open (concrete question)). Classify the maximal vector spaces of $n\times n$ matrices with zero determinant. Source: Brešar--Šemrl 1999, p. 1262. Needed: The classification for $n>4$; known only for $n\le 4$ over algebraically closed fields.
- **BD-64** (open (classification problem)). Describe the maps $\alpha$ between algebras (or rings) that preserve anticommutativity, i.e. $x\circ y=0\Rightarrow x^\alpha\circ y^\alpha=0$ (maps that preserve zero Jordan products). Source: Brešar 2023, p. 2330002-65. Needed: A classification; the survey proves only the surjective additive case on $M_n(S)$, $n\ge 4$ (Theorem 4.18).
- **BD-65** (open (direction)). Compute the strong degree of a ring and of some of its subsets. Source: Beidar--Brešar--Chebotar 2002, p. 949. Needed: A computation of the strong degree in general.
- **BD-66** (open (direction)). Can Theorem 4.3 of the commuting survey be strengthened? Source: Brešar 2004, p. 378. Needed: A strengthening; Lee--Lee proved the $n=2$ symmetric or skew-element analog without the degree restriction.
- **BD-67** (open (classification problem)). Describe the Dirac maps (Lie homomorphisms from a commutative Poisson algebra $A$ to the algebra of linear operators on a Hilbert space). Source: Brešar 2023, p. 2330002-53. Needed: A classification; the survey treats a generalized 4-free version (Theorem 4.8).
- **BD-68** (open (problem)). Describe the structure of additive commuting maps in arbitrary rings. Source: Brešar 2004, p. 372. Needed: A description for arbitrary rings; the semiprime case is solved and the general ring case is called unapproachable.
- **BD-69** (open). Handbook `prob:class:phi-quasinilpotent`: same as BD-02. Source: Brešar--Villena 2002, Remark 5.3, p. 720. Needed: See BD-02.
- **BD-70** (open). Handbook `prob:open:jordan-cstar`: same as BD-03. Source: Brešar 2005, Section 5, p. 421. Needed: See BD-03.
- **BD-73** (open for $n\ge 3$). Vukman's conjecture: if a symmetric biderivation of a prime ring has trace $f$ with $[f(x),x]_n$ central for all $x$, is $D=0$? Source: Vukman 1990, pp. 188--189; handbook `prob:open:vukman`. Needed: Vukman proves $n\le 2$ (Theorem 2, p. 184).
- **BD-74** (open in general). Larson's question: for which algebras is the space of bounded derivations reflexive? Source: Hadwin--Li 2004, p. 703; handbook `prob:open:larson`. Needed: Settled for completely distributive commutative subspaces and $J$-subspace lattices (Theorem 2.15).
- **BD-75** (open in general). Šemrl's question: is every 2-local derivation of an infinite-dimensional Lie algebra over a field of characteristic $0$ a derivation? Source: Ayupov--Yusupov 2020, p. 1; handbook `prob:open:twolocal`. Needed: Yes for the Witt and positive Witt algebras; no for a thin Lie algebra (Theorems 4.1, 4.4, 4.8).
- **BD-77** (open). Dixmier's conjecture: is every endomorphism of the $n$-th Weyl algebra an automorphism? Source: Belov-Kanel--Kontsevich 2007, p. 1; Bavula 2017, pp. 1--2; handbook `prob:open:dixmier`. Needed: A proof or a counterexample for some $n\ge1$.
- **BD-78** (open). Zariski--Lipman conjecture: if the module of derivations of a local ring is free, is the variety smooth at the point? Source: Biswas--Gurjar--Kolte 2014, Conjecture 1.1, p. 270; handbook `prob:open:zl`. Needed: Settled for positively graded domains, hypersurfaces, complete intersections, log canonical singularities; open in general.
- **BD-79** (open). Handbook `prob:open:zl-projective`: is the projective surface of Remark 1.3 of Biswas--Gurjar--Kolte smooth? Source: Biswas--Gurjar--Kolte 2014, Remark 1.3, p. 271. Needed: A proof or a counterexample.
- **BD-80** (open in dimension 5). Freudenburg's Homogeneous Dependence Problem: is the rank of a standard homogeneous locally nilpotent derivation with $D^2x_i=0$ always below $n$? Source: Freudenburg 2017, Section 3.9, p. 107; handbook `prob:open:hdp`. Needed: Known in other dimensions (p. 108).
- **BD-81** (open in general). Bass's triangularization problem for unipotent group actions on affine space. Source: Freudenburg 2017, Question 11.4, p. 288; handbook `prob:open:bass`. Needed: A proof or a counterexample.
- **BD-82** (open for every $n\ge2$). Jacobian conjecture. Source: Freudenburg 2017, p. 81; handbook `prob:open:jc`. Needed: A proof or a counterexample.
- **BD-83** (open). Handbook `prob:open:sw`: same as BD-01. Source: Brešar--Villena 2002, p. 710. Needed: See BD-01.
- **BD-85** (open). The minimal degree $m_d$ of a central polynomial of $M_d(F)$ is open; $2d\le m_d\le d^2$. Source: Bajuk--Brešar--Fagundes--Ioppolo 2024, p. 587. Needed: The exact value of $m_d$ for $d\ge 3$.
- **BD-86** (open). Kissin--Shulman Problem 3.10: does the range-inclusion theorem hold for prime $C^*$-algebras? Source: Brešar 2005 (Quart. J. Math.), p. 37. Needed: A proof or a counterexample.

### Conflicts and checks

- The handbook states `prob:open:herstein` as open in characteristic 2 and for $S_4$ rings. Part III of the series assumes char $\ne 2$ throughout. The two statements agree on the characteristic not 2 case. The characteristic 2 case is refuted by the simple ring $M_2(\mathbb F_2)$ (see BD-71).
- The handbook (2024) lists `prob:open:commuting` as open. Liu 2019 and Liu--Pu 2021 answer forms of this problem. The one-sided ideal form is not covered by those papers; check the exact statement before calling the handbook row settled.
- 2026-12-29 `bb946285-2882-4e1e-8b60-860a82316234` (resume: `claude --resume bb946285-2882-4e1e-8b60-860a82316234`)
- 2026-12-30 `d6bc2c2d-b01d-4dbd-ae33-93b2a4182a53` (resume: `claude --resume d6bc2c2d-b01d-4dbd-ae33-93b2a4182a53`)
- 2026-12-30 `a212bb02-21a4-4b45-90f9-a41478066e74` (resume: `claude --resume a212bb02-21a4-4b45-90f9-a41478066e74`)
- 2026-12-30 `e1a735f3-3ec0-40b6-94cf-b16bde1a1d6d` (resume: `claude --resume e1a735f3-3ec0-40b6-94cf-b16bde1a1d6d`)

## Questions and conjectures by author

The questions and conjectures of the authors are kept in one hub. Fifteen come from the open-problem list of the Handbook of Derivations of Rings and Algebras; seven come from the Consensus search of 2026-12-28; six come from the papers of Benkovič and Khrypchenko. The hub groups 28 items of the register (BD-69 to BD-96) by theme and names the author of each one.

### Named hub items

| Author | Question | Hub item | State |
|---|---|---|---|
| Herstein | Lie derivation of a simple ring is a derivation plus a central map | BD-71 | refuted in characteristic 2 by $M_2(\mathbb F_2)$; char not 2 solved (three papers) |
| Benkovič | $f$-derivations of triangular algebras, coefficient sum zero | BD-72 | partly settled: counterexample on $T_2(R)$ for degree 3; exact $\delta+\gamma$ criterion; degree-3 scans; general case open |
| Benkovič, Eremita | multiplicative Lie $n$-derivations of triangular rings: the 2012 conjecture | BD-91 | settled (yes): $M_m(R)$, $m\ge3$ by Wang--Wang 2013, Corollary 2 (full text); trivial nest $B(H)$ by Ashraf et al. 2023 (abstract) |
| Benkovič | Lie triple derivations of unital algebras with idempotents | BD-92, BD-93, BD-94 | all settled (yes); see the rows below |
| Khrypchenko, Wei | Lie-type derivations of finitary incidence algebras | BD-95 | settled: necessary and sufficient condition (Yang--Wei 2021, arXiv:2105.10685) |
| Fornaroli, Khrypchenko, Santulo | strong commutativity preservers of incidence algebras | BD-96 | partly settled: height-one posets, chains and $T4a,T4b$ over every field; four-point posets over $\mathbb F_2,\mathbb F_3$; general height-two open |
| Vukman | symmetric biderivation with commuting power of its trace | BD-73 | open for $n\ge3$; $n\le2$ proved |
| Larson | algebras whose space of bounded derivations is reflexive | BD-74 | open in general |
| Šemrl | 2-local derivation of an infinite-dimensional Lie algebra | BD-75 | open in general |
| Lee | additive map with $[f(x),x]_n=0$ in a semiprime ring | BD-76 | partly settled (Liu 2019; Liu--Pu 2021) |
| Dixmier | every endomorphism of the Weyl algebra is an automorphism | BD-77 | open |
| Zariski, Lipman | free module of derivations forces smoothness | BD-78, BD-79 | open |
| Jacobian | nonvanishing constant Jacobian forces automorphism | BD-82 | open for every $n\ge2$ |
| Bass | triangularization of unipotent actions on affine space | BD-81 | open in general |
| Freudenburg | Homogeneous Dependence Problem | BD-80 | open in dimension 5 |
| L'vov, Kaplansky | the image of a multilinear polynomial on $M_d(F)$ is a vector space | BD-84 | open |
| Kaplansky, Aupetit | invertibility-preserving maps between semisimple Banach algebras | BD-90 | partly settled |
| Shulman, Shulman | algebra generated by inner derivations | BD-89 | settled for finite-dimensional central simple |
| Beidar | functional identity of degree $m$ in a prime ring | BD-87 | settled (abstract) |
| Mathieu | norm of the composition of two derivations | BD-88 | partly settled; sharpness open (BD-12) |
| Kissin, Shulman | range-inclusion theorem on prime $C^*$-algebras | BD-86 | open |

### Group G1. Lie and Jordan derivations on rings

| ID | Author | Question | State |
|---|---|---|---|
| BD-71 | Herstein 1961 | Is every Lie derivation of a simple ring an ordinary derivation plus a map into the center? | refuted in characteristic 2 by $M_2(\mathbb F_2)$; char not 2 solved by Beidar--Brešar--Chebotar--Martindale |
| BD-87 | Beidar 1998 | Describe additive maps of a prime ring that satisfy a functional identity of degree $m$. | settled (abstract) |
| BD-89 | Shulman--Shulman | Does every $T$ of the form $Tx=\sum a_kxb_k$ with $\sum a_kb_k=\sum b_ka_k=0$ lie in the algebra generated by inner derivations? | settled for finite-dimensional central simple algebras |
| BD-91 | Benkovič--Eremita 2012 | Benkovič--Eremita conjecture: Corollary 6.3 holds also in the case $B_m^k(R)=M_m(R)$, and Corollary 6.4 holds also when $N$ is a trivial nest. | settled (yes): $M_m(R)$, $m\ge3$ by Wang--Wang 2013, Corollary 2 (full text); trivial nest $B(H)$ by Ashraf et al. 2023 (abstract) |
| BD-92 | Benkovič 2015 | Does there exist a unital 2-torsion free algebra $A$ with a nontrivial idempotent $e$ satisfying (2), satisfying assumptions (A)--(D) of Theorem 5.1, with a Lie triple derivation of the nonstandard form from Theorem 5.1? | settled (yes): $A_{10}$ over $\mathbb F_3$ (and as an $R$-algebra, $R=\mathbb F_3[x,y]/(x,y)^2$, all of (A)--(D)); see `checks/bd92-bd93-nonstandard-lie-derivations/` |
| BD-93 | Benkovič 2015 | Does there exist such an algebra $A$ satisfying assumptions (i), (ii) of Theorem 5.3 that admits a Lie derivation of nonstandard form? | settled (yes): the same $A_{10}$ over $\mathbb F_3$; see `checks/bd92-bd93-nonstandard-lie-derivations/` |
| BD-94 | Benkovič 2015 | Does there exist a unital 2-torsion free algebra $A$ with a nonstandard-form Lie triple derivation of $M_2(A)$? | settled (yes): $M_2(B)$, $B$ the exterior algebra over $\mathbb F_3$; see `checks/r26-m2-lie-triple-derivations/` |
| BD-95 | Khrypchenko--Wei 2020 | Does Theorem 2.13 hold without the additivity assumption, for multiplicative Lie-type derivations of finitary incidence algebras? | settled (condition): holds iff each connected component contains at most one edge class (Yang--Wei 2021, arXiv:2105.10685, Theorem 4.3) |

### Group G2. Local and 2-local maps

| ID | Author | Question | State |
|---|---|---|---|
| BD-74 | Larson; Hadwin--Li 2004 | For which algebras is the space of bounded derivations reflexive? | open in general |
| BD-75 | Šemrl 1997; Ayupov--Yusupov 2020 | Is every 2-local derivation of an infinite-dimensional Lie algebra a derivation? | open in general |
| BD-86 | Kissin--Shulman; Brešar 2005 | Does the range-inclusion theorem hold for prime $C^*$-algebras? | open |

### Group G3. Functional identities and commuting maps

| ID | Author | Question | State |
|---|---|---|---|
| BD-72 | Benkovič 2014 | Classify the $f$-derivations of a triangular algebra when the coefficients of $f$ sum to $0$. | partly settled: counterexample on $T_2(R)$ for degree 3; exact $\delta+\gamma$ criterion; degree-3 scans; general case open |
| BD-73 | Vukman 1990 | If the trace $f$ of a symmetric biderivation has $[f(x),x]_n$ in the center, is $D=0$? | open for $n\ge3$ |
| BD-76 | Lee 1997 | Does $[f(x),x]_n=0$ force $f(x)=\lambda x+\mu(x)$ in a semiprime ring? | partly settled |

### Group G4. Commutative algebra and differential operators

| ID | Author | Question | State |
|---|---|---|---|
| BD-77 | Dixmier | Is every endomorphism of the $n$-th Weyl algebra an automorphism? | open |
| BD-78 | Zariski--Lipman | If the module of derivations of a local ring is free, is the variety smooth at the point? | open in general |
| BD-79 | Zariski--Lipman projective case | Is the projective surface of Remark 1.3 of Biswas--Gurjar--Kolte smooth? | open |
| BD-80 | Freudenburg 2017 | Is the rank of a standard homogeneous locally nilpotent derivation with $D^2x_i=0$ below $n$? | open in dimension 5 |
| BD-81 | Bass; Freudenburg 2017 | Can a unipotent group action on affine space be triangularized in the rational sense? | open in general |
| BD-82 | Jacobian conjecture | Is a polynomial map with nonzero constant Jacobian an automorphism? | open for every $n\ge2$ |

### Group G5. Polynomial identities, images and preservers

| ID | Author | Question | State |
|---|---|---|---|
| BD-84 | L'vov--Kaplansky | Is the image of a multilinear polynomial on $M_d(F)$ a vector space? | open |
| BD-85 | (classical) | Minimal degree $m_d$ of a central polynomial of $M_d(F)$, $2d\le m_d\le d^2$. | open |
| BD-90 | Kaplansky--Aupetit | Every unital invertibility-preserving linear surjection between semisimple Banach algebras is a Jordan homomorphism. | partly settled |
| BD-96 | Fornaroli--Khrypchenko--Santulo 2022 | Strong commutativity preserver of an incidence algebra: after a shift-type preserver and an inner automorphism it preserves the diagonal. | partly settled: height-one posets, chains and $T4a,T4b$ over every field; four-point posets over $\mathbb F_2,\mathbb F_3$; general height-two open |

### Group G6. Derivations on Banach algebras

| ID | Author | Question | State |
|---|---|---|---|
| BD-69 (= BD-02) | Brešar--Villena 2002 | $\varphi$-derivation with $\Delta^2(a)=0$ on the radical: is $\Delta(a)$ quasinilpotent? | open |
| BD-70 (= BD-03) | Brešar 2005 | Is every Jordan derivation from a $C^*$-algebra into a Banach bimodule a derivation? | open |
| BD-83 (= BD-01) | Brešar--Villena 2002; Mathieu 1994 | Does every (possibly discontinuous) derivation of a Banach algebra leave every primitive ideal invariant? | open |
| BD-88 | Mathieu 1990; Brešar 1991 | What is the norm of the composition of two derivations of a prime $C^*$-algebra? | partly settled; the $1/6$ constant is open |

### The hub in numbers

- 21 named entries (authors or sources) in the table above.
- 28 items (BD-69 to BD-96) in six groups: G1 8, G2 3, G3 3, G4 6, G5 4, G6 4.
- Open: 15. Partly settled: 6 (BD-72, BD-76, BD-88, BD-89, BD-90, BD-96). Settled: 6 (BD-87, BD-91, BD-92, BD-93, BD-94, BD-95). Refuted: 1 (BD-71).
- 2026-12-29 `bb946285-2882-4e1e-8b60-860a82316234` (resume: `claude --resume bb946285-2882-4e1e-8b60-860a82316234`)
- 2026-12-30 `d6bc2c2d-b01d-4dbd-ae33-93b2a4182a53` (resume: `claude --resume d6bc2c2d-b01d-4dbd-ae33-93b2a4182a53`)
- 2026-12-30 `a212bb02-21a4-4b45-90f9-a41478066e74` (resume: `claude --resume a212bb02-21a4-4b45-90f9-a41478066e74`)
- 2026-12-30 `e1a735f3-3ec0-40b6-94cf-b16bde1a1d6d` (resume: `claude --resume e1a735f3-3ec0-40b6-94cf-b16bde1a1d6d`)

## Progress

### Numbers

- **183** papers and **6** books on Brešar's homepage.
- 64 papers matched to local text (similarity at least 0.92) and 30 read for open-problem wording.
- **74** sources in the reference list; 43 mapped library files.
- Papergraph database: 167 Brešar records, 2,761 citing edges from 1,381 works and 1,303 reference edges to 773 references.
- Author graph: **1,100** canonical authors and **1,308** edges (875 cites-bresar, 313 cited-by-bresar, 120 coauthor).
- Citation network: the top 60 citing authors and the top 60 referenced authors. The full data are in `data/citation-network.tsv`, `data/author-graph-nodes.tsv` and `data/author-graph-edges.tsv`.
- Register: 96 BD items and 14 SD items; states: 66 open, 17 partly settled, 11 settled in the register, 2 refuted, plus 14 settled items in the literature.
- Axiom path: 148 nodes; kinds axiom 1, conjecture 87, definition 11, reference 49; status checked 3, cited 60, open 76, proved 7, refuted 2.
- Lean: 3 of 87 results and conjectures naming a Lean check.

### Search log

- Brešar's homepage: 183 papers and 6 books. The list is parsed into `data/bibliography.tsv`.
- Local library and corpus: 9,881 titles in the corpus index; 64 Brešar papers matched; 30 papers with open-problem wording read with their printed page numbers.
- Papergraph database: 167 Brešar records; cached edges read directly (2,761 citing edges from 1,381 works; 1,303 reference edges to 773 references).
- Consensus: 24 queries (2026-12-28). The key is set, and the hybrid search returns up to 300 results per query.
- Fetches: five citing papers have no local copy and stay recorded as leads; the rest of the recent citers are leads in the citation network.

### Special-algebra proof strategy

Owner directive (2026-12-29): when a proof or a disproof of a general item is stuck, start with these algebras and families:

- path algebras $kQ$ and bound quiver algebras $kQ/I$;
- Leavitt path algebras $L_K(E)$;
- matrix algebras $M_n(B)$ and their variants: upper triangular and block upper triangular matrix algebras, generalized matrix algebras, full matrix-unit models;
- incidence algebras $I(P,k)$ and their variants;
- trivial extension algebras $T(A,M)$ and their variants (one-point extensions);
- the other algebras the field works on: triangular algebras, group algebras $L^1(G)$ and Banach algebras, $C^*$-algebras and von Neumann algebras, Weyl and polynomial algebras, free algebras, finite-dimensional algebras, Lie algebras and Jordan algebras.

and its test outcome **BD-10 ($S_4$ hypothesis).** Brešar leaves the $S_4$ case of the Lie derivation form open (Brešar 1993, p. 528). By his Lemma 1 (p. 530) a prime $S_4$-ring is commutative or a subring of $M_2(F)$. The test family is therefore $M_2(F)$ and its subrings. The test was run with exact finite arithmetic; the checkers and data are in `checks/bd04-bd08-bd10-finite-checks/`. Over $M_2(\mathbb F_3)$, $M_2(\mathbb F_5)$, $M_2(\mathbb F_7)$ and every subring of $M_2(\mathbb F_3)$ and $M_2(\mathbb F_5)$, the space of Lie derivations is the sum of the derivations and the additive central maps that vanish on commutators. The full $M_2(\mathbb F_2)$ fails in characteristic $2$: the map with $D(E_{21})=E_{12}$ and $D(E_{11})=D(E_{12})=D(E_{22})=0$ is a Lie derivation and not a derivation. So the $S_4$ test gives supporting evidence in characteristic not $2$ and no counterexample within the hypothesis; a general proof stays open. The same finite run tested **BD-04** and **BD-08**. For BD-04, every commuting trace on the tested $M_2(\mathbb F_p)$ and $M_3(\mathbb F_p)$ decomposes as in Theorem 4.2(ii) when $\operatorname{char}>n$; the literal formula fails when $\operatorname{char}\le n$. For BD-08, every solution in the tested full matrix algebras is of base type, and $T_2(F)$ gives a new non-base example with $A=E_{11}$ and $B=E_{11}+E_{12}$. The previous candidate was **BD-94** (Benkovič 2015, p. 164): a nonstandard Lie triple derivation of $M_2(A)$ for a $2$-torsion free noncommutative algebra $A$ that is not generated by idempotents and commutators. It is settled in the affirmative: with $B=\Lambda(x,y)=\mathbb F_3\langle x,y\rangle/(x^2,y^2,xy+yx)$ (dimension 4, idempotents $0,1$, center $\operatorname{span}\{1,xy\}$, commutator subspace $\operatorname{span}\{xy\}$) and $A=M_2(B)$ (dimension 16), the Lie triple derivations have dimension 25 and the standard forms $d+\gamma$ dimension 24 over $\mathbb F_3$ (and over $\mathbb F_5$, $\mathbb F_7$). The exact witness, dimensions and checkers are in `checks/r26-m2-lie-triple-derivations/`. The next candidate was **BD-92/BD-93** (Benkovič 2015, p. 164): the two sibling existence questions on the sharpness of assumptions (A)--(D) of Theorem 5.1 and (i), (ii) of Theorem 5.3. Both are now settled in the affirmative by the 10-dimensional algebra $A_{10}$ over $\mathbb F_3$ (a generalized matrix algebra with Peirce dimensions $(3,3,1,3)$); over $R=\mathbb F_3[x,y]/(x,y)^2$ it satisfies all four (A)--(D). The exact certificate is in `checks/bd92-bd93-nonstandard-lie-derivations/`. BD-91 and BD-95 were settled by the literature search: Wang--Wang 2013, Corollary 2 (full matrix algebra $M_m(R)$, $m\ge3$, full text read) and Ashraf et al. 2023 (standard operator algebras, abstract) settle BD-91; Yang--Wei 2021 (arXiv:2105.10685, Theorem 4.3, full text read) answers BD-95 with a necessary and sufficient condition. The next candidate is **BD-96** (Fornaroli--Khrypchenko--Santulo 2022, p. 19): a bijective strong commutativity preserver of a finite connected incidence algebra $I(X,K)$ becomes diagonal-preserving after composing with a shift-type strong commutativity preserver $S_\alpha$ and an inner automorphism. The test families are incidence algebras of finite connected posets of 2, 3 and 4 points over $\mathbb F_2$ and $\mathbb F_3$, using the finite-algebra machinery of `checks/bd92-bd93-nonstandard-lie-derivations/`. BD-96 is partly settled by two chats: the conjecture holds for every finite connected height-one poset, every finite chain, and the two height-two four-point posets $T4a$ and $T4b$, over every field. A height-two normalization criterion is proved under (H1) no bad non-bridge cover projection and (H2) $t_{xv}(E)\ne0$ for every non-cover pair. All connected four-point posets are settled over $\mathbb F_2$ and $\mathbb F_3$ by exact censuses; for $D9a$--$D9c$ over $\mathbb F_3$ the 243 spectrum candidates equal the 243 inner conjugates of $D$. The general height-two case is open: (H1) and (H2) are unproved over arbitrary fields, and the $T4$ rank-stratum argument does not extend to $D9a$--$D9c$ (the diagonal rank-$\le2$ locus has only two rank-two lines and no diagonal rank-one point). The exact checkers and finite data are in `checks/bd96-incidence-strong-commutativity/`. The test on **BD-71** (Herstein's Problem 3) used the same finite-matrix machinery: on the simple ring $M_2(\mathbb F_2)$ the map $D(E_{21})=E_{12}$ is a Lie derivation, the Lie derivations have dimension $7$, and the derivations plus central maps have dimension $4$; hence BD-71 is refuted in characteristic $2$ (checkers in `checks/bd04-bd08-bd10-finite-checks/`). The characteristic not $2$ case is the literature result of Beidar--Brešar--Chebotar--Martindale I--III. The next candidate was **BD-72** (Benkovič 2014, Problem 1.2): an $f$-derivation of a triangular algebra with coefficient sum $\alpha=0$, and the conditions on $A$ and $f$ under which $d=\delta+\gamma$ with $\delta$ a derivation and $\gamma:A\to Z(A)$ linear with $\gamma(f(A,\dots,A))=0$. The test families were the triangular algebras $T_2(K)$, $T_3(K)$, the block upper triangular algebras and the incidence algebras of small connected posets, over $\mathbb F_2$ and $\mathbb F_3$, for multilinear polynomials of degree $2$ and $3$ with $\alpha=0$. BD-72 is partly settled. Universal standard form fails on $T_2(R)$ over every nonzero commutative unital ring $R$ for the degree-3 polynomial $f=x_3[x_1,x_2]$, with the explicit $f$-derivation $D(E_{11})=-E_{11}-2E_{22}$, $D(E_{12})=0$, $D(E_{22})=E_{22}$ outside $\operatorname{Der}+\operatorname{Hom}(A,Z(A))$. The exact criterion for $\delta+\gamma$ is proved, and a nonzero multilinear $f$ with $\alpha=0$ that vanishes identically on a triangular algebra with $eAf\ne0$ makes every linear map an $f$-derivation while $\mathrm{id}$ is not standard (the degree-4 polynomial $[x_1,x_2][x_3,x_4]$ collapses on $T_2(K)$, block-upper algebras and the 4-point star). Exact projective degree-3 scans cover $T_2(\mathbb F_p)$ for $p=2,3,5,7$ and nine small triangular algebras over $\mathbb F_2,\mathbb F_3$. The general case is open: degree 3 on arbitrary triangular algebras, degree $\ge4$ without collapse, and characteristic 2. The exact checkers are in `checks/bd72-f-derivations-triangular/`. The candidate **BD-41** (Brešar 2021, p. 160) asked whether, for a given associative algebra $A$, there is a positive integer $N$ such that every commutator in $A$ is a sum of at most $N$ square-zero elements. It is partly settled. The test families were the small matrix and triangular algebras, the incidence algebras of the 3- and 4-point posets, the path algebras of the small acyclic quivers and the trivial extension algebras over $\mathbb F_2$ and $\mathbb F_3$. All 64 algebras have $[A,A]=\operatorname{span}S(A)$ and exact $N\in\{0,1,2,3,4\}$; $M_3(\mathbb F_3)$ has $N=4$ with witness $I_3$. A counterexample outside the special list is the 10-dimensional monomial algebra $F\langle x,y\rangle/I$ with basis $[1,x,y,xx,xy,yx,yy,xyx,yxy,xyxy]$: $[x,y]=xy-yx\notin\operatorname{span}S(A)$ over every field, so $N(A)=\infty$. The rank-bit decomposition proves $N(I(P,F))\le\lceil\log_2 h(P)\rceil$ and $N(FQ)\le\lceil\log_2 h(Q)\rceil$; in particular $N=2$ for height $3,4$ posets and longest-path $3,4$-vertex quivers. Exact FWT/DFT scans cover $T_n$ through $T_8(\mathbb F_2)$ and $T_6(\mathbb F_3)$, and the poset scans cover all 5- and 6-point posets over $\mathbb F_2,\mathbb F_3$ and all 207 seven-point 5-chain posets over $\mathbb F_2$. The parabolic algebra $P(3,1)(\mathbb F_3)$ has $N=4$. Open walls: a constant bound (2 or 4) for all $T_n(F)$; the bound $N(I(P,F))\le2$ for all finite posets. The exact checkers are in `checks/bd41-square-zero-sums/`. The next candidate was **BD-41 part 2**: the smallest dimension of a finite-dimensional algebra with a commutator outside the linear span of the square-zero elements over $\mathbb F_2$, $\mathbb F_3$ and arbitrary fields. It is partly settled. The exact minimum is 6 over $\mathbb F_2$ and $\mathbb F_3$, for unital algebras and for all associative algebras, attained by the skew-polynomial algebra $K[t;\sigma]/(t^3)$ with $K=\mathbb F_4,\mathbb F_9$; the lower bound comes from a Peirce and local case analysis and a filtered split-local CNF check for the dimension-6 character lemma. Over a field with a 4-dimensional noncommutative division algebra the minimum is 4. Strictly nonunital algebras satisfy $6\le\dim\le7$ over $\mathbb F_2$ (7 attained) and $6\le\dim\le9$ over $\mathbb F_3$ (9 attained). The exact monomial scan through dimension 9 finds no counterexample over $\mathbb F_2,\mathbb F_3$, so the minimal unital monomial dimension is 10. The exact value over algebraically closed fields stays open. The checkers are in `checks/bd41-part2-minimal-dimension/`. The candidate **BD-41 part 3** was the strictly nonunital minimum over $\mathbb F_2$ and $\mathbb F_3$ (dimension 6 over $\mathbb F_2$; dimensions 6 to 8 over $\mathbb F_3$), equivalently the dimension-7 (respectively 7 to 9) unital algebra with a character. It is settled: the exact strictly nonunital minimum is 7 over both $\mathbb F_2$ and $\mathbb F_3$, attained by $D\times Z$ with $D=K[t;\sigma]/(t^3)$, $K=\mathbb F_4,\mathbb F_9$, and $Z$ a one-dimensional zero-multiplication algebra (dimension 8 over $\mathbb F_3$ by $D\times Z^2$). The dimension-7 character lemma over $\mathbb F_2,\mathbb F_3$ says a unital dimension-7 algebra with a character $\chi$ has $N=\infty$ iff $\ker\chi$ has a two-sided identity and $N(\ker\chi)=\infty$ (equivalently $A\cong F\times\ker\chi$); the strict-kernel statement fails from unital dimension 8. The lower bound 6 is excluded by the two-generation reduction, the four filtered split-local CNF profiles over both fields and the 20 positive Peirce quadruples over $\mathbb F_2$ and 18 over $\mathbb F_3$ plus the structural exclusion of the opposite pair $(4,1,1,1)/(1,4,1,1)$. Over $\mathbb R$ and $\mathbb Q$ the strict minimum is 5 via $\mathbb H\times Z$. The algebraically closed field minimum stays open (unital in $[6,10]$, strictly nonunital in $[6,9]$). The test families were the filtered split-local and Peirce algebras of the stated dimensions, with exact CNF search and a structural argument. The checkers are in `checks/bd41-part3-strict-nonunital/`. The candidate **BD-14** (Bajuk--Brešar--Fagundes--Ioppolo 2024, p. 618) asked for the maximal $N(d)$ such that for multilinear polynomials $f,g$ of degree $m$ on $M_d(F)$, if every zero of $f$ in $M_d(F)^m$ is a zero of $g$ and $m<N(d)$, then $g$ is a linear combination of $f$ and a polynomial identity. It is partly settled. Over every field $F$, $N_F(2)=4$ (degrees 1--3 force $g=\lambda f$; in degree 4, $f_4=[x_1,x_2][x_3,x_4]$ and $g_4=[x_3,x_4][x_1,x_2]$ have equal zero sets and $\mathrm{PI}_{2,4}=Fs_4$). The $M_2$ block embedding gives $N_F(d)\ge4$ for every $d\ge2$. On $M_3$, $N_F(3)\ge5$ over every field by degree-3 and degree-4 proofs using 17 exact integer pair templates and the complete $S_4$ support-graph census; an explicit degree-8 central polynomial built from a 360-term 3-weak identity and the Razmyslov transform gives $5\le N_F(3)\le9$ for every $\lvert F\rvert>3$. In degree 5 on $M_3$, 38 strong pair templates and an exhaustive census of all 280,840 size-3 and 8,214,570 size-4 supports prove the statement for supports of size at most 4; 241,800 five-element supports remain uncovered, the first being $\{01234,01243,01324,03412,10234\}$. The full degree-5 statement, the exact $N_F(3)$ in $[5,9]$, and the general $N(d)$ stay open. The test families were $M_2(F)$ and $M_3(F)$ with exact linear algebra on the coefficient space of multilinear polynomials. The checkers are in `checks/bd14-multilinear-nullstellensatz/`. The candidate **BD-14 part 2** was the full degree-5 statement on $M_3(F)$ for all supports, especially the 241,800 uncovered five-element supports. It is partly settled: the component-wise contraction lemma proves $g=\lambda f$ over every field whenever each connected component of the 42-delta pair graph on the support has a singleton deletion fibre in one contraction $D_j$; the exhaustive C++ census covers all 190,578,024 five-supports, writes 241,800 certificates, and leaves zero. Hence degree-5 $M_3(F)$ holds for every support of size at most 5 over every field. The first former wall support $\{01234,01243,01324,03412,10234\}$ is covered by $D_0$. The test families were the support graphs on $S_5$, the 38 strong pair templates, the contractions $D_j$ and the exact five-support census. The checkers are in `checks/bd14-part2-m3-degree5/`. The candidate **BD-14 part 3** is partly settled. Every support of size at most 8 is rigid over every field. Every support of size at least 79 is also rigid, and a disconnected support of size 78 makes the threshold sharp. The minimum-kernel/bridge class contributes 2,785,950 rigid supports of sizes 9--16. The exact contraction matrix has rank 76, so $\dim_{\mathbb Q}K=44$. The 6,240 residual size-6 supports were regenerated from all 3,652,745,460 size-6 supports and certified in 28 orbits. The next finite target is the residue of size-9 supports after all general criteria, especially those with disconnected pair and contraction graphs. The checkers are in `checks/bd14-part3-m3-degree5/`. The candidate **BD-29** is refuted on $M_2(\mathbb F_4)$. The reversed commutator-product pair has equal zero sets, 252 independent zero pure tensors prove the $f$-zpd property, and a matrix-unit witness rules out $g=\lambda f+h$. The published source assumes $f(1,\dots,1)\ne0$; the earlier extraction lost the inequality glyph. The checker is in `checks/bd29-prop-41/`. The candidate **BD-36** is partly settled by a literature result and tests on special algebras. Finite-dimensional unital zpd and zJpd agree in characteristic not 2. The nonunital $A_2,B_4$ give both separations. In characteristic 2, $\mathbb F_4$ and $M_2(R_5)$ give both separations among finite-dimensional unital algebras. Exact censuses cover labeled dimension-2 structures and unital dimension-3 structures over $\mathbb F_2,\mathbb F_3$, plus matrix, path, incidence and trivial-extension families. The general infinite-dimensional unital relation remains open. The checkers are in `checks/bd36-zpd-zjpd/`. The candidate **BD-84** is partly settled. Degree 2 is classified over every field. The degree-3 trace criterion and elementary full-image case hold over every field. Exact scans confirm the literal finite-field analogue for the listed cases through $M_2(\mathbb F_2)$ degree 4 and $M_3(\mathbb F_3)$ degree 3. The next active chat tests $M_3(\mathbb F_4)$ and $M_4(\mathbb F_2)$ in degree 3. The general infinite-field conjecture remains open. The checkers are in `checks/bd84-lvov-kaplansky/`. - 2026-12-29 `bb946285-2882-4e1e-8b60-860a82316234` (resume: `claude --resume bb946285-2882-4e1e-8b60-860a82316234`) - 2026-12-30 `d6bc2c2d-b01d-4dbd-ae33-93b2a4182a53` (resume: `claude --resume d6bc2c2d-b01d-4dbd-ae33-93b2a4182a53`) - 2026-12-30 `a212bb02-21a4-4b45-90f9-a41478066e74` (resume: `claude --resume a212bb02-21a4-4b45-90f9-a41478066e74`) - 2026-12-30 `e1a735f3-3ec0-40b6-94cf-b16bde1a1d6d` (resume: `claude --resume e1a735f3-3ec0-40b6-94cf-b16bde1a1d6d`)

### Phase log

- **2026-12-28, Phase 0.** The ledger skeleton. The register and the literature search start.
- **2026-12-28, Phase 1.** Brešar's homepage parsed (183 papers and 6 books); 64 papers matched to local text and 30 read for open-problem wording; 58 sources; the papergraph citation network; the register of 25 questions, 22 hub items and SD-01 to SD-12.
- **2026-12-29, Phase 1b.** The related-author hub page: 22 questions in six groups.
- **2026-12-29, Phase 1c.** The special-algebra proof strategy. The full author graph: 1,100 canonical authors and 1,308 edges.
- **2026-12-29, Phase 1d.** The program starts on Open Math OS: the standard files, the sources, the books and three Ultramath chats.

## Axiom path

Every definition, result and conjecture of the register has a node in the axiom path of the program. The path runs from the Mathlib foundations and eleven definitions to the conjectures.

- **148** nodes: axiom 1, conjecture 87, definition 11, reference 49.
- Status: checked 3, cited 60, open 76, proved 7, refuted 2.
- Results and conjectures naming a Lean check: 3 of 87.

Open the interactive debugger: <https://abderrahim-lectures.github.io/derivations-open-questions/axiom-path.html> (source: `docs/axiom-path.html`).

## Lean checks

### Existing declarations

- `lean/Research/Derivations/LieDerivations.lean`: `IsLieDerivation`, `IsJordanDerivation`, `IsDerivation`, `assoc`, `assoc_symm`, `isJordanDerivation_of_isDerivation`, `isDerivation_iff_isJordanDerivation`.
- `lean/Research/Derivations/DerInnder.lean`: `Der`, `Der.mem`, `Der.leibniz`, `innerDerivation`, `innerDerivation_mem_Der`, `Der.add_mem`, `Der.neg_mem`, `Der.zero_mem`, `Inner.subset_Der`, `Cohomologous`, `HH1`, `HH1Trivial`, `zero_isInner`.
- `lean/Research/Derivations/DerivableAtZero.lean`: `IsDerivableAtZero`, `IsDerivation`, `id_isDerivableAtZero`, `id_not_isDerivation`.
- `lean/Research/Derivations/TrivialExtDerivation.lean`: `centralDeriv_leibniz_snd`, `centralDerivation_mem_Der`, `HH1_ne_zero`.
- `lean/Research/Incidence/JordanDerivation.lean`: an incidence-algebra Jordan derivation file.
- `lean/BresarDerivations/PaperBD94.lean` (namespace `BresarDerivations.PaperBD94`; imports `BresarDerivations.Basic`, `LieDerivations`, `DerInnder`): the BD-94 formalization. `lem_centre` (center of $B$ is $\operatorname{span}\{1,xy\}$, $x\notin Z(B)$, $Z(A)=Z(B)I$), `prop_b_properties` ($\dim B=4$, nontrivial, 2-torsion free, idempotents $0,1$, subalgebra generated by idempotents and commutators is $\operatorname{span}\{1,xy\}$), `thm_ltd` (`delta` is a Lie triple derivation), `thm_nonstandard` (`delta` is not of standard form $d+\gamma$), `cor_answer` (Benkovič's question has a positive answer). Supporting definitions: `B`, `A`, `delta`, `IsLieTripleDerivation`, `doubleCommutatorSubmodule`, `IsStandardForm`.
- `lean/BresarDerivations/PaperBD92BD93.lean` (namespace `BresarDerivations.PaperBD92BD93`; imports `BresarDerivations.Basic`, `LieDerivations`, `DerInnder`): the BD-92 and BD-93 formalization. `lem_a10_basic` (the coordinate model `A10` of the 10-dimensional $\mathbb F_3$-algebra, its basis and multiplication table, the idempotents `e,f`, the Peirce pieces and the center of dimension 3), `thm_lie` (`delta` is a Lie derivation), `thm_ltd` (`delta` is a Lie triple derivation), `thm_nonstandard` (`delta` is in neither standard form), `prop_hypotheses` (condition (2), assumptions (i),(ii),(D), failures of (1)--(4) and (A)--(C) over $\mathbb F_3$, $R\cong\mathbb F_3[x,y]/(x,y)^2$, and all (A)--(D) over $R$), `cor_answer` (the two Benkovič questions have a positive answer).

### Coverage of the register

| Node | Statement | Lean declaration | Status |
|---|---|---|---|
| `def_derivation` | $D(xy)=D(x)y+xD(y)$ | `IsDerivation` (LieDerivations.lean); `Der` (DerInnder.lean); `BresarDerivations.IsDerivation` (foundation file) | exists |
| `def_jordan_derivation` | Jordan product rule | `IsJordanDerivation` (LieDerivations.lean); `BresarDerivations.IsJordanDerivation` | exists |
| `def_lie_derivation` | Lie product rule | `IsLieDerivation` (LieDerivations.lean); `BresarDerivations.IsLieDerivation` | exists |
| `def_local_derivation` | local witness at each point | `BresarDerivations.IsLocalDerivation` (foundation file) | exists in the foundation file |
| `def_2local_derivation` | local witness at each pair | `BresarDerivations.IsTwoLocalDerivation` (foundation file) | exists in the foundation file |
| `def_biderivation` | biderivation | `BresarDerivations.IsBiderivation`, `IsLieBiderivation`, `IsSymmetricBiderivation`, `IsSymmetricLieBiderivation` | exists in the foundation file |
| `def_functional_identity` | functional identity | `BresarDerivations.fiSum`, `IsFunctionalIdentity`, `IsCentralFunctionalIdentity`, `IsStandardSolution` | exists in the foundation file |
| `def_dfree` | d-free set | `BresarDerivations.IsDFreeSubset`, `IsDFreeRing` | exists in the foundation file |
| `def_commuting_map` | $[f(x),x]=0$ | `BresarDerivations.IsCommutingMap`, `IsCentralizingMap` | exists in the foundation file |
| `def_zpd` | zpd algebra | existing in `lean/Research/Zpd/` (cross-program layer); `BresarDerivations.IsZeroProductDetermined`, `IsZeroProductDeterminedRing` | exists outside this project |
| `def_zjpd` | zJpd algebra | existing in `lean/Research/Zpd/` (cross-program layer); `BresarDerivations.IsZeroJordanProductDetermined`, `IsZeroJordanProductDeterminedRing` | exists outside this project |
| `bd_94` | nonstandard Lie triple derivation of $M_2(\Lambda(x,y))$ over $\mathbb F_3$ | `BresarDerivations.PaperBD94.cor_answer` (`thm_ltd`, `thm_nonstandard`, `lem_centre`, `prop_b_properties`) in `lean-omm/lean/BresarDerivations/PaperBD94.lean` | formalized (checked) |
| `bd_92` | nonstandard Lie triple derivation of a unital 2-torsion free algebra with an idempotent under (2) and (A)--(D) | `BresarDerivations.PaperBD92BD93.cor_answer` (`thm_ltd`, `thm_nonstandard`, `prop_hypotheses`, `lem_a10_basic`) in `lean-omm/lean/BresarDerivations/PaperBD92BD93.lean` | formalized (checked) |
| `bd_93` | nonstandard Lie derivation under (i), (ii) | `BresarDerivations.PaperBD92BD93.cor_answer` (`thm_lie`, `thm_nonstandard`, `prop_hypotheses`, `lem_a10_basic`) in `lean-omm/lean/BresarDerivations/PaperBD92BD93.lean` | formalized (checked) |

### Counts

- 148 nodes: 1 axiom, 11 definitions, 87 conjectures, 49 references.
- Status: proved 7, checked 3, cited 60, open 76, refuted 2.
- Results and conjectures with a Lean check: 3 of 87 (BD-92, BD-93, BD-94; nodes `bd_92`, `bd_93`, `bd_94`).

The foundation file stays in the Open Math OS project until the first open node is picked. At that point its definitions are adapted to `lean/Research/Derivations/` and the target statement goes in as a `theorem` node with a Lean check and the status `checked`. The BD-94 and BD-92/BD-93 papers are formalized; the other settled results wait in `formalization-debt.md` (BD-71, BD-72, BD-96 and BD-41 are the next formalization targets once they are written as papers). The formalization chats are launched one paper at a time; the schedulers were stopped on 2026-12-30 by the owner. These results are settled in the register but have no Lean declaration yet; see `formalization-debt.md`. - **BD-92 and BD-93** are formalized in `lean-omm/lean/BresarDerivations/PaperBD92BD93.lean`; the finite certificate remains `checks/bd92-bd93-nonstandard-lie-derivations/`. - **BD-14 (partly settled, own proof and finite checks).** Over every field $F$, $N_F(2)=4$ and $N_F(d)\ge4$ for every $d\ge2$; $N_F(3)\ge5$ over every field; $5\le N_F(3)\le9$ for $\lvert F\rvert>3$ via an explicit degree-8 central polynomial of $M_3$. Degree-5 rigidity on $M_3$ holds over every field for supports of size at most 8 and size at least 79, and for the 2,785,950 minimum-kernel/bridge supports of sizes 9--16. The threshold 79 is sharp and $\dim_{\mathbb Q}K=44$. The residue after all general criteria, the exact $N_F(3)$ and the general $N(d)$ remain open. The exact checkers and finite data are in `checks/bd14-multilinear-nullstellensatz/`, `checks/bd14-part2-m3-degree5/` and `checks/bd14-part3-m3-degree5/`. A Lean formalization would define the polynomial and support objects and verify the template, census, contraction, kernel and spectral certificates. - **BD-71 (refuted, own finite certificate).** The simple ring $M_2(\mathbb F_2)$ has the Lie derivation $D(E_{21})=E_{12}$ that is not a derivation plus a central map (dimensions $7$ against $4$); the characteristic not $2$ case is the literature result of Beidar--Brešar--Chebotar--Martindale I--III. The finite certificate is `checks/bd04-bd08-bd10-finite-checks/` (Python and native Lean checks: `bd10_D2_additive`, `bd10_D2_lie`, `bd10_D2_not_inner_plus_central`). A Lean formalization would define $M_2(\mathbb F_2)$, the Lie derivation identity, the derivation and central-map spaces, and prove $D$ lies outside their sum by the dimension count or the direct coefficient argument. - **BD-72 (partly settled, own proof and finite checks).** Universal standard form fails on $T_2(R)$ for $f=x_3[x_1,x_2]$ (the witness $D$ is outside $\operatorname{Der}+\operatorname{Hom}(A,Z(A))$); the exact $\delta+\gamma$ criterion and the degree-4 collapse are proved; exact degree-3 scans cover $T_2(\mathbb F_p)$ and nine small triangular algebras. The general case is open. The exact checkers, the native Lean certificate `research/bd72/Lean/bd72_checks.lean` and the data are in `checks/bd72-f-derivations-triangular/`. A Lean formalization would define $T_2(R)$, the $f$-derivation identity, the witness $D$ and the spaces $\operatorname{Der}$ and $\operatorname{Hom}(A,Z(A))$, and prove the counterexample and the degree-4 collapse. - **BD-96 (partly settled, own proof and finite checks).** The conjecture holds for every finite connected height-one poset, every finite chain and the two height-two four-point posets $T4a$ and $T4b$, over every field; a height-two normalization criterion holds under (H1) and (H2); all connected four-point posets are settled over $\mathbb F_2$ and $\mathbb F_3$. The general height-two case is open. The proof, exact checkers and finite data are in `checks/bd96-incidence-strong-commutativity/`. A Lean formalization would define the incidence algebra $I(X,K)$, strong commutativity preservers, shifts $S_\alpha$ and inner automorphisms, and prove the height-one theorem, the chain consequence from the triangular-matrix classification, the $T4a,T4b$ rank-stratum lemmas and the height-two normalization criterion. - **BD-41 (partly settled, own proof and finite checks).** The 10-dimensional monomial algebra has a commutator outside the linear span of the square-zero elements over every field ($N=\infty$); 64 small algebras over $\mathbb F_2,\mathbb F_3$ have exact $N\in\{0,1,2,3,4\}$; the rank-bit decomposition proves $N(I(P,F))\le\lceil\log_2 h(P)\rceil$ and $N(FQ)\le\lceil\log_2 h(Q)\rceil$; the trivial extension satisfies $N(A)\le N(A[\varepsilon])\le N(A)+1$. Part 2: the minimum dimension is 6 over $\mathbb F_2$ and $\mathbb F_3$ for unital and arbitrary algebras, attained by the skew-polynomial algebra $K[t;\sigma]/(t^3)$ with $K=\mathbb F_4,\mathbb F_9$; the strictly nonunital minimum is 7 over both $\mathbb F_2$ and $\mathbb F_3$, attained by $D\times Z$ with $Z$ a one-dimensional zero-multiplication algebra, and the dimension-7 character lemma over $\mathbb F_2,\mathbb F_3$ holds ($N(A)=\infty$ iff $\ker\chi$ has a two-sided identity and $N(\ker\chi)=\infty$); over $\mathbb R$ and $\mathbb Q$ the strict minimum is 5; the minimal monomial dimension is 10; the exact value over algebraically closed fields is open. The exact checkers and outputs are in `checks/bd41-square-zero-sums/`, `checks/bd41-part2-minimal-dimension/` and `checks/bd41-part3-strict-nonunital/`. A Lean formalization would define the monomial algebra and the functional $S(A)$, prove the square-zero classification and $[x,y]\notin S(A)$, check the finite table values by exact enumeration, and prove the skew-polynomial certificate and the lower-bound case analysis. - **BD-29 (refuted, own finite certificate).** The reversed commutator-product pair on $M_2(\mathbb F_4)$ answers Proposition 4.1 negatively without the nonzero hypothesis. The checker and 252-tuple certificate are in `checks/bd29-prop-41/`. A Lean formalization would define $\mathbb F_4$, $M_2(\mathbb F_4)$, the two polynomials, the zero-tensor rank certificate and the final matrix-unit witness. - **BD-36 (partly settled, literature and own finite certificates).** Finite-dimensional unital zpd and zJpd coincide in characteristic not 2. The nonunital examples $A_2,B_4$ and the characteristic-2 examples $\mathbb F_4,M_2(R_5)$ give both separations. Exact tables and proofs are in `checks/bd36-zpd-zjpd/`. The general infinite-dimensional unital relation remains open. Lean work would verify the symbolic examples, the finite enumerations and all 112 matrix-generation identities. - **BD-84 (partly settled, literature and own finite checks).** Degree 2 is classified over every field. The degree-3 trace criterion and elementary full-image case hold over every field. The exact finite-field scans in `checks/bd84-lvov-kaplansky/` confirm the listed cases through $M_2(\mathbb F_2)$ degree 4 and $M_3(\mathbb F_3)$ degree 3. The general conjecture remains open. Lean work would formalize the trace criteria, matrix-image computations and orbit certificates. - **BD-91 and BD-95** are literature results (Wang--Wang 2013; Ashraf et al. 2023; Yang--Wei 2021) and have no own Lean result. - 2026-12-29 `bb946285-2882-4e1e-8b60-860a82316234` (resume: `claude --resume bb946285-2882-4e1e-8b60-860a82316234`) - 2026-12-30 `d6bc2c2d-b01d-4dbd-ae33-93b2a4182a53` (resume: `claude --resume d6bc2c2d-b01d-4dbd-ae33-93b2a4182a53`) - 2026-12-30 `a212bb02-21a4-4b45-90f9-a41478066e74` (resume: `claude --resume a212bb02-21a4-4b45-90f9-a41478066e74`) - 2026-12-30 `e1a735f3-3ec0-40b6-94cf-b16bde1a1d6d` (resume: `claude --resume e1a735f3-3ec0-40b6-94cf-b16bde1a1d6d`)

## References

74 sources of the register, the hub and the axiom path (`data/sources.tsv`).

1. Alaminos, Bresar and Villena, The strong degree of von Neumann algebras (2004)
2. Alaminos, Bresar, Extremera and Villena, Zero Jordan product determined Banach algebras (2021)
3. Alaminos, Bresar, Extremera, Godoy and Villena, Derivations and homomorphisms in commutator-simple algebras (2023)
4. Ayupov and Yusupov, 2-Local derivations of infinite-dimensional Lie algebras (2020)
5. Bajo et al., Non-existence of symmetric biderivations (2025)
6. Bajuk, Bresar, Fagundes and Ioppolo, f-zpd algebras and a multilinear Nullstellensatz (2024)
7. Bajuk, Bresar, Fagundes and Ioppolo, f-zpd algebras and a multilinear Nullstellensatz (2024), published text
8. Bavula, The group of automorphisms of the Lie algebra of derivations (2017)
9. Beidar, Bresar and Chebotar, Functional identities revised (2002)
10. Belov-Kanel and Kontsevich, The Jacobian conjecture is stably equivalent to the Dixmier conjecture (2007)
11. Benkovic and Eremita, Multiplicative Lie n-derivations of triangular rings (2012)
12. Benkovic, A note on f-derivations of triangular algebras (2014)
13. Benkovic, Lie triple derivations of unital algebras with idempotents (2015)
14. Biswas, Gurjar and Kolte, On the Zariski-Lipman conjecture (2014)
15. Bresar and Semrl, Invertibility preserving maps preserve idempotents (1998)
16. Bresar and Semrl, On locally linearly dependent operators and derivations (1999)
17. Bresar and Villena, The noncommutative Singer-Wermer conjecture and phi-derivations (2002)
18. Bresar and Vukman, On certain subrings of prime rings with derivations (1993)
19. Bresar and Zalar, On the structure of Jordan *-derivations (1992)
20. Bresar and Zelmanov, Jordan homomorphisms and T-ideals (2025)
21. Bresar and Zhao, Biderivations and commuting linear maps on Lie algebras (2018)
22. Bresar, Commuting maps: a survey (2004)
23. Bresar, Finite dimensional zero product determined algebras are generated by idempotents (2016)
24. Bresar, Functional identities and their applications (2023)
25. Bresar, Functional identities: a survey (2000)
26. Bresar, Grasic and Sanchez Ortega, Zero product determined matrix algebras (2009)
27. Bresar, Guo, Liu, Lu and Zhao, Zero product determined Lie algebras (2019)
28. Bresar, Jordan derivations revisited (2005)
29. Bresar, On d-free rings (2003)
30. Bresar, On the distance of the composition of two derivations (1991)
31. Bresar, The range and kernel inclusion of algebraic derivations and commuting maps (2005)
32. Commutativity preserving linear maps and Lie automorphisms of triangular matrix algebras (1999)
33. Derivations in prime rings (1958)
34. Fornaroli, Khrypchenko and Santulo, Commutativity preservers of incidence algebras (2022)
35. Freudenburg, Algebraic theory of locally nilpotent derivations (2017)
36. Hadwin and Li, Local derivations and local automorphisms (2004)
37. Herstein, Jordan derivations of prime rings (1957)
38. Herstein, Lie and Jordan structures in simple associative rings (1961)
39. Jacobson, Abstract derivation and Lie algebras (1937)
40. Jia and Xiao, Finite dimensional zero Jordan product determined algebras are generated by idempotents (2026)
41. Kadison, Local derivations (1990)
42. Khrypchenko and Wei, Lie-type derivations of finitary incidence algebras (2020)
43. Lee, Derivations and centralizing mappings in prime rings (1997)
44. Leibniz, Nova methodus pro maximis et minimis (1684)
45. M. Brešar with A. Fernandez Lopez, On a class of finitary Lie algebras characterized through derivations (2010)
46. M. Brešar with B. Magajna and Š. Špenko, Identifying derivations through the spectra of their values (2012)
47. M. Brešar with C. Procesi and Š. Špenko, Quasi-identities on matrices and the Cayley-Hamilton polynomial (2015)
48. M. Brešar with I. Klep, A local-global principle for linear dependence of noncommutative polynomials (2012)
49. M. Brešar with J. Alaminos, J. Extremera, Š. Špenko, and A. R. Villena, Derivations preserving quasinilpotent elements (2014)
50. M. Brešar with K.I. Beidar, M. A. Chebotar, and W. S. Martindale, On Herstein's Lie map conjectures, I (2001)
51. M. Brešar with K.I. Beidar, M. A. Chebotar, and W. S. Martindale, On Herstein's Lie map conjectures, II (2001)
52. M. Brešar with K.I. Beidar, M. A. Chebotar, and W. S. Martindale, On Herstein's Lie map conjectures, III (2002)
53. M. Brešar with P. Šemrl, Mappings which preserve idempotents, local automorphisms, and local derivations (1993)
54. M. Brešar with Y. Turovskii, Polynomially compact derivations on Banach algebras (2009)
55. M. Brešar with Š. Špenko, Functional identities in one variable, J. Algebra 401 (2014), 234-244 (with Š. Špenko) ([pdf](https://users.fmf.uni-lj.si/bresar/documents/FIonevar.pdf)) (2014)
56. M. Brešar with Š. Špenko, On Lie and associative algebras containing inner derivations (2012)
57. M. Brešar with Ž. Bajuk, P. Fagundes and A. Ioppolo, f-zpd algebras and a multilinear Nullstellensatz (2024)
58. M. Brešar, Automorphisms and derivations of finite-dimensional algebras (2022)
59. M. Brešar, Centralizing mappings and derivations in prime rings (1993)
60. M. Brešar, Commuting traces of biadditive mappings, commutativity-preserving mappings and Lie mappings (1993)
61. M. Brešar, Derivations of tensor products of nonassociative algebras (2017)
62. M. Brešar, Functional identities and rings of quotients (2016)
63. M. Brešar, Functional identities on tensor products of algebras (2016)
64. M. Brešar, Functional identities-Birkhäuser Verlag (2007)
65. M. Brešar, Jordan derivations on semiprime rings (1988)
66. M. Brešar, Jordan {g, h}-derivations on tensor products of algebras (2016)
67. M. Brešar, Near-derivations in Lie algebras (2008)
68. M. Brešar, Zero product determined algebras (2021)
69. Martindale, Lie derivations of primitive rings (1964)
70. Multiplicative Lie n-derivations of generalized matrix algebras (2013)
71. Nonlinear Lie-Type Derivations of finitary Incidence Algebras and Related Topics (2021)
72. Polynomials of small degree evaluated on matrices (2013)
73. The Lvov-Kaplansky conjecture for polynomials of degree three ()
74. Vukman, Two results concerning symmetric bi-derivations on prime rings (1990)

## Cite

```bibtex
@misc{AdrabiDerivationsOpenQuestions,
  author = {Adrabi, Abderrahim},
  title = {Open Questions and Conjectures on Derivations},
  year = {2026},
  howpublished = {\url{https://github.com/abderrahim-lectures/derivations-open-questions}}
}
```

## Repository layout

- `data/` — the register (`conjectures.md`), the hub (`hub.md`), the big picture, the strategy, the Lean coverage, the axiom path (`axiom-path.json`), the references (`sources.tsv`), the citation network and the author graph.
- `docs/` — the built site: `index.html` and the axiom-path debugger `axiom-path.html`.
- `tools/` — `sync_data.py`, `make_site.py`, `make_readme.py`, `site_data.py`, `site_render.py`, `site_assets.py`, `axiom-path.py`, the layout checker and the vendored KaTeX.

## Build

```bash
python3 -I tools/sync_data.py        # copy the ledger data
python3 -I tools/axiom-path.py build data && mv data/axiom-path.html docs/
python3 -I tools/make_site.py        # rebuild docs/index.html
python3 -I tools/make_readme.py      # rebuild README.md
node tools/check-page-layout.mjs docs/index.html
bash tools/update_site.sh            # all of the above
bash tools/update_site.sh --push     # rebuild, commit and push
```
