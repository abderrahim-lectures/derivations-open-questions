# Big picture: derivations and related maps around Matej Brešar

Scope: the open questions and conjectures on derivations and related topics. The register of the questions is `conjectures.md`. This file holds the objects, the main known results and the map of the field, each with a located citation.

## 1. The objects

- **Derivation.** A linear map $D\colon A\to A$ on an associative algebra with $D(xy)=D(x)y+xD(y)$. The product rule is Leibniz's rule (Leibniz 1684, p. 467). The definition on an abstract algebra appears in Jacobson 1937, p. 206. In the handbook: Chapter 1, Section 1.1.
- **Jordan derivation.** An additive map $d$ with $d(x\circ y)=d(x)\circ y+x\circ d(y)$, where $x\circ y=xy+yx$ (Herstein 1957, p. 1104). Every derivation is a Jordan derivation (same page).
- **Lie derivation.** A map $d$ with $d([x,y])=[d(x),y]+[x,d(y)]$ (Martindale 1964, p. 183).
- **Local derivation.** A linear map $D$ with the property that for each $x$ there is a derivation $D_x$ with $D(x)=D_x(x)$ (Kadison 1990, p. 494; the term is also in Brešar--Šemrl 1993, p. 483).
- **2-local derivation.** A map $D$ (not assumed linear) such that for each pair $x,y$ there is a derivation $D_{x,y}$ with $D(x)=D_{x,y}(x)$ and $D(y)=D_{x,y}(y)$. The notion is Šemrl's (quoted in Ayupov--Kudaybergenov 2012, p. 15).
- **Biderivation.** A biadditive map $B$ that is a derivation in each argument when the other is fixed. In the Lie setting: $B([x,y],z)=[B(x,z),y]+[x,B(y,z)]$. Vukman 1989 starts the ring-theoretic theory (p. 245).
- **Generalized derivation.** A map of the form $F(x)=d(x)+T(x)$ with $d$ a derivation and $T$ a multiplier, in one of several inequivalent conventions. Brešar 1995, *On generalized biderivations and related maps*.
- **Higher derivation.** A sequence $d_0,d_1,\dots$ with $d_n(xy)=\sum_{i+j=n}d_i(x)d_j(y)$ (Hasse--Schmidt; handbook Chapter 7).
- **Functional identity (FI).** An identity on a ring of the form $\sum_i E_i(x_1,\dots,\hat x_i,\dots,x_m)x_i+\sum_j x_jF_j(\dots)=0$, or the same with the sum in the centre, where the $E_i,F_j$ are unknown functions. The theory is set out in Brešar--Chebotar--Martindale 2007, p. 9.
- **$d$-free set.** A subset $S$ of a ring such that the two families of FIs of degree at most $d$ have only the standard solutions. Introduced by Beidar and Chebotar (Beidar--Chebotar 2000, I and II). Brešar 2003, Definition 2.1 (p. 2290) gives the ring version.
- **Commuting map.** A map $f$ with $[f(x),x]=0$ for all $x$. Brešar's survey (2004) covers the theory.
- **Zero product determined (zpd) algebra.** Every bilinear functional that vanishes on pairs with $xy=0$ has the form $\varphi(x,y)=\tau(xy)$. The term starts in Brešar--Grašič--Sánchez Ortega 2009 (p. 1486). The Lie and Jordan variants are zLpd and zJpd. Brešar's book *Zero Product Determined Algebras* (2021) is the monograph.

## 2. The main known results

- **Posner's theorem.** Let $R$ be a prime ring of characteristic not $2$. If $d_1d_2$ is a derivation, then $d_1=0$ or $d_2=0$ (Posner 1957). Brešar 1991 extends the result to $C^*$-algebras and to distances from inner derivations.
- **Jordan derivations.** Herstein 1957 proves that every Jordan derivation of a prime ring of characteristic not $2$ is a derivation (p. 1104). Brešar 1988 extends this to semiprime rings (p. 1003). Brešar 2005 studies Jordan derivations into a module and leaves the $C^*$-algebra case open (Section 5, p. 421).
- **Lie derivations and Herstein's conjectures.** Martindale 1964 classifies Lie derivations of primitive rings with a nontrivial idempotent (p. 183). Brešar 1993 extends this to prime rings of characteristic not $2$ that do not satisfy $S_4$ (p. 529). The full series *On Herstein's Lie map conjectures* I--III (Beidar--Brešar--Chebotar--Martindale 2001, 2001, 2002) solves the Lie map conjectures of Herstein. The 2023 survey reports that all of them are settled (p. 1).
- **Functional identities.** The general theory is in Brešar--Chebotar--Martindale 2007. The survey *Functional identities and their applications* (2023) covers the theory of $d$-free sets (Section 3) and its applications (Section 4). The fundamental theorem says that a prime ring $R$ with $\deg(R)\ge d$ is a $d$-free subset of its maximal left ring of quotients (Brešar 2016, Abstract).
- **Singer--Wermer.** Singer and Wermer (1955) prove that a continuous derivation on a commutative Banach algebra maps into the radical, and conjecture that continuity is not needed. Thomas (1988) proves the conjecture for all commutative Banach algebras. Sinclair (1969) shows that a continuous derivation of any Banach algebra leaves primitive ideals invariant. The noncommutative form without continuity is the noncommutative Singer--Wermer conjecture (Brešar--Villena 2002, p. 710).
- **2-local derivations.** Ayupov and Kudaybergenov 2012: every 2-local derivation of $B(H)$ is a derivation (Theorem 2.3, p. 16). Ayupov and Arzikulov 2014 extend this to semi-finite von Neumann algebras. Ayupov and Kudaybergenov 2015 cover all von Neumann algebras. Ayupov and Yusupov 2020 show that the Witt algebra and the positive Witt algebra satisfy the property, but a thin Lie algebra does not (Theorems 4.1, 4.4, 4.8).
- **Range-inclusive maps.** Brešar 2009 proves that in a prime ring with a nontrivial idempotent every range-inclusive additive map into itself is commuting (Corollary, p. 154). Wang 2009 removes the unitality condition.
- **Zero product determined algebras.** Brešar 2016: a finite-dimensional unital algebra is zpd if and only if it is generated by idempotents (p. 130). Brešar--Grašič--Sánchez Ortega 2009: matrix algebras $M_n(B)$ are zpd for $n\ge 2$; the case $n=2$ over a field is left open there (p. 1492). The Lie analogue holds for $M_n(B)$ for every $n\ge 2$ (Theorem 4.1 of the same paper).
- **Commutator-simple algebras.** Alaminos--Brešar--Extremera--Godoy--Villena 2023 define commutator-simple algebras and prove that every continuous local derivation of $L^1(G)$ is a derivation for a unimodular locally compact group $G$ (Theorem 3.3).

## 3. The map of Brešar's work on derivations

The 183 papers on his homepage run from 1988 to 2026. They fall into five connected groups.

1. **Jordan and Lie derivations on rings.** 1988 to 2005: Jordan derivations on prime and semiprime rings, Jordan and Lie *-derivations, Jordan ideals, the Herstein Lie map conjectures. The tool is functional identity theory after 1990.
2. **Functional identities and $d$-free sets.** 1995 to 2024: the survey 2000, the book 2007, the two papers with Beidar and Chebotar on the fractional and strong degree (2002), the $d$-free rings paper (2003), the 2023 survey. This group supplies the method for the other groups.
3. **Derivations on Banach algebras.** 1990 to 2009: derivations mapping into the radical and the socle, the noncommutative Singer--Wermer conjecture, $\varphi$-derivations, the strong degree of von Neumann algebras, derivations preserving quasinilpotent elements, polynomially compact derivations, local derivations on group algebras.
4. **Local and 2-local maps.** 1993 to 2023: local automorphisms and local derivations with Šemrl, local derivations in finite-dimensional algebras (2022), commutator-simple algebras (2023).
5. **Zero product determined algebras.** 2009 to 2024: the matrix theorem (2009), the finite-dimensional theorem (2016), the Lie analogue (2019), two-sided zpd (2022), $f$-zpd (2024), and the monograph (2021). The related biderivations of Lie algebras (2018, 2019) and the commuting map survey (2004) bridge groups 2 and 5.

## 4. Where the frontier lies

The register `conjectures.md` holds 96 questions and conjectures (BD-01 to BD-96) and 14 settled items (SD-01 to SD-14). A second pass added 43 questions (BD-26 to BD-68) from the books and surveys, with quotes, pages and notes. The main live clusters are:

- **Banach-algebra derivations.** The noncommutative Singer--Wermer conjecture (BD-01) is the deepest open question. Smaller questions sit around it: the $\varphi$-derivation quasinilpotent problem (BD-02), the constant $1/6$ in the composition bound (BD-12), the local derivation question for group algebras (BD-17, partly settled by SD-10), the cyclic derivation questions (BD-48, BD-49) and the Lie derivation question for $C^*$-algebras into their Banach bimodule without continuity (BD-55).
- **Jordan derivations.** The $C^*$-algebra into a Banach bimodule question (BD-03) is settled by Peralta--Russo 2014 (SD-13), and the real case of the Jordan $*$-derivation classification (BD-11) is settled by Šemrl 1994 (SD-14).
- **Functional identities.** The equivalence of the four $d$-free conditions in prime rings (BD-05), the strong degree equality of Lemma 4.4 (BD-06), the improvement of the $5$-free hypothesis (BD-07), the functional identities in superalgebras (BD-24) and the hidden functional identities programme (BD-60).
- **Commuting maps and traces.** The degree conjecture for commuting traces (BD-04, partly settled), the $S_4$ hypothesis (BD-10, partly settled), the subring question (BD-09, partly settled), the n-commuting maps problem for one-sided ideals (BD-76, partly settled), and the range-inclusive map question (BD-15, settled by SD-01).
- **Zero product determined and $f$-zpd.** The $n=2$ matrix case (BD-20, partly settled), the $N(d)$ bound (BD-14, partly settled), the zJpd group algebra question (BD-13), the question of zpd algebras without idempotent generation (BD-22, partly settled), the removal of $f(1,\dots,1)=0$ (BD-29), and the Lipschitz function algebras (BD-38).
- **Lie algebras.** The 3-free Lie algebra question (BD-16), the symmetric biderivation question (BD-18, settled in finite dimension by Bajo et al. 2025, SD-05), and the question of which Lie algebras are zpd (BD-34, BD-35).
- **Special-algebra tests.** A finite check in `checks/bd04-bd08-bd10-finite-checks/` tested BD-04, BD-08 and BD-10 on matrix algebras and their subrings. In characteristic not $2$, every tested Lie derivation of $M_2(\mathbb F_p)$ and its subrings is a derivation plus a central map, and the full $M_2(\mathbb F_2)$ fails in characteristic $2$ outside the hypothesis. Every tested commuting trace decomposes when $\operatorname{char}>n$, and the literal formula fails when $\operatorname{char}\le n$. For BD-08 the small full-matrix solutions are all of base type, and $T_2(F)$ gives a new non-base example.
- **Nonstandard Lie triple derivations of $M_2(A)$.** BD-94 (Benkovič 2015, p. 164) is settled in the affirmative: for the exterior algebra $B$ on two generators over $\mathbb F_3$ and $A=M_2(B)$, a Lie triple derivation exists that is not of the form $d+\gamma$. The exact witness and checkers are in `checks/r26-m2-lie-triple-derivations/`.
- **Nonstandard Lie and Lie triple derivations under the assumptions of Benkovič 2015.** BD-92 and BD-93 are settled in the affirmative by one 10-dimensional algebra $A_{10}$ over $\mathbb F_3$. It satisfies (2), (D) and (i), (ii), fails all of (1)--(4), and one linear map $\delta$ is both a Lie derivation outside $\operatorname{Der}+\Gamma_1$ and a Lie triple derivation outside $\operatorname{Der}+\operatorname{SingJordanDer}+\Gamma_2$. Over $R=\mathbb F_3[x,y]/(x,y)^2$ the same algebra satisfies all four (A)--(D). The exact certificate is in `checks/bd92-bd93-nonstandard-lie-derivations/`.
- **Multiplicative Lie-type derivations of triangular rings and incidence algebras.** BD-91 and BD-95 are settled by later literature: Wang--Wang 2013 (Corollary 2) cover $M_m(R)$ with $m\ge3$ and Ashraf et al. 2023 (abstract) cover the trivial nest $B(H)$; Yang--Wei 2021 (arXiv:2105.10685, Theorem 4.3) give the necessary and sufficient condition for all nonlinear Lie $n$-derivations of $FI(X,R)$ to have proper form.

## 5. How to read the register

The register `conjectures.md` holds the full statements. The related-author items are grouped by theme in `hub.md`. The special-algebra strategy in `special-algebras-strategy.md` maps every open item to the families to test first. The full author graph is in `author-graph-nodes.tsv` and `author-graph-edges.tsv`. The state values are **open**, **partly settled**, **settled**, **refuted**, **lead**. A "settled" item names the paper that settles it and whether its full text was read. A "lead" item rests on an abstract or a database record only. Every item names what is needed to close it.

## Claude sessions

- 2026-12-29 `bb946285-2882-4e1e-8b60-860a82316234` (resume: `claude --resume bb946285-2882-4e1e-8b60-860a82316234`)
