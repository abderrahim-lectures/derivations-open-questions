# BD-41 literature search (2026-12-30)

All searches were run on 2026-12-30 (UTC).  Raw query output is preserved in
`results/bd41-zbmath-extra-queries.txt` and `results/bd41-lit-m10-*.txt`.
Searches are bounded: a null result is not a proof that no paper exists.

## Source text and register

- M. Brešar, *Zero Product Determined Algebras*, Frontiers in Mathematics,
  Birkhäuser/Springer 2021: Section 9, p. 160 (BD-41 statement, N=4 for
  M_n(F) and B(H), N=22 for M_n(B)); Example 1.11 and Theorem 9.1 (unital zpd
  algebra: commutators are sums of square-zero elements); Remark 9.3;
  Theorem 9.4 (closed span in Banach algebras); Corollary 9.5; Corollary 9.6.
  Local text: `books/zero-product-determined-algebras-2021.txt` (and
  `sources/BresarZPDBook2021.txt`), lines 497--505 and 6690--6806.
- `reports/conjectures.md`, row BD-41 (open, p. 160); row BD-50 is the
  companion question about the non-closed linear span and is not addressed here.

## zbMATH queries (REST API, exact strings)

Run through `.skill/zbmath-query/scripts/zbmath.py search ...`:

| query | hits | relevant records |
|---|---:|---|
| `ab:"square-zero" ti:"sums"` | 20 | Wang--Wu 1991 Zbl 0745.47006; Hattingh 2018 arXiv:1804.02140; Fillmore 1967 Zbl 0159.19302; Botha 2012 Zbl 1298.15026; de Seguins Pazzis 2017 Zbl 1360.15019; Takahashi 2000 Zbl 0953.15016; de Seguins Pazzis 2012 Zbl 1253.15020; Novak 2009; Shitov 2016; Słowik 2019 |
| `ti:"Sums of two square-zero matrices over an arbitrary field"` | 1 | Botha 2012, Zbl 1298.15026 |
| `au:Alaminos ti:"Commutators and square-zero elements"` | 1 | Alaminos--Brešar--Extremera--Špenko--Villena 2016, Zbl 1345.46040 |
| `ab:"commutator" ab:"square-zero" ab:"sum"` | 6 | Wang--Wu 1991; Chebotar--Lee--Puczylowski 2010 Zbl 1202.16001; Alaminos et al. 2016; Robert 2016; Gardella--Lee--Thiel 2025 |
| `ab:"incidence algebra" ab:"square-zero"` | 1 | Simson 1992 (unrelated: representations of posets) |
| `ab:"triangular" ab:"square-zero" ab:"commutator"` | 0 | -- |
| `ab:"strictly upper triangular" ab:"square-zero"` | 7 | Hou--Li--Zheng 2018 Zbl 1395.15026; de Seguins Pazzis 2022 Zbl 1528.15002; others unrelated |
| `ab:"upper triangular" ab:"square-zero matrices"` | 3 | Hou--Li--Zheng 2018; Karagueuzian--Oliver--Ventura 2006; an unavailable-licence 2010 record |
| `ab:"triangular" ab:"sum of two square-zero"` | 1 | de Seguins Pazzis 2022 Zbl 1528.15002 |
| `ti:commutators ti:square-zero` | 3 | Alaminos et al. 2016; Marcoux--Radjavi--Zhang 2026; Drnovšek--Kandić 2026 |
| `ab:"sums of square-zero"` | 2 | Hattingh 2018; Alaminos et al. 2016 |
| `ab:"commutators" ab:"square-zero elements" ab:incidence` | 0 | -- |
| `ab:"commutators" ab:"square-zero elements" ab:path` | 0 | -- |
| `ab:"commutators" ab:"square-zero elements" ab:triangular` | 0 | -- |
| `ab:"commutators" ab:"square-zero elements" ab:"trivial extension"` | 0 | -- |

## arXiv API queries (export.arxiv.org, exact query text)

- `all:"square-zero elements" AND all:commutators` -- 5 records
  (Gardella--Lee--Thiel 2409.03362; Gardella--Thiel 2306.16510;
  Gardella--Thiel 2210.07891; Alaminos et al. 1307.2210;
  Phuc--Danchev 2611.24594).
- `all:"square-zero elements" AND all:commutators AND all:incidence` -- 0.
- `all:"square-zero elements" AND all:commutators AND all:path` -- 0.
- `all:"square-zero elements" AND all:commutators AND all:triangular` -- 0.
- `all:"square-zero" AND all:"upper triangular" AND all:commutators` -- 0.
- `all:"square-zero elements" AND all:commutators AND all:"trivial extension"` -- 0.
- `all:"sums of square-zero" AND all:matrices` -- 1 (Hattingh 1804.02140v1).

Direct arXiv abstract checks:

- <https://arxiv.org/abs/2107.04273> (de Seguins Pazzis, *Sums and products
  of two quadratic endomorphisms of a countable-dimensional vector space*,
  2021): abstract states every strictly upper-triangular infinite matrix with
  entries in a field is the sum of two square-zero infinite matrices
  "potentially non-triangular, though"; the triangular-summands question for
  infinite matrices is therefore not settled there.
- <https://arxiv.org/abs/2306.15118> (Qian Chen, *On Panja-Prasad
  conjecture*, 2023): Waring problem for T_n(K), about p(T_n(K))+p(T_n(K))=J^r
  for a noncommutative polynomial p, a different question from sums of
  square-zero elements.
- <https://arxiv.org/abs/2608.13877> (Gargate--Saenz, *Sum of two strictly
  n-zero matrices*, 2026): "strictly n-zero" means nilpotency index n, not
  square-zero; not directly applicable.
- <https://arxiv.org/abs/1804.02140> (C. J. Hattingh, *Sums and products of
  square-zero matrices*, 2018): dissertation consolidating matrix results
  over arbitrary fields (Botha, Howell, Takahashi, Wang--Wu, de Seguins
  Pazzis); full text downloaded and searched by the bibliography member.

## OpenAlex queries (api.openalex.org, exact URLs in raw log)

- Works by DOI: Alaminos et al. 2016 (22 citations listed), de Seguins Pazzis
  2017 (18 citations listed), Brešar 2021 book (45 citations).
- Search text `"commutators" "square-zero" "incidence algebra"` -- 9 total,
  none relevant.
- Search text `"commutators" "square-zero" "path algebra"` -- 65 total, none
  relevant (Hochschild cohomology / monomial algebras).
- Search text `"commutators" "square-zero" "triangular algebras"` -- 15 total,
  none relevant.
- Search text `"commutators" "square-zero" "trivial extension"` -- 49 total,
  none relevant.
- Search text `"sums of square-zero" matrices` -- 56 total, includes Słowik
  2015/2017/2018, Botha 2012, Hattingh 2018, de Seguins Pazzis 2017, and
  `Decompositions of matrices by using commutators` (2022,
  <https://doi.org/10.1016/j.laa.2022.12.019>, arXiv:2209.03195) -- the latter
  is about decomposing matrices into commutators, not into square-zero terms.

## Key located statements

- **Wang--Wu 1991** (Stud. Math. 99, 115--127, DOI
  <https://doi.org/10.4064/sm-99-2-115-127>, Zbl 0745.47006): sums of
  square-zero operators on Hilbert space; N=4 for B(H) is the bound quoted by
  Brešar 2021 p. 160.
- **Botha 2012** (Linear Algebra Appl. 436, 516--524, DOI
  <https://doi.org/10.1016/j.laa.2011.07.011>, Zbl 1298.15026): necessary and
  sufficient conditions for a matrix over an arbitrary field to be a sum of
  two square-zero matrices.  (Review located; full text not read here.)
- **de Seguins Pazzis 2017** (Linear Algebra Multilinear Algebra 65, 787--805,
  DOI <https://doi.org/10.1080/03081087.2016.1202187>, Zbl 1360.15019,
  arXiv:1605.05131): every trace-zero matrix A over an arbitrary field has
  A ⊕ 0_p a sum of three square-zero matrices (p = number of rows of A);
  over characteristic 2 every trace-zero matrix is a sum of three square-zero
  matrices.  The summary recalls that every complex trace-zero matrix is a
  sum of four square-zero matrices, not necessarily three.  Our exact value
  N(M_3(F_3))=4 with witness I_3 attains the quoted bound 4 in characteristic 3.
- **Alaminos--Brešar--Extremera--Špenko--Villena 2016** (Q. J. Math. 67, 1--13,
  DOI <https://doi.org/10.1093/qmath/hav037>, Zbl 1345.46040): commutators and
  square-zero elements in Banach algebras; includes the N=22 bound for
  M_n(B) quoted by Brešar 2021 (review located; N=22 not reproved here).
- **Hou--Li--Zheng 2018** (Linear Algebra Multilinear Algebra 66(9),
  1917--1924, DOI <https://doi.org/10.1080/03081087.2017.1376615>,
  Zbl 1395.15026): OpenAlex abstract (recovered by the literature member)
  states that every infinite strictly upper triangular matrix over an
  associative ring with identity is a sum of at most four square-zero
  matrices.  The full text was inaccessible (publisher PDF blocked by a human
  check), so this remains an abstract-level lead; whether the summands stay
  triangular was not verified.
- **Słowik 2019** (Bull. Iran. Math. Soc. 45, 911--916, DOI
  <https://doi.org/10.1007/s41980-018-0172-0>): confirms the Hou--Li--Zheng
  at-most-4 statement in its introduction; not a proof of our triangular
  variant.
- **Gardella--Thiel 2023** (Linear Algebra Appl. 670, 121--153, arXiv:2210.07891):
  zero-product balanced algebras have their commutator subspace described in
  terms of square-zero elements (linear span, not a uniform summand bound).
- **Chebotar--Lee--Puczylowski 2010** (Bull. Lond. Math. Soc. 42, 191--194,
  DOI <https://doi.org/10.1112/blms/bdp089>, Zbl 1202.16001): commutators and
  nilpotent elements in simple rings; the general nilpotent-sum question is
  negative, positive with a nontrivial idempotent (quoted in Brešar 2021
  pp. 157--158).

## No located prior answer for the specific family values

No searched record gives exact values N(A) for incidence algebras, path
algebras of small quivers, upper triangular matrix algebras T_n(F) over
finite fields, or their trivial extensions; no record was located for the
10-dimensional monomial counterexample algebra below.  This is a bounded
search, not a novelty proof.
