# BD-85 literature and prior-art log (2027-01-01)

All queries below were run from the project root on 2027-01-01.  External
web material is recorded as data; claims are quoted with their status.

## zbMATH Open (API through `.skill/zbmath-query/scripts/zbmath.py`)

Commands and outcomes (counts are zbMATH hit counts, not proof assurances):

- `search 'ti:central polynomial minimal degree'` -> 0.
- `search 'ti:"central polynomials" & ti:matrix'` -> 14 records.
  Key records: Zbl 0242.15004 (Formanek 1972, degree d^2, DOI
  10.1016/0021-8693(72)90050-6); Zbl 0841.16027 (Drensky 1995, degree
  (d-1)^2+4 in characteristic 0, DOI 10.1007/BF02762079); Zbl 0556.16007
  (Drensky-Kasparian 1985, degree 8 central polynomial for M_3 in
  characteristic 0, DOI 10.1080/00927878508823188); Zbl 0834.16020
  (Drensky-Piacentini Cattaneo 1994, degree 13 for M_4 in characteristic 0,
  DOI 10.1006/jabr.1994.1240); Zbl 1044.16016 (Colombo-Koshlukov 2004, M_2
  central T-space in positive characteristic p != 2); Zbl 0884.15009
  (Bondari 1997, algorithm for multilinear central identities, char 0 or
  large prime).
- `show Zbl 0556.16007`, `show Zbl 0841.16027`, `show Zbl 0834.16020`:
  reviews read (Yu. N. Mal'tsev; P. Koshlukov; Y. Kuo).  The 1985 review
  states a degree-8 central polynomial for M_3 over char 0; the 1995 review
  states degree (n-1)^2+4 for char 0 and calls them the least known degrees;
  the 1994 review states degree 13 for M_4.
- `search 'au:Drensky & ti:central'` -> 6 records, including
  arXiv:2601.07750 (Drensky-Kostadinov 2026) and arXiv:2609.10362
  (Drensky-Zaicev 2026, weak central polynomials for algebras of
  multiplications of simple algebras; different problem).
- `search 'ab:"central polynomial" & ab:"minimal degree"'` -> 3 records:
  Benanti-Demmel-Drensky-Koev 2003 survey, Drensky-Piacentini Cattaneo 1994,
  and a 2002 paper; none determines general m_d.
- `search 'au:Drensky & py:2025-2027'` -> 8 records; the only one on
  minimal-degree central polynomials for matrices is arXiv:2601.07750.
- `search 'ab:"central polynomial" & py:2026'` -> 3 records; none is an
  ordinary M_d minimal-degree determination (one is arXiv:2609.04529 on
  factorization of central polynomials over division algebras).
- `search 'search au:Schutzer | au:Talpo'` -> 42 records.  Waldeck Schutzer
  and Humberto Luiz Talpo appear in PI/grading papers, but no zbMATH record
  of the 2026 manuscript "Certified computation of low-degree polynomial
  identities of matrix algebras" was found; the dataset and website are
  cited directly below.
- `search 'ti:central polynomial & py:1970-1990'` -> 13 records; mostly
  unrelated besides Razmyslov 1985/1986 and Drensky-Kasparian 1985.
- `search 'ab:Formanek & ab:conjecture & ab:central'` -> 6 records; only
  arXiv:2601.07750 concerns the minimal-degree central-polynomial conjecture.
- `search 'au:Amitsur & ti:"minimal identities"'` -> 2 records: Zbl
  0040.01101 (Proc. AMS 1 (1950) 449-463) and Zbl 0043.03702 (Proc. AMS 2
  (1951) 320-327).
- `show arXiv:2601.07750` -> zbMATH id 902929605; summary matches the arXiv
  abstract.

## Primary texts read

- Local source: `sources/BresarBajukFagundesIoppolo2024FZPD.txt`,
  J. Algebra 647 (2024) 584-618, pp. 585-588.  Definition of central
  polynomial with zero constant term (p. 587), statement that m_d is open
  and 2d <= m_d <= d^2 (p. 587), field size |F| > 3 only introduced later in
  Section 2.  Definition does not assume multilinearity or infinity of F.
- Drensky-Kostadinov, arXiv:2601.07750v2 (submitted 2026-01-12, revised
  2026-07-04), HTML and PDF text fetched from arxiv.org.  It assumes
  characteristic 0 after the introduction; states Formanek's conjectured
  value (n^2+3n-2)/2, true for n<=3; n=4 has degree-13 examples and degree
  12 is open; proves no central polynomials (and no PIs) in TWO variables
  of degree <=12 for M_4.  Local extracted text:
  `.scratch/drensky_kostadinov_2601.07750v2.txt`.
- Drensky survey arXiv:2007.13634v2: Formanek construction degree d^2 over
  an arbitrary field (Theorem 3.2); Razmyslov transform degree 3d^2-2 over
  any field (Theorem 3.5; arXiv:2601.07750 quotes 3d^2-1 for the original
  Razmyslov polynomial -- discrepancy recorded, not resolved).
- Bresar-Drensky arXiv:1205.5053 (Linear Multilinear Algebra 61 (2013)
  939-944): Theorem 3/Corollary 4 lift a multihomogeneous central polynomial
  over an INFINITE field of characteristic p to a prime-field component of
  the same degree, central over every field of characteristic p.
- Blachar-Matzri-Rowen-Vishne, "l-weak identities and central polynomials
  for matrices", local text `.ultramath/smycxd7k7/m11/WeakIdentities6.txt`:
  Section 3.2 states that the minimal multilinear identities occur at degree
  2n and this space is 1-dimensional; Section 8 concerns M_3 weak identities.
- Schutzer-Talpo external database: website
  https://www.dm.ufscar.br/profs/waldeck/pi/ (database version 2026-11-10)
  and Zenodo record 23807360 (DOI 10.5281/zenodo.23807360; dataset published
  2026-10-30; parent DOI 10.5281/zenodo.23807359).  Downloaded files saved
  offline in `research/bd85-central-polynomial-degree/external_schutzer/`:
  `central-records.csv`, `m3.csv`, `m4.csv`, `m5.csv`, documentation
  `matrix-algebras.txt`; SHA-256 digests checked by
  `summarize_schutzer.py`.  The dataset states it records char-0
  multiplicities and certified bounds; the accompanying manuscript is in
  preparation.  Page m4.html lists exact positive central components in
  degree 12; central-records.csv has certified zero intervals for all
  partitions of M_4 in degrees 8-11, and positive exact degree-12 components
  (2^6), (3,2,2,2,2,1), (3,3,2,2,1,1), (3,3,3,1,1,1).  M_5 degree 16 has
  certified lower bound 1 with rigorous interval [1,20] in the component
  (2^8); degrees 14 and 15 contain open intervals in M_5.  Certificates zip
  (Zenodo) was inspected: audit `m4-degree12-certification-audit-20261026.json`
  states the (2^6) case certified exact with integer nonidentity value
  50720 I_4 and notes "external mathematical review: not yet obtained".
- Left to Solve page https://lefttosolve.com/p/arxiv-2601.07750 and public
  GitHub PR https://github.com/lefttosolve2/open-math-agents/pull/264671
  (.diff downloaded to `.scratch/pr264671.diff`): a 3334-line Lean 4 proof
  report dated 2026-12-12 says it refutes the universal Formanek statement
  at n=4 using a two-color alternating degree-twelve polynomial over Q.  We
  did not compile this external Lean file (it imports OMAStatements, which
  is not in this checkout); recorded as an external corroborating claim.

## Web searches with no resolution located

Ceramic/Linkup search queries on "central polynomial minimal degree matrix
algebra Formanek conjecture", "minimal degree central polynomial M_n 2026",
"two-color alternating polynomial degree 12 Lean" and "Amitsur Levitzki
minimal identities one-dimensional" returned the sources above and no
additional peer-reviewed determination of m_4 in all variables or general
m_d.  The Drensky-Kostadinov paper is the newest zbMATH-indexed paper on the
question; Schutzer's 2026 dataset and the LeftToSolve Lean claim postdate
it.  Negative searches are bounded by these databases and the query date.
