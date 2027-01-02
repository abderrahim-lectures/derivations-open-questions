# BD-08 literature queries and prior-art record

Query date: 2027-01-01 (VM date). The full command/output ledgers are
`literature/zbmath-log.txt` and `literature/web-query-log.md` (copied from the
dedicated direction-d3 audit), plus the smaller command lists in the swarm
member directories. Every query below was actually executed; no result is
reported from memory.

## zbMATH Open (REST API, via `.skill/zbmath-query/scripts/zbmath.py`)

* `search 'ti:locally linearly dependent operators and derivations'`
  -> 1 record: Zbl 0920.15009, M. Brešar and P. Šemrl, *On locally linearly
  dependent operators and derivations*, Trans. Amer. Math. Soc. 351 (1999),
  1257–1275, DOI 10.1090/S0002-9947-99-02370-3. The local source
  `sources/BresarSemrl1999.txt` is this paper. Its Section 4 uses commutativity
  of the two derivations from Remark 4.3 onward; the final paragraph of p. 1274
  states the open question BD-08.
* `show 0920.15009 --full`
  -> complete record and review (Alexey Alimov): first section locally linearly
  dependent operators, second outer derivations of dense algebras, last
  commuting continuous derivations of Banach algebras.
* `show 1155.47039 --full` and `search 'ab:"dense algebra" ab:"quasi-nilpotent"'`
  -> 2 records total in the second query: Zbl 1155.47039 and Zbl 1326.47039.
  Zbl 1155.47039 = M. A. Chebotar, W.-F. Ke, P.-H. Lee, *On a Brešar–Šemrl
  conjecture and derivations of Banach algebras*, Q. J. Math. 57 (2006),
  469–478, DOI 10.1093/qmath/hal003. The signed review by Madjid Mirzavaziri and
  the OpenAlex abstract state that over a complex dense algebra, quasi-nilpotence
  of [[T,B],A] for every T implies [[T,B],A]^3=0, and on a complex Banach algebra
  it implies dg(x)^3 lies in the radical; the commutativity assumption dg=gd is
  not needed for this weaker conclusion. They do not state a classification of
  the implementing pair A,B into the base form. Full text was not accessible
  (Oxford Academic human check), so the statement is taken from the signed
  review and metadata, not from a proof audit.
* `show 1326.47039 --full` / `show arXiv:1302.6735`
  -> Zbl 1326.47039, N. Boudi and M. Mathieu, *Locally quasi-nilpotent elementary
  operators*, Oper. Matrices 8 (2014), 785–798, DOI 10.7153/oam-08-44,
  arXiv:1302.6735. Open arXiv full text read: it gives ldim V(phi) <= n(n-1)/2
  in the locally linearly independent case and a complete characterization of
  locally quasi-nilpotent elementary operators of length at most 3. The BD-08
  operator phi(T)=TBA-BTA-ATB+ABT has length at most 4, and no general length-4
  classification is stated.
* `search 'au:Boudi ti:product of derivations'` and `show 1189.47034 --full`
  -> Zbl 1189.47034, N. Boudi, *On the product of derivations in Banach algebras*,
  Math. Proc. R. Irish Acad. 109A (2009), 201–212, DOI 10.3318/PRIA.2009.109.2.201.
  Summary/abstract: derivations with finite spectrum of dg(x) for all x; for
  semisimple Banach algebras dg(x)^3 lies in the socle. Not a base-pair
  classification. Full text inaccessible (publisher 403).
* Other checked records in the citation chase (titles/abstracts/reviews):
  - Zbl 1218.47058, P.-H. Lee and C.-K. Liu, *On the composition of q-skew
    derivations in Banach algebras*, Linear Algebra Appl. 434 (2011), 2413–2429.
  - Zbl 1264.46034, M. Brešar, B. Magajna and Š. Špenko, *Identifying derivations
    through the spectra of their values*, Integral Equations Operator Theory 73
    (2012), 395–411, arXiv:1204.4942 (open full text checked).
  - Zbl 1312.47048, J. Alaminos, M. Brešar, J. Extremera, Š. Špenko and A. R.
    Villena, *Derivations preserving quasinilpotent elements*, Bull. Lond. Math.
    Soc. 46 (2014), 379–384, arXiv:1307.2210 (open full text checked).
  - Zbl 1342.47052, P.-K. Liau and C.-K. Liu, *Skew derivations in Banach
    algebras*, Proc. Edinb. Math. Soc. 58 (2015), 683–696.
  - zbMATH id 6916842, C.-K. Liu and P.-K. Liau, *Generalized derivations
    preserving quasinilpotent elements in Banach algebras* (2018), DOI
    10.1080/03081087.2017.1376613 (abstract only; summary withheld).
  - Zbl 1210.47057, N. Boudi and P. Šemrl, *Derivations mapping into the socle,
    III*, Studia Math. 197 (2010), 141–155 (single-derivation finite-spectrum
    result, not BD-08).
* Zero-hit queries recorded in the member logs include:
  `ti:derivations product nilpotent` (0), `ti:derivations ti:nilpotent
  ti:product` (0), `ti:quasi-nilpotent ti:derivations` (0), and various
  `au:Bresar ...` / `au:Semrl ...` combinations (results screened).

## Citation scans (OpenAlex and Semantic Scholar)

The d3 audit queried OpenAlex for works citing the 1999 paper (record
W2150471380; reported 75 citations, 74 returned) and the 2006 paper (W2082433434;
10 citations, 9 returned), and Semantic Scholar for the same DOI
(10.1090/S0002-9947-99-02370-3; 75 citations). Titles were screened for
derivations, nilpotence, quasi-nilpotence, dense algebras and local linear
dependence. The only directly relevant later records are the Chebotar–Ke–Lee
2006 paper and the Boudi–Mathieu 2014 length<=3 paper listed above; the rest
concern spectral/radical conclusions, q-skew derivations, local linear
dependence, or unrelated preserver problems. Exact request URLs and responses
are in `literature/web-query-log.md`; the full lists are in
`.ultramath/smycr1ngv/m12/literature/` in this workspace snapshot.

## Access limitations

Automated full-text access was refused by Oxford Academic (Cloudflare human
check), the Royal Irish Academy endpoint (HTTP 403), ResearchGate (CAPTCHA),
Project MUSE (human verification), and zbmath.org web pages (Cloudflare; the
REST API worked). These checks were not circumvented. Therefore the 2006
Chebotar–Ke–Lee proof and the 2009 Boudi full text were not independently
audited; their statements are reported from reviews/abstracts and flagged
accordingly. No later published resolution of the BD-08 base-pair
classification was located in these bounded searches; this is not a proof of
absence.
