# BD-56 post-2007 audit: search and verification log

**Date:** 2027-01-01 UTC.  
**Member directory:** `.ultramath/smycxka29/m10/`.  
**Companion report:** [bd56-post2007-state-audit.md](.ultramath/smycxka29/m10/bd56-post2007-state-audit.md).

## 1. Database method

I used the local `zbmath-query` skill and its official REST-API client. From this member directory the client is `../../../.skill/zbmath-query/scripts/zbmath.py`; from the project root it is `.skill/zbmath-query/scripts/zbmath.py`. Requests were sequential. Ceramic and Linkup web searches were used only for discovery; mathematical statements were checked against primary texts or signed zbMATH reviews whenever available.

Representative exact queries and results:

| Query (after `zbmath.py`) | Result and use |
|---|---|
| `search 'ti:"Left derivations characterized by acting on multilinear polynomials"' --limit 10` | 1 record, Zbl 1244.16034; `show 1244.16034 --full` supplied Lanski’s review. |
| `search 'ti:"f-Biderivations and Jordan biderivations"' --limit 10` | 1 record, Zbl 1502.16043; arXiv:2001.09361 identified. |
| `search 'ti:f-derivation* \| ti:f-biderivation*' --limit 50` | 38 records. Most concern other meanings of $f$-derivation on lattices/BCI-algebras etc. Zbl 1565.16039 was excluded because its $f:R\to R$ is a mapping, not a polynomial. Zbl 1513.16022 had no review/summary and was not used for a mathematical claim. |
| `search 'cc:16R60 & py:2008-2026' --limit 100` | 229 total. I inspected the first 100 titles and then used targeted `show` queries; I did **not** read all 229 records and do not claim exhaustive coverage. |
| `search 'cc:16R60 & ti:polynomial* & (ti:preserv* \| ti:map* \| ti:derivation* \| ti:centralizer*) & py:2008-2026' --limit 100` | 4 records: Zbl 1236.15057, 1355.16016, 1185.15025, 1244.16034. |
| `search 'ti:"acting on" & (ti:polynomial* \| ti:power*)' --limit 50` | 40 records. The ring-theory family found through 2025 explicitly says multilinear polynomials, apart from the separate power-map result in the 2011 Liau–Liu review. |
| `search 'ti:power* & (ti:preserv* \| ti:map*) & (cc:16W20 \| cc:16R60 \| cc:16N60) & py:2008-2026' --limit 50` | 11 records. Several are power-*commuting* maps, a different identity, and were not misclassified as power-preserving maps. |
| `search 'cc:16R60 & py:2026-2027' --limit 100` | 10 records. All titles were inspected; targeted records included Zbl 8162098, 8236831, arXiv:2607.27225, and arXiv:2412.19223. |
| `search 'ti:"zero-sum coefficient"' --limit 20` | No zbMATH record. This is not evidence of nonexistence; the Kim–Lee paper was independently found and read from the journal site using DOI 10.5539/jmr.v8n5p37. |
| `search 'au:Benkovic* & au:Eremita & py:2004' --limit 20` | 2 records; Zbl 1076.16021 is the left-centralizer paper. |
| `search 'ti:"On additive isomorphisms of prime rings preserving polynomials"' --limit 10` | 1 record, Zbl 0934.16030. |
| `search 'ti:"Functional identities" & au:Brešar* & py:2007'` | 2 records; Zbl 1132.16001 is the book. |
| `search 'au:Brešar* & ti:power*' --limit 50` | 1 record, Zbl 0896.16023, the 1998 power-map paper. |
| `search 'ti:"Maps preserving nth powers"' --limit 10` | Returned no record despite the known paper above. This demonstrates phrase/index sensitivity; negative phrase searches were not treated as evidence of absence. |
| `search 'ti:"Identities on additive mappings in semiprime rings"' --limit 10` | 1 record, Zbl 1525.16015; publisher full text then inspected. |

One broader query (`(ti:"nth powers" \| ti:"n-th powers" \| ...) & ...`) timed out and returned no usable data; it was not counted as a negative result.

## 2. Primary texts actually read

The following files are in this member directory unless a project-relative path is stated. PDF text was extracted with `pdftotext -layout` and searched with `rg`.

- `benkovic-eremita-2004.pdf` and `.txt`: Benkovič–Eremita 2004, DOI 10.5486/pmd.2004.2890. Downloaded from `https://publi.math.unideb.hu/paper/941/download/`. Theorems 3.2/3.3 and Example 3.4 read in full.
- `arxiv-2001.09361.pdf`: Bahmani–Bennis–Ebrahimi Vishki–Fahid, arXiv:2001.09361. Definition of multilinear $f$ and Theorem 2.1 read.
- `kim-lee-2016.pdf` and `.txt`: Kim–Lee 2016, downloaded from `https://ccsenet.org/journal/index.php/jmr/article/download/62464/33908`. The service `pdf_extract` failed on this PDF’s font encoding; `pdftotext` succeeded. Case 3 and Theorems 10/12 read.
- `bresar-spenko-2014-one-variable.pdf` and `.txt`: arXiv:1307.2260. Theorems 3.3 and 7.1 and the closing open-problem paragraph read.
- `alaminos-etal-2012-zero-polynomial.pdf` and `.txt`: arXiv:1204.5215. Introduction and Theorem 2.2 read, including the explicit multilinear restriction.
- `bresar-2023-survey.pdf` and `.txt`: arXiv:2302.10451. Section 4.7 and Theorem 4.14 read.
- `lee-lin-2024-division.pdf` and `.txt`: arXiv:2401.03112. Theorems A and B read.
- `ansari-rehman-2023.pdf` and `.txt`: downloaded from `https://matstud.org.ua/ojs/index.php/matstud/article/download/317/167`. Theorems 1–6 and Example 1 read. `ansari-rehman-2023-page8.png` is a rendering of printed p. 140 used to verify the exponents and maps visually; p. 141 was also rendered while locating the example.
- Project-primary local texts: `books/functional-identities-2007.txt` (section 6.5, p. 188, bibliography [34]/[47]/[78]) and `sources/Benkovic2014.txt` (Theorems 1.1/1.3 and Problem 1.2).

Useful reproduction commands from this directory:

```bash
rg -n 'Theorem 3.3|Theorem 7.1|remains open|Case 3|third case|Problem 1.2' \
  benkovic-eremita-2004.txt bresar-spenko-2014-one-variable.txt \
  kim-lee-2016.txt ../../../sources/Benkovic2014.txt
sed -n '108,130p' ansari-rehman-2023.txt
sed -n '236,278p' ansari-rehman-2023.txt
sed -n '428,448p' ansari-rehman-2023.txt
rg -n 'Theorem 2.2|multilinear|not yet completely solved' \
  alaminos-etal-2012-zero-polynomial.txt
rg -n 'Theorem 4.14|multilinear polynomial' bresar-2023-survey.txt
```

## 3. Review-only and metadata-only evidence

- **Review only:** Liau–Liu 2011 (Zbl 1244.16034, reviewer Charles Lanski); Hsu–Kao–Liu 2026 (zbMATH 8236831, reviewer Giovanni Scudo); Bera–Dhara 2025 (Zbl 1565.16035, reviewer Giovanni Scudo); Beidar–Fong 1999 (Zbl 0934.16030, reviewer M. Brešar); Brešar–Martindale–Miers 1998 (Zbl 0896.16023, reviewer C. Lanski).
- **Metadata/abstract only:** Singh–Tiwari arXiv:2412.19223 and Luo–Li arXiv:2607.27225. No detailed proof claim in the report rests on these abstracts.
- OpenAlex record W2029852556 confirmed the Liau–Liu title, authors, volume 39, issue 6, pages 1979–1991, and closed-access status before a later API refusal.

## 4. Access refusals and limits

- `https://www.tandfonline.com/doi/abs/10.1080/00927872.2010.480960` returned a Cloudflare human check (`permission_denied`). I did not retry or circumvent it. The Liau–Liu mathematical details are therefore explicitly review-based.
- A later OpenAlex citing-work list request for Beidar–Fong returned HTTP 429 with `Retry-After: 83329`. I did not wait, retry, or use another route to circumvent that refusal. No exhaustive citing-paper claim is made.
- The Springer book URL redirected to an authorization page; no attempt was made to bypass it. The book passage was instead verified in the project’s existing local text.
- Some zbMATH titles/abstracts are withheld for licensing reasons. Those records are labeled **R/M**, and no hidden text was reconstructed.

## 5. Arithmetic and claim discipline

No floating-point or randomized check was used. The only arithmetic criticism made in the report is exact: in Ansari–Rehman’s Example 1, an entry $2u\in2\mathbb Z_8$ has fourth power $(2u)^4=16u^4=0$ in $\mathbb Z_8$, so $x^4=0$ throughout the displayed ring. This was checked directly from the printed definitions and the page image. The report introduces no new finite-ring counterexample and no new general theorem.

A negative search result means only “not located by the recorded queries on 2027-01-01.” It is not a proof that no paper exists.
