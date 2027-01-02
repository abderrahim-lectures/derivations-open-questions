# BD-41 part 5, target (c): literature query and access log

Session: swarm `smycqx4xq`, member `m12`, direction `d1`.
HTTP response Date headers during the session were **2027-01-01 UTC**.  This is a bounded access log, not a proof that no other copy exists.  Repeated safe metadata requests are consolidated below; blocked sites were not retried or bypassed.

## 1. Target identifiers

- Hou--Li--Zheng: Xin Hou, Shangzhi Li, Qingqing Zheng, *On the decompositions of infinite upper triangular matrices over rings*, DOI [10.1080/03081087.2017.1376615](https://doi.org/10.1080/03081087.2017.1376615), Zbl 1395.15026, zbMATH id 6916844, OpenAlex W2754991522.
- de Seguins Pazzis preprint: [arXiv:2107.04273](https://arxiv.org/abs/2107.04273), *Sums and products of two quadratic endomorphisms of a countable-dimensional vector space*.
- de Seguins Pazzis published article: DOI [10.1080/03081087.2021.1968332](https://doi.org/10.1080/03081087.2021.1968332), Zbl 1528.15002, OpenAlex W3197490989, HAL hal-03993036.
- Słowik: DOI [10.1007/s41980-018-0172-0](https://doi.org/10.1007/s41980-018-0172-0), OpenAlex W2895432791.

## 2. Web-search queries

“Irrelevant” below means that the returned material did not supply the target full text; it is not a claim that the query had no mathematical relation to any result.

| Provider | Exact query | Outcome |
|---|---|---|
| Ceramic | `"10.1080/03081087.2017.1376615"` | Provider 502 (`provider_unavailable`). |
| Ceramic | `"Zbl 1395.15026" Hou Li Zheng square-zero` | Zero results. |
| Ceramic | `Hou Li Zheng 2018 infinite strictly upper triangular matrices four square-zero matrices title` | Irrelevant bibliography material; no target text. |
| Linkup | `"10.1080/03081087.2017.1376615"` | Unrelated ORCID/publication pages; no target text. |
| Linkup | `"Xin Hou" "Shangzhi Li" "Qingqing Zheng" square-zero` | Unrelated namesakes; no target text. |
| Ceramic | `"On the decompositions of infinite upper triangular matrices over rings"` | Irrelevant results; no target text. |
| Linkup | `"On the decompositions of infinite upper triangular matrices over rings" PDF` | Related citing works, not the target PDF. |
| Ceramic | `"On the decompositions of infinite upper triangular matrices over rings" Hou Li Zheng pdf` | Irrelevant bibliography material. |
| Linkup | `On decompositions infinite upper triangular matrices over rings Xin Hou Shangzhi Li Qingqing Zheng 1917 1924` | Found a citing 2024 article and related ResearchGate records, not the target text. |
| Ceramic | `Hou Li Zheng decompositions infinite upper triangular matrices rings 1917 1924` | Irrelevant results. |
| Linkup | `"On the decompositions" "infinite upper triangular" Hou filetype:pdf -tandfonline` | Citing/related works only. |
| Linkup | `"1376615" "square-zero" Hou Li Zheng triangular summands` | Found Słowik's open article and its secondary Hou--Li--Zheng sentence; no Hou--Li--Zheng full text. |
| Linkup | `"On the decompositions of infinite upper triangular matrices over rings" Beihang` | Related ResearchGate record, no target manuscript. |
| Linkup | `"On the decompositions of infinite upper triangular matrices over rings" ResearchGate` | Related records, no direct target full text. |
| Ceramic | `"decompositions of infinite upper triangular matrices" "Hou"` | Irrelevant results. |
| Linkup | `"On the decompositions of infinite upper triangular matrices over rings" repository OR preprint OR manuscript -researchgate -tandfonline` | No target manuscript located. |
| Linkup | `"10.1080/03081087.2017.1376615" DeepDyve OR ReadCube OR Ingenta OR Scopus` | Generic provider information, no target text. |
| Ceramic | `"On the decompositions of infinite upper triangular matrices over rings" abstract` | Irrelevant results. |
| Linkup | `"Sums and products of two quadratic endomorphisms" published DOI` | Located the arXiv PDF and related de Seguins Pazzis works. |

## 3. Metadata and repository requests

All URLs below were public and required no credentials.  The saved responses are under `metadata/`; `fetch_metadata.py` records the exact request URLs and HTTP statuses in `metadata/fetch-log.json`.

### Hou--Li--Zheng

| Request | Outcome |
|---|---|
| `https://doi.org/10.1080/03081087.2017.1376615` | HTTP 302 to the Taylor & Francis full-text URL; no article text returned by the DOI service. |
| `https://api.crossref.org/works/10.1080%2F03081087.2017.1376615` | HTTP 200. Verified title, authors, volume 66, issue 9, pages 1917--1924, online 2017-09-14 and print 2018-09-02. Only a publisher PDF link was deposited. |
| `https://api.crossref.org/works/10.1080%2F03081087.2017.1376615/transform/application/x-bibtex` | HTTP 200; bibliographic BibTeX, no full text. |
| Crossref `query.title=On the decompositions of infinite upper triangular matrices over rings`, `rows=3` | Target metadata returned; no additional full-text location. |
| `https://api.openalex.org/works/https://doi.org/10.1080/03081087.2017.1376615` and `https://api.openalex.org/works/W2754991522?select=...` | HTTP 200. Abstract token index recovered; `is_oa=false`, `oa_status=closed`, `any_repository_has_fulltext=false`, `has_fulltext=false`, PDF/GROBID false, one DOI location with `pdf_url=null`. |
| `https://api.openalex.org/works?filter=cites:W2754991522` | Three citing works: *Products of unipotent matrices of index 2 over division rings* (2024), *Sums of Square-Zero Infinite Matrices Revisited* (2018/2019), and *Groups generated by matrices of finite order* (2025). Only Słowik was open and was read; the other two were closed in OpenAlex. |
| `https://api.semanticscholar.org/graph/v1/paper/DOI:10.1080/03081087.2017.1376615?fields=title,authors,abstract,openAccessPdf,externalIds,url,year,venue` | HTTP 200; `openAccessPdf.status=CLOSED`, empty PDF URL, `abstract=null` because the publisher elided it. |
| `https://pub.orcid.org/v3.0/0000-0002-3991-2344/works` | HTTP 200. Xin Hou's public ORCID list contains the target DOI, but only the DOI landing URL and no manuscript file. |
| arXiv API `search_query=ti:"On the decompositions of infinite upper triangular matrices over rings"`, `max_results=10` | HTTP 200, `<opensearch:totalResults>0</opensearch:totalResults>`. Saved as `metadata/arxiv-hou-title-query.xml`. |
| HAL API general query `q="10.1080/03081087.2017.1376615"` | HTTP 200, `numFound=0`. |
| HAL API `q=doiId_s:"10.1080/03081087.2017.1376615"` | HTTP 200, `numFound=0`. |
| HAL API `q=title_t:"On the decompositions of infinite upper triangular matrices over rings"` | HTTP 200, `numFound=0`. |
| zbMATH skill script `show 1395.15026 --full` | Record and DOI returned; title/source/summary unavailable through the API because of conflicting licences. Saved as `zbmath-1395.15026.txt`. |
| Local project search: `rg -n -i -l '1376615|On the decompositions of infinite upper triangular|Hou.{0,30}Li.{0,30}Zheng' .` (excluding VCS/swarm/scratch) | Only the task, previous reports, memory, and metadata logs; no local article full text. |

### de Seguins Pazzis and Słowik

| Request | Outcome |
|---|---|
| `https://arxiv.org/abs/2107.04273` | HTTP 200; abstract, version, 45-page comment, PDF/source links. |
| `https://arxiv.org/html/2107.04273v1` | HTTP 200; complete experimental HTML full text. |
| `https://arxiv.org/pdf/2107.04273` | HTTP 200; 45-page PDF downloaded, 368703 bytes. SHA-256 `ee8f6646ce7a5b8d04f53a46e76150068192c3d89786f824cea45d835a48565c`. Full text extracted and read. |
| zbMATH skill script `show arXiv:2107.04273 --full` and `show 1528.15002 --full` | Both resolve to Zbl 1528.15002 and DOI 10.1080/03081087.2021.1968332; summary withheld by licence. |
| Crossref `query.title=Sums and products of two quadratic endomorphisms of a countable-dimensional vector space`, then direct `https://api.crossref.org/works/10.1080%2F03081087.2021.1968332` | HTTP 200. Published title uses “pairs”; volume 70, issue 21, pages 6718--6752; online 2021-09-06, print 2022-12-20. |
| OpenAlex title search and `https://api.openalex.org/works/W3197490989?select=...` | HTTP 200. Links published DOI to arXiv:2107.04273; green OA through arXiv; HAL location also listed. |
| `https://hal.science/hal-03993036` and HAL API `q=halId_s:hal-03993036` | HTTP 200. Published-abstract metadata repeats “(potentially non-triangular, though)”; page says “Fichier non déposé” and API supplies no `fileMain_s`/`files_s`. |
| `https://link.springer.com/content/pdf/10.1007/s41980-018-0172-0.pdf` | HTTP 200; six-page open-access Słowik PDF downloaded, 373671 bytes. SHA-256 `d78a0604a8f13b37a11d4479985abecb9d0add10cc590804071c5b118ecc8e09`. Full text extracted and read. |
| `https://api.openalex.org/works/W2895432791?select=...` | HTTP 200; confirms hybrid OA, CC BY, and the Springer PDF location. |
| Semantic Scholar API for DOI 10.1007/s41980-018-0172-0 | HTTP 200; confirms the same open PDF and abstract. |
| `https://content.openalex.org/works/W2895432791.grobid-xml` | HTTP 401, API key required. Not needed: the publisher's open PDF was already obtained. No key was requested or invented. |

## 4. Access refusals and authentication walls

| Site and URL | Exact outcome and action taken |
|---|---|
| `https://www.tandfonline.com/doi/full/10.1080/03081087.2017.1376615` | Cloudflare human check; tool returned `permission_denied`. Stopped using the site; did not try its PDF/TDM links or another route around the check. |
| `https://zbmath.org/6916844` | Cloudflare human check; `permission_denied`. Stopped using the web page. The documented API record had already been saved. |
| `https://www.researchgate.net/search/publication?q=On%20the%20decompositions%20of%20infinite%20upper%20triangular%20matrices%20over%20rings` | CAPTCHA; `permission_denied`. Stopped using ResearchGate. |
| `https://www.deepdyve.com/search?query=10.1080%2F03081087.2017.1376615` | Cloudflare human check; `permission_denied`. Stopped using DeepDyve. |
| Scopus title-search URL `https://www.scopus.com/search/form.uri?display=basic&searchQuery=TITLE("On the decompositions of infinite upper triangular matrices over rings")` | HTTP 307 to Elsevier OAuth authorization. The redirect was not followed and no credentials were sought. |

Unpaywall was not queried because its API requires an email address and none was supplied; no placeholder or invented identity was used.  OpenAlex and Semantic Scholar independently reported the Hou--Li--Zheng article as closed.

## 5. Reproduction

From the project root:

```bash
bash .ultramath/smycqx4xq/m12/reproduce.sh
```

This is offline.  It regenerates and byte-compares both PDF text extractions, checks the PDF SHA-256 hashes, checks the saved metadata and verbatim quotes, proves the symbolic upper-triangular corner identity, and runs the exact modular projection examples over $\mathbb F_2,\mathbb F_3,\mathbb F_5$.  `fetch_metadata.py` is an optional network refresh of the safe public metadata only; it is not part of the offline reproduction and never contacts the blocked sites.
