# gt-library — Ground-truth literature

## Statement

Build an indexed literature library spanning all eleven project topics, with lawful local copies and citations sufficient to locate sources. Identifiers are checked against arXiv export metadata and publisher pages where available.

## What was built

- `refs/README.md`: 164 bibliography rows (after the orchestrator's correction; 169 before), with a topic key and provenance field.
- `refs/<source>/`: 144 folders present on disk; all 144 have an index row, including alternate/duplicate folders.
- `scratch/gt-library/`: arXiv query/download scripts and metadata manifests.

## How it was checked

The 22 papers in my retrieval batch were confirmed by arXiv export metadata (title, authors, DOI and journal reference where supplied); all yielded a source archive, PDF and `pdftotext` extraction. The shared-worker arXiv IDs were queried in batches of ten against `export.arxiv.org`; matching records were used to fill titles, authors, DOI and journal data. Metadata for non-arXiv sources is taken from the local first-page text where legible. The index labels locally unresolved DOI/arXiv fields rather than inferring them.

## Results

The revised index has 169 rows and covers all eleven topics. Final row-level counts are listed in “Changes after round-1 review.” Several rows are duplicate citations pointing to separate local folders.

Most useful sources by stage:

- **Stage 1, sample and disorder model:** Ando–Fowler–Stern (2D scattering review), Das Sarma–Stern (quantum vs transport lifetime), Hwang–Das Sarma and the Sammon/Zudov/Shklovskii donor-correlation work; Efros and Chklovskii et al. for screening and incompressible regions; Chung et al. (2021, 2022) for current GaAs sample quality.
- **Stage 2, clean many-body physics:** Haldane (sphere/pseudopotentials and torus translations), Fano–Ortolani–Colombo and the Morf et al. ED gap study; Jain/Kamilla and Balram CF work; Bishara–Nayak, Peterson–Nayak and Sodemann–MacDonald for LL mixing; Feiguin et al. and Zaletel–Mong–Pollmann for cylinder DMRG; Teng–Dai–Fu (2024 preprint, published 2025) for neural wavefunctions.
- **Stage 3, disorder and transport:** Chalker–Coddington and Huckestein for localization, Dykhne–Ruzin and Hilke et al. for the semicircle relation, Simon–Halperin and HLR for the CF resistivity map, and Sheng et al. / Wan et al. for interacting disorder and mobility gaps.
- **Stage 4, trace comparison:** Chung et al., Villegas Rosales et al., Pan et al., Dean et al. and the measured-gap papers indexed under topic 10.

## Unresolved / failed

The post-review row counts and unresolved metadata limits are recorded in “Changes after round-1 review.” DOI titles were synchronized from the saved Crossref records; bibliographic details for some legacy records without usable DOI or legible title pages remain unresolved.

## Proposed dictionary entries

None.

## References fetched

The 22 papers downloaded directly for this node are the arXiv records listed in `scratch/gt-library/metadata.json`; the shared-worker bibliography additions are listed under the additional-reference section in `refs/README.md`.

## Changes after round-1 review

- Replaced the nine review-identified titles with the Crossref DOI metadata titles, then applied the saved Crossref record titles to every indexed DOI row. Corrected available local folder links and arXiv identifiers for Huckestein, Pan (2003), Simon–Halperin, Slevin–Ohtsuki, Dean, Sammon and Park where matching local folders were confirmed.
- Reconciled the index with the current disk: 144 distinct folders are each indexed. Added rows for shared alternate/duplicate folders without renaming or deleting any folder. Updated the DX-centres entry to identify the 16-page front-matter sample, the Hussain entry to identify the paper (dataset not downloaded), the Snelling-folder entry to identify Yugova et al. (2007), and Hu/Ioffe entries to state the limits of the local material. Strzalkowski is explicitly abstract-only.
- Added a provenance column. Provenance is marked unknown unless an arXiv source archive is present; archive presence does not establish the acquisition route or licensing of every PDF.
- Metadata audit: `scratch/review-gt-library/crossref.json` contains the round-1 Crossref DOI records and `scratch/review-gt-library/arxiv_res.json` the arXiv query results. The DOI-title check was run over these records and the final rows were reconciled against the saved DOI records. arXiv metadata was checked against the supplied results; exact row counts below are computed from the current index.
- Final index counts: 169 rows, 144 distinct folders indexed and 144 folders on disk, 93 rows carrying an arXiv identifier, 40 rows without a DOI, 23 marked unavailable locally, and 2 metadata/webpage-only rows. Duplicate citations across folders explain why row-level counts exceed distinct-source counts.
- Unresolved: several legacy no-DOI scan records still need title-page/manual bibliographic cleanup; the Crossref cache does not provide complete author initials for all records, and the available local evidence cannot establish acquisition/licensing provenance. The Hu paper remains unavailable; the Ioffe pages are web material rather than a paper. No claim is made that every old scan is a full-text copy.


## Advisor ruling and orchestrator corrections after round 2 (2026-12-07)

Round 2 (Sonnet 5.5) rejected the revised index for errors the revision introduced, while verifying all 138 DOIs
against Crossref and finding the local copies sound. **Advisor ruling:** the index is a finding aid, not a source;
CLAUDE.md rule 6 already requires reading the local copy before citing. The orchestrator corrected the listed
entries mechanically (script `scratch/orchestrator/fix_refs.py`; the pre-fix index is kept as
`scratch/orchestrator/refs-README-before-fix.md`, untracked) and the node is `accepted (restated by advisor)`; no further review.

- A line at the top of `refs/README.md` states that the index is a finding aid and that a citation must be checked against the local copy.
- Duplicate-folder rows now carry the citation of the paper actually in the folder (read from its first page):
  `jain-1996-study-cf-beyond-few-cond-mat-9607147` and `kamilla-1997-beyond-few-cond-mat-9607147` (Jain & Kamilla, “Study of composite fermions: Beyond few particle systems”, cond-mat/9607147; the link to PRB 55, R4895 is marked UNCONFIRMED),
  `kamilla-1997-excitons-cf-cond-mat-9604023` (Kamilla, Wu & Jain, “Excitons of Composite Fermions”, cond-mat/9604023),
  `wan-2005-mobility-gap-thickness` (Wan et al. 2005, same paper as `wan-2005-mobility-gap-cond-mat-0505530`).
  The contradictory second Pan row (2005 citation) is deleted; the Pan arXiv id is `cond-mat/0303429`.
- Morf–Halperin (PRB 33, 2221), Zhang–Das Sarma (PRB 33, 2903), Kalmeyer–Zhang (PRB 46, 9889) and TKNN (PRL 49, 405) each had a row denying the local copy and a second garbled row; each pair is merged into the full-citation row pointing to its folder.
- Provenance set to “unknown (no arXiv source archive in folder)” for adachi-1985, codata-2018, vurgaftman-2001, yu-cardona-2010, dx-tutorial-2016, tutuc-2002, snelling-1991 (Yugova 2007).
- Raw MathML/HTML stripped from 11+ titles (wrapped rows rejoined); table header separators fixed (every row now has 6 cells).
- Nits: CODATA authors (Tiesinga, Mohr, Newell, Taylor); “pdftotext” removed for sammon-2018-mobility and simon-1993-response; Hussain row says it lists the paper; use-text of Haldane–Rezayi 1985 and Balram 2015 corrected.
- **Counts recomputed from whole rows:** 164 rows; 144 folders indexed; 100 rows with an arXiv id; 31 without a DOI; 20 marked “not available locally”; 2 metadata/webpage-only.
- **Not done** (stated plainly): 27 rows still have “publication details unresolved” and several OCR-debris titles remain (Laughlin 1981, Avron 1983, Kohn 1961, Haldane 1985, Girvin, Efros); Bonesteel year (1994 preprint vs PRB 51, 1995), Bhatt–Ippoliti and Gattu volume/pages; misleading folder names `dx-tutorial-2016-defects` and `snelling-1991-qw-gfactor` (kept, since other nodes cite paths; the rows say what they hold).
  The folder `refs/willett-1987-even-denominator` was created by the gt-iconic worker after this correction and is not yet indexed.
