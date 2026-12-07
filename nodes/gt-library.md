# gt-library — Ground-truth literature

## Statement

Build an indexed literature library spanning all eleven project topics, with lawful local copies and citations sufficient to locate sources. Identifiers are checked against arXiv export metadata and publisher pages where available.

## What was built

- `refs/README.md`: 160 indexed bibliography rows, grouped by the requested topic numbers.
- `refs/<source>/`: 144 source folders present in the shared checkout. I left folders owned by other workers untouched and indexed the ones not already covered by an arXiv ID or DOI row.
- `scratch/gt-library/`: arXiv query/download scripts and metadata manifests.

## How it was checked

The 22 papers in my retrieval batch were confirmed by arXiv export metadata (title, authors, DOI and journal reference where supplied); all yielded a source archive, PDF and `pdftotext` extraction. The shared-worker arXiv IDs were queried in batches of ten against `export.arxiv.org`; matching records were used to fill titles, authors, DOI and journal data. Metadata for non-arXiv sources is taken from the local first-page text where legible. The index labels locally unresolved DOI/arXiv fields rather than inferring them.

## Results

Rows per topic: 1: 10; 2: 12; 3: 19; 4: 3; 5: 11; 6: 3; 7: 43; 8: 12; 9: 29; 10: 12; 11: 6. Of the 160 rows, 31 remain unavailable locally; remaining entries include local PDFs, text, LaTeX sources, or metadata/webpage artifacts (some source folders contain partial forms only).

Most useful sources by stage:

- **Stage 1, sample and disorder model:** Ando–Fowler–Stern (2D scattering review), Das Sarma–Stern (quantum vs transport lifetime), Hwang–Das Sarma and the Sammon/Zudov/Shklovskii donor-correlation work; Efros and Chklovskii et al. for screening and incompressible regions; Chung et al. (2021, 2022) for current GaAs sample quality.
- **Stage 2, clean many-body physics:** Haldane (sphere/pseudopotentials and torus translations), Fano–Ortolani–Colombo and the Morf et al. ED gap study; Jain/Kamilla and Balram CF work; Bishara–Nayak, Peterson–Nayak and Sodemann–MacDonald for LL mixing; Feiguin et al. and Zaletel–Mong–Pollmann for cylinder DMRG; Teng–Dai–Fu (2024 preprint, published 2025) for neural wavefunctions.
- **Stage 3, disorder and transport:** Chalker–Coddington and Huckestein for localization, Dykhne–Ruzin and Hilke et al. for the semicircle relation, Simon–Halperin and HLR for the CF resistivity map, and Sheng et al. / Wan et al. for interacting disorder and mobility gaps.
- **Stage 4, trace comparison:** Chung et al., Villegas Rosales et al., Pan et al., Dean et al. and the measured-gap papers indexed under topic 10.

## Unresolved / failed

Thirty-one bibliography entries are still marked “not available locally.” These are mainly early papers/books with no arXiv deposit or sources for which I did not find a lawful open PDF in this pass; they retain their citation/DOI in the index. DOI was not recoverable from the available local record for 30 additional rows, and the index flags those cases. The index contains 129 explicit DOI identifiers; their DOI title metadata was resolved, and false/mismatched identifiers found during this check were corrected or removed. ArXiv metadata was checked for 87 indexed IDs. Some PDFs with poor first-page text extraction have author/title metadata that needs manual publisher-level verification before citation. Two shared folders have only webpage/metadata artifacts, and one is empty. The intended scope was roughly 80–150, but concurrent workers had added many more source folders, so the final index exceeds that range rather than omitting those shared references.

## Proposed dictionary entries

None.

## References fetched

The 22 papers downloaded directly for this node are the arXiv records listed in `scratch/gt-library/metadata.json`; the shared-worker bibliography additions are listed under the additional-reference section in `refs/README.md`.
