# Review of gt-library — round 1
Reviewer: Claude Sonnet 5.5
Verdict: FIX NEEDED

The folders are in good shape: every indexed local copy I opened is the paper it is named for, and all 86 arXiv ids and 128 of 129 DOIs resolve. The index text is the weak part. Several rows carry confident, wrong titles or availability statements, and the counts in the node file are not exact. The fixes are editorial: no new fetching is needed beyond one or two sources.

## Major issues

1. **Wrong titles attached to correct DOIs (all in rows marked "not available locally", plus two rows with local files).**
   Where: `refs/README.md`, the rows for the DOIs below. I compared each DOI's Crossref record (title, authors, volume, pages) with the index text. The authors, journal, volume and page numbers match. The quoted title is a different paper's title or an invention, so a reader would cite or look for a paper that does not exist.
   - PRL 54, 237 (1985), Haldane & Rezayi. The row says "Spin-singlet wave function for the fractional quantum Hall effect". Crossref: "Finite-Size Studies of the Incompressible State of the Fractionally Quantized Hall Effect and its Excitations".
   - PRB 92, 075410 (2015), Balram et al. The row says "FQHE in the second Landau level: The role of Landau-level mixing". Crossref: "Fractional quantum Hall effect in graphene: Quantitative comparison between theory and experiment". The row's stated use (topic 5, LL mixing) is therefore wrong.
   - Phys. Rev. Materials 2, 064604 (2018), Sammon–Zudov–Shklovskii. The row says "Dopant correlations and mobility of modulation-doped…". Crossref: "Mobility and quantum mobility of modern GaAs/AlGaAs heterostructures".
   - PRB 48, 17368 (1993), Simon–Halperin. The row says "Composite fermion representation for the compressible states…". Crossref: "Finite-wave-vector electromagnetic response of fractional quantized Hall states".
   - PRB 80, 041304 (2009), Slevin–Ohtsuki. The row says "Corrections to scaling at the integer quantum Hall transition". Crossref: "Critical exponent for the quantum Hall transition".
   - PRL 100, 146803 (2008), Dean et al. The row says "Multicomponent FQH states in the second Landau level". Crossref: "Intrinsic Gap of the ν=5/2 Fractional Quantum Hall State".
   - PRL 46, 618 (1981), Economou–Soukoulis. The row says "Static Conductivity and the Anderson Transition in Two Dimensions". Crossref: "Static Conductance and Scaling Theory of Localization in One Dimension".
   - PRB 44, 5246 (1991), Lopez–Fradkin (local PDF present). The row says "Fermionic Chern-Simons theory for the FQHE". The title page of the local PDF reads "Fractional quantum Hall effect and Chern-Simons gauge theories".
   - PRL 55, 2095 (1985), Haldane (local PDF present). The row says "…symmetries of Landau levels". The title page reads "Many-Particle Translational Symmetries of Two-Dimensional Electrons at Rational Landau-Level Filling".
   - The node file says "false/mismatched identifiers found during this check were corrected or removed". At least these nine remain.
   - Fix: take title, authors and journal data for every row from the Crossref or arXiv record, not from memory. The script I used (`scratch/review-gt-library/doi.py`) shows how. Re-run it and clear every row it flags.

2. **The index contradicts the disk: seven rows say "not available locally" or "arXiv: none" while the file is in `refs/`; 15 folders are not indexed.**
   - Index rows with folder `—` and "not available locally", where a local arXiv PDF exists in a folder the index never mentions:
     - Huckestein, RMP 67, 357. The row says "arXiv: none", but `refs/huckestein-1995-scaling-iqhe-cond-mat-9501106` holds arXiv:cond-mat/9501106.
     - Pan et al., PRL 90, 016801. The row says "arXiv: none", but `refs/pan-2003-cf-fqhe-cond-mat-0303429` holds cond-mat/0303429.
     - Simon–Halperin 1993: `refs/simon-1993-response-cond-mat-9307048`.
     - Slevin–Ohtsuki 2009: `refs/slevin-2009-qh-exponent-0905.1163`.
     - Dean 2008: `refs/dean-2008-intrinsic-gap-5-2-0801.3312`.
     - Sammon 2018: `refs/sammon-2018-mobility-1804.06936`.
     - Park–Meskini–Jain: the row has arXiv:cond-mat/9910277 and folder `—`, but `refs/park-1999-activation-gaps-*` exists.
   - The 144 folders on disk contain 15 that no row points to. Seven are the folders above. Eight are duplicates of an indexed folder (bishara-the-effect, jain-1996-study-cf-beyond, jain-1997-cf-hilbert-space, kamilla-1997-excitons-cf, park-1999-…-thickness, sheng-2003-mobility-gap-collapse, wan-2005-mobility-gap-thickness, zaletel-2013-…).
   - Only 129 distinct folders are indexed, not 144 as the node file implies. Check (d) of the task fails for these rows: an available source is labelled unavailable with a wrong identifier.
   - The node file also names Huckestein as a stage-3 source while the index says it is unavailable.
   - Fix: point each of those rows at its folder, with the correct "Form" and the arXiv id. Delete or index the duplicates.

3. **Rows with no usable source are labelled correctly, but two rows present a different object from the one cited, and one shows a 16-page excerpt as a PDF of a book.**
   - `refs/dx-tutorial-2016-defects`:
     - The row says J. C. Bourgoin (ed.), World Scientific (1989), form "PDF, pdftotext".
     - The PDF is 16 pages: front matter and foreword of "Physics of DX Centers in GaAs Alloys", Trans Tech Publications, Solid State Phenomena vol. 10, © 1990, a Kobo preview.
     - The publisher and year in the row are wrong, and the row does not say it is a front-matter sample.
     - The folder name ("tutorial-2016") is also wrong.
   - `refs/hussain-2025-711-pnasnexus`:
     - The row cites the Zenodo dataset 10.5281/zenodo.16236507, which does resolve.
     - The folder holds the PNAS Nexus paper full text (PMC12366788), not the dataset. The row should list the paper (DOI 10.1093/pnasnexus/pgaf254) and say the dataset was not downloaded.
   - `refs/snelling-1991-qw-gfactor`:
     - The folder, and the year "1991", name a paper that is not the content.
     - The file is Yugova et al., PRB 75, 245302 (2007); the row's authors and DOI are correct, but the year and folder name are not.
   - `refs/hu-1996-resonant-polaron`:
     - The only content is an APS Cloudflare "Checking your browser" page.
     - The row is correctly marked "metadata / webpage only", but its citation is "Hu et al. (1996), 'resonant polaron'", which identifies nothing.
     - Either find the paper or drop the row.
   - `refs/ioffe-nsm-algaas` is two Ioffe NSM web pages. It is correctly marked webpage-only, but the citation is "Ioffe et al. (), 'algaas'".

4. **Bibliographic data are missing or garbled in 47 of 160 rows (29%).**
   - Each of these rows says "local source record; publication details unresolved", with no journal, volume or page.
   - Several titles are OCR debris from the first page:
     - Thouless 1982: "merized ground state for arbitrary values of M R. Sugar, N. Andrei…".
     - Kohn 1961: "1242 J. P. HOBSON AND I. H. KHAN clearly dependent on…".
     - Haldane 1985-periodic: "Rapid Communications corrections unless requested by the author".
     - Others: "homotopy", "gauge", "resonant polaron", "algaas".
     - Others still carry author names or affiliations inside the title: "…quantum Hall regime D. B. Chklovskii", "…Vadirn Kalmeyer and Shou-Cheng Zhang", "…Niu, D. J. Thouless,* and Yong-Shi Wu t".
   - Most of these have a DOI that Crossref could supply. The node file says some metadata "needs manual publisher-level verification before citation"; that is true but is not a statement of completeness.
   - For the task's requirement of "correct bibliographic data", the library fails for about a third of its rows. The rows are not wrong, just unusable as citations.
   - Fix: complete these rows from Crossref (author, title, journal, volume, pages, year). Where there is no DOI, use the paper's own first page.

5. **Counts in the node file are not accurate, and the node file is silent on the points above.**
   - 160 rows ✓.
   - 31 "not available" ✓. All 31 have folder `—`.
   - 22 fetched ✓. `scratch/gt-library/metadata.json` has 22 ids, each present on disk and in the index.
   - 144 folders on disk ✓, but only 129 are indexed (issue 2). The node file writes "144 source folders present" as if all were indexed.
   - "30 without DOI" is wrong: 31 rows have no DOI (129 with + 31 without = 160). One of them (`jain-1996-study-of`) says "DOI: not assigned" rather than "not identified"; that may be the reason for 30.
   - "ArXiv metadata was checked for 87 indexed IDs": I count 86 rows with an arXiv id. They are the same 86 as in my check, with three ids used by two rows each.
   - The node file also says "129 explicit DOI identifiers; their DOI title metadata was resolved". That is not what the data show: about 12 resolve to a different title than the one in the row (issue 1).
   - Fix: restate the counts after the corrections above, and add the missing facts to "Unresolved / failed".

## Minor issues and nits

- The topic column is numbered 1–11 but the README never says what the numbers mean. Rows from the second half of the table (the added shared-worker references) carry boilerplate use text. "GaAs growth, disorder and scattering" appears on 34 rows, including Balram's CF papers, Fukui's Chern numbers, Wang–Cooper–Halperin–Stern and Zhao's crystallization paper. 15 more rows say "use equations/results extracted in local PDF; note conventions before comparison". Topic 7 (43 rows) is a catch-all. Add a topic key and fix the obvious misfiles.
- No provenance column: nothing records where each PDF came from. The README says only "lawful open copy". Many paywalled 1980s–1990s PRL/PRB pages are scans, and there is a full 793-page copy of Yu–Cardona, 4th ed. (Springer). I cannot judge lawfulness from the disk, so I record this as unverified. A source URL per row, or per folder in a one-line note, would settle it.
- Local files that are not what "Form" implies:
  - Huang 2024 and Hussain 2025 are Europe PMC XML and text, not PDF. "pdftotext" is a loose label.
  - `strzalkowski-1976-gaas-dielectric` is an abstract-only stub, correctly marked "pdftotext" but not "abstract only"; its own `abstract.txt` says "This is not a full-text copy".
- `refs/kohn-1961-cyclotron/paper.pdf` begins on page 1242 with the tail of the Hobson–Khan paper that precedes Kohn's on the same page; the Kohn paper is in the file. Not a defect, but it explains the garbled row title.
- Published titles that differ from the arXiv title, which the row follows (Teng et al. → "Solving the fractional quantum Hall problem with self-attention neural network"; Villegas Rosales 2022 → "Composite fermion mass: Experimental measurements in ultrahigh-quality…"; Nakamura). Add the published title or note the difference.
- Year mismatches against Crossref's issue year: Bonesteel (1994 arXiv vs PRB 51 published 1995), Bachmann–De Roeck–Fraas–Lange (2020 vs 2021), Bachmann et al. rational indices (2020 vs 2021), CODATA (2018 recommended values, published 2021, authors listed as "Codata et al." instead of Tiesinga, Mohr, Newell, Taylor). `jain-2020-thirty-years`' DOI 10.1142/11751 is the book's DOI, not the chapter's; say so.
- Author-name diacritics (Weiße, d'Ambrumenil, García, Středa) differ from Crossref; harmless.
- Coverage is otherwise adequate against the wave brief: all eleven topics are represented, including transport (Dykhne, Dykhne–Ruzin, Simon–Halperin, semicircle, Hilke, Ruzin–Feng, Sheng/Wan with Chern numbers, Chalker–Coddington as an unavailable entry) and recent work (Chung 2021/2022, Teng 2024, Huang 2024, Gattu 2025, Hussain 2025, Nakamura 2020). Notable classics are unavailable: Laughlin 1983, Jain 1989, Willett 1987, Halperin 1984, Morf–Halperin 1986, Haldane–Rezayi. The index says so plainly.
- The node file describes the "not available locally" rows as "mainly early papers/books"; at least six of them are on arXiv and on disk (issue 2).

## Checked

- **Index parse.** `scratch/review-gt-library/parse.py`: 160 rows, topic counts match the node file (10, 12, 19, 3, 11, 3, 43, 12, 29, 12, 6); 129 rows with a folder (all 129 exist on disk, no duplicates); 31 "not available" rows, all with folder `—`; 2 "metadata / webpage only".
- **Content of every indexed folder (129).** `check.py` extracts the first two pages of the first PDF (or the text/XML where there is none) and counts the title words from the row. All 129 pass at ≥ 60% word overlap except 7 flagged, all inspected by hand: five are scanned PDFs without text (Chklovskii 1992, Avron–Seiler–Simon 1983, Laughlin 1981, Lopez–Fradkin 1991, Haldane 1985); I looked at the rendered title pages and each is the right paper. The other two are the Cloudflare page (Hu 1996) and the Strzalkowski abstract stub. No cookie wall, bot-check page or wrong paper is passed off as a full copy, apart from the 16-page DX excerpt (issue 3).
  - Further by-eye title pages: Avron 1983, Chklovskii 1992, Laughlin 1981, Haldane 1985, Lopez 1991, Kohn 1961, Thouless 1982, Yugova (Snelling folder), Dean, Sammon, Simon 1993, Slevin, Huckestein, Pan 2003, Park 1999, Sheng 2003, Wan 2005 (via first-page text).
  - The "Form" column was also compared with the file listing: every row that claims a PDF has one; no row claims a LaTeX source or pdftotext that is not there.
- **arXiv ids.** `ax.py`: all 86 rows with an arXiv id queried against `export.arxiv.org` (20 ids per request, 3 s pause). All 86 exist. Titles match at ratio ≥ 0.85 and first authors match; one DOI cross-check (arXiv-supplied DOI vs the row's) found no disagreement. The one flag (Weiße) is a diacritic.
- **DOIs.** `doi.py`: all 129 DOIs sent to the Crossref works API. 128 resolve; the Zenodo dataset DOI resolves through doi.org (200, `zenodo.org/records/16236508`) and DataCite. Title, year and first author compared with the row. About 25 flags; after inspecting each, the substantive ones are listed in issue 1 and the minor ones above.
- **Counts.** 160 rows ✓; 31 unavailable ✓; 144 folders on disk ✓ (129 indexed); 22 fetched ✓ (ids in `scratch/gt-library/metadata.json`, all on disk and in the index); DOI-less rows 31 (node: 30); arXiv rows 86 (node: 87); DOI rows 129 ✓.
- **Not done.** I did not fetch new papers. I could not check how each local PDF was obtained or whether each copy is lawful. I did not read the content of the 22 retrieved papers beyond their title pages and extracted text.
- Scratch files: `scratch/review-gt-library/` (scripts, parsed rows, Crossref and arXiv results, a few rendered pages).
