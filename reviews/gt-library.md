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


# Round 2
Reviewer: Claude Sonnet 5.5
Verdict: REJECT

Most of the round-1 list is fixed. The nine wrong titles are corrected, every folder on disk is indexed, and the five labels I asked about are now truthful. But the revision added new wrong rows of the same kind as round 1 issue 1, and part of round 1 issue 2 is still open. The round-1 rule is that a wrong, confident citation is the failure, so I cannot accept.

## Major issues

1. **Four rows added in the revision cite a different paper from the one in their folder.**
   Where: the "folder duplicate/alternate copy" rows at the end of `refs/README.md`. Each copies the citation of an indexed source instead of reading the folder.
   - `refs/jain-1996-study-cf-beyond-few-cond-mat-9607147`: the row cites "Composite Fermions in the Hilbert Space of the Lowest Electronic Landau Level", IJMPB 11, 2621, arXiv:cond-mat/9704031. The folder's PDF is "Study of composite fermions: Beyond few particle systems", cond-mat/9607147v2.
   - `refs/kamilla-1997-excitons-cf-cond-mat-9604023`: the row cites "Quantitative study of large composite-fermion systems", PRB 55, R4895. The folder's PDF is "Excitons of Composite Fermions", cond-mat/9604023 (PRB 54, 4873).
   - `refs/wan-2005-mobility-gap-thickness`: the row cites Das Sarma & Hwang, PRB 88, 035439 (2013), arXiv:1304.4668. The folder's PDF is Wan, Sheng, Rezayi, Yang, Bhatt & Haldane, "Mobility gap in fractional quantum Hall liquids: Effects of disorder and layer thickness".
   - `refs/pan-2003-cf-fqhe-cond-mat-0303429` is indexed twice with contradictory citations. The main row (Pan 2003, PRL 90, 016801) is right and matches the PDF. The duplicate row cites Pan et al. 2005 (PRL 95, 066808, cond-mat/0506623). The main row also writes the arXiv id as "arXiv:0303429", without "cond-mat/".
   - A related unverified link is `refs/kamilla-1997-beyond-few-cond-mat-9607147`. Its row cites PRB 55, R4895 (title "Quantitative study of large…") with "arXiv: none". The folder is arXiv cond-mat/9607147, titled "Study of composite fermions: Beyond few particle systems". arXiv lists no DOI or journal reference for that id, so nothing local or on arXiv shows the two are the same work. The row states the link without saying so.
   - Fix: take each duplicate row's citation from the folder's own first page. Alternatively delete the duplicate rows and state in one sentence that the duplicate folders hold the same paper. Mark the PRB 55, R4895 link as unconfirmed.

2. **The index still denies local copies that exist (round 1 issue 2, second half).**
   Check (2) asks that no row denies a local copy that exists. The folder-name comparison now passes: 144 on disk, 144 indexed. But four papers are marked "not available locally" in the main table while their PDFs are in `refs/` under other rows:
   - Morf & Halperin, PRB 33, 2221 (topic 2): `refs/morf-1986-disk-excitations`. The title page matches, but that row gives only "Morf et al. (1986) … publication details unresolved", filed under topic 10.
   - F. C. Zhang & Das Sarma, PRB 33, 2903 (topic 5): `refs/zhang-1986-excitation-gap`, which also has no details and is filed under topic 10.
   - Kalmeyer & Zhang, PRB 46, 9889 (topic 9): `refs/kalmeyer-1992-metallic-phase`, "unresolved" and filed under topic 7.
   - TKNN, PRL 49, 405 (topic 11): `refs/thouless-1982-tknn`, "unresolved", with an OCR-debris title.
   - Each paper therefore has two rows, one denying the copy and one with garbled bibliography. The "23 unavailable" count is inflated by these four.
   - Fix: merge each pair into one row with the full citation, the folder and the correct form.

3. **The provenance column is false for at least seven rows.**
   The column says "arXiv source/PDF (archive present; download origin not independently logged)", and the README says provenance is "unknown unless an arXiv source archive is present". For these folders there is no archive: only `source.pdf` and `source.txt`.
   - Five of them have "arXiv: none": `adachi-1985-gaas-algaas`, `codata-2018-constants`, `vurgaftman-2001-bandparameters`, `yu-cardona-2010-fundamentals-semiconductors` (a 793-page Springer book) and `dx-tutorial-2016-defects` (a Kobo preview).
   - The other two are `tutuc-2002-spin-polarization` and `snelling-1991-qw-gfactor` (Yugova 2007, physics/0610216).
   - Labelling commercial books and journal PDFs as arXiv-sourced hides the open question of how they were obtained. That question is the reason for the column, and round 1 listed it as unverified.
   - The label looks like a heuristic keyed on folder contents that is wrong for folders where `source.pdf` is the only file.
   - Fix: mark these rows "unknown", or give the real source.

4. **The node file's counts are wrong, and 11 rows contain raw MathML.**
   - The counts come from line-based regexes. 11 rows (Chung 2022, Zhao 2011, Ito, Pfau, Balram 2018 and 2020, Du 1994, Rezayi, Samkharadze, Yugova, Dean, Tutuc) have raw `<mml:math …>` XML in the title, and these rows wrap over several lines. A regex run on `refs/README.md` that counts lines misreads them.
   - Parsing whole rows, I get:

     | Count | Node file | Actual |
     |---|---|---|
     | rows | 169 | 169 |
     | distinct folders | 144 | 144 |
     | metadata/webpage-only | 2 | 2 |
     | "not available locally" | 23 | 24 (the Pfau row is split) |
     | rows without a DOI | 40 | 31 |
     | rows with an arXiv id | 93 | about 100 (99 by a strict `cond-mat/NNNNNNN` or `YYMM.NNNNN` pattern, plus the malformed Pan row) |

   - The wrapped rows also break the markdown table, and a reader sees XML where the title should be.
   - The header separator rows have 7 columns for 6 header cells in the first table, and the second table's header lists 5 columns for 6 cells per row.
   - Fix: strip the MathML (use "ν = 5/2" or similar), recompute the counts from whole rows, and correct the table headers.

## Minor issues and nits

- **Bibliographic completeness (round 1 issue 4):**
  - 27 rows (down from 47) still say "local source record; publication details unresolved". Each says so plainly, so none is misleading about its status.
  - Several still carry OCR-debris titles: "gauge" (Laughlin 1981), "homotopy" (Avron 1983), "merized ground state…" (Thouless), "1242 J. P. HOBSON AND I. H. KHAN…" (Kohn), "Rapid Communications corrections…" (Haldane 1985), "…quantiitri Hall effect Surface Science Division…" (Girvin), "…Vadirn Kalmeyer and Shou-Cheng Zhang", "…A. L. ~ f r o s". For a reference index, these rows identify nothing useful.
  - For the well-known papers (Girvin–MacDonald–Platzman, Laughlin 1981, Niu–Thouless–Wu, Kohn 1961, Haldane 1985, Kalmeyer–Zhang) the lookup is trivial.
  - On its own this would not be a reject reason. The author states the limit.
- **Row use text:** the use text of Haldane–Rezayi ("Spin-singlet model state…") and Balram 2015 ("LL-mixing influence on second-LL states") still describes the old wrong title. Both papers are about something else (finite-size studies; graphene).
- **Hussain row:** the title is the dataset's but the DOI is the paper's (Crossref returns an empty title for it). The row says "dataset not downloaded", which is honest. Say plainly that it lists the paper.
- **Form column:** "pdftotext" is claimed for `sammon-2018-mobility` and `simon-1993-response` but no `.txt` exists in either folder.
- **Folder names:** the DX folder name (`dx-tutorial-2016`) and the Snelling folder (`snelling-1991`, Yugova 2007) are still wrong; the rows now say so correctly.
- **Round-1 nits (not fixed):** CODATA authors are "Codata et al." instead of Tiesinga et al.; the Bonesteel year is 1994 against the PRB 51 issue year 1995; Bhatt–Ippoliti and Gattu lack volume and pages.

## Checked

- **Round 1 issue 1, nine wrong titles: resolved.**
  - All 138 DOIs in the index were re-queried against Crossref (`scratch/review-gt-library/r2/doi2.py`, 0.8 s pause per call). 131 resolved on the first pass and 7 returned HTTP 429. I re-queried those 7 by hand after a pause (Du 1994, Geraedts, Hastings–Michalakis 2015, Hussain, Schweitzer–Markoš, Villegas Rosales 2022, Wang–Cooper–Halperin–Stern). The Crossref record agrees with the index for each of them.
  - Title ratio is ≥ 0.85 for every row except those carrying raw MathML (all resolve once markup is stripped; the 11 rows are listed above).
  - Volume, first page, first author and year also agree, except the known nits: Bonesteel year 1995, Weiße, d'Ambrumenil, García and Středa diacritics, CODATA authors, Bhatt–Ippoliti volume, Gattu volume and page.
  - This covers far more than the 20 randomly chosen rows asked for. The nine round-1 DOIs (Haldane–Rezayi, Balram 2015, Sammon, Simon–Halperin, Slevin–Ohtsuki, Dean, Economou–Soukoulis, Lopez–Fradkin, Haldane 1985) all carry the correct titles now.
- **Round 1 issue 2 (folders vs index).**
  - `parse2.py` joins wrapped rows and compares them with `ls refs/`: 144 directories on disk, 144 distinct folders in the index, none missing either way. One folder (`pan-2003-…`) has two rows. No row with a folder is marked "not available".
  - The remaining problem is that four papers have a local copy under another row (issue 2 above).
  - Huckestein, Pan 2003, Simon–Halperin 1993, Slevin–Ohtsuki, Dean, Sammon and Park now point to their folders with arXiv ids.
- **Round 1 issue 3 (labels):**
  - DX-centres is now "Physics of DX Centers in GaAs Alloys, Solid State Phenomena 10, Trans Tech Publications (1990; 16-page front-matter/foreword sample, not full text)".
  - Hussain is now "PNAS Nexus paper; dataset not downloaded".
  - The Snelling folder now cites Yugova et al., PRB 75, 245302 (2007).
  - Hu 1996 is "[citation unresolved: local folder contains only an APS Cloudflare challenge]".
  - Ioffe is "Ioffe NSM, AlGaAs and GaAs materials webpages".
  - All five are truthful. The provenance column on DX and Yugova is false (issue 3).
- **Content of the new rows' folders.** `check2.py` extracts page 1–2 text of each folder's PDF (or the text/XML where there is no PDF) and tests the row title's words and arXiv id against it. It flagged the Jain, Pan and Wan rows. I looked at the PDF title pages of all four rows in issue 1 and of `kamilla-1996-excitons`, `kamilla-1997-beyond-few` and `jain-1996-study-of`.
- **Round 1 issue 5 (counts):** computed from whole rows in `parse2.py`, see the table in issue 4. 169, 144 and 2 are right; 23, 40 and 93 are not.
- **arXiv:** `export.arxiv.org` queried for cond-mat/9607147, 9604023 and 9704031: titles and DOIs as stated in issue 1 (9607147 has no DOI or journal reference).
- **Not done:** I did not re-run the round-1 arXiv check on all ids. The ids of the rows I flagged are the only ones re-queried. I did not judge the lawfulness of any copy. Provenance is not established by the index.
- Scratch: `scratch/review-gt-library/r2/` (`parse2.py`, `doi2.py`, `crossref2.json`, `check2.py`, `rows2.json`).
