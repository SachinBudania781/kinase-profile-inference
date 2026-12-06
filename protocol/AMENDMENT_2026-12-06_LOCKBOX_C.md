# Amendment 2026-12-06: Lockbox C eligibility and design (Part 2)

**Status.** Written on 2026-12-06 (IST), before any Lockbox C file was downloaded and before any model was run on any Lockbox C candidate. It applies to **Lockbox C only**. The registered text (`OSF_preregistration.md`), Lockbox A, Lockbox B, the frozen code (tag `freeze-2026-11-24`) and `ERRATA_2026-12.md` are not edited. This file is committed to GitHub before any Lockbox C file is downloaded, and it is registered on OSF with Part 2 (target 15 Dec 2026).

**Unchanged for Lockbox C:** the five models and XGBoost reference, the response scale (`log10(IC50_variant / IC50_reference)`), the censoring convention (section 5.2), the episode definition (5.3), residue folds (seed 20261112), the gain metric and the residue-site bootstrap (7.3), the win/tie rule, T1 to T4 (section 8), the failure handling (10.1) and the run-once protocol (10.4).

## 1. Why this amendment exists

Lockbox B criterion C1 asked for IC50 values in a table of the paper's own text. A search on 2026-12-06 pooled 5,190 open-access papers from Europe PMC (kinase, mutation, inhibitor and potency terms in title or abstract) and parsed about 1,400 of the best-ranked full texts table by table. Under the Lockbox B rules it found one new in-text panel (Mologni 2015, ALK) and a second (Nakazawa 2025, FLT3) that needs the 3-inhibitor change below. Most mutant-by-inhibitor potency data sit in supplementary files or deposited datasets, as section 2 item 7 of the registration already said. Widening where the numbers may sit, before any such file is opened, widens the pool without letting results steer which panels enter.

## 2. Criteria for Lockbox C

| # | Criterion | Change from Lockbox B (section 4.4) |
| --- | --- | --- |
| C1 | Open-access full text. Each IC50 (or GI50 or EC50) is stated as a number in one of: the paper's own table; a supplementary table or source-data file in machine-readable form (xlsx, csv, or a PDF table with selectable text); a public dataset (figshare, Zenodo and similar) that the paper names as the data of that table or figure. | **Widened.** Not allowed: values read off a figure, heat-map image or dose-response curve; compiled review tables; values obtained from authors on request. |
| C2 | Not one of the 59 archive folders, not a Lockbox A or B source, not a development stress test. Checked by source DOI and by variant-name search. | Unchanged. Now explicit about stress tests (Lee2026_EGFR, Oh2026_ALK, Jung2025_ABL1, Chakraborty2024_SRC). |
| C3 | One kinase gene (fusion backgrounds of one gene allowed). A **reference row** in the same table or file: wild type, or the construct the authors declare as their reference (for example JAK2 V617F, FLT3-ITD), named in `study.json`; every variant is scaled by it. At least 8 variants with every inhibitor measured. **At least 3 inhibitors.** One assay. | **Changed:** reference may be the declared reference construct; 3 inhibitors allowed. A 3-inhibitor panel gives k = 2 only (as Abadie in Lockbox A); 4 or more give k = 2 and 3. Where a source reports more than one condition (for example with and without IL-3), the condition used is the one the source calls primary, else the one with the most complete variant-by-inhibitor grid, chosen from the file layout and recorded in `study.json` before the build. |
| C4 | Same response scale and censoring convention as Lockbox A (`>x` lower bound, `<x` upper bound). Where a source gives a confidence interval, the point estimate is used. | Interval sentence added. |
| C5 | Descriptive similarity to Lockbox A (`lockbox_similarity.py`, six metrics). | **Now descriptive only.** No panel is excluded for failing it. (For Lockbox B the keep decision was made after the metrics were seen; here it is fixed in advance.) |
| C6 | Provenance. For every source file: URL or DOI, retrieval date, file name, SHA-256 of the original. The original stays unmodified in `LockboxC_Data/raw/`. The panel is built from it by script (or by hand with cell references kept, as in Lockbox B). | New. |
| C7 | Mechanical inclusion. Every candidate in section 3 that passes C1 to C4 and C6 is admitted. No panel is added or dropped after any model has run on any Lockbox C panel. No candidate is added after 12 Dec 2026. | New. |

Site rule for compound mutants (as in Lockbox B): the first-listed position, except where several compound mutants share a background mutation, then the position of the added mutation. The rule used is written in each panel's spec before it is built.

## 3. Candidate registry (frozen today; no supplementary file has been opened)

**In the paper's own table (read for structure on 2026-12-06):**

| Source | Kinase | Structure | Reference |
| --- | --- | --- | --- |
| Mologni 2015, Oncotarget, doi 10.18632/oncotarget.3122, Table 2 | ALK (NPM-ALK, Ba/F3) | wild-type row + 8 variants (G1128S, C1156F, I1171N, I1171T, F1174I, N1178H, E1210K, C1156F/D1203N) x 6 inhibitors (ASP3026, brigatinib, alectinib, crizotinib, ceritinib, lorlatinib); exact values | wild type |
| Nakazawa 2025, OncoTargets and Therapy, doi 10.2147/OTT.S479519, Table 1 | FLT3 (Ba/F3) | 31 variants x 3 inhibitors (gilteritinib, quizartinib, midostaurin); IC50 with 95% CI, exact values; about 18 sites by first-listed position | FLT3-ITD (authors' reference standard; no wild-type row) |

**Numbers expected in a file (structure below is from the paper text only; to be confirmed when the file is opened):**

| Source | Kinase | File | Expected structure |
| --- | --- | --- | --- |
| Kesarwani 2015, Sci Rep, doi 10.1038/srep14538 | JAK2 | Supplementary Table 1 in `srep14538-s1.pdf` | 40 variants in JAK2-V617F; ruxolitinib plus AZD1480, CYT-387, lestaurtinib, fedratinib; IC50 normalised to V617F; Ba/F3; conditions with and without IL-3 |
| Tangpeerachaikul 2025, Mol Cancer Ther, doi 10.1158/1535-7163.MCT-25-0025 | ROS1 | `mct-25-0025_supplementary_table_s4_suppst4.xlsx` (S4, potency against resistant clones) | resistant Ba/F3 CD74-ROS1 clones x TKIs; counts unknown |
| Mizuno 2023, Mol Cancer Ther, doi 10.1158/1535-7163.MCT-22-0302 | MAP2K1 | `mct-22-0302_supplementary_tables_suppst.xlsx` (S1 to S9; drug sensitivity in S5 and S6) | variants x MEK inhibitors in more than one cell system; counts unknown |
| Thawani 2024, npj Precis Oncol, doi 10.1038/s41698-024-00663-1 | ROS1 | figshare dataset 10.6084/m9.figshare.26166898 named in the paper's data statement, plus the supplement PDF | Ba/F3 ROS1 mutants x several TKIs; counts unknown. The paper has an Author Correction (doi 10.1038/s41698-024-00676-w), to be read before the data are used |
| Oiki 2025, Cells, doi 10.3390/cells14171386 | EGFR (uncommon mutations) | `cells-14-01386-s001.zip` | 8 TKIs named in the text; mutation count unknown |
| Lin 2024, Cancer Discovery, doi 10.1158/2159-8290.CD-24-0231 | ALK | `cd-24-0231_supplementary_figures_s1-s17_suppsf1.pdf` | IC50 heat maps; admitted only if numbers are printed in a table |

## 4. Screened and not admitted

| Source | Reason |
| --- | --- |
| Masuzawa 2017 EGFR (10.18632/oncotarget.22297) | archive folder `Masuzawa2017_EGFR` (C2) |
| Oh 2026 ALK atlas (10.1186/s13059-026-03977-4) | development stress test `Oh2026_ALK` (C2) |
| Villa 2024, Takei 2025 | Lockbox B |
| Wang 2022 TRK (10.3390/molecules27196500) | three kinase genes (C3) |
| Kancha 2011 ERBB2 (10.1371/journal.pone.0026760) | 2 inhibitors in the table (C3) |
| Yang 2025 ALK (10.1097/CAD.0000000000001695) | no reference row in the table (C3) |
| Iyer 2023 ROS1 (10.15252/emmm.202217367) | kinase activity by immunoblot; no variant-by-inhibitor IC50 grid found in the text read (not read in full) |

## 5. Procedure (no model touches any panel)

1. Commit and push this file. Then download the section 3 files into `LockboxC_Data/raw/<panel>/`, outside the repository, next to `LockboxB_Data`.
2. Record URL, date, file name and SHA-256 for each original file (C6).
3. Check structure only: rows, columns, units, reference row, bounds, conditions. Apply C1 to C4 and write the inclusion table (admitted or not, with the reason) before any model is run.
4. Build panels with `build_lockbox_panel.py`; check overlap by variant name with development, A and B (reported as in registration section 2 item 3); run `lockbox_similarity.py` (descriptive).
5. Hash the Lockbox C data and episode manifest, and record both in the Part 2 registration before the run.
6. Run once with the frozen code (10.4). Close the candidate list on 12 Dec; register on 15 Dec; score on 17 Dec.

## 6. Hypotheses and reporting for Lockbox C

- **H1-C (replication).** Equal-study-weighted mean relative MAE gain of SER over XGBoost across the admitted Lockbox C panels, averaged over budgets within each study. Interval: 10,000 residue-site bootstrap draws within each study (7.3). *Reading rule (as H1-B):* **supportive** if the point estimate is above zero; **confirmatory** only if it is above 2%, the 95% interval is above zero, and at least three studies are admitted. Below three studies, Lockbox C is reported as supportive at most.
- **H2-C (plain baseline).** SER minus RidgeSupports, same estimand, paired bootstrap, reported with its 95% interval. SER is called better if the interval is above zero, ridge better if it is below zero, otherwise no clear difference. One comparison, so no adjustment. *Post hoc origin:* on Lockbox B, RidgeSupports scored 22.88% against SER's 16.78% (`DEVELOPMENT_LOG.md`, D11).
- **H3-C (decision rule for ridge versus SER).** Not yet written. Origin: the observation, made after Lockbox B was scored, that ridge's advantage falls with panel size (Spearman -0.45 over the 20 studies of development, A and B). One rule, derived on development, A and B only, fixed and registered by 15 Dec; no tuning afterwards.
- **Further comparators** (tuned RidgeSupports, SoftImpute, kNN, GP, TabPFN): named, with settings fixed on development panels only, by 15 Dec, in code tagged `freeze-ext-<date>`. Those added are confirmatory on Lockbox C and labelled post hoc on A and B. None is added after the Lockbox C data hash is recorded.
- **T1 to T4** as registered. T1 is defined only where a (query, mask) group has at least 20 eligible variants; it is expected only for panels with about 30 variants or more (Nakazawa, and Kesarwani if admitted). Elsewhere the output says "undefined".
- **Pooling.** Lockbox C is never pooled with A or B for any inference. A per-study table listing every study on every lockbox side by side is descriptive. Leave-one-study-out, median study gain, episode-weighted gain and the studies-won count are reported as in 7.6.

## 7. Disclosures

1. No model has been run on any Lockbox C candidate.
2. Looks taken: the text and abstracts of all candidates; the in-text IC50 tables of Mologni (Table 2) and Nakazawa (Table 1) for structure; and, for papers not admitted, the tables of Masuzawa, Kancha, Wang, Yang and the ALK I1171T neuroblastoma paper (PMC6071567, two inhibitors). No supplementary file has been opened.
3. This amendment follows a search that found few in-text panels. It is motivated by data availability, not by any model result.
4. Several candidates share common resistance mutations with panels in development, A or B (ALK, ROS1 G2032R and others). Overlap by name is reported, never by measurement, as in registration section 2 item 3.
5. One author holds all tables; there is no independent curator (as in the registration).
6. Source licences differ (CC BY, CC BY-NC, CC BY-NC-ND) and are recorded per panel. For NC-ND sources the numeric values are redistributed with citation as a data table; if that is not acceptable, only the file hash and the build script are published.
