# Lockbox C: inclusion table (criteria C1 to C4 and C6 applied to the files)

**Status.** Written 2026-12-06 (IST), after the source files were opened for structure and before any panel was built and before any model was run on any Lockbox C panel. Rules: `protocol/AMENDMENT_2026-12-06_LOCKBOX_C.md`, commit `b55c06d`, committed 2026-12-06 14:32:25 +0530, pushed 14:32:30 +0530 (device reflog). Rule C7 (mechanical inclusion) applies: every candidate that passes C1 to C4 and C6 is admitted, every other candidate is not, and nothing is changed after a model has run.

**Result: 4 panels admitted, 4 candidates not admitted.** With 4 admitted studies, H1-C can be read as confirmatory (it needs at least 3).

**Correction, same day, before any model was run.** The first version of this record (commit `2b41fbb`) said a bound on a reference row would be carried through to a bounded response (section 3, item 3). When the frozen builder `build_lockbox_panel.py` was read to write the panel specs, it was found that it cannot do this. The Lin panel is therefore built with 7 inhibitors, not 8 (lorlatinib left out). Items changed: the Lin row of table 1, the Lin row of table 2, and section 3 items 3, 4 and 6 (new), and disclosure 3. The other three panels are unchanged. The panels were then built and recounted; see `protocol/LOCKBOX_C_BUILD_2026-12-06.md`.

## 1. Inclusion table

| Candidate | C1 numbers in an allowed place | C2 new source | C3 structure | C4 scale and bounds | Decision |
| --- | --- | --- | --- | --- | --- |
| **Mologni 2015**, ALK, Oncotarget, 10.18632/oncotarget.3122 | Yes: Table 2 of the paper | Yes | Reference: wild-type NPM/ALK row. 8 variants, 6 inhibitors, every cell filled. Ba/F3 | Exact values, mean ± SD (mean used). No bounds | **Admit** |
| **Nakazawa 2025**, FLT3, OncoTargets Ther, 10.2147/OTT.S479519 | Yes: Table 1 of the paper | Yes | Reference: FLT3-ITD row (declared reference construct, no wild-type row). 31 variants, 3 inhibitors, every cell filled. Ba/F3 | Exact values with 95% CI (point estimate used). No bounds | **Admit** (k = 2 only) |
| **Tangpeerachaikul 2025**, ROS1, Mol Cancer Ther, 10.1158/1535-7163.MCT-25-0025 | Yes: Supplementary Table S4 (xlsx) | Yes (Lockbox B Peng 2024 ROS1 is a different paper) | Reference: "Wild-type (parental)" Ba/F3 CD74-ROS1 row. 28 variants, 6 inhibitors, 174 of 174 cells filled. 3-day viability, one assay | Exact values, geometric mean ×/÷ geometric SD (geometric mean used). No bounds | **Admit** |
| **Lin 2024**, ALK, Cancer Discov, 10.1158/2159-8290.CD-24-0231 | Yes: table with selectable text on page 5 of the supplementary PDF (Supplementary Fig. S4, 45 rows by 8 inhibitors, numbers are text) | Yes | Sub-panel **Ba/F3 EML4-ALK v1**: reference row "—" (wild-type kinase domain). 21 variants, 8 inhibitors measured, 176 of 176 cells filled (no ND); **7 inhibitors used**, lorlatinib left out (section 3, item 3). One assay (cell viability) | Geometric mean ×/÷ SD (mean used). 4 bounds among the 176 cells, one of them on the reference row (lorlatinib); 3 bounds in the 147 cells used | **Admit** |
| Kesarwani 2015, JAK2, Sci Rep, 10.1038/srep14538 | **No.** Supplementary Table 1 is a picture of a table. The PDF has no selectable text (375 characters on the title page only) and the paper has no table | Yes | Would pass: JAK2-V617F reference, 5 inhibitors, with and without IL-3 | n/a | **Not admitted (C1)** |
| Mizuno 2023, MAP2K1, Mol Cancer Ther, 10.1158/1535-7163.MCT-22-0302 | **No.** S7 and S8 hold ordinal classes 0 to 3 built from IC50 thresholds, not IC50 values. S4, S5 and S9 hold raw barcode read counts. The paper has no IC50 table. | Yes | 3 BRAF inhibitors in the class tables | n/a | **Not admitted (C1)** |
| Thawani 2024, ROS1, npj Precis Oncol, 10.1038/s41698-024-00663-1 | **No.** IC50 values are in a heat map (Fig. 1a, 2a). The figshare files hold raw viability curves, not IC50 values | Yes | **No.** 4 constructs only in Ba/F3 (wild type, L2086F, two compound mutants) | n/a | **Not admitted (C1, C3)** |
| Oiki 2025, EGFR, Cells, 10.3390/cells14171386 | **No.** IC50 values are in growth curves (one number in the text). The supplementary tables are lists of COSMIC cases | Yes | **No.** 5 mutation groups | n/a | **Not admitted (C1, C3)** |

C2 was checked by source DOI, first-author name and inhibitor-name search over the repository, `LockboxB_Data` and the cleaned-data folder. No candidate DOI or author name occurs. Inhibitor names occur as follows: ASP3026, taletrectinib and NVL-655 nowhere; zotizalkib in Villa 2024 and Takei 2025 (Lockbox B) and Oh 2026 (development); gilteritinib, quizartinib, midostaurin and entrectinib only in the multi-kinase compendia KiRHub2026 and OKL2026 and in Takei 2025. Those are inhibitor overlaps, not source overlaps (different papers and assays), so no candidate is excluded by C2. Overlap by variant name is reported after the build (disclosure 3).

## 2. Admitted panels in numbers (counted from the files, two independent counts agree)

| Panel | Reference row | Variants | Inhibitors | Cells | Bounds | Sites (first-listed position) | k available |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Mologni ALK | wild-type NPM/ALK | 8 | ASP3026, AP26113 (brigatinib), alectinib, crizotinib, ceritinib, PF-06463922 (lorlatinib) | 48 | 0 | 6 | 2 and 3 |
| Nakazawa FLT3 | FLT3-ITD | 31 | gilteritinib, quizartinib, midostaurin | 93 | 0 | 18 | 2 |
| Tangpeerachaikul ROS1 | wild-type (parental) | 28 | crizotinib, entrectinib, lorlatinib, taletrectinib, repotrectinib, zidesamtinib | 168 | 0 | 19 | 2 and 3 |
| Lin ALK (Ba/F3 EML4-ALK v1) | wild-type kinase domain | 21 | crizotinib, ceritinib, alectinib, brigatinib, ensartinib, zotizalkib, NVL-655 (lorlatinib left out, section 3 item 3) | 147 | 3 | 11 | 2 and 3 |

Cells exclude the reference row. Mologni's "Parental (+IL3)" row is the Ba/F3 parent without ALK and is not a variant.

## 3. Choices fixed from the file layout (before any build, no model seen)

1. **Tangpeerachaikul:** S4 holds two blocks, IC50,u (adjusted for protein binding) and total IC50 (not adjusted). The **total IC50** block is used because it is the measured value; the unbound block is the same numbers rescaled by one factor per inhibitor, which cancels in the variant-to-reference ratio. The clone "I1934N/I1934S" is one row and is one variant at site 1934.
2. **Lin:** Supplementary Fig. S4 mixes cell systems. Only **Ba/F3 EML4-ALK v1** is used: it is the only single system with at least 8 variants and every inhibitor measured. Ba/F3 EML4-ALK v3 has 5 variants and ensartinib not determined; the patient-derived and neuroblastoma lines have one line per variant and background. Bounds in the sub-panel: lorlatinib on the reference row (`< 3.64`), NVL-655 on G1202R (`< 0.729`), ceritinib on L1198F (`> 1000`), alectinib on G1202R/L1196M (`> 2340`). One cell (ensartinib on L1198F) has a single repeat.
3. **Bound on the reference (Lin, lorlatinib), corrected:** the reference value for lorlatinib is a bound (`< 3.64`). The first version of this record said such a reference bound would be carried through to a lower-bound response. The frozen builder has no rule for this: it stops with the error "native reference ... is missing or censored; panel cannot be scaled". The builder is frozen and was not changed. **Lorlatinib is therefore left out of the Lin panel.** Every cell of that column would be a lower bound against the same ceiling, so little is lost. The other three bounds are cells of variants (NVL-655 on G1202R `< 0.729`; ceritinib on L1198F `> 1000`; alectinib on G1202R/L1196M `> 2340`) and are kept as bounds, with the bound value used as the response ratio, as the builder does for Lockbox B. Lin keeps 21 variants, 7 inhibitors, 11 sites and k = 2 and 3, and still meets C3 (at least 8 variants, at least 3 inhibitors). This was found when the builder was read, before any panel was built and before any model was run.
4. **Site rules** (written in each panel's spec): Mologni, Nakazawa and Tangpeerachaikul use the first-listed position (6, 18 and 19 sites); Nakazawa has mixed names ("D835L+K", "I836L+D", "F590 D593delinsLY", "E598/Y599del"). Lin has several compound mutants on the G1202R or I1171N background, so the rule of the amendment applies: the position of the added mutation (for example G1202R/L1196M takes 1196). This gives 11 sites.
5. **Nakazawa:** reference FLT3-ITD is itself a variant row of the table; it serves as the reference and is not scored as a variant.
6. **One number per cell:** the frozen builder reads one number per cell. Each source cell is therefore reduced to its point estimate (the first number, with a leading `<` or `>` kept). The original text of every cell is kept unchanged in `LockboxC_Data/_specs/verbatim/` and is covered by the data hashes in the build record.

## 4. Provenance (C6)

All files retrieved 2026-12-06 by the author (publisher downloads) or by Claude (Europe PMC full-text XML for the two in-text tables). The original files are in `LockboxC_Data/raw/<panel>/`, unmodified. The two zips that arrived without a paper name were matched by their file names: `6543972.zip` holds `mct-22-0302_*` (Mizuno) and `7906514.zip` holds `mct-25-0025_*` (Tangpeerachaikul). The figshare zip `26166898.zip` matches the figshare handle 10.6084/m9.figshare.26166898 named in Thawani's data statement.

| Panel | Source file | SHA-256 | Licence |
| --- | --- | --- | --- |
| Mologni | `PMC4467397_EuropePMC_fullTextXML.xml` | `7e1df18c8823efdac64d69a0d090de3577aaf375151f8a1aba75e7e76d4236b8` | CC BY |
| Nakazawa | `PMC11974573_EuropePMC_fullTextXML.xml` | `b1df68ed37b649b6f9a465cf663bed3583055da18430154e017f40741e66623e` | Dove Medical Press licence (CC BY-NC, as in the amendment) |
| Tangpeerachaikul | `7906514.zip` (S1 to S7, figures S1 to S12) | `6708a740219fe070d8f2f0189919429e5e8fc28061aab8e970ec0566b3eb3a8d` | CC BY-NC-ND 4.0 |
| Tangpeerachaikul | `mct-25-0025_supplementary_table_s4_suppst4.xlsx` (extracted from the zip) | `bbbef8b5050b54f24eeba773547d1e0f057eece44723a1f07d4ce5d17a17c96a` | CC BY-NC-ND 4.0 |
| Lin | `cd-24-0231_supplementary_figures_s1-s17_suppsf1.pdf` | `a9ae807adbbdd485aea7e709d39dd009bb3541425f3046369dd596665aa575e8` | CC BY-NC-ND 4.0 |
| Kesarwani | `41598_2015_BFsrep14538_MOESM1_ESM.pdf` | `62fcb225d5c4d13eca75cfda5872da07dcef58ff001b2bb227b768de88e1aead` | CC BY 4.0 |
| Mizuno | `6543972.zip` | `f799ace3119b3e4d166d7e3ab5e63c8e141f378a903efbac57003abb3fc8cb9d` | CC BY-NC-ND 4.0 |
| Thawani | `26166898.zip` (figshare) | `d96d3b54ccbdac372e4a8f54a58ccd9335e290466e046e350908420f09b2b7a9` | CC BY-NC-ND 4.0 |
| Thawani | `41698_2024_663_MOESM1_ESM.pdf` | `54803d45658363800d3ae757d416da42fe53edbaca688dca48f7d3df4289ebcb` | CC BY-NC-ND 4.0 |
| Oiki | `cells-14-01386-s001.zip` | `ec7fb0dcd5729f320121e5a81d8dcf224fc30fc39ff009d8def8399230bd888a` | CC BY 4.0 |

The counting scripts and their outputs are in `LockboxC_Data/_inclusion_checks/` (`parse_inclusion.py` for Tangpeerachaikul, `parse_lin.py` for Lin). They read the originals and write only to a work folder. The Thawani Author Correction (10.1038/s41698-024-00676-w) was not read, because the Thawani data fail C1 and C3 without it.

## 5. Disclosures

1. No model has been run on any Lockbox C panel. Looks taken in this step: table layouts and values of all eight candidates, to apply C1 to C4. Nothing was tuned or chosen by any result.
2. Kesarwani 2015 would pass C3 and C4 and is excluded only because its table is a picture. This is reported so that a reader can see the exclusion was made by the written rule.
3. Overlap by variant name with development, Lockbox A and Lockbox B is reported by name only, in `protocol/LOCKBOX_C_BUILD_2026-12-06.md`, as in the registration.
4. Single author, no independent curator.
