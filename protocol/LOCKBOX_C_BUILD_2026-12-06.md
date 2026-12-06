# Lockbox C: panel build, name overlap and descriptive similarity

**Status.** Written 2026-12-06 (IST), after the four admitted panels were built and before any model was run on any Lockbox C panel. Rules: `protocol/AMENDMENT_2026-12-06_LOCKBOX_C.md` (procedure steps 4 to 6). Inclusion record: `protocol/LOCKBOX_C_INCLUSION_2026-12-06.md` (corrected in the same commit as this file; see its correction note). No panel was added, removed or changed after the build. No model has been trained or scored; the only calculations on the built tables are counts, the descriptive metrics of `lockbox_similarity.py` and name matching.

## 1. How the panels were made

1. `dev_tools/make_lockbox_c_specs.py` read the unmodified original files (hashes in the inclusion record, section 4) and wrote one spec per panel plus a verbatim copy of every source cell. Run in the cloud workspace (Python 3.13.18, openpyxl 3.1.5, pdftotext 24.02.0). All its internal checks passed (row and column counts, header text, reference row present).
2. The frozen `build_lockbox_panel.py` (SHA-256 `df84cc35bdc0811ada9afe2deb2ba2738e8dda879438d59f93b8cfacdf6f2e3d`, unchanged) built each panel on the author's computer (Python 3.10.12, numpy 2.2.6, scipy 1.15.3). A second build into a scratch folder gave byte-identical `SER_responses.csv` and `study.json` for all four panels.
3. The frozen `data_pipeline.py lockbox` command wrote the episode manifests and the private truth files with a registry file of its own, `lockbox_c/panels_lockbox_C.json`. The frozen role list has only `lockbox_A` and `lockbox_B`, so the four panels carry the role name `lockbox_B` inside that file only. The file sits outside `configs/` because `integrity.py` hashes `configs/*.json`. A check after these steps: the frozen code bundle and the configs hash still equal the freeze record (`protocol/integrity_record.json`), and no file was added to the hashed set.
4. Recount, independent of the builder: every response in `SER_responses.csv` was recomputed as log10(variant / reference) from the verbatim source cell and the reference cell of the same inhibitor. Maximum absolute difference 0 in all four panels. Variant, site, inhibitor, cell and bound counts equal the corrected inclusion record. The builder removes spaces inside names ("F590 D593delinsLY" becomes "F590D593delinsLY"); position 590 is as intended.

## 2. The four panels

| Panel | Variants | Sites | Inhibitors | Cells | Bounds | k | Episodes k = 2 | Episodes k = 3 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Mologni2015_ALK | 8 | 6 | 6 | 48 | none | 2, 3 | 480 | 480 |
| Nakazawa2025_FLT3 | 31 | 18 | 3 | 93 | none | 2 | 93 | - |
| Tangpeerachaikul2025_ROS1 | 28 | 19 | 6 | 168 | none | 2, 3 | 1680 | 1680 |
| Lin2024_ALK | 21 | 11 | 7 | 147 | 2 lower, 1 upper | 2, 3 | 2205 | 2940 |

Total 4458 episodes at k = 2 and 5100 at k = 3 (9558 in all). Episode counts equal D x C(D-1, k) per variant, as expected for complete profiles. No variant was dropped (`dropped_variants.json` is empty for all four).

## 3. Overlap by variant name with development, Lockbox A and Lockbox B panels of the same gene

Names are matched exactly after removing spaces. A shared name is not a shared measurement: the papers, cell systems and assays differ. Nothing is excluded or reweighted by this table (C5, C7).

### Mologni2015_ALK (ALK, 8 variants)
- stress_test / Oh2026_ALK: 6 shared of 8: C1156F, E1210K, F1174I, I1171N, I1171T, N1178H
- lockbox_A / Zhang2016_ALK: 2 shared of 8: E1210K, I1171N
- lockbox_A / Gainor2016_ALK: 3 shared of 8: E1210K, I1171N, I1171T
- lockbox_B / Takei2025_ALK: 1 shared of 8: I1171N

### Nakazawa2025_FLT3 (FLT3, 31 variants)
No variant name is shared with any earlier panel of this gene.

### Tangpeerachaikul2025_ROS1 (ROS1, 28 variants)
No variant name is shared with any earlier panel of this gene.

### Lin2024_ALK (ALK, 21 variants)
- stress_test / Oh2026_ALK: 14 shared of 21: C1156Y, D1203N, E1210K, G1202R, G1269A, I1171N, I1171S, I1171T, L1196M, L1196Q, L1198F, S1206F, S1206Y, V1180L
- lockbox_A / Zhang2016_ALK: 11 shared of 21: C1156Y, D1203N, E1210K, G1202R, G1269A, I1171N, L1196M, L1198F, S1206F, S1206Y, V1180L
- lockbox_A / Gainor2016_ALK: 9 shared of 21: C1156Y, D1203N, E1210K, G1202R, I1171N, I1171S, I1171T, L1196M, L1198F
- lockbox_B / Takei2025_ALK: 2 shared of 21: G1202R, I1171N

The two ALK panels (Mologni, Lin) share many variant names with the ALK panels used in development and in Lockbox A, mainly the common resistance mutations (G1202R, I1171N, L1196M, E1210K and others). Nakazawa (FLT3) and Tangpeerachaikul (ROS1) share none. This is stated here so that a reader can weigh the ALK panels accordingly.

## 4. Descriptive similarity (same metrics and slack as for Lockbox B, C5)

In the table, the group "candidates" lists the four Lockbox C panels first and then the three Lockbox B panels, for comparison; "reference" is Lockbox A and "context" three development panels.

| Panel | Group | variants | sites | drugs | censored_fraction | median_response | iqr_response | mean_interdrug_spearman | effective_rank | first_pc_share |
|---|---|---|---|---|---|---|---|---|---|---|
| An2023_EGFR | reference | 199 | 131 | 5 | 0.00 | -2.01 | 3.41 | 0.48 | 2.40 | 0.60 |
| Abadie2026_EGFR | reference | 370 | 62 | 3 | 0.00 | -0.45 | 0.60 | 0.25 | 2.66 | 0.50 |
| Bahcall2022_MET | reference | 8 | 8 | 6 | 0.00 | 0.96 | 1.43 | 0.28 | 2.51 | 0.50 |
| Fujino2019_MET | reference | 26 | 12 | 7 | 0.18 | 0.79 | 1.29 | 0.29 | 2.34 | 0.55 |
| Wylie2017_ABL1 | reference | 16 | 15 | 6 | 0.00 | 0.14 | 0.81 | 0.37 | 1.65 | 0.76 |
| Zhang2016_ALK | reference | 16 | 12 | 4 | 0.00 | 0.48 | 0.47 | 0.25 | 3.15 | 0.44 |
| Gainor2016_ALK | reference | 10 | 8 | 5 | 0.00 | 0.46 | 0.72 | 0.49 | 2.31 | 0.61 |
| Mologni2015_ALK | candidates | 8 | 6 | 6 | 0.00 | 0.84 | 0.79 | 0.60 | 2.00 | 0.67 |
| Nakazawa2025_FLT3 | candidates | 31 | 18 | 3 | 0.00 | -0.24 | 0.54 | -0.19 | 2.41 | 0.54 |
| Tangpeerachaikul2025_ROS1 | candidates | 28 | 19 | 6 | 0.00 | 0.72 | 0.41 | 0.79 | 1.44 | 0.83 |
| Lin2024_ALK | candidates | 21 | 11 | 7 | 0.02 | 0.43 | 0.86 | 0.25 | 3.48 | 0.41 |
| Villa2024_ALK | candidates | 9 | 8 | 7 | 0.05 | 0.34 | 0.87 | 0.79 | 1.46 | 0.82 |
| Takei2025_ALK | candidates | 12 | 11 | 4 | 0.06 | 1.06 | 1.01 | 0.49 | 2.14 | 0.62 |
| Peng2024_ROS1 | candidates | 14 | 8 | 4 | 0.16 | 1.39 | 1.78 | 0.68 | 1.67 | 0.75 |
| Robichaux2021_EGFR | context | 77 | 13 | 18 | 0.00 | -0.51 | 1.67 | 0.47 | 3.05 | 0.52 |
| Estevam2025_MET | context | 3214 | 287 | 10 | 0.00 | -1.78 | 2.27 | 0.91 | 1.17 | 0.92 |
| Nakamura2021_FGFR1_FGFR2_FGFR3 | context | 72 | 3 | 8 | 0.00 | 0.49 | 1.21 | 0.32 | 2.58 | 0.57 |

Screen against the Lockbox A range, widened by 25% of the range on both sides:

- Mologni2015_ALK: outside on one metric, mean inter-inhibitor Spearman (0.60)
- Nakazawa2025_FLT3: outside on one metric, mean inter-inhibitor Spearman (-0.19)
- Tangpeerachaikul2025_ROS1: outside on one metric, mean inter-inhibitor Spearman (0.79)
- Lin2024_ALK: inside on all six screened metrics (mean inter-inhibitor Spearman 0.25)

The Lockbox A range for the mean inter-inhibitor Spearman is 0.25 to 0.49 (0.19 to 0.55 with the slack). The other five screened metrics (censored fraction, median response, IQR of response, effective rank, first principal component share) are inside the range for all four panels.

Read as description only. Three panels differ from Lockbox A in how strongly the inhibitors move together (Nakazawa has a negative mean correlation across its three inhibitors). No panel is excluded or reweighted for this.

## 5. Hashes for the registration (Part 2)

Panel data (SHA-256 over the sorted `panel/file<TAB>file-hash` lines, frozen `hash_files` rule), over `SER_responses.csv`, `source_IC50.csv`, `study.json`, `EDA.json` and `dropped_variants.json` of each panel:

| Panel | Hash |
| --- | --- |
| Mologni2015_ALK | `a8be0c7351b021feb93ac73227b97ddc14dc531096f9f45d365998ce4b280912` |
| Nakazawa2025_FLT3 | `d772890b8a53d0fe0b666aaeb198781a224cf1693ae3bcf3e3b86d7a525e64e0` |
| Tangpeerachaikul2025_ROS1 | `3fa5c557f6e04e2d885effb17dea9558d097db716471eebb0bbdecbbe7c15f12` |
| Lin2024_ALK | `188f3cbad346081794f01167b49df038fa97107df6668d118e6b96fc9c465642` |
| **All four panels** | `70c94cde2258c83c5ccb4ce2ba2523fe6c02fb434e43d34c887fbd6a0ba4684f` |

**Lockbox C episode manifest hash** (frozen rule over the eight manifests with support values, k = 2 and k = 3): `e2343c918e7aa987959ba8b3d64f59f9efddee8fdab09044fb7b0e93272a8234`

Cohort counts file `_cohort_counts.json`: `9aab5cfdf500e1f355c1a8fa98f5237e2910ad4ed6854551a4e0f3b8fa184771`

Specs, source-cell copies and code:

| File | SHA-256 |
| --- | --- |
| `_specs/Lin2024_ALK.json` | `75e82c87ad61f1dd372d66868eae36a8c3bb4f44aa2bb94d74bacf694562c26d` |
| `_specs/Mologni2015_ALK.json` | `701af02fbc0d6ee31d7ce3ea4ea123010b1172d516f85734d75915ae8719f7e8` |
| `_specs/Nakazawa2025_FLT3.json` | `ed7b3e34e0d37919ca68779e4bad0c3d2cc9b6742bf713f6313142c0ab451f75` |
| `_specs/Tangpeerachaikul2025_ROS1.json` | `d2f55b112d5655874079b3c5e237ad5530c3d36a725d75db2653d84182467e87` |
| `_specs/verbatim/Lin2024_ALK_source_literals_verbatim.csv` | `f89b3790ddb0cf38ac4cc7e87b65c04406ecda797479aecb62e2969bd26140c1` |
| `_specs/verbatim/Mologni2015_ALK_source_literals_verbatim.csv` | `6f19fdcb1f3074d41d304e31d0914651ad4071e5a155bc21fcd282a14445766a` |
| `_specs/verbatim/Nakazawa2025_FLT3_source_literals_verbatim.csv` | `29942d69aa23b537cdeb5184aa6bbc451019ad7af9d04df6bed18f820b0850d7` |
| `_specs/verbatim/Tangpeerachaikul2025_ROS1_source_literals_verbatim.csv` | `b9ef982b5480e32a3f8bde8caa62da766a9bed5dada24f7769fe89e18cfcf644` |
| `kinase-profile-inference/dev_tools/make_lockbox_c_specs.py` | `843e71455a9bf18d49cef6211c7ad02552f0892600687f7997ee5404f4526d88` |
| `kinase-profile-inference/dev_tools/lockbox_c_audit.py` | `1817dcdd80327f34f3a93720001c5ff8ab62fe316736cc559d04ad54a740554a` |
| `kinase-profile-inference/lockbox_c/panels_lockbox_C.json` | `1c06924242149f41d3f950702f688a2dcdfcfbc406e2a61d8c54a135fc769e14` |

The panel tables, specs and the private manifests and truth files stay outside the repository until the one scoring run, as for Lockbox B (`LockboxC_Data/`, with `_private/` for the truth files). The hashes above fix their content before any model sees them.

## 6. Disclosures

1. No model has been run on any Lockbox C panel. Looks taken: the built tables were opened to recount, to compute the descriptive metrics in section 4 and to match names in section 3.
2. One change was made between the first inclusion record and the build: lorlatinib was left out of the Lin panel because the frozen builder cannot scale an inhibitor whose reference value is a bound. It was found when the builder was read, before any build. See the correction note in the inclusion record.
3. Each source cell is stored as its point estimate; the verbatim text of every cell is in `_specs/verbatim/` and is covered by the hashes above.
4. Single author, no independent curator.
