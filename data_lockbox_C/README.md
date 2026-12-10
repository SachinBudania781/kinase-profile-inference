# Lockbox C panels

Four panels curated from open-access publications for the third pre-registered confirmatory test (Part 2, OSF registration `cj9ta`, hypotheses H1-C, H2-C, H3-C). The source tables were transcribed by hand from the published tables; the transcription specs are in `_specs/`, and the descriptive similarity of these panels to the reference panels is in `_similarity/`. No model was run on these panels before the freeze tag `freeze-lockbox-c` and the Part 2 registration (10 Dec 2026); the one-shot run and its scoring were done on 10 Dec 2026 (results in `results/lockbox_C/`). The folders were kept outside the repository until then and were added afterwards.

| Folder | Kinase | Source |
| --- | --- | --- |
| `Mologni2015_ALK` | ALK | Mologni et al. 2015, NPM/ALK mutants resistant to ASP3026 display variable sensitivity to alternative ALK inhibitors but succumb to the novel compound PF-06463922. Oncotarget <https://doi.org/10.18632/oncotarget.3122> (CC BY) |
| `Nakazawa2025_FLT3` | FLT3 | Nakazawa et al. 2025, Anti-Tumor Effects of Gilteritinib on FLT3 Mutations: Insights into Resistance. OncoTargets and Therapy <https://doi.org/10.2147/OTT.S479519> (CC BY-NC) |
| `Tangpeerachaikul2025_ROS1` | ROS1 | Tangpeerachaikul et al. 2025, Zidesamtinib Selective Targeting of Diverse ROS1 Drug-Resistant Mutations. Molecular Cancer Therapeutics <https://doi.org/10.1158/1535-7163.MCT-25-0025> (CC BY-NC-ND 4.0) |
| `Lin2024_ALK` | ALK | Lin et al. 2024, NVL-655 Is a Selective and Brain-Penetrant Inhibitor of Diverse ALK-Mutant Oncoproteins, Including Lorlatinib-Resistant Compound Mutations. Cancer Discovery <https://doi.org/10.1158/2159-8290.CD-24-0231> (CC BY-NC-ND 4.0) |

Each panel folder holds `SER_responses.csv` (the table the pipeline reads), `source_IC50.csv` (the transcribed values), `EDA.json`, `study.json` and `dropped_variants.json`. `study.json` gives the table, assay and licence of each source.

## Check that a copy is intact

```
cd data_lockbox_C
sha256sum -c CHECKSUMS.sha256 --quiet
```

`CHECKSUMS.sha256` lists a SHA-256 for every file in this folder except itself and this README. The values are numbers read from the published tables of the papers above, with the citation; the licences of the sources differ (two are non-commercial, two of them no-derivatives), so check each source before reusing a table outside this study.
