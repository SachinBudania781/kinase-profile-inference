# DRAFT of the Part 2 registration text (Lockbox C). Not yet registered.

**Before you paste (delete this box):** fill the bracketed fields: `[COMMIT]` (hash of the commit with the tag `freeze-lockbox-c`, from `git log --oneline -1` when you tag it), and `[DATE]`. Change nothing else. After registering, save the pasted text as `protocol/PART2_REGISTRATION_AS_REGISTERED.md` and commit it. Do not run any model on Lockbox C before this text is on OSF.

---

# Kinase Profile Inference, Part 2: Lockbox C (a third pre-registered confirmatory test)

**Author.** Sachin Budania, Indian Institute of Technology Bombay (single author; Claude, an AI assistant, helped with code and drafting; no independent curator).
**Parent registration.** OSF 5SBCK (DOI 10.17605/OSF.IO/5SBCK), registered 13 November 2026. Code: https://github.com/SachinBudania781/kinase-profile-inference.
**Registered on:** [DATE] (IST). **Repository state this text refers to:** commit [COMMIT], tag `freeze-lockbox-c`. The tag holds every code file, registry and record named below.

## 1. Status and what is fixed here

No model of any kind has been run on any Lockbox C panel. Everything below was written and committed to GitHub before the run. The run is done once, after this registration. Lockbox C is a separate test: it is never pooled with Lockbox A or Lockbox B for any inference.

Looks taken at the Lockbox C tables before this text: counts, recounting each response from its source cell, name overlap with earlier panels, and the descriptive similarity metrics of `lockbox_similarity.py`. No model output was seen.

## 2. The four panels and their hashes

Rules for admission (C1 to C7) are in `protocol/AMENDMENT_2026-12-06_LOCKBOX_C.md` (commit b55c06d, committed before any Lockbox C file was downloaded; SHA-256 `1afe46e5ae483fcd0f46a94d51d3cf20a5ab197efa0124c6cc8ff0e00b8764cb`). Admitted and not admitted candidates, with reasons: `protocol/LOCKBOX_C_INCLUSION_2026-12-06.md` (SHA-256 `98bbe8965e862ce0a0524647bff009a9589608f6783d2ef5fd46c85adfbc60e2`). Build record: `protocol/LOCKBOX_C_BUILD_2026-12-06.md` (commit 6128586; SHA-256 `f708314215b233172f76029fdc8576e0597d583f6259887452fe8b8441bff7e8`).

| Panel | Variants | Residue sites | Inhibitors | Episodes k = 2 | Episodes k = 3 |
| --- | --- | --- | --- | --- | --- |
| Mologni2015_ALK | 8 | 6 | 6 | 480 | 480 |
| Nakazawa2025_FLT3 | 31 | 18 | 3 | 93 | none |
| Tangpeerachaikul2025_ROS1 | 28 | 19 | 6 | 1680 | 1680 |
| Lin2024_ALK | 21 | 11 | 7 | 2205 | 2940 |

Lin2024_ALK: lorlatinib was left out because the frozen builder cannot scale an inhibitor whose reference value is a bound; this was decided before any build (see the inclusion record).

SHA-256 of the panel data (frozen `hash_files` rule over `SER_responses.csv`, `source_IC50.csv`, `study.json`, `EDA.json`, `dropped_variants.json`):

| Item | SHA-256 |
| --- | --- |
| **All four panels** | `70c94cde2258c83c5ccb4ce2ba2523fe6c02fb434e43d34c887fbd6a0ba4684f` |
| Mologni2015_ALK | `a8be0c7351b021feb93ac73227b97ddc14dc531096f9f45d365998ce4b280912` |
| Nakazawa2025_FLT3 | `d772890b8a53d0fe0b666aaeb198781a224cf1693ae3bcf3e3b86d7a525e64e0` |
| Tangpeerachaikul2025_ROS1 | `3fa5c557f6e04e2d885effb17dea9558d097db716471eebb0bbdecbbe7c15f12` |
| Lin2024_ALK | `188f3cbad346081794f01167b49df038fa97107df6668d118e6b96fc9c465642` |
| **Episode manifest** (eight manifests, k = 2 and 3, frozen rule) | `e2343c918e7aa987959ba8b3d64f59f9efddee8fdab09044fb7b0e93272a8234` |

The response tables stay outside the repository until the scoring step, as for Lockbox B. After scoring they are added to the repository with their checksums.

## 3. Frozen code and records

- **Frozen release:** tag `freeze-2026-11-24` (commit db9d8ff). Code bundle SHA-256 `a74a4b61178ed5baaaf96081af61409105627e3dad05f2a7485c10fb13a5bb58`; configuration hash `78827c27563f6a2264d4c07b43d2db2e0ba072614b4acf2012b3a902d7175075`. None of the frozen files is changed. All five predictors, their settings, the evaluator, the folds (seed 20261112) and the 10,000-draw residue-site bootstrap are as registered.
- **Run registry:** `lockbox_c/run_registry_lockbox_C.json` (SHA-256 `3bee67dbabfae6ab8bd27ce5e151a8d1ca95918ff9e8f12dc74eafab2d03c856`), made by `lockbox_c/make_run_registry.py` (SHA-256 `f728201bf310113b9ede91163f455368afcb7775fc8014f5bfaacd8eba8e4630`). It lists the ten development panels, copied unchanged from `configs/panels.json`, and the four Lockbox C panels, copied unchanged from `lockbox_c/panels_lockbox_C.json` (SHA-256 `1c06924242149f41d3f950702f688a2dcdfcfbc406e2a61d8c54a135fc769e14`). It lists no Lockbox A or B panel. The frozen role list has only `lockbox_A` and `lockbox_B`, so the four Lockbox C panels carry the role name `lockbox_B` inside this file only. The development panels are there because the frozen runner fits its development pool (SAER-7g, AlignedAddAudit, NestedAligned) from the development panels of the registry it is given, exactly as it did for Lockbox A and B.
- **Integrity record for the run:** `protocol/integrity_record_lockbox_C.json` (SHA-256 `0fc7a6d3f4b26e67d4d73fba3dd9aca13578007fd1758f00a4ed3a270d81d9df`), made with the run registry by the frozen `integrity.py`. It holds the frozen code bundle hash above, the configuration hash, the development data hash `7e362a53f43bfcdc825e92411c162e4e994dc9ef291dde8f6d306a79dbc4a7b5` (equal to the development hash in the frozen record `protocol/integrity_record.json`, SHA-256 `33bd84698dce6846b39efdd00b6f884740eb3b35f796eedd026f43699147c314`) and the Lockbox C data hash `70c94cde...` above. The runner verifies it before it runs and refuses a second run into the same folder.

## 4. Hypotheses and reading rules (fixed; the full text is in the amendment and the H3-C addendum)

Estimand for all of them: gain G = 100 x (MAE of XGBoost - MAE of the method) / MAE of XGBoost on the registered primary loss, averaged over the budgets of a study, then with equal weight over the Lockbox C studies. Uncertainty: 10,000 residue-site bootstrap draws within each study (seed 20261112); percentile 95% interval; the same draws for every method, so differences are paired.

- **H1-C (replication).** Gain of SER over XGBoost. *Supportive* if the estimate is above zero. *Confirmatory* only if it is above 2%, the 95% interval is above zero, and at least three studies are scored.
- **H2-C (plain baseline).** SER minus RidgeSupports. SER better if the interval is above zero, ridge better if below zero, otherwise no clear difference. One comparison, no adjustment. Post hoc origin: on Lockbox B, RidgeSupports scored 22.88% against SER's 16.78%.
- **H3-C (rule for ridge versus SER).** Text and derivation: `protocol/ADDENDUM_2026-12-06_H3C.md` (commit 3bf5347; SHA-256 `3d1dd980988ca869b8fd23dff4970a991a29e1b66eadf0d5804b849bea0dea22`). Rule: RidgeSupports if a panel has 11 or fewer residue sites, otherwise SER. Picks: RidgeSupports for Mologni (6) and Lin (11); SER for Nakazawa (18) and Tangpeerachaikul (19). A pick is right if its gain is at least the other method's gain minus 1.0 point. Reported: right picks of 4; mean gain of the rule, of always-SER and of always-RidgeSupports; rule minus SER and rule minus ridge with 95% intervals; descriptively the picks at T = 10 and T = 12. *Supported* if at least 3 of 4 picks are right and the rule's mean gain is at least the larger fixed-choice mean; otherwise *not supported*. Never called confirmatory. The rule, T and the reading are not changed after this registration. The rule is post hoc on the data it came from (development, A and B, after Lockbox B was scored).
- **Descriptive sensitivity of H1-C (registered here, not a hypothesis).** The same estimate with the two ALK panels (Mologni2015_ALK, Lin2024_ALK) left out, because they share many variant names with ALK panels in development and in Lockbox A (reported in the build record, section 3). Two studies remain, so it cannot be called confirmatory.
- **T1 to T4, leave-one-study-out, median study gain, episode-weighted gain, studies won:** as registered for Lockbox B and reported by the frozen evaluator. T1 is "undefined" wherever fewer than 20 eligible variants exist.
- **Pooling.** Lockbox C is never pooled with A or B. A table with every study on every lockbox side by side is descriptive.

## 5. Further comparators (settings fixed on development panels only)

Document: `protocol/ADDENDUM_2026-12-06_EXT_COMPARATORS.md` (SHA-256 `b8b6044d432d67f20ede4214660ba2a68066746bd68fbce01c17e6c5976216dc`). Code: folder `ext/`, tag `freeze-ext-2026-12-06` (commit ed83d4c), integrity record `protocol/ext_integrity_record.json` (SHA-256 `224af8f43ccf875ddb82666b2dc8f5107fa3d2328f6287956e37b7b5a67df33d`), extension bundle `60202902c3a9e19f01d2f66d41965ba88c2437a77d8dec65c54f63b3c882d02d`, fixed settings `ext/settings_fixed.json` (SHA-256 `74e8ef7564afe3acaf2988cf290b825d5741de630684766b1afcd2fba61bc86f`).

Comparators and settings: RidgeTuned (lambda 0.01), SoftImpute (threshold 0.02, rank 1), KNN (K 20, median), GP (length 1, noise 2, linear weight 1), TabPFN (library defaults, context cap 2,000). The settings were chosen on the ten development panels; one grid shift for GP and SoftImpute is disclosed in the addendum; no further change is allowed. They are confirmatory comparators on Lockbox C and are labelled post hoc on Lockbox A and B (run only after the tag existed).

**TabPFN status.** The development dry run required by the addendum completed on the curator machine on 6 December 2026 (IST): `ext/run_ext.py predict --methods TabPFN` on Lee2026_EGFR, all 4,764 episodes, no fallback episodes, no non-finite prediction, 1,360 s on a CPU. The rule of the addendum therefore applies: **TabPFN is run on Lockbox C and the Holm family has five comparators.** Installed in the curator's system Python 3.13 on Windows (numpy 2.3.0, pandas 2.3.0, scikit-learn 1.7.0, scipy 1.15.3, xgboost 3.4.1): `tabpfn` 10.3.0, `torch` 2.7.1; weights file `tabpfn-v3.5-20260909.safetensors` (SHA-256 `ece4d67eadfea42eb0e610df5189bea60cb7f31073d81e9c7a019b76eacf0be3`), the library default model; the context cap is 2,000 and nothing is tuned. These packages are not upgraded before the run. Descriptive only, not used for any choice: on Lee2026_EGFR TabPFN scored a gain of 1.79% over XGBoost (95% interval -0.59 to 4.00, 2,000 draws), SER 0.65% and RidgeSupports -0.74%; the SER and ridge values equal those of the H3-C addendum table. Dry-run prediction hash (`ext_run_manifest.json`, `predictions_sha256`): `d4925449ebdd978972a08a835b755db8900f92f6205336ea16656d8ec6192020`.

Reading for each comparator m: D_m = equal-study mean of (gain of SER minus gain of m); SER better if the 95% interval is above zero, m better if below zero, otherwise no clear difference. Holm step-down at 0.05 over the comparators that are run, on the evaluator's two-sided bootstrap p; the Holm result is the registered claim for the family. H2-C is separate and unadjusted.

## 6. Scoring code

`lockbox_c/score_lockbox_C.py` (SHA-256 `50043dbae449a094d904315d1e1cb2e7b4f6c6efe92dab88e51d77b503a49252`) computes H1-C, H2-C, H3-C and the ALK sensitivity from the same evaluator functions and draws; tests `lockbox_c/tests/test_score.py` (`a71c68fee2781be24a9d09c4a26ccc27bdb6bc5c46873b7fe134e6aa6bd7c3b3`). Checked before this registration: it reproduces the frozen evaluator's SER gain and interval on the development panels (4.24%, 2.91 to 5.28), Lockbox A (3.52%, 1.48 to 5.60) and Lockbox B (16.78%, 12.71 to 19.53), and the 20-study table of the H3-C addendum (always SER 5.87%, always ridge 4.35%, rule 6.91%). `lockbox_c/record_environment.py` (`bd32e8e31020ece67c6111b9fd9b8f3194f00eb72d9b8ed47c0b5dd664a44609`) writes the Python and package versions of the run to `environment_record.json` (see the second erratum in `protocol/ERRATA_2026-12.md`).

## 7. How the run is done (exact commands, run once, after this registration)

**Two environments, fixed before the run.** `VENV` is `.venv\Scripts\python.exe` in the repository folder: Python 3.13.14, numpy 2.5.4, scipy 1.18.1, scikit-learn 1.9.1, xgboost 3.4.1, torch 2.15.0 (`requirements-lock.txt`). It is the environment of the 24 November runs, and a rehearsal in it reproduced the 24 November Lockbox B prediction file of Takei2025_ALK (k = 3) byte for byte (SHA-256 `2b94574e9506544f7b6ea0e796bb0ec0f86a477ac76d48a7f42c7bd4c8a0208a`). `SYS` is `python`, the curator's system Python 3.13 (versions in section 5), the only environment in which `tabpfn` is installed and in which the TabPFN dry run completed. All frozen steps, the merge, the evaluator, the comparator table, the scoring script and the environment record for them use `VENV`; only the extension prediction step uses `SYS`. The same rehearsal run in `SYS` gave identical XGBoost, SER, RidgeSupports, QueryMedian and CovarianceLocalMedian predictions but SAER-7g, AlignedAddAudit and NestedAligned predictions that differed by up to 0.083 (library versions), which is why the frozen run is not done in `SYS`. No package is installed or upgraded in either environment before the run.

All commands are run from the repository folder. `C` is `..\LockboxC_Data` (the folder `LockboxC_Data` next to the repository). `REG` is `lockbox_c\run_registry_lockbox_C.json`. On Windows, before step 2, set `TABPFN_NO_BROWSER` to `true` (the license was accepted before the dry run).

1. Frozen methods, one run for each panel with `VENV` (may be run in parallel, each into its own folder):
   `VENV run_study.py --registry REG --archive-root data --lockbox-b-root C --roles lockbox_B --panels PANEL --allow-lockbox --integrity-record protocol\integrity_record_lockbox_C.json --out runs\lockbox_C_PANEL`
   for PANEL in Mologni2015_ALK, Nakazawa2025_FLT3, Tangpeerachaikul2025_ROS1, Lin2024_ALK. Each panel and budget is run exactly once. The prediction files of the four folders are copied into `runs\lockbox_C\all`, and `VENV integrity.py hash-dir runs\lockbox_C\all` is recorded.
2. Extension comparators, one run for all four panels with `SYS`:
   `SYS ext\run_ext.py predict --registry REG --archive-root data --lockbox-b-root C --roles lockbox_B --methods RidgeTuned,SoftImpute,KNN,GP,TabPFN --allow-lockbox --integrity-record protocol\integrity_record_lockbox_C.json --ext-integrity-record protocol\ext_integrity_record.json --out runs\lockbox_C_ext`
3. Merge, with `VENV`: `VENV ext\run_ext.py merge --base runs\lockbox_C\all --ext runs\lockbox_C_ext --out runs\lockbox_C\merged`
4. Frozen evaluator, with `VENV`: `VENV evaluator.py --runs runs\lockbox_C\merged --archive-root data --lockbox-b-root C --registry REG --roles lockbox_B --score-lockbox --out results\lockbox_C`
5. Comparator table, with `VENV`: `VENV ext\paired_vs_ser.py --runs runs\lockbox_C\merged --archive-root data --lockbox-b-root C --registry REG --roles lockbox_B --score-lockbox --out results\lockbox_C\ext_paired`
6. H1-C, H2-C, H3-C, with `VENV`: `VENV lockbox_c\score_lockbox_C.py --runs runs\lockbox_C\merged --archive-root data --lockbox-b-root C --registry REG --roles lockbox_B --score-lockbox --out results\lockbox_C\scores`
7. Environment records: `VENV lockbox_c\record_environment.py --out results\lockbox_C\environment_frozen.json` and `SYS lockbox_c\record_environment.py --out results\lockbox_C\environment_ext.json`

Rules for the run: the frozen and extension code are not changed. A run that stops with an error before writing the prediction file of a panel and budget is repeated with the same command into a new folder after the cause (for example a full disk) is removed outside the code; no result is looked at in between, and the error and the repeat are disclosed. If the frozen code itself raises an error for a panel, that panel and budget is reported as "failed to run" with the error text, the evaluator's own handling of incomplete configurations applies, and the summaries are reported on what ran, labelled as incomplete. Nothing is dropped or changed because of a result.

## 8. Timeline

The amendment planned: candidate list closed 12 Dec 2026, registration 15 Dec, scoring 17 Dec. The work was done earlier and these dates were moved up; nothing else was changed. The candidate list is closed on the registration date given at the top of this text (rule C7 allows additions only until 12 Dec; none was added after the inclusion record of 6 Dec, which lists four admitted and four not admitted candidates). This registration: the date at the top of this text. The Lockbox C run and scoring follow after it, on the same or the next day, with the commands of section 7. A rehearsal of the same command chain, on one Lockbox B panel (Takei2025_ALK, both budgets; already scored and public), was done on 6 Dec 2026 (disclosure 7). Immediately before the run these checks are made and their output kept: the tag `freeze-lockbox-c` exists, the working tree has no uncommitted change, and no code file, registry or record named in sections 3 and 6 differs from the tag (`git diff freeze-lockbox-c --stat` lists at most added files); `integrity.py verify` passes with `protocol/integrity_record_lockbox_C.json`; `ext/run_ext.py check` passes with `protocol/ext_integrity_record.json`; the package versions equal those of section 7. Results are reported whatever they are.

## 9. Disclosures

1. Single author; no independent curator; all tables transcribed by the author from published tables or supplements; source licences differ and are recorded per panel.
2. The ALK panels share variant names with development and Lockbox A panels (names only, never measurements); nothing is excluded or reweighted for this.
3. H2-C, H3-C and the further comparators were named after Lockbox A and B were scored, because RidgeSupports beat SER on Lockbox B. They are post hoc in origin and tested prospectively on Lockbox C only.
4. The development numbers of the further comparators are optimistic: their settings were chosen on the same panels (addendum, section 3).
5. Four panels is a small sample; intervals are wide. Nakazawa has one budget (k = 2).
6. Corrections already recorded: `protocol/ERRATA_2026-12.md` (two entries).
7. Rehearsal on Lockbox B, 6 Dec 2026 (IST), after the extension tag `freeze-ext-2026-12-06` and before this registration. To test the run path, the frozen methods were run on Takei2025_ALK k = 3 in two environments (the 24 Nov prediction file was reproduced byte for byte in `.venv`; section 7), and then the whole chain of section 7 was run once on Takei2025_ALK, both budgets, in folder `runs/rehearsal_chain` (not committed): the five further comparators, merge, evaluator, comparator table, the Lockbox C scoring script in partial mode, and the environment records. This is the post hoc Lockbox B run that the addendum allows after the tag; no setting, rule or code was changed after it, and the post hoc Lockbox A and B tables will repeat these Takei numbers. The results were seen: on Takei2025_ALK the gains over XGBoost were SER 28.32%, RidgeSupports 28.91%, GP 31.22%, RidgeTuned 26.54%, TabPFN 20.58%, KNN 11.32%, SoftImpute 10.51%. No model of any kind has touched any Lockbox C panel.
8. Dates moved up. The amendment planned registration on 15 Dec and scoring on 17 Dec 2026; both were moved earlier by the author because the code, records and checks were ready. This changes no rule, panel, method or reading.
