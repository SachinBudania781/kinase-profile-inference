# Lockbox C: run notes

Record of how the one-shot Lockbox C run went, written after scoring. The commands are those of section 7 of the registered Part 2 text (`protocol/PART2_REGISTRATION_AS_REGISTERED.md`, OSF `cj9ta`); the code state is tag `freeze-lockbox-c` (commit 03b592f50e83f91c93818cc12ed4a9e83d32b3eb) with the extension freeze `freeze-ext-2026-12-06`.

## Timing

- OSF registration of Part 2: 2026-12-10 14:35:11 UTC.
- Start markers written by the lockbox gate: 2026-12-10 14:43:29 UTC (extension run) and 14:43:31 UTC (four frozen runs, one marker each, identical content). Last prediction file written about 16:00 UTC.
- Frozen code bundle in every marker: `a74a4b61178ed5baaaf96081af61409105627e3dad05f2a7485c10fb13a5bb58`. Extension code bundle: `60202902c3a9e19f01d2f66d41965ba88c2437a77d8dec65c54f63b3c882d02d`.

## What ran

- Frozen methods in the `.venv` environment (Python 3.13.14, numpy 2.5.4, scipy 1.18.1, scikit-learn 1.9.1, xgboost 3.4.1, torch 2.15.0+cpu), one process per panel, each panel and budget run once. Panels and budgets: Mologni2015_ALK k=2 and k=3, Nakazawa2025_FLT3 k=2, Tangpeerachaikul2025_ROS1 k=2 and k=3, Lin2024_ALK k=2 and k=3 (9,558 episodes).
- Extension comparators (RidgeTuned, SoftImpute, KNN, GP, TabPFN) in the system Python (numpy 2.3.0, pandas 2.3.0, scikit-learn 1.7.0, scipy 1.15.3, xgboost 3.4.1, tabpfn 10.3.0, torch 2.7.1+cpu), one process for all panels. No extension method used its fallback on any episode (`fallback_episodes` is 0 in `run_record/ext_run_manifest.json`).
- No run stopped with an error, no run was repeated, and no code, configuration or setting was changed. The environment records are `environment_frozen.json` and `environment_ext.json`; both match the versions in the registered text.

## Frozen-code errors (reported under the registered rule)

The frozen code raised errors on some episodes of Mologni2015_ALK; the registered rule applies (those episodes are failed, the evaluator's handling of incomplete configurations applies, and the summaries are on what ran, labelled incomplete). All failed episodes are in fold 0, 180 of 480 episodes in each budget:

- k=2: SAER-7g, AlignedAddAudit and NestedAligned: `exception:ValueError:Found array with 1 sample(s) (shape=(1, 6)) while a minimum of 2 is required by GaussianMixture.`
- k=3: the same three methods with the same error, and CovarianceLocalMedian: `insufficient_eligible_training_profiles`.

The primary method SER, the reference XGBoost, QueryMedian, RidgeSupports and all five extension comparators have no failed episode on any panel. In `panel_budget_table.csv` the rows of the four affected methods on Mologni2015_ALK are computed on the 300 episodes that ran (column `failed_episodes` is 180) and are incomplete. The three SAER-family methods and CovarianceLocalMedian are descriptive in Part 2; H1-C, H2-C and H3-C use SER, XGBoost and RidgeSupports and are not affected.

## Checksums

`run_record/` holds the run manifests and start markers, `hash_dir_frozen_predictions.txt` (the `integrity.py hash-dir` value of the folder with the 14 frozen prediction and decision files), and SHA-256 lists of the frozen, extension and merged prediction files. The prediction files themselves are not tracked (the `runs/` folder is ignored; they can be regenerated).
