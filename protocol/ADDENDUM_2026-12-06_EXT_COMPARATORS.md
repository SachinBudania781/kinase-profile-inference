# Addendum to the Lockbox C amendment: extra comparators (settings fixed on development panels)

**Status.** Written 2026-12-06 (IST), after the four Lockbox C panels were built and hashed, and before any model has been run on any Lockbox C panel. It carries out the line "Further comparators" in section 6 of `protocol/AMENDMENT_2026-12-06_LOCKBOX_C.md` (commit `b55c06d`). Nothing else in the amendment is changed. The H3-C addendum (commit `3bf5347`) is separate and untouched.

## 1. What is registered here

Five comparators, all outside the frozen release: **RidgeTuned, SoftImpute, KNN, GP, TabPFN**. They are confirmatory comparators on Lockbox C (reading in section 5) and are labelled post hoc on Lockbox A and Lockbox B. None is added after the Lockbox C data hash is recorded (`70c94cde...`, episode manifest `e2343c91...`).

*Post hoc origin.* They were named in the amendment on 6 Dec 2026, after Lockbox A and B had been scored, because plain RidgeSupports beat SER on Lockbox B (22.88% against 16.78%). The reason for adding them is to answer the question "does SER lose only to ridge, or to other simple methods that a reviewer would also try?"

## 2. The methods

All five predict the query inhibitor's response for an episode (variant, query, supports) from the variant's measured supports and from the training variants, which are all variants outside the episode's own residue-site fold (the registered folds, seed 20261112). The hidden query response is never read; a test checks that changing every other value in the held-out fold leaves a prediction unchanged. A prediction is clipped to the training range of the query inhibitor. If a method cannot predict an episode (too few complete training rows), the training median of the query inhibitor is used and the episode is counted as a fallback; the fallback counts are reported per method and panel.

| Method | What it does | Setting fixed on development |
| --- | --- | --- |
| RidgeTuned | Ridge on the support responses (scaled by training SD, intercept not penalised), fitted per (query, support set). Penalty = lambda times the number of complete training rows. | lambda = 0.01 |
| SoftImpute | Soft-thresholded SVD completion of the training response matrix (columns centred), then a ridge fold-in of the new variant from its supports. | threshold 0.02 of the largest singular value, rank 1 |
| KNN | Training variants with all supports and the query measured; supports standardised by training SD; the K nearest by Euclidean distance; their query responses are aggregated. Ties go to the earlier training row. | K = 20, median |
| GP | Gaussian-process regression per (query, support set), fixed kernel: RBF on standardised supports plus an optional linear term, target standardised, at most 300 training rows (seeded subsample). No marginal-likelihood fitting. | length 1, noise variance 2, linear weight 1 |
| TabPFN | TabPFN regressor on the same episode features as the XGBoost reference, library defaults, one fit per outer fold on at most 2,000 training episodes (seeded subsample). Nothing is tuned. | context cap 2,000 |

**TabPFN rule.** The model weights are on Hugging Face, which this build machine could not reach, so TabPFN has not been run anywhere yet. Rule, fixed now: TabPFN is run on Lockbox C if and only if its development dry run (Lee2026_EGFR, all episodes, `ext/run_ext.py predict --methods TabPFN`) completes on the curator machine before the Part 2 registration. If it does, TabPFN joins the family of comparators (five); the installed `tabpfn` and `torch` versions are recorded. If it does not, TabPFN is declared "not run" with the reason and the family has four. The decision cannot depend on any Lockbox C result.

## 3. How the settings were fixed (development panels only)

*Data.* The ten development panels (six core_dev, four stress_test); no lockbox panel was read. For each panel and budget, a seeded random sample of up to 3,000 episodes (seed 20261112 with a hash of the panel name and budget) was predicted for every candidate setting. Loss is the registered primary loss (absolute error to the reported number). A setting's score is 100 x (MAE of XGBoost - MAE of the setting) / MAE of XGBoost on the sampled episodes, with XGBoost taken from the frozen development run (`runs/dev_final/all`), averaged over budgets within a study and then over the ten studies with equal weight (the evaluator's averaging). The setting with the highest score is fixed; ties go to the earlier entry of the grid.

*Candidate grids.* RidgeTuned: lambda in 0.003, 0.01, 0.03, 0.1, 0.3, 1, 3. KNN: K in 5, 10, 20, 40, 80 by mean or median. GP: length in 1, 2, 4, 8; noise in 0.2, 0.5, 1, 2; linear weight in 0, 1, 4. SoftImpute: threshold fraction in 0.005, 0.01, 0.02, 0.05, 0.1; rank in 1, 2, 4.

*One grid shift, disclosed.* In the first pass, GP used length 0.5, 1, 2, noise 0.05, 0.2, 0.5, linear 0, 1, and SoftImpute used threshold fractions 0.05 to 0.5 and ranks 2, 4, 8. The best setting of both sat at the edge of its grid (GP: length 2, noise 0.5, linear 1, score 2.10; SoftImpute: threshold 0.05, rank 2, score -5.12). Each grid was therefore shifted once toward that edge, to the grids above, and the whole selection was rerun. **No further change is allowed.** After the shift, GP's best noise (2) is the largest value in its grid and SoftImpute's best rank (1) is its smallest possible value; both were accepted without another shift. RidgeTuned and KNN were interior in the first pass and unchanged (identical results on the rerun). The first-pass outputs are kept in `ext/results/selection_pass1/` and `ext/results/settings_pass1.json`.

*Development scores of the fixed settings (same sampled episodes).*

| Method | Equal-study mean gain over XGBoost, development | 
| --- | --- |
| GP | 2.71% |
| RidgeTuned | 1.44% |
| KNN | -0.18% |
| SoftImpute | -3.53% |
| For comparison, frozen SER | 4.05% |
| For comparison, frozen RidgeSupports | 1.80% |

*Full development run with the fixed settings (all episodes, frozen evaluator, 10,000 draws).* GP 2.77% (95% CI 0.45 to 5.15), RidgeTuned 1.36% (-1.01 to 4.77), KNN 0.17% (-2.23 to 4.00), SoftImpute -3.35% (-6.49 to 1.00); SER 4.24% (2.91 to 5.28), reproducing the registered development result. SER minus each method, paired (`ext/paired_vs_ser.py`): GP 1.47 (-0.93 to 2.83), RidgeTuned 2.88 (-0.81 to 4.28), KNN 4.07 (0.52 to 5.73), SoftImpute 7.59 (2.92 to 9.82). **These are not independent evidence:** the settings were chosen on the same panels, so every comparator's development number is optimistic. Files: `ext/results/dev_merged_eval/results.json`, `ext/results/dev_paired/paired_vs_ser.json`.

*Fallbacks on development.* None for any method (the development panels are dense).

## 4. Code and hashes

- Extension code, tests and fixed settings are in `ext/`, outside the files that the frozen integrity record covers (top-level `*.py`, `tests/*.py`, `configs/*.json`, `requirements.txt`). The frozen record was checked after `ext/` was added: code, configuration and data still match (frozen code bundle `a74a4b61178ed5baaaf96081af61409105627e3dad05f2a7485c10fb13a5bb58`).
- Extension integrity record: `protocol/ext_integrity_record.json`, bundle SHA-256 `60202902c3a9e19f01d2f66d41965ba88c2437a77d8dec65c54f63b3c882d02d`. Key files: `ext/comparators.py` `d0ee7e38638bd47e084f1a55ca353341954bf25e505ed56f0d9124131456c947`; `ext/settings_fixed.json` `74e8ef7564afe3acaf2988cf290b825d5741de630684766b1afcd2fba61bc86f`; `ext/run_ext.py` `e0fcb6608b6e5f4e1b68c28a794134807e4608f6846167fb613fed3f03efe29b`; `ext/paired_vs_ser.py` `09cc6cdc8cd9c869df678e57fa9efa0aa0edfe269f72196ba1ba84a62b0f8c3a`; `ext/select_settings.py` `b227d14f080480ea71bc3cd05707c50b47b5a0bd5c31590f9ca13a729d2ba3ab`.
- Tag `freeze-ext-2026-12-06` marks the commit that contains these files and this addendum.
- Selection outputs: `ext/results/selection` (72 files, bundle `ddb9a65bfb0563906f7d46f0f25f4c089c2c61bfcfbe1528f06cb64e439b33f8`), first pass `ext/results/selection_pass1` (`cda7f8ec54281840e5224a50403b09f96a5396c9b129249a538727d636642105`).
- Tests: 34 passed in the build container (Python 3.13.18, numpy 2.5.3, scipy 1.18.1, scikit-learn 1.9.1, xgboost 3.4.1): equality with scikit-learn's Ridge and Gaussian-process regressor, a brute-force nearest-neighbour check, soft-thresholded SVD on a complete matrix, no use of any held-out value other than the episode's supports (all four methods), training rows equal to the other folds, determinism, subset equal to full prediction, fallback flags, TabPFN fold logic with a stand-in model, merge into the frozen prediction files and scoring by the frozen evaluator, the lockbox gate (refusal without flags, refusal on a changed hash, refusal of a second run), and the paired comparison.
- Development runs used the build VM (Python 3.10.12, numpy 2.2.6, scipy 1.15.3). The comparators use only numpy.

## 5. How the comparators are read on Lockbox C

- **Estimand.** For comparator m, D_m = equal-study mean over the admitted Lockbox C studies of (gain of SER over XGBoost minus gain of m over XGBoost), gains averaged over budgets within a study. Interval: percentile 95% over the evaluator's 10,000 residue-site draws, the same draws for SER and m, so the difference is paired (`ext/paired_vs_ser.py`).
- **Reading.** SER better than m if the interval is above zero; m better than SER if it is below zero; otherwise no clear difference.
- **Family.** Holm step-down at alpha 0.05 over the comparators that are run (four, or five if TabPFN runs), on the evaluator's two-sided bootstrap p. The Holm result is the registered claim for the family; the unadjusted interval is reported beside it. H2-C (SER against RidgeSupports) is separate and unadjusted, as registered.
- **Also reported, descriptive.** Each comparator's own gain over XGBoost with its interval, the fallback count per method and panel, and the per-study differences.
- **Lockbox A and B.** The same table, run only after the tag `freeze-ext-2026-12-06` exists, labelled post hoc. Lockbox C is never pooled with A or B.
- **No claim of superiority is needed.** A comparator that beats SER on Lockbox C is reported as such; the registered hypotheses H1-C to H3-C are unchanged.

## 6. Order of work on Lockbox C

Frozen `run_study.py` first, then `ext/run_ext.py predict`, then `ext/run_ext.py merge`, then the frozen `evaluator.py` and `ext/paired_vs_ser.py` on the merged folder. Both run steps check their integrity records and refuse a second run into the same folder. The Lockbox C run command lines are given in the Part 2 registration text.

## 7. Disclosures

1. The settings were chosen on the ten development panels and are evaluated on the same panels in section 3; those numbers are optimistic and are not evidence for or against any comparator.
2. GP and SoftImpute grids were shifted once after the first pass (section 3). A second look at the same panels with another shift is not allowed.
3. Selection used a seeded sample of at most 3,000 episodes per panel and budget, not every episode; the full development run in section 3 used every episode and gave nearly the same gains (GP 2.77 against 2.71, RidgeTuned 1.36 against 1.44, KNN 0.17 against -0.18, SoftImpute -3.35 against -3.53).
4. RidgeTuned scored below the frozen RidgeSupports on development (1.36% against 1.72%, full run). It is kept because it was named in the amendment.
5. The settings picker was sped up once by running outer folds in parallel; a test confirmed identical predictions.
6. TabPFN has not been run on any panel by this build (section 2). Its status is decided by the rule above.
7. The five comparators were named after Lockbox B was scored (section 1). No model of any kind has been run on any Lockbox C panel.
