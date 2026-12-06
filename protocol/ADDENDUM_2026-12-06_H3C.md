# Addendum to the Lockbox C amendment: H3-C (decision rule for ridge versus SER)

**Status.** Written 2026-12-06 (IST), after the four Lockbox C panels were built (`protocol/LOCKBOX_C_BUILD_2026-12-06.md`) and before any model has been run on any Lockbox C panel. It supplies the text of H3-C, which section 6 of `protocol/AMENDMENT_2026-12-06_LOCKBOX_C.md` (commit `b55c06d`) listed as "not yet written". Nothing else in the amendment is changed, and the amendment file is untouched.

## 1. The rule

**Use RidgeSupports if the panel has 11 or fewer residue sites, otherwise use SER.** "Sites" is the number of distinct residue sites of the panel after the panel's site rule (the "Sites" column of the build record: Mologni 6, Lin 11, Nakazawa 18, Tangpeerachaikul 19). RidgeSupports means the registered method with its frozen settings, not a tuned version.

## 2. Origin and derivation (development, Lockbox A and Lockbox B only)

*Post hoc origin.* After Lockbox B was scored, RidgeSupports (22.88%) beat SER (16.78%) there (`DEVELOPMENT_LOG.md`, D11), and ridge's advantage was seen to fall with panel size. This rule turns that observation into a fixed, testable statement. It is exploratory on the data it came from.

*Data.* The 20 studies of development (10), Lockbox A (7) and Lockbox B (3), from `results/dev_final`, `results/lockbox_A` and `results/lockbox_B` (`panel_budget_table.csv`). For each study, the gain of SER and of RidgeSupports over XGBoost in percent, averaged over the budgets of that study. Equal weight per study. No Lockbox C file was read.

*Procedure.* The selection rule is stated here, but the full threshold curve, for sites and for variants, was looked at before this text was written. The family is "RidgeSupports if sites <= T, else SER". T is the observed site count that maximises the equal-weight mean gain of the picked method; ties go to the smaller T. The result is T = 11. The script is `dev_tools/h3c_derivation.py` and its output is `dev_tools/results/h3c_derivation.json`.

| Quantity (mean over the 20 studies) | Value |
| --- | --- |
| Always SER | 5.87% |
| Always RidgeSupports | 4.35% |
| The rule (T = 11) | 6.91% |
| Best method chosen per study (oracle, not a rule) | 7.64% |
| The rule with T chosen leaving the studied panel out (leave-one-study-out) | 5.96% |

- The rule picks the method with the higher gain in 15 of 20 studies. Ridge beats SER in 10 of 20.
- Spearman correlation of (ridge gain minus SER gain) with the number of sites is -0.48, and with the number of variants -0.46.
- Shuffle check of the selection: in 5000 random shuffles of the site counts (seed 20261206), the best threshold reached a mean gain of 6.91% or more in 3.5% of them (shuffle median 5.98%).
- Threshold neighbours: T = 12 gives 6.12% and T = 8 gives 6.73%.

**What this does and does not show.** The in-sample gain of the rule over always-SER (1.05 points) is partly selection: T was chosen on the same studies. When T is chosen without the studied panel, the mean gain (5.96%) is about that of always-SER (5.87%). The rule is therefore a hypothesis for Lockbox C to test, not an established rule.

| Study | Role | Sites | Variants | SER gain % | Ridge gain % | Rule picks | Better method |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Nakamura2021_FGFR1_FGFR2_FGFR3 | core_dev | 3 | 72 | 0.00 | 1.62 | RidgeSupports | RidgeSupports |
| Bahcall2022_MET | lockbox_A | 8 | 8 | 0.90 | 7.66 | RidgeSupports | RidgeSupports |
| Gainor2016_ALK | lockbox_A | 8 | 10 | 3.51 | -5.21 | RidgeSupports | SER |
| Peng2024_ROS1 | lockbox_B | 8 | 14 | 19.03 | 23.75 | RidgeSupports | RidgeSupports |
| Villa2024_ALK | lockbox_B | 8 | 9 | 3.00 | 15.96 | RidgeSupports | RidgeSupports |
| OKL2026_multi_kinase | core_dev | 11 | 59 | 4.75 | 7.77 | RidgeSupports | RidgeSupports |
| Takei2025_ALK | lockbox_B | 11 | 12 | 28.32 | 28.91 | RidgeSupports | RidgeSupports |
| Fujino2019_MET | lockbox_A | 12 | 26 | -2.17 | 1.02 | SER | RidgeSupports |
| Zhang2016_ALK | lockbox_A | 12 | 16 | 9.57 | -9.56 | SER | SER |
| Robichaux2021_EGFR | core_dev | 13 | 77 | 6.69 | 4.83 | SER | SER |
| Wylie2017_ABL1 | lockbox_A | 15 | 16 | 7.43 | 3.77 | SER | SER |
| DuongLy2016_multi_kinase | core_dev | 21 | 76 | 8.39 | 10.67 | SER | RidgeSupports |
| KiRHub2026_multi_kinase | core_dev | 48 | 314 | 8.65 | 3.57 | SER | SER |
| Abadie2026_EGFR | lockbox_A | 62 | 370 | 0.98 | -1.05 | SER | SER |
| An2023_EGFR | lockbox_A | 131 | 199 | 4.39 | 4.46 | SER | RidgeSupports |
| Chakraborty2024_SRC | stress_test | 246 | 3375 | 1.08 | -2.84 | SER | SER |
| Lee2026_EGFR | stress_test | 286 | 1588 | 0.65 | -0.74 | SER | SER |
| Estevam2025_MET | core_dev | 287 | 3214 | 9.58 | -6.85 | SER | SER |
| Jung2025_ABL1 | stress_test | 322 | 1836 | 1.68 | -1.89 | SER | SER |
| Oh2026_ALK | stress_test | 331 | 1932 | 0.89 | 1.08 | SER | RidgeSupports |

## 3. The test on Lockbox C

1. **Picks.** By the site counts above: RidgeSupports for Mologni (6) and Lin (11); SER for Nakazawa (18) and Tangpeerachaikul (19). The site counts were public (inclusion record and build record) when this rule was written. T = 11 comes from section 2 and was not set by looking at them.
2. **Gains.** For each Lockbox C study, the gain of SER and of RidgeSupports over XGBoost, averaged over the budgets available for that study (Nakazawa: k = 2 only), as in H1-C.
3. **Right pick.** The picked method's gain is at least the other method's gain minus 1.0 percentage point (a difference under 1 point counts as a right pick either way).
4. **Reported.** The number of right picks out of 4. The equal-weight mean gain of the rule's picks, of always-SER (this equals the H1-C number) and of always-RidgeSupports. The differences rule minus SER and rule minus RidgeSupports, each with a 95% interval from the same 10,000 residue-site bootstrap draws within each study as in 7.3. Descriptively, the picks at T = 10 (which sends Lin to SER) and T = 12.
5. **Reading rule.** *Supported* if the rule makes at least 3 right picks of 4 and its mean gain is at least the larger of the two fixed-choice means. Otherwise *not supported*. H3-C is never called confirmatory: it was derived on data that suggested it, and Lockbox C has 4 studies.
6. **One rule, no change.** The rule, T and the reading rule are not changed after the Part 2 registration, and no other threshold or variable is added as a rival rule.

## 4. Clarification of one phrase in the amendment

Section 6 of the amendment says no further comparator is added "after the Lockbox C data hash is recorded". This is read as: recorded in the Part 2 registration on OSF, as procedure step 5 says. The same hash also stands in `LOCKBOX_C_BUILD_2026-12-06.md`, committed on 2026-12-06, before the further comparators were fixed. No comparator has seen any Lockbox C response value. The further comparators (tuned RidgeSupports, SoftImpute, kNN, GP, TabPFN) are still to be fixed on development panels only, before the Part 2 registration, in code tagged `freeze-ext-<date>`; that will be a second addendum.

## 5. Disclosures

1. Single author, with Claude as assistant; no independent curator.
2. The rule was derived on results that were already scored and public (development, A and B), after Lockbox B was scored. It is post hoc on those data and is tested prospectively only on Lockbox C.
3. The site counts of the Lockbox C panels were known when the rule was written (section 3, item 1).
4. Sites were chosen as the size variable instead of variants after a first look at both: sites had the larger correlation (-0.48 against -0.46) and the slightly better in-sample gain (6.91% against 6.85%, both in `h3c_derivation.json`).
5. The derivation script had a shuffle error at first (the sizes were reshuffled once per threshold instead of once per shuffle); it was caught by comparing with an earlier ad hoc run and fixed before any number was used here. The script and output in the repository are the fixed version.

## 6. Files

| File | SHA-256 |
| --- | --- |
| `dev_tools/h3c_derivation.py` | `4a73862703980f6266d7ff722990b12d3a22b8d2e221a4dfa4416f6e1715b673` |
| `dev_tools/results/h3c_derivation.json` | `1dda5a7b03d7d1ffb94ae7cf23a6a5be09436bfd9cfda3d1e660f58e870d05fc` |
