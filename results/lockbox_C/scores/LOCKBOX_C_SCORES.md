# Lockbox C results (scoring script output)

Studies scored: Lin2024_ALK, Mologni2015_ALK, Nakazawa2025_FLT3, Tangpeerachaikul2025_ROS1. Bootstrap: 10000 residue-site draws, seed 20261112.

## H1-C: SER against XGBoost

Equal-study mean gain **2.29%** (95% interval -0.57 to 4.85). Reading: **supportive**.
Criteria: point above 2%: True; interval above zero: False; at least three studies: True.

## H2-C: SER minus RidgeSupports

SER 2.29%, RidgeSupports 1.67%. Difference **0.62** points (95% interval -2.90 to 6.65). Reading: **no clear difference**.

## H3-C: rule 'RidgeSupports if 11 or fewer sites, else SER'

| Study | Sites | SER gain % | Ridge gain % | Pick | Right pick |
|---|---|---|---|---|---|
| Lin2024_ALK | 11 | 0.32 | 1.57 | RidgeSupports | yes |
| Mologni2015_ALK | 6 | -0.37 | -4.68 | RidgeSupports | no |
| Nakazawa2025_FLT3 | 18 | 0.91 | 4.60 | SER | no |
| Tangpeerachaikul2025_ROS1 | 19 | 8.31 | 5.19 | SER | yes |

Right picks: **2 of 4**. Mean gain: rule 1.53%, always SER 2.29%, always RidgeSupports 1.67%.
Rule minus SER: -0.77 (95% interval -5.12 to 1.35). Rule minus RidgeSupports: -0.14 (95% interval -2.87 to 4.22).
Reading: **not supported** (never confirmatory).

Descriptive, other thresholds:

- T=10: picks Lin2024_ALK=SER, Mologni2015_ALK=RidgeSupports, Nakazawa2025_FLT3=SER, Tangpeerachaikul2025_ROS1=SER; right picks 1 of 4; rule mean gain 1.22%.
- T=12: picks Lin2024_ALK=RidgeSupports, Mologni2015_ALK=RidgeSupports, Nakazawa2025_FLT3=SER, Tangpeerachaikul2025_ROS1=SER; right picks 2 of 4; rule mean gain 1.53%.

## Descriptive: H1-C without the ALK panels

Studies Nakazawa2025_FLT3, Tangpeerachaikul2025_ROS1 (left out: Lin2024_ALK, Mologni2015_ALK). Gain 4.61% (95% interval 0.92 to 8.04).
