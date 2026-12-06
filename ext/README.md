# ext/ : extra comparators for Lockbox C

Five methods that are **not** part of the frozen release: `RidgeTuned`, `SoftImpute`, `KNN`, `GP`, `TabPFN`.
They are confirmatory comparators on Lockbox C and post hoc on Lockbox A and B. None is added after the
Lockbox C data hash is recorded (amendment 2026-12-06, section 6).

This folder is outside the files the frozen integrity record hashes (`*.py`, `tests/*.py`,
`configs/*.json`, `requirements.txt` at the top level of the repository). It has its own record,
`protocol/ext_integrity_record.json`, and its own tag, `freeze-ext-<date>`.

| File | What it is |
|---|---|
| `comparators.py` | The methods. Imports only the frozen `data_pipeline` (TabPFN also imports `core_models.xgb_features`). |
| `select_settings.py` | Chooses each method's one setting on the ten development panels only. |
| `settings_fixed.json` | The chosen settings (hashed in the extension record). |
| `run_ext.py` | `predict`, `merge` into the frozen prediction files, `record` and `check` the extension hash. |
| `tests/` | Unit tests, leak tests and runner/lockbox-gate tests (synthetic panels only). |
| `results/` | Development selection outputs (first pass kept in `selection_pass1/`). Not hashed. |

Run order on a lockbox (curator step): frozen `run_study.py` first, then `ext/run_ext.py predict`, then
`ext/run_ext.py merge`, then the frozen `evaluator.py` on the merged folder.
