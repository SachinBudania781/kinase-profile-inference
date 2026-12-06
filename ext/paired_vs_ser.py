"""SER minus each other method, same estimand and same bootstrap draws as the frozen evaluator.

    python ext/paired_vs_ser.py --runs <merged predictions> --archive-root <data> --roles core_dev,stress_test --out <dir>

For every method m other than XGBoost and SER: D_m = equal-study mean over studies of
(gain of SER over XGBoost - gain of m over XGBoost), gains averaged over budgets within a study. Interval:
percentile 95% over the evaluator's 10,000 residue-site bootstrap draws (seed 20261112), the same draws for
SER and for m, so the difference is paired. ``p`` is the evaluator's two-sided bootstrap p. For the family of
extension comparators the Holm step-down of the evaluator is applied at alpha 0.05.
Reading: SER better if the interval is above zero, m better if below zero, otherwise no clear difference.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

import data_pipeline as dp  # noqa: E402
import evaluator as ev  # noqa: E402
from ext import comparators as cmp  # noqa: E402

REFERENCE, PRIMARY = ev.REFERENCE, ev.PRIMARY


def paired_vs_ser(studies: dict, draws: int = 10000, seed: int = dp.SEED, methods=None) -> dict:
    mats = ev.bootstrap_matrices(studies, draws, seed)
    methods = methods or sorted({m for n in studies for sc in studies[n].values() for m in sc.preds} - {REFERENCE, PRIMARY})
    rows_s, boot_s = ev.study_table(studies, PRIMARY, mats)
    per_s, pb_s = ev.study_gains(rows_s, boot_s)
    out = {}
    for m in methods:
        rows, boot = ev.study_table(studies, m, mats)
        if not rows:
            continue
        per, pb = ev.study_gains(rows, boot)
        names = sorted(set(per_s) & set(per))
        if not names or any(per_s[s] is None or per[s] is None or pb[s] is None or pb_s[s] is None for s in names):
            out[m] = {"available": False}
            continue
        diff = float(np.mean([per_s[s] - per[s] for s in names]))
        bd = np.mean([pb_s[s] - pb[s] for s in names], axis=0)
        ci = ev.percentile_ci(bd)
        verdict = "SER better" if ci[0] > 0 else "method better" if ci[1] < 0 else "no clear difference"
        out[m] = {"available": True, "studies": names, "ser_minus_method": diff, "ci95": ci, "p": ev.bootstrap_p(bd), "reading": verdict,
                  "method_gain_vs_xgboost": float(np.mean([per[s] for s in names])), "ser_gain_vs_xgboost": float(np.mean([per_s[s] for s in names])),
                  "per_study_ser_minus_method": {s: float(per_s[s] - per[s]) for s in names}}
    fam = {m: out[m]["p"] for m in cmp.EXT_METHODS if m in out and out[m].get("available")}
    if fam:
        h = ev.holm(fam, 0.05)
        for m, rec in h.items():
            out[m]["holm_family"] = list(fam)
            out[m]["holm_threshold"] = rec["threshold"]
            out[m]["holm_reject"] = rec["reject"]
    return out


def markdown(res: dict) -> str:
    lines = ["| Method | Own gain vs XGBoost | SER minus method | 95% interval | p | Reading | Holm (extension family) |", "|---|---|---|---|---|---|---|"]
    for m, r in res.items():
        if not r.get("available"):
            lines.append(f"| {m} | undefined | | | | | |")
            continue
        holm = "" if "holm_reject" not in r else ("rejected" if r["holm_reject"] else "not rejected")
        lines.append(f"| {m} | {r['method_gain_vs_xgboost']:.2f} | {r['ser_minus_method']:.2f} | {r['ci95'][0]:.2f} to {r['ci95'][1]:.2f} | {r['p']:.3f} | {r['reading']} | {holm} |")
    return "\n".join(lines) + "\n"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--runs", required=True)
    p.add_argument("--archive-root", required=True)
    p.add_argument("--lockbox-b-root", default=None)
    p.add_argument("--roles", default="core_dev,stress_test")
    p.add_argument("--score-lockbox", action="store_true")
    p.add_argument("--registry", default=None)
    p.add_argument("--draws", type=int, default=10000)
    p.add_argument("--out", required=True)
    a = p.parse_args(argv)
    roles = a.roles.split(",")
    if set(roles) & set(dp.LOCKBOX_ROLES) and not a.score_lockbox:
        p.error("lockbox roles need --score-lockbox (scoring join is a curator step after the release freeze)")
    registry = dp.load_registry(a.registry)
    roots = {"archive": a.archive_root}
    if a.lockbox_b_root:
        roots["lockbox_b"] = a.lockbox_b_root
    studies = {}
    for name in dp.panels_by_role(registry, roles):
        panel = dp.load_panel(registry, name, roots, allow_lockbox=a.score_lockbox)
        for k in panel.budgets():
            f = Path(a.runs) / f"{name}_k{k}_predictions.csv.gz"
            if not f.exists():
                continue
            preds, failures, ids = ev.load_predictions_csv(f)
            ep = dp.build_episodes(panel, k)
            if not np.array_equal(ids, ep.ids):
                raise SystemExit(f"{f.name}: episode ids do not match the registered manifest")
            studies.setdefault(name, {})[k] = ev.score_runs(panel, ep, preds, failures)
    if not studies:
        raise SystemExit("no predictions found")
    res = paired_vs_ser(studies, a.draws)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "paired_vs_ser.json").write_text(json.dumps(res, indent=2, default=ev._default) + "\n")
    (out / "paired_vs_ser.md").write_text(markdown(res))
    print(markdown(res))


if __name__ == "__main__":
    main()
