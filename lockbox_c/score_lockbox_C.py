"""Lockbox C scoring: H1-C, H2-C and H3-C, with the frozen evaluator's estimand and bootstrap draws.

    python lockbox_c/score_lockbox_C.py --runs <predictions folder> --archive-root data \
        --lockbox-b-root ../LockboxC_Data --registry lockbox_c/run_registry_lockbox_C.json \
        --roles lockbox_B --score-lockbox --out results/lockbox_C

Rules implemented (protocol/AMENDMENT_2026-12-06_LOCKBOX_C.md section 6 and protocol/ADDENDUM_2026-12-06_H3C.md section 3):

H1-C  Equal-study mean gain of SER over XGBoost (gains averaged over budgets within a study). Interval: percentile 95%
      over the evaluator's 10,000 residue-site bootstrap draws (seed 20261112). Supportive if the estimate is above zero;
      confirmatory only if it is above 2%, the interval is above zero and at least three studies are scored.
H2-C  SER minus RidgeSupports, same estimand, same draws (paired). SER better if the interval is above zero,
      ridge better if below zero, otherwise no clear difference. One comparison, no adjustment.
H3-C  Rule: RidgeSupports if the panel has 11 or fewer residue sites, else SER. Right pick: the picked method's gain is at
      least the other method's gain minus 1.0 point. Reported: right picks out of the studies, equal-study mean gain of the
      rule, of always-SER and of always-RidgeSupports, rule minus SER and rule minus ridge with 95% intervals from the same
      draws, and (descriptively) the picks at T = 10 and T = 12. Supported if at least 3 right picks of 4 and the rule's mean
      gain is at least the larger fixed-choice mean; never called confirmatory.
Descriptive sensitivity of H1-C without the ALK panels (study names ending in _ALK), same draws.

The bootstrap matrices depend on the sorted set of studies, so every Lockbox C study must be scored together; the script
refuses a partial set unless --allow-partial is given (rehearsals only).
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

SER, RIDGE, XGB = ev.PRIMARY, "RidgeSupports", ev.REFERENCE
SITE_THRESHOLD = 11
TOLERANCE = 1.0
PRACTICAL = 2.0


def per_study(studies: dict, method: str, mats: dict):
    rows, boot = ev.study_table(studies, method, mats)
    per, pb = ev.study_gains(rows, boot)
    return rows, per, pb


def _mean_boot(pbs):
    return np.mean(pbs, axis=0)


def _ci(x):
    lo, hi = ev.percentile_ci(x)
    return [lo, hi]


def h1c(per_s: dict, pb_s: dict) -> dict:
    names = sorted(per_s)
    est = float(np.mean([per_s[s] for s in names]))
    ci = _ci(_mean_boot([pb_s[s] for s in names]))
    if est > PRACTICAL and ci[0] is not None and ci[0] > 0 and len(names) >= 3:
        reading = "confirmatory"
    elif est > 0:
        reading = "supportive"
    else:
        reading = "not supported"
    return {"studies": names, "gain_percent": est, "ci95": ci, "reading": reading,
            "criteria": {"point_above_2": bool(est > PRACTICAL), "interval_above_zero": bool(ci[0] is not None and ci[0] > 0),
                         "at_least_three_studies": len(names) >= 3},
            "per_study_gain": {s: float(per_s[s]) for s in names}}


def h2c(per_s: dict, pb_s: dict, per_r: dict, pb_r: dict) -> dict:
    names = sorted(set(per_s) & set(per_r))
    diff = float(np.mean([per_s[s] - per_r[s] for s in names]))
    bd = _mean_boot([pb_s[s] - pb_r[s] for s in names])
    ci = _ci(bd)
    reading = "SER better" if ci[0] > 0 else "ridge better" if ci[1] < 0 else "no clear difference"
    return {"studies": names, "ser_minus_ridge": diff, "ci95": ci, "p_two_sided": ev.bootstrap_p(bd), "reading": reading,
            "ser_gain": float(np.mean([per_s[s] for s in names])), "ridge_gain": float(np.mean([per_r[s] for s in names]))}


def picks_at(sites: dict, threshold: int) -> dict:
    return {s: (RIDGE if n <= threshold else SER) for s, n in sites.items()}


def h3c(per_s, per_r, pb_s, pb_r, sites: dict, threshold: int = SITE_THRESHOLD, tol: float = TOLERANCE, with_boot: bool = True) -> dict:
    names = sorted(per_s)
    picks = picks_at({s: sites[s] for s in names}, threshold)
    pick_gain = {s: per_r[s] if picks[s] == RIDGE else per_s[s] for s in names}
    other_gain = {s: per_s[s] if picks[s] == RIDGE else per_r[s] for s in names}
    right = {s: bool(pick_gain[s] >= other_gain[s] - tol) for s in names}
    out = {"threshold": threshold, "tolerance": tol, "studies": names, "sites": {s: int(sites[s]) for s in names}, "picks": picks,
           "pick_gain": {s: float(pick_gain[s]) for s in names}, "ser_gain": {s: float(per_s[s]) for s in names},
           "ridge_gain": {s: float(per_r[s]) for s in names}, "right_pick": right, "right_picks": int(sum(right.values())),
           "of": len(names), "rule_mean_gain": float(np.mean(list(pick_gain.values()))),
           "always_ser_mean_gain": float(np.mean([per_s[s] for s in names])),
           "always_ridge_mean_gain": float(np.mean([per_r[s] for s in names]))}
    if with_boot:
        pb_pick = {s: pb_r[s] if picks[s] == RIDGE else pb_s[s] for s in names}
        d_ser = _mean_boot([pb_pick[s] - pb_s[s] for s in names])
        d_rdg = _mean_boot([pb_pick[s] - pb_r[s] for s in names])
        out["rule_minus_ser"] = {"estimate": out["rule_mean_gain"] - out["always_ser_mean_gain"], "ci95": _ci(d_ser)}
        out["rule_minus_ridge"] = {"estimate": out["rule_mean_gain"] - out["always_ridge_mean_gain"], "ci95": _ci(d_rdg)}
    return out


def h3c_reading(r: dict) -> str:
    best_fixed = max(r["always_ser_mean_gain"], r["always_ridge_mean_gain"])
    ok = r["right_picks"] >= 3 and r["rule_mean_gain"] >= best_fixed
    return "supported" if ok else "not supported"


def sensitivity_without(per_s, pb_s, drop: list) -> dict:
    names = sorted(s for s in per_s if s not in set(drop))
    if not names:
        return {"studies": [], "available": False}
    est = float(np.mean([per_s[s] for s in names]))
    return {"available": True, "studies": names, "left_out": sorted(set(drop) & set(per_s)), "gain_percent": est,
            "ci95": _ci(_mean_boot([pb_s[s] for s in names])), "note": "descriptive; same draws as H1-C"}


def load_studies(registry, roots, roles, runs_dir, allow_lockbox, panels=None):
    studies, missing = {}, []
    for name in dp.panels_by_role(registry, roles):
        if panels and name not in panels:
            continue
        panel = dp.load_panel(registry, name, roots, allow_lockbox=allow_lockbox)
        for k in panel.budgets():
            f = Path(runs_dir) / f"{name}_k{k}_predictions.csv.gz"
            if not f.exists():
                missing.append(f.name)
                continue
            preds, failures, ids = ev.load_predictions_csv(f)
            ep = dp.build_episodes(panel, k)
            if not np.array_equal(ids, ep.ids):
                raise SystemExit(f"{f.name}: episode ids do not match the registered manifest")
            studies.setdefault(name, {})[k] = ev.score_runs(panel, ep, preds, failures)
    return studies, missing


def score(studies: dict, draws: int = 10000, seed: int = dp.SEED) -> dict:
    mats = ev.bootstrap_matrices(studies, draws, seed)
    rows_s, per_s, pb_s = per_study(studies, SER, mats)
    rows_r, per_r, pb_r = per_study(studies, RIDGE, mats)
    for nm, per in (("SER", per_s), ("RidgeSupports", per_r)):
        bad = [s for s, v in per.items() if v is None]
        if bad:
            raise SystemExit(f"{nm}: gain undefined (XGBoost MAE is zero) in {bad}")
    sites = {s: next(iter(studies[s].values())).n_sites for s in studies}
    res = {"seed": seed, "draws": draws, "studies": sorted(studies), "sites": sites,
           "budgets": {s: sorted(studies[s]) for s in sorted(studies)},
           "H1_C": h1c(per_s, pb_s), "H2_C": h2c(per_s, pb_s, per_r, pb_r)}
    h3 = h3c(per_s, per_r, pb_s, pb_r, sites, SITE_THRESHOLD)
    h3["reading"] = h3c_reading(h3)
    res["H3_C"] = h3
    res["H3_C_descriptive_thresholds"] = {f"T={t}": h3c(per_s, per_r, pb_s, pb_r, sites, t, with_boot=False) for t in (10, 12)}
    res["H1_C_without_ALK"] = sensitivity_without(per_s, pb_s, [s for s in per_s if s.endswith("_ALK")])
    res["failed_episodes"] = {m: {f"{r['study']}|k{r['budget']}": r["failed_episodes"] for r in rows if r["failed_episodes"]}
                              for m, rows in ((SER, rows_s), (RIDGE, rows_r))}
    return res


def fmt(x, nd=2):
    return "undefined" if x is None else f"{x:.{nd}f}"


def markdown(res: dict) -> str:
    h1, h2, h3 = res["H1_C"], res["H2_C"], res["H3_C"]
    L = ["# Lockbox C results (scoring script output)", "",
         f"Studies scored: {', '.join(res['studies'])}. Bootstrap: {res['draws']} residue-site draws, seed {res['seed']}.", "",
         "## H1-C: SER against XGBoost", "",
         f"Equal-study mean gain **{fmt(h1['gain_percent'])}%** (95% interval {fmt(h1['ci95'][0])} to {fmt(h1['ci95'][1])}). Reading: **{h1['reading']}**.",
         f"Criteria: point above 2%: {h1['criteria']['point_above_2']}; interval above zero: {h1['criteria']['interval_above_zero']}; at least three studies: {h1['criteria']['at_least_three_studies']}.", "",
         "## H2-C: SER minus RidgeSupports", "",
         f"SER {fmt(h2['ser_gain'])}%, RidgeSupports {fmt(h2['ridge_gain'])}%. Difference **{fmt(h2['ser_minus_ridge'])}** points (95% interval {fmt(h2['ci95'][0])} to {fmt(h2['ci95'][1])}). Reading: **{h2['reading']}**.", "",
         f"## H3-C: rule 'RidgeSupports if {h3['threshold']} or fewer sites, else SER'", "",
         "| Study | Sites | SER gain % | Ridge gain % | Pick | Right pick |", "|---|---|---|---|---|---|"]
    for s in h3["studies"]:
        L.append(f"| {s} | {h3['sites'][s]} | {fmt(h3['ser_gain'][s])} | {fmt(h3['ridge_gain'][s])} | {h3['picks'][s]} | {'yes' if h3['right_pick'][s] else 'no'} |")
    L += ["", f"Right picks: **{h3['right_picks']} of {h3['of']}**. Mean gain: rule {fmt(h3['rule_mean_gain'])}%, always SER {fmt(h3['always_ser_mean_gain'])}%, always RidgeSupports {fmt(h3['always_ridge_mean_gain'])}%.",
          f"Rule minus SER: {fmt(h3['rule_minus_ser']['estimate'])} (95% interval {fmt(h3['rule_minus_ser']['ci95'][0])} to {fmt(h3['rule_minus_ser']['ci95'][1])}). "
          f"Rule minus RidgeSupports: {fmt(h3['rule_minus_ridge']['estimate'])} (95% interval {fmt(h3['rule_minus_ridge']['ci95'][0])} to {fmt(h3['rule_minus_ridge']['ci95'][1])}).",
          f"Reading: **{h3['reading']}** (never confirmatory).", "", "Descriptive, other thresholds:", ""]
    for key, r in res["H3_C_descriptive_thresholds"].items():
        pk = ", ".join(s + "=" + r["picks"][s] for s in r["studies"])
        L.append(f"- {key}: picks {pk}; right picks {r['right_picks']} of {r['of']}; rule mean gain {fmt(r['rule_mean_gain'])}%.")
    w = res["H1_C_without_ALK"]
    L += ["", "## Descriptive: H1-C without the ALK panels", ""]
    if w.get("available"):
        L.append(f"Studies {', '.join(w['studies'])} (left out: {', '.join(w['left_out']) or 'none'}). Gain {fmt(w['gain_percent'])}% (95% interval {fmt(w['ci95'][0])} to {fmt(w['ci95'][1])}).")
    else:
        L.append("No study left.")
    if res.get("failed_episodes", {}).get(SER) or res.get("failed_episodes", {}).get(RIDGE):
        L += ["", f"Failed episodes (counted by the evaluator): {json.dumps(res['failed_episodes'])}"]
    return "\n".join(L) + "\n"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--runs", required=True)
    p.add_argument("--archive-root", required=True)
    p.add_argument("--lockbox-b-root", default=None)
    p.add_argument("--registry", default=None)
    p.add_argument("--roles", default="lockbox_B")
    p.add_argument("--panels", default=None)
    p.add_argument("--score-lockbox", action="store_true")
    p.add_argument("--allow-partial", action="store_true", help="rehearsals only: score a subset of panels or budgets")
    p.add_argument("--draws", type=int, default=10000)
    p.add_argument("--out", required=True)
    a = p.parse_args(argv)
    roles = a.roles.split(",")
    if set(roles) & set(dp.LOCKBOX_ROLES) and not a.score_lockbox:
        p.error("lockbox roles need --score-lockbox (scoring join is a curator step after registration)")
    registry = dp.load_registry(a.registry)
    roots = {"archive": a.archive_root}
    if a.lockbox_b_root:
        roots["lockbox_b"] = a.lockbox_b_root
    only = set(a.panels.split(",")) if a.panels else None
    studies, missing = load_studies(registry, roots, roles, a.runs, a.score_lockbox, only)
    if not studies:
        raise SystemExit("no predictions found")
    if missing and not a.allow_partial:
        raise SystemExit("missing prediction files (all studies must be scored together): " + ", ".join(missing))
    res = score(studies, a.draws)
    res["partial_rehearsal"] = bool(a.allow_partial and missing)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "LOCKBOX_C_SCORES.json").write_text(json.dumps(res, indent=2, default=ev._default) + "\n", encoding="utf-8")
    (out / "LOCKBOX_C_SCORES.md").write_text(markdown(res), encoding="utf-8")
    print(markdown(res))


if __name__ == "__main__":
    main()
