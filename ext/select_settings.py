"""Choose each tunable comparator's single setting on development panels only.

    python ext/select_settings.py --archive-root <data> --base-runs runs/dev_final/all --out ext/results/selection --jobs 4
    python ext/select_settings.py --finalize --out ext/results/selection --settings-out ext/settings_fixed.json

Rules (written before the numbers were seen):
  * Only roles core_dev and stress_test are loaded. A lockbox role is refused.
  * For every development panel and budget, a seeded random sample of up to ``--sample`` episodes is
    predicted (the same sample for every method and setting). Training rows for each episode are the
    variants outside its residue-site fold, exactly as in the frozen runs.
  * Loss is the registered primary loss: absolute error to the reported number. The score of a setting is
    100 * (MAE_XGBoost - MAE_setting) / MAE_XGBoost on the sampled episodes, XGBoost taken from the
    frozen development run; averaged over budgets within a study, then over the ten studies with equal
    weight (the same averaging as the evaluator).
  * The setting with the highest score is fixed. Ties go to the earlier entry of the candidate grid.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

import data_pipeline as dp  # noqa: E402
from ext import comparators as cmp  # noqa: E402

DEV_ROLES = ("core_dev", "stress_test")
REFERENCES = ("SER", "RidgeSupports", "QueryMedian")


def sample_positions(name: str, k: int, n_episodes: int, size: int) -> np.ndarray:
    if n_episodes <= size:
        return np.arange(n_episodes)
    salt = int(hashlib.sha256(f"{name}|{k}".encode()).hexdigest()[:8], 16)
    rng = np.random.default_rng([dp.SEED, salt])
    return np.sort(rng.choice(n_episodes, size, replace=False))


def read_columns(path: Path, wanted: tuple):
    import csv
    import gzip
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    ids = np.array([r["episode_id"] for r in rows])
    cols = {m: np.array([float(r[m]) if r.get(m, "") != "" else np.nan for r in rows]) for m in wanted if m in rows[0]}
    return ids, cols


_SHARED: dict = {}


def _fold_chunk(fold):
    m, panel, ep, grid, sel = (_SHARED[x] for x in ("method", "panel", "ep", "grid", "sel"))
    keep = sel[panel.folds[ep.i[sel]] == fold]
    return fold, keep, cmp.predict(m, panel, ep, grid, only=keep)


def predict_by_fold(method, panel, ep, grid, sel, workers: int):
    """Same numbers as ``cmp.predict``; folds are independent, so they can run in separate processes."""
    if workers <= 1:
        return cmp.predict(method, panel, ep, grid, only=sel)
    import multiprocessing as mp
    _SHARED.update(method=method, panel=panel, ep=ep, grid=grid, sel=sel)
    with mp.get_context("fork").Pool(workers) as pool:
        parts = pool.map(_fold_chunk, [int(f) for f in np.unique(panel.folds)])
    pred = np.full((len(sel), len(grid)), np.nan)
    fb = np.zeros(pred.shape, dtype=bool)
    where = {int(e): n for n, e in enumerate(sel)}
    for _, keep, (p_, f_) in parts:
        idx = np.array([where[int(e)] for e in keep], dtype=int)
        pred[idx], fb[idx] = p_, f_
    return pred, fb


def run_task(task: dict) -> dict:
    name, k, method = task["panel"], task["k"], task["method"]
    out = Path(task["out"]) / f"{method}__{name}_k{k}.json"
    if out.exists():
        return {"skipped": str(out)}
    t0 = time.time()
    registry = dp.load_registry(task.get("registry"))
    if registry["panels"][name]["role"] not in DEV_ROLES:
        raise SystemExit(f"{name} is not a development panel; refusing.")
    panel = dp.load_panel(registry, name, {"archive": task["archive_root"]}, allow_lockbox=False)
    ep = dp.build_episodes(panel, k)
    ids, cols = read_columns(Path(task["base_runs"]) / f"{name}_k{k}_predictions.csv.gz", ("XGBoost",) + REFERENCES)
    if not np.array_equal(ids, ep.ids):
        raise SystemExit(f"{name} k={k}: frozen development predictions are not on the registered episode manifest")
    sel = sample_positions(name, k, len(ep), task["sample"])
    truth = panel.y[ep.i[sel], ep.q[sel]]
    xgb = cols["XGBoost"][sel]
    ok = np.isfinite(xgb)
    mae_x = float(np.abs(xgb[ok] - truth[ok]).mean())
    refs = {}
    for r in REFERENCES:
        if r in cols:
            v = cols[r][sel]
            both = ok & np.isfinite(v)
            refs[r] = {"mae": float(np.abs(v[both] - truth[both]).mean()), "mae_xgboost_same_episodes": float(np.abs(xgb[both] - truth[both]).mean()),
                       "n": int(both.sum())}
    grid = list(cmp.GRIDS[method])
    pred, fb = predict_by_fold(method, panel, ep, grid, sel, task.get("fold_workers", 1))
    rows = []
    for j, g in enumerate(grid):
        mae = float(np.abs(pred[ok, j] - truth[ok]).mean())
        rows.append({"setting": g, "mae": mae, "gain": 100.0 * (mae_x - mae) / mae_x, "fallback_rate": float(fb[:, j].mean())})
    res = {"panel": name, "k": k, "method": method, "episodes_total": int(len(ep)), "episodes_sampled": int(len(sel)),
           "sample_ids_sha256": hashlib.sha256("\n".join(ep.ids[sel].tolist()).encode()).hexdigest(),
           "mae_xgboost": mae_x, "references": refs, "settings": rows, "seconds": round(time.time() - t0, 1)}
    Path(task["out"]).mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1) + "\n")
    return {"done": f"{method} {name} k={k}", "seconds": res["seconds"]}


def finalize(out_dir: Path, settings_out: Path, methods, sample: int):
    results = {}
    for f in sorted(out_dir.glob("*__*.json")):
        r = json.loads(f.read_text())
        results.setdefault(r["method"], {})[(r["panel"], r["k"])] = r
    chosen, summary = {}, {}
    for method in methods:
        got = results.get(method, {})
        studies = sorted({p for p, _ in got})
        if not studies:
            raise SystemExit(f"no selection results for {method}")
        grid = list(cmp.GRIDS[method])
        per_study = np.zeros((len(studies), len(grid)))
        for a, s in enumerate(studies):
            budgets = sorted(k for p, k in got if p == s)
            per_study[a] = np.mean([[row["gain"] for row in got[(s, k)]["settings"]] for k in budgets], axis=0)
        score = per_study.mean(0)
        best = int(np.argmax(score))
        chosen[method] = grid[best]
        summary[method] = {"studies": studies, "n_study_budget_runs": len(got), "score_by_setting": [
            {"setting": g, "score": float(score[j])} for j, g in enumerate(grid)], "chosen_index": best,
            "chosen_per_study_gain": {s: float(per_study[a, best]) for a, s in enumerate(studies)},
            "chosen_fallback_rate": float(np.mean([got[key]["settings"][best]["fallback_rate"] for key in got]))}
    refs = {}
    for r in REFERENCES:
        per = {}
        for method, got in results.items():
            for (p, k), rec in got.items():
                if r in rec["references"]:
                    x = rec["references"][r]
                    per.setdefault(p, {})[k] = 100.0 * (x["mae_xgboost_same_episodes"] - x["mae"]) / x["mae_xgboost_same_episodes"]
            break
        refs[r] = {"per_study": {p: float(np.mean(list(v.values()))) for p, v in per.items()}}
        refs[r]["mean_over_studies"] = float(np.mean(list(refs[r]["per_study"].values())))
    payload = {"selected_on": "development panels only (roles core_dev and stress_test)", "episodes_sampled_per_panel_budget": sample,
               "seed": dp.SEED, "score": "equal-study mean over budgets of 100*(MAE_XGBoost-MAE_setting)/MAE_XGBoost on the sampled episodes",
               "settings": {**chosen, "TabPFN": {"context_cap": cmp.TABPFN_DEFAULTS["context_cap"], "tuned": False}},
               "development_summary": summary, "frozen_methods_on_same_episodes": refs}
    settings_out.write_text(json.dumps(payload, indent=1) + "\n")
    return payload


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--archive-root")
    p.add_argument("--base-runs")
    p.add_argument("--registry", default=None)
    p.add_argument("--out", default=str(REPO / "ext" / "results" / "selection"))
    p.add_argument("--methods", default=",".join(cmp.TUNABLE))
    p.add_argument("--panels", default=None)
    p.add_argument("--sample", type=int, default=3000)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--fold-workers", type=int, default=1, help="processes over outer folds inside one task (use with --jobs 1)")
    p.add_argument("--finalize", action="store_true")
    p.add_argument("--settings-out", default=str(REPO / "ext" / "settings_fixed.json"))
    a = p.parse_args(argv)
    methods = a.methods.split(",")
    if a.finalize:
        payload = finalize(Path(a.out), Path(a.settings_out), methods, a.sample)
        for m in methods:
            s = payload["development_summary"][m]
            print(m, "chosen", payload["settings"][m], "score %.3f" % s["score_by_setting"][s["chosen_index"]]["score"],
                  "fallback %.4f" % s["chosen_fallback_rate"])
        return
    if not a.archive_root or not a.base_runs:
        p.error("--archive-root and --base-runs are required")
    registry = dp.load_registry(a.registry)
    names = [n for n in dp.panels_by_role(registry, DEV_ROLES) if not a.panels or n in a.panels.split(",")]
    tasks = []
    for name in names:
        budgets = [2, 3]
        for k in budgets:
            if (Path(a.base_runs) / f"{name}_k{k}_predictions.csv.gz").exists():
                for m in methods:
                    tasks.append({"panel": name, "k": k, "method": m, "archive_root": a.archive_root, "base_runs": a.base_runs,
                                  "out": a.out, "sample": a.sample, "registry": a.registry,
                                  "fold_workers": a.fold_workers})
    print(f"{len(tasks)} tasks, {a.jobs} worker(s)", flush=True)
    t0 = time.time()
    if a.jobs > 1:
        with ProcessPoolExecutor(max_workers=a.jobs) as ex:
            for r in ex.map(run_task, tasks):
                print(r, "%.0fs elapsed" % (time.time() - t0), flush=True)
    else:
        for t in tasks:
            print(run_task(t), "%.0fs elapsed" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
