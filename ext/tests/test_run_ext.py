"""Tests for the runner, the merge into frozen prediction files and the lockbox gate (synthetic panels only)."""
import gzip
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
import data_pipeline as dp  # noqa: E402
import evaluator as ev  # noqa: E402
import integrity as ig  # noqa: E402
from ext import run_ext as rx  # noqa: E402
from ext import comparators as cmp  # noqa: E402

try:
    from conftest import write_ser_panel  # noqa: E402
except Exception:                                                   # pragma: no cover
    write_ser_panel = None

pytestmark = pytest.mark.skipif(write_ser_panel is None, reason="frozen tests/conftest.py not available")

FAKE_SETTINGS = {"settings": {"RidgeTuned": {"lam": 0.01}, "SoftImpute": {"shrink": 0.02, "rank": 1},
                              "KNN": {"K": 20, "agg": "median"}, "GP": {"length": 1.0, "noise": 2.0, "linear": 1.0},
                              "TabPFN": {"context_cap": 2000, "tuned": False}}}


def _setup(tmp_path, role):
    root = tmp_path / "data"
    write_ser_panel(root, "SynthA", n_sites=12, per_site=2, drugs=("a", "b", "c", "d", "e"), seed=1)
    registry = {"seed": dp.SEED, "panels": {"SynthA": {"role": role, "root": "archive", "format": "ser_csv",
                                                       "multi_gene": False, "prior": "drug_median"}}}
    reg_path = tmp_path / "panels.json"
    reg_path.write_text(json.dumps(registry))
    settings = tmp_path / "settings.json"
    settings.write_text(json.dumps(FAKE_SETTINGS))
    return root, reg_path, settings


def _args(**kw):
    import argparse
    base = dict(archive_root=None, lockbox_b_root=None, roles="core_dev", panels=None, methods="RidgeTuned,SoftImpute,KNN,GP",
                settings=None, registry=None, repo=str(ROOT), episode_index=None, out=None, allow_lockbox=False,
                integrity_record=None, ext_integrity_record=None)
    base.update(kw)
    return argparse.Namespace(**base)


def test_predict_merge_and_frozen_evaluator_scores_every_column(tmp_path):
    cm = pytest.importorskip("core_models")
    root, reg, settings = _setup(tmp_path, "core_dev")
    out = tmp_path / "ext_out"
    rx.cmd_predict(_args(archive_root=str(root), registry=str(reg), settings=str(settings), out=str(out)))
    assert (out / "SynthA_k2_ext_predictions.csv.gz").exists() and (out / "ext_run_manifest.json").exists()
    registry = dp.load_registry(reg)
    panel = dp.load_panel(registry, "SynthA", {"archive": str(root)}, allow_lockbox=False)
    base_dir = tmp_path / "base"
    for k in panel.budgets():
        run = cm.run_panel(panel, k, cm.load_config(), methods=("XGBoost", "SER", "RidgeSupports", "QueryMedian"))
        cm.save_run(run, base_dir)
    merged = tmp_path / "merged"
    rx.cmd_merge(type("A", (), {"base": str(base_dir), "ext": str(out), "out": str(merged)}))
    studies = {}
    for k in panel.budgets():
        preds, failures, ids = ev.load_predictions_csv(merged / f"SynthA_k{k}_predictions.csv.gz")
        ep = dp.build_episodes(panel, k)
        assert np.array_equal(ids, ep.ids)
        assert set(preds) >= {"XGBoost", "SER", "RidgeSupports", "RidgeTuned", "SoftImpute", "KNN", "GP"}
        assert all(np.isfinite(preds[m]).all() for m in ("RidgeTuned", "SoftImpute", "KNN", "GP"))
        studies.setdefault("SynthA", {})[k] = ev.score_runs(panel, ep, preds, failures)
    res = ev.evaluate(studies, {"bootstrap_draws": 200})
    for m in ("RidgeTuned", "SoftImpute", "KNN", "GP"):
        assert m in res["summaries"] and res["summaries"][m]["panel_rows"]


def test_merge_refuses_mismatched_episodes_and_duplicate_columns(tmp_path):
    ids = ["e1", "e2"]
    ext = tmp_path / "ext"
    base = tmp_path / "base"
    rx.write_ext_predictions(ext, "P", 2, ids, [0, 1], {"GP": np.array([0.1, 0.2])})
    dp.write_gz_deterministic(base / "P_k2_predictions.csv.gz", "episode_id,fold,XGBoost,failure_reasons\ne1,0,0.5,\ne3,1,0.6,\n")
    with pytest.raises(SystemExit):
        rx.cmd_merge(type("A", (), {"base": str(base), "ext": str(ext), "out": str(tmp_path / "o1")}))
    dp.write_gz_deterministic(base / "P_k2_predictions.csv.gz", "episode_id,fold,GP,failure_reasons\ne1,0,0.5,\ne2,1,0.6,\n")
    with pytest.raises(SystemExit):
        rx.cmd_merge(type("A", (), {"base": str(base), "ext": str(ext), "out": str(tmp_path / "o2")}))


def test_lockbox_roles_refused_without_flags_and_with_wrong_record(tmp_path):
    root, reg, settings = _setup(tmp_path, "lockbox_A")
    out = tmp_path / "o"
    with pytest.raises(SystemExit):
        rx.cmd_predict(_args(archive_root=str(root), registry=str(reg), settings=str(settings), roles="lockbox_A", out=str(out)))
    frozen = ig.compute(ROOT, str(root), None, str(reg))
    ext = rx.ext_record(ROOT)
    bad = json.loads(json.dumps(ext))
    bad["ext_bundle_sha256"] = "0" * 64
    (tmp_path / "frozen.json").write_text(json.dumps(frozen))
    (tmp_path / "ext_bad.json").write_text(json.dumps(bad))
    with pytest.raises(SystemExit) as exc:
        rx.cmd_predict(_args(archive_root=str(root), registry=str(reg), settings=str(settings), roles="lockbox_A", out=str(out),
                             allow_lockbox=True, integrity_record=str(tmp_path / "frozen.json"),
                             ext_integrity_record=str(tmp_path / "ext_bad.json")))
    assert "Integrity check failed" in str(exc.value)
    assert not (out / rx.EXT_MARKER).exists()


def test_lockbox_runs_once_only(tmp_path):
    root, reg, settings = _setup(tmp_path, "lockbox_A")
    out = tmp_path / "o"
    (tmp_path / "frozen.json").write_text(json.dumps(ig.compute(ROOT, str(root), None, str(reg))))
    (tmp_path / "ext.json").write_text(json.dumps(rx.ext_record(ROOT)))
    kw = dict(archive_root=str(root), registry=str(reg), settings=str(settings), roles="lockbox_A", out=str(out), allow_lockbox=True,
              integrity_record=str(tmp_path / "frozen.json"), ext_integrity_record=str(tmp_path / "ext.json"))
    rx.cmd_predict(_args(**kw))
    assert (out / rx.EXT_MARKER).exists() and (out / "SynthA_k2_ext_predictions.csv.gz").exists()
    with pytest.raises(SystemExit) as exc:
        rx.cmd_predict(_args(**kw))
    assert "already ran once" in str(exc.value)


def test_extension_record_detects_any_change(tmp_path):
    repo = tmp_path / "repo"
    shutil.copytree(ROOT / "ext", repo / "ext", ignore=shutil.ignore_patterns("__pycache__", "results"))
    rec = rx.ext_record(repo)
    assert not rx.compare_records(rec, rx.ext_record(repo))
    target = repo / "ext" / "comparators.py"
    target.write_text(target.read_text() + "\n# edit\n")
    assert rx.compare_records(rec, rx.ext_record(repo))
    target.write_text(target.read_text().replace("\n# edit\n", ""))
    assert not rx.compare_records(rec, rx.ext_record(repo))
    (repo / "ext" / "new_file.py").write_text("x = 1\n")
    assert any("new_file.py" in p for p in rx.compare_records(rec, rx.ext_record(repo)))


def test_tabpfn_requested_without_package_stops_before_running(tmp_path, monkeypatch):
    root, reg, settings = _setup(tmp_path, "core_dev")
    monkeypatch.setitem(sys.modules, "tabpfn", None)           # makes `import tabpfn` fail
    out = tmp_path / "o"
    with pytest.raises(SystemExit):
        rx.cmd_predict(_args(archive_root=str(root), registry=str(reg), settings=str(settings), methods="TabPFN", out=str(out)))
    assert not out.exists() or not list(out.glob("*.csv.gz"))
