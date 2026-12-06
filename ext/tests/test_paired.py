"""Tests for the paired SER-minus-method comparison (synthetic predictions on synthetic panels)."""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import data_pipeline as dp  # noqa: E402
import evaluator as ev  # noqa: E402
from ext import paired_vs_ser as pv  # noqa: E402
from test_comparators import make_panel  # noqa: E402


def make_studies(seed=0):
    studies = {}
    rng = np.random.default_rng(seed)
    for n, (name, ps) in enumerate((("S1", 1), ("S2", 2), ("S3", 3))):
        panel = make_panel(seed=ps, name=name, n_sites=10 + n)
        for k in (2, 3):
            ep = dp.build_episodes(panel, k)
            t = panel.y[ep.i, ep.q]
            preds = {"XGBoost": t + rng.normal(0, 0.6, len(t)), "SER": t + rng.normal(0, 0.5, len(t)),
                     "GP": t + rng.normal(0, 0.55, len(t)), "RidgeSupports": t + rng.normal(0, 0.7, len(t))}
            preds["SERcopy"] = preds["SER"].copy()
            studies.setdefault(name, {})[k] = ev.score_runs(panel, ep, preds, {})
    return studies


def test_difference_matches_manual_computation_and_copy_is_zero():
    studies = make_studies()
    res = pv.paired_vs_ser(studies, draws=500)
    mats = ev.bootstrap_matrices(studies, 500, dp.SEED)
    manual = {}
    for m in ("SER", "GP"):
        rows, boot = ev.study_table(studies, m, mats)
        per, pb = ev.study_gains(rows, boot)
        manual[m] = (per, pb)
    est = np.mean([manual["SER"][0][s] - manual["GP"][0][s] for s in studies])
    bd = np.mean([manual["SER"][1][s] - manual["GP"][1][s] for s in studies], axis=0)
    assert res["GP"]["ser_minus_method"] == pytest.approx(est)
    assert res["GP"]["ci95"] == pytest.approx(ev.percentile_ci(bd))
    assert res["SERcopy"]["ser_minus_method"] == pytest.approx(0.0, abs=1e-12)
    assert res["SERcopy"]["ci95"] == pytest.approx([0.0, 0.0], abs=1e-12)
    assert res["SERcopy"]["reading"] == "no clear difference"


def test_holm_family_covers_only_extension_methods_and_markdown_renders():
    studies = make_studies(1)
    res = pv.paired_vs_ser(studies, draws=300)
    assert res["GP"]["holm_family"] == ["GP"]
    assert "holm_reject" not in res["RidgeSupports"]
    text = pv.markdown(res)
    assert "GP" in text and "RidgeSupports" in text
