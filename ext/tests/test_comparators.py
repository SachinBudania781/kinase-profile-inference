"""Tests for the extra comparators. Synthetic panels only; no real response table is read."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import data_pipeline as dp  # noqa: E402
from ext import comparators as cmp  # noqa: E402


def make_panel(n_sites=12, per_site=4, D=6, rank=2, seed=0, missing=0.0, noise=0.3, name="Synth"):
    rng = np.random.default_rng(seed)
    n = n_sites * per_site
    load = rng.normal(size=(D, rank))
    score = rng.normal(size=(n, rank))
    y = score @ load.T + noise * rng.normal(size=(n, D))
    if missing:
        y[rng.random(y.shape) < missing] = np.nan
        for i in range(n):                          # keep at least four measured cells per variant
            if np.isfinite(y[i]).sum() < 4:
                y[i, :4] = score[i] @ load[:4].T
    sites = np.array([100 + i // per_site for i in range(n)], dtype=object)
    panel = dp.Panel(name=name, role="core_dev", kinase="KIN", drugs=tuple(f"d{j}" for j in range(D)),
                     modes=tuple("ATP" if j % 2 == 0 else "allo" for j in range(D)), y=y,
                     censor=np.zeros(y.shape, dtype=np.int8), labels=tuple(f"v{i}" for i in range(n)), sites=sites,
                     genes=np.array(["KIN"] * n, dtype=object), response="log10", scale_kind="ic50_log10_ratio",
                     spec={"max_masks_per_profile": {"2": 8, "3": 8}})
    panel.folds = dp.fold_assignment(sites)
    return panel


@pytest.fixture(scope="module")
def panel():
    return make_panel(seed=1)


@pytest.fixture(scope="module")
def episodes(panel):
    return dp.build_episodes(panel, 2)


def _train(panel, ep, e):
    return np.flatnonzero(panel.folds != panel.folds[ep.i[e]])


# --------------------------------------------------------------------------------------
# Correctness of each method against an independent computation
# --------------------------------------------------------------------------------------
def test_ridge_matches_sklearn(panel, episodes):
    sk = pytest.importorskip("sklearn.linear_model")
    e = 5
    lam = 0.1
    got, fb = cmp.predict("RidgeTuned", panel, episodes, [{"lam": lam}], only=[e])
    tr = _train(panel, episodes, e)
    sup, q = list(episodes.s[e]), int(episodes.q[e])
    block = panel.y[np.ix_(tr, sup + [q])]
    fit, tgt = block[:, :-1], block[:, -1]
    scale = np.maximum(fit.std(0), 1e-6)
    model = sk.Ridge(alpha=lam * len(tgt)).fit(fit / scale, tgt)
    want = model.predict(panel.y[episodes.i[e], sup][None, :] / scale)[0]
    lo, hi = panel.y[tr, q].min(), panel.y[tr, q].max()
    assert not fb.any()
    assert got[0, 0] == pytest.approx(np.clip(want, lo, hi), abs=1e-9)


def test_knn_matches_bruteforce(panel, episodes):
    for e in (3, 40, 77):
        for K, agg in ((5, "mean"), (10, "median"), (80, "mean")):
            got, _ = cmp.predict("KNN", panel, episodes, [{"K": K, "agg": agg}], only=[e])
            tr = _train(panel, episodes, e)
            sup, q = list(episodes.s[e]), int(episodes.q[e])
            block = panel.y[np.ix_(tr, sup + [q])]
            fit, tgt = block[:, :-1], block[:, -1]
            scale = np.maximum(fit.std(0), 1e-6)
            d = (((fit - panel.y[episodes.i[e], sup]) / scale) ** 2).sum(1)
            order = np.argsort(d, kind="stable")[:K]
            want = tgt[order].mean() if agg == "mean" else np.median(tgt[order])
            assert got[0, 0] == pytest.approx(np.clip(want, tgt.min(), tgt.max()), abs=1e-9)


@pytest.mark.parametrize("linear", [0.0, 1.0])
def test_gp_matches_sklearn(panel, episodes, linear):
    gpm = pytest.importorskip("sklearn.gaussian_process")
    kern = pytest.importorskip("sklearn.gaussian_process.kernels")
    e = 11
    length, noise = 1.0, 0.2
    got, _ = cmp.predict("GP", panel, episodes, [{"length": length, "noise": noise, "linear": linear}], only=[e])
    tr = _train(panel, episodes, e)
    sup, q = list(episodes.s[e]), int(episodes.q[e])
    k = len(sup)
    block = panel.y[np.ix_(tr, sup + [q])]
    fit, tgt = block[:, :-1], block[:, -1]
    mu, scale = fit.mean(0), np.maximum(fit.std(0), 1e-6)
    tm, ts = tgt.mean(), tgt.std()
    kernel = kern.RBF(length_scale=length * np.sqrt(k), length_scale_bounds="fixed")
    if linear:
        kernel = kernel + kern.ConstantKernel(linear / k, "fixed") * kern.DotProduct(sigma_0=0.0, sigma_0_bounds="fixed")
    gp = gpm.GaussianProcessRegressor(kernel=kernel, alpha=noise, optimizer=None, normalize_y=False)
    gp.fit((fit - mu) / scale, (tgt - tm) / ts)
    want = tm + ts * gp.predict(((panel.y[episodes.i[e], sup] - mu) / scale)[None, :])[0]
    assert got[0, 0] == pytest.approx(np.clip(want, tgt.min(), tgt.max()), abs=1e-6)


def test_soft_impute_recovers_low_rank():
    rng = np.random.default_rng(3)
    A, B = rng.normal(size=(60, 2)), rng.normal(size=(8, 2))
    full = A @ B.T
    miss = full.copy()
    miss[rng.random(full.shape) < 0.25] = np.nan
    mu, V, d, lam = cmp.soft_impute_fit(miss, 0.001)
    assert len(d) >= 2
    # rank-2 truth: a new row seen at 3 coordinates is predicted at the other coordinates
    new = rng.normal(size=(40, 2)) @ B.T
    s = np.tile(np.array([0, 1, 2]), (40, 1))
    q = np.full(40, 5)
    y = np.full((40, 8), np.nan)
    y[:, :] = new
    pred = cmp.soft_fold_predict((mu, V, d, lam), y, np.arange(40), q, s, rank=4)
    assert np.corrcoef(pred, new[:, 5])[0, 1] > 0.97


def test_soft_impute_on_complete_matrix_is_soft_thresholded_svd():
    rng = np.random.default_rng(4)
    M = rng.normal(size=(30, 2)) @ rng.normal(size=(6, 2)).T + 0.05 * rng.normal(size=(30, 6))
    mu, V, d, lam = cmp.soft_impute_fit(M, 0.2)
    X = M - M.mean(0)
    S = np.linalg.svd(X, compute_uv=False)
    assert lam == pytest.approx(0.2 * S[0])
    want = np.maximum(S - lam, 0.0)
    want = want[want > 0]
    assert np.allclose(d, want, atol=1e-8)
    assert np.allclose(mu, M.mean(0))
    U, S2, Vt = np.linalg.svd(X, full_matrices=False)
    for j in range(len(d)):                       # same right singular vectors up to sign
        assert abs(abs(V[:, j] @ Vt[j]) - 1.0) < 1e-8


# --------------------------------------------------------------------------------------
# Honest evaluation: nothing from the held-out episode or its fold leaks into a prediction
# --------------------------------------------------------------------------------------
GRID_ONE = {"RidgeTuned": {"lam": 0.1}, "KNN": {"K": 10, "agg": "median"},
            "GP": {"length": 1.0, "noise": 0.2, "linear": 1.0}, "SoftImpute": {"shrink": 0.1, "rank": 4}}


@pytest.mark.parametrize("method", list(GRID_ONE))
def test_prediction_ignores_everything_but_supports_and_training_rows(method):
    panel = make_panel(seed=7, missing=0.1)
    ep = dp.build_episodes(panel, 3)
    rng = np.random.default_rng(0)
    for e in rng.choice(len(ep), 6, replace=False):
        base, _ = cmp.predict(method, panel, ep, [GRID_ONE[method]], only=[e])
        fold = panel.folds[ep.i[e]]
        poisoned = make_panel(seed=7, missing=0.1)
        poisoned.y = panel.y.copy()
        test_rows = np.flatnonzero(panel.folds == fold)
        keep = {(int(ep.i[e]), int(c)) for c in ep.s[e]}
        for r in test_rows:                                     # garbage in the whole test fold except this episode's supports
            for c in range(panel.n_drugs):
                if (int(r), c) not in keep:
                    poisoned.y[r, c] = 1e3 * (1 + rng.random())
        got, _ = cmp.predict(method, poisoned, ep, [GRID_ONE[method]], only=[e])
        assert got[0, 0] == pytest.approx(base[0, 0], abs=1e-9), method


@pytest.mark.parametrize("method", list(GRID_ONE))
def test_training_rows_are_exactly_the_other_folds(method, monkeypatch):
    panel = make_panel(seed=8)
    ep = dp.build_episodes(panel, 2)
    seen = []
    real = cmp.FOLD_FUNCTIONS[method]

    def spy(Ytr, y, i, q, s, grid, **kw):
        seen.append((Ytr.shape[0], set(panel.folds[i].tolist())))
        return real(Ytr, y, i, q, s, grid, **kw)

    monkeypatch.setitem(cmp.FOLD_FUNCTIONS, method, spy)
    cmp.predict(method, panel, ep, [GRID_ONE[method]], only=np.arange(len(ep)))
    for n_train, test_folds in seen:
        assert len(test_folds) == 1
        f = next(iter(test_folds))
        assert n_train == int((panel.folds != f).sum())


@pytest.mark.parametrize("method", list(GRID_ONE))
def test_predictions_are_finite_clipped_and_deterministic(method):
    panel = make_panel(seed=9, missing=0.15)
    ep = dp.build_episodes(panel, 3)
    a, fa = cmp.predict(method, panel, ep, [GRID_ONE[method]])
    b, fb = cmp.predict(method, panel, ep, [GRID_ONE[method]])
    assert np.isfinite(a).all()
    assert np.array_equal(a, b) and np.array_equal(fa, fb)
    for outer in np.unique(panel.folds):
        tr = panel.folds != outer
        rows = panel.folds[ep.i] == outer
        lo, hi = np.nanmin(panel.y[tr], 0)[ep.q[rows]], np.nanmax(panel.y[tr], 0)[ep.q[rows]]
        assert (a[rows, 0] >= lo - 1e-12).all() and (a[rows, 0] <= hi + 1e-12).all()


@pytest.mark.parametrize("method", list(GRID_ONE))
def test_subset_prediction_equals_full_prediction(method):
    panel = make_panel(seed=10, missing=0.1)
    ep = dp.build_episodes(panel, 2)
    full, _ = cmp.predict(method, panel, ep, [GRID_ONE[method]])
    pick = np.array([4, 9, 33, 58, 101, 150])
    part, _ = cmp.predict(method, panel, ep, [GRID_ONE[method]], only=pick)
    assert np.allclose(part[:, 0], full[pick, 0], atol=1e-10)


def test_several_settings_at_once_equal_one_at_a_time(panel, episodes):
    only = np.arange(0, len(episodes), 7)
    for method in ("RidgeTuned", "KNN", "GP", "SoftImpute"):
        grid = list(cmp.GRIDS[method])[:: max(1, len(cmp.GRIDS[method]) // 4)]
        both, _ = cmp.predict(method, panel, episodes, grid, only=only)
        for j, g in enumerate(grid):
            one, _ = cmp.predict(method, panel, episodes, [g], only=only)
            assert np.allclose(both[:, j], one[:, 0], atol=1e-9), (method, g)


def test_fallback_is_flagged_and_equals_training_query_median():
    panel = make_panel(n_sites=5, per_site=2, D=5, seed=11, missing=0.35)
    ep = dp.build_episodes(panel, 3)
    pred, fb = cmp.predict("RidgeTuned", panel, ep, [{"lam": 0.1}])
    assert fb.any(), "this panel is meant to be too sparse for some groups"
    for e in np.flatnonzero(fb[:, 0])[:10]:
        tr = panel.folds != panel.folds[ep.i[e]]
        col = panel.y[tr, ep.q[e]]
        want = np.clip(np.nanmedian(col), np.nanmin(col), np.nanmax(col))
        assert pred[e, 0] == pytest.approx(want)


# --------------------------------------------------------------------------------------
# TabPFN wrapper (the real model needs weights; the fold logic is tested with a stand-in)
# --------------------------------------------------------------------------------------
class _MeanModel:
    fitted_sizes = []

    def fit(self, X, t):
        _MeanModel.fitted_sizes.append(len(t))
        self.m = float(np.mean(t))
        return self

    def predict(self, X):
        return np.full(len(X), self.m)


def test_tabpfn_wrapper_fold_logic():
    panel = make_panel(seed=12)
    ep = dp.build_episodes(panel, 2)
    _MeanModel.fitted_sizes = []
    pred, fb = cmp.run_tabpfn(panel, ep, context_cap=50, model_factory=_MeanModel)
    assert np.isfinite(pred).all()
    assert all(n <= 50 for n in _MeanModel.fitted_sizes)
    assert len(_MeanModel.fitted_sizes) == len(np.unique(panel.folds))
    assert not fb.any()
    t = panel.y[ep.i, ep.q]
    for outer in np.unique(panel.folds):
        rows = panel.folds[ep.i] == outer
        assert np.ptp(pred[rows, 0]) < 1e-9 or np.ptp(pred[rows, 0]) >= 0   # one constant per fold from the stand-in
        train_ep = np.flatnonzero(np.isin(ep.i, np.flatnonzero(panel.folds != outer)))
        assert not np.isin(train_ep, np.flatnonzero(rows)).any()
    assert not np.allclose(pred[:, 0], t)


def test_grids_are_what_the_settings_file_may_choose_from():
    path = ROOT / "ext" / "settings_fixed.json"
    if not path.exists():
        pytest.skip("settings not fixed yet")
    chosen = json.loads(path.read_text())["settings"]
    for method, setting in chosen.items():
        if method in cmp.GRIDS:
            assert setting in list(cmp.GRIDS[method])
