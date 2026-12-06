"""Extra comparators for Lockbox C (pure numpy; imports only the frozen data pipeline).

Five methods that were not part of the frozen release: RidgeTuned, SoftImpute, KNN, GP and TabPFN.
Each one predicts a query inhibitor's response for an episode (variant i, query q, supports S) using
only (a) the measured supports of that variant and (b) the training variants, which are all variants
outside the episode's own residue-site fold. The hidden query response of the episode is never read.

Common rules, so the five are comparable with the frozen RidgeSupports:
  * nested residue-site folds are the ones in ``panel.folds`` (registered rule, seed 20261112);
  * training rows for outer fold f are every variant whose fold is not f;
  * a prediction is clipped to the training range of the query inhibitor;
  * if a method cannot predict an episode (too few complete training rows), the prediction falls back to
    the training median of the query inhibitor and the fallback is counted and reported;
  * the settings are chosen once, on development panels only (``select_settings.py``), and then fixed
    (``settings_fixed.json``). Nothing is chosen on a lockbox panel.
"""

from __future__ import annotations

import numpy as np

import data_pipeline as dp

SEED = dp.SEED
EXT_METHODS = ("RidgeTuned", "SoftImpute", "KNN", "GP", "TabPFN")
TUNABLE = ("RidgeTuned", "SoftImpute", "KNN", "GP")

# --------------------------------------------------------------------------------------
# Candidate settings (the only values development panels may choose between)
#
# Grid history (development only). First pass: GP length (0.5, 1, 2) x noise (0.05, 0.2, 0.5) x linear (0, 1);
# SoftImpute shrink (0.05, 0.1, 0.2, 0.35, 0.5) x rank (2, 4, 8). The best setting of both sat on the edge of
# its grid, so each grid was shifted once toward the edge (the values below). No further change is allowed.
# RidgeTuned and KNN were interior in the first pass and were not changed.
# --------------------------------------------------------------------------------------
RIDGE_GRID = tuple({"lam": v} for v in (0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0))
KNN_GRID = tuple({"K": K, "agg": a} for K in (5, 10, 20, 40, 80) for a in ("mean", "median"))
GP_GRID = tuple({"length": l, "noise": n, "linear": c} for l in (1.0, 2.0, 4.0, 8.0) for n in (0.2, 0.5, 1.0, 2.0) for c in (0.0, 1.0, 4.0))
SOFT_GRID = tuple({"shrink": f, "rank": r} for f in (0.005, 0.01, 0.02, 0.05, 0.1) for r in (1, 2, 4))
GRIDS = {"RidgeTuned": RIDGE_GRID, "KNN": KNN_GRID, "GP": GP_GRID, "SoftImpute": SOFT_GRID}

MIN_KNN_ROWS = 3          # fewest complete training rows for a kNN prediction
GP_ROW_CAP = 300          # most training rows one GP uses (fixed, seeded subsample)
SOFT_MAX_ITER = 200
SOFT_TOL = 1e-5           # relative change of the low-rank matrix, as in the softImpute package
TABPFN_DEFAULTS = {"context_cap": 2000}


# --------------------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------------------
def _groups(q: np.ndarray, s: np.ndarray):
    """Yield (query, supports, episode positions) for each distinct (query, support set)."""
    masks = np.column_stack([q, s])
    uniq, inv = np.unique(masks, axis=0, return_inverse=True)
    inv = np.asarray(inv).ravel()
    order = np.argsort(inv, kind="stable")
    bounds = np.searchsorted(inv[order], np.arange(len(uniq) + 1))
    for g in range(len(uniq)):
        yield int(uniq[g, 0]), [int(v) for v in uniq[g, 1:]], order[bounds[g]:bounds[g + 1]]


def _complete_block(Ytr: np.ndarray, sup: list, query: int):
    block = Ytr[:, sup + [query]]
    ok = np.isfinite(block).all(axis=1)
    return block[ok][:, :-1], block[ok][:, -1]


def _sqdist(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    return np.maximum((A * A).sum(1)[:, None] + (B * B).sum(1)[None, :] - 2.0 * A @ B.T, 0.0)


def _query_location(Ytr: np.ndarray):
    """Per-inhibitor training median (pooled median where an inhibitor has no training value)."""
    with np.errstate(all="ignore"):
        per = np.nanmedian(Ytr, axis=0)
        pooled = np.nanmedian(Ytr) if np.isfinite(Ytr).any() else 0.0
        lo, hi = np.nanmin(Ytr, axis=0), np.nanmax(Ytr, axis=0)
    per = np.where(np.isfinite(per), per, pooled)
    lo = np.where(np.isfinite(lo), lo, -np.inf)
    hi = np.where(np.isfinite(hi), hi, np.inf)
    return per, lo, hi


# --------------------------------------------------------------------------------------
# Per-fold predictors: return (E, G) with NaN where the method cannot predict
# --------------------------------------------------------------------------------------
def ridge_fold(Ytr, y, i, q, s, grid):
    """Ridge on the support responses scaled by training SDs, intercept unpenalised.

    The penalty is ``lam * n_fit`` (n_fit = complete training rows for this query/support set), so one
    ``lam`` means the same amount of shrinkage in a panel with 60 variants and one with 3,000."""
    E, k = s.shape
    out = np.full((E, len(grid)), np.nan)
    eye = np.eye(k)
    for query, sup, take in _groups(q, s):
        fit, target = _complete_block(Ytr, sup, query)
        n = len(target)
        if n < k + 2:
            continue
        mu, scale = fit.mean(0), np.maximum(fit.std(0), 1e-6)
        Z = (fit - mu) / scale
        tm = target.mean()
        A, b = Z.T @ Z, Z.T @ (target - tm)
        P = (y[np.ix_(i[take], sup)] - mu) / scale
        for j, g in enumerate(grid):
            w = np.linalg.solve(A + g["lam"] * n * eye, b)
            out[take, j] = tm + P @ w
    return out


def knn_fold(Ytr, y, i, q, s, grid, chunk=512):
    """Mean or median of the query response of the K nearest training variants (standardised supports)."""
    E, k = s.shape
    out = np.full((E, len(grid)), np.nan)
    kmax = max(g["K"] for g in grid)
    for query, sup, take in _groups(q, s):
        fit, target = _complete_block(Ytr, sup, query)
        n = len(target)
        if n < MIN_KNN_ROWS:
            continue
        scale = np.maximum(fit.std(0), 1e-6)
        Z = fit / scale
        P = y[np.ix_(i[take], sup)] / scale
        kk = min(kmax, n)
        for start in range(0, len(take), chunk):
            sl = slice(start, start + chunk)
            d2 = _sqdist(P[sl], Z)
            idx = np.argsort(d2, axis=1, kind="stable")[:, :kk]      # ties broken by training row order
            T = target[idx]
            for j, g in enumerate(grid):
                m = min(g["K"], n)
                block = T[:, :m]
                out[take[sl], j] = block.mean(1) if g["agg"] == "mean" else np.median(block, axis=1)
    return out


def gp_fold(Ytr, y, i, q, s, grid):
    """Gaussian-process regression, fixed kernel: RBF on standardised supports (+ optional linear term).

    Target standardised per query/support set, prior mean zero on that scale (so a prediction far from
    all training variants returns the training mean). Length scale is per-dimension: the RBF argument
    is squared distance / (2 length^2 k). ``noise`` is the noise variance on the standardised target.
    No marginal-likelihood optimisation: kernel hyperparameters are the fixed development choice."""
    E, k = s.shape
    out = np.full((E, len(grid)), np.nan)
    lengths = sorted({g["length"] for g in grid})
    linears = sorted({g["linear"] for g in grid})
    for query, sup, take in _groups(q, s):
        fit, target = _complete_block(Ytr, sup, query)
        n = len(target)
        if n < k + 2:
            continue
        if n > GP_ROW_CAP:
            keep = np.sort(np.random.default_rng(SEED).choice(n, GP_ROW_CAP, replace=False))
            fit, target, n = fit[keep], target[keep], GP_ROW_CAP
        mu, scale = fit.mean(0), np.maximum(fit.std(0), 1e-6)
        Z = (fit - mu) / scale
        tm, ts = target.mean(), max(float(target.std()), 1e-6)
        tc = (target - tm) / ts
        P = (y[np.ix_(i[take], sup)] - mu) / scale
        D_ff, D_pf = _sqdist(Z, Z), _sqdist(P, Z)
        L_ff, L_pf = Z @ Z.T / k, P @ Z.T / k
        for length in lengths:
            R_ff = np.exp(-D_ff / (2.0 * length ** 2 * k))
            R_pf = np.exp(-D_pf / (2.0 * length ** 2 * k))
            for lin in linears:
                K_ff, K_pf = R_ff + lin * L_ff, R_pf + lin * L_pf
                evals, Q = np.linalg.eigh((K_ff + K_ff.T) / 2.0)
                evals = np.maximum(evals, 0.0)
                proj = Q.T @ tc
                for j, g in enumerate(grid):
                    if g["length"] == length and g["linear"] == lin:
                        alpha = Q @ (proj / (evals + g["noise"]))
                        out[take, j] = tm + ts * (K_pf @ alpha)
    return out


def soft_impute_fit(Ytr: np.ndarray, shrink: float, max_iter: int = SOFT_MAX_ITER, tol: float = SOFT_TOL):
    """Soft-thresholded SVD completion of the training response matrix (columns centred on observed means).

    ``shrink`` is the threshold as a fraction of the largest singular value of the centred, zero-filled
    matrix. Returns (column means, V, shrunk singular values, threshold)."""
    obs = np.isfinite(Ytr)
    count = obs.sum(0)
    mu = np.where(count > 0, np.where(obs, Ytr, 0.0).sum(0) / np.maximum(count, 1), 0.0)
    X = np.where(obs, Ytr - mu, 0.0)
    smax = np.linalg.svd(X, compute_uv=False)[0] if X.size else 0.0
    if not smax > 0:
        return mu, np.zeros((Ytr.shape[1], 0)), np.zeros(0), 0.0
    lam = shrink * smax
    L = np.zeros_like(X)
    for _ in range(max_iter):
        U, S, Vt = np.linalg.svd(np.where(obs, X, L), full_matrices=False)
        d = np.maximum(S - lam, 0.0)
        L_new = (U * d) @ Vt
        change = float(((L_new - L) ** 2).sum() / max((L ** 2).sum(), 1e-12))
        L = L_new
        if change < tol:
            break
    keep = d > 0
    return mu, Vt.T[:, keep], d[keep], lam


def soft_fold_predict(fit, y, i, q, s, rank: int):
    """Fold-in a new variant from its k supports: ridge on loadings B = V sqrt(d), penalty lam."""
    mu, V, d, lam = fit
    r = min(rank, len(d))
    if r == 0:
        return mu[q].copy()
    B = V[:, :r] * np.sqrt(d[:r])
    Bs = B[s]                                              # (E, k, r)
    xs = y[i[:, None], s] - mu[s]                          # (E, k)
    A = np.einsum("ekr,ekt->ert", Bs, Bs) + lam * np.eye(r)
    rhs = np.einsum("ekr,ek->er", Bs, xs)
    a = np.linalg.solve(A, rhs[..., None])[..., 0]
    return mu[q] + np.einsum("er,er->e", B[q], a)


def soft_fold(Ytr, y, i, q, s, grid):
    out = np.full((len(q), len(grid)), np.nan)
    fits = {}
    for j, g in enumerate(grid):
        if g["shrink"] not in fits:
            fits[g["shrink"]] = soft_impute_fit(Ytr, g["shrink"])
        out[:, j] = soft_fold_predict(fits[g["shrink"]], y, i, q, s, g["rank"])
    return out


FOLD_FUNCTIONS = {"RidgeTuned": ridge_fold, "KNN": knn_fold, "GP": gp_fold, "SoftImpute": soft_fold}


# --------------------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------------------
def predict(method: str, panel: dp.Panel, ep: dp.EpisodeSet, settings, only=None):
    """Predict with ``method`` for several settings at once.

    ``settings``: list of setting dicts (for a final run, one). ``only``: episode positions to predict
    (default all). Returns (preds, fallback): float (n_sel, G) and bool (n_sel, G), aligned with ``only``
    (sorted) or with all episodes. ``fallback`` marks predictions replaced by the training median of the
    query inhibitor because the method could not predict the episode."""
    if method not in FOLD_FUNCTIONS:
        raise ValueError(f"{method} is not a tunable numpy comparator (use run_tabpfn for TabPFN)")
    fn = FOLD_FUNCTIONS[method]
    settings = list(settings)
    sel = np.arange(len(ep)) if only is None else np.sort(np.asarray(only, dtype=np.int64))
    out = np.full((len(sel), len(settings)), np.nan)
    fb = np.zeros(out.shape, dtype=bool)
    ef = panel.folds[ep.i[sel]]
    for outer in np.unique(panel.folds):
        pos = np.flatnonzero(ef == outer)
        if len(pos) == 0:
            continue
        train_rows = np.flatnonzero(panel.folds != outer)
        if len(train_rows) < 3:
            continue
        Ytr = panel.y[train_rows]
        e = sel[pos]
        raw = fn(Ytr, panel.y, ep.i[e], ep.q[e], ep.s[e], settings)
        per, lo, hi = _query_location(Ytr)
        bad = ~np.isfinite(raw)
        raw = np.where(bad, per[ep.q[e]][:, None], raw)
        raw = np.clip(raw, lo[ep.q[e]][:, None], hi[ep.q[e]][:, None])
        out[pos], fb[pos] = raw, bad
    return out, fb


def run_tabpfn(panel: dp.Panel, ep: dp.EpisodeSet, only=None, context_cap: int = TABPFN_DEFAULTS["context_cap"],
               device: str = "auto", model_factory=None):
    """TabPFN regressor on the same episode features as the XGBoost reference, library defaults.

    One fit per outer fold on at most ``context_cap`` training episodes (fixed seeded subsample).
    Needs the ``tabpfn`` package and its model weights on the machine that runs it. ``model_factory``
    is for tests only. Returns (preds, fallback) like ``predict`` with one column."""
    if model_factory is None:
        from tabpfn import TabPFNRegressor            # raises ImportError if the package is absent

        def model_factory():
            return TabPFNRegressor(device=device, random_state=SEED)
    import core_models as cm                          # frozen feature builder; imported only here
    X = cm.xgb_features(panel, ep)
    t = panel.y[ep.i, ep.q]
    sel = np.arange(len(ep)) if only is None else np.sort(np.asarray(only, dtype=np.int64))
    out = np.full((len(sel), 1), np.nan)
    ef = panel.folds[ep.i[sel]]
    for outer in np.unique(panel.folds):
        pos = np.flatnonzero(ef == outer)
        if len(pos) == 0:
            continue
        train_rows = np.flatnonzero(panel.folds != outer)
        train_ep = np.flatnonzero(np.isin(ep.i, train_rows))
        if len(train_ep) < 3:
            continue
        ctx = cm.subsample_indices(train_ep, context_cap, SEED)
        model = model_factory()
        model.fit(X[ctx], t[ctx])
        out[pos, 0] = np.asarray(model.predict(X[sel[pos]]), dtype=float)
    Ytr_all = panel.y
    fb = np.zeros(out.shape, dtype=bool)
    for outer in np.unique(panel.folds):
        pos = np.flatnonzero(ef == outer)
        if len(pos) == 0:
            continue
        Ytr = Ytr_all[panel.folds != outer]
        per, lo, hi = _query_location(Ytr)
        e = sel[pos]
        bad = ~np.isfinite(out[pos])
        out[pos] = np.where(bad, per[ep.q[e]][:, None], out[pos])
        out[pos] = np.clip(out[pos], lo[ep.q[e]][:, None], hi[ep.q[e]][:, None])
        fb[pos] = bad
    return out, fb
