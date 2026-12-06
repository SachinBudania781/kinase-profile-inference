"""Derivation of the H3-C rule (ridge versus SER by panel size). Uses only the 20 development, Lockbox A and Lockbox B studies.

Reads the three per-panel, per-budget result tables that are already scored and public in the repository, and the panel sizes
(variants, residue sites, inhibitors) from the frozen loader. It reads no Lockbox C file and runs no model.

Rule family: "RidgeSupports if sites <= T, else SER". T is chosen among the observed site counts to maximise the equal-weight
mean of the picked method's gain (gain = relative MAE gain over XGBoost, in percent, averaged over budgets within a study);
ties go to the smaller T. The script also reports leave-one-study-out threshold choice, a shuffle check of the selection
(5,000 shuffles of the site counts, seed 20261206) and the Spearman correlations.

    python3 h3c_derivation.py --repo <repo> --archive-root <data> --lockbox-b-root <data_lockbox_B> --out <json>
"""
import argparse, csv, json, sys, collections
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr

SEED = 20261206
N_SHUFFLE = 5000


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True)
    ap.add_argument("--archive-root", required=True)
    ap.add_argument("--lockbox-b-root", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    repo = Path(a.repo)
    sys.path.insert(0, str(repo))
    import data_pipeline as dp

    reg = dp.load_registry()
    roots = {"archive": a.archive_root, "lockbox_b": a.lockbox_b_root}
    size = {}
    for n, s in reg["panels"].items():
        if s["role"] in ("core_dev", "stress_test", "lockbox_A", "lockbox_B") and s["root"] in roots:
            p = dp.load_panel(reg, n, roots, allow_lockbox=True)
            size[n] = {"role": s["role"], "variants": int(p.n), "sites": int(p.n_sites), "inhibitors": int(p.n_drugs)}
    gain = collections.defaultdict(lambda: collections.defaultdict(list))
    for d in ("dev_final", "lockbox_A", "lockbox_B"):
        for r in csv.DictReader((repo / "results" / d / "panel_budget_table.csv").open(encoding="utf-8")):
            if r["method"] in ("SER", "RidgeSupports") and r["gain_defined"] == "True":
                gain[r["study"]][r["method"]].append(float(r["gain_percent"]))
    rows = []
    for n, z in size.items():
        if n in gain and "SER" in gain[n] and "RidgeSupports" in gain[n]:
            rows.append({"study": n, **z, "ser": float(np.mean(gain[n]["SER"])), "ridge": float(np.mean(gain[n]["RidgeSupports"]))})
    rows.sort(key=lambda r: (r["sites"], r["study"]))
    S = np.array([r["sites"] for r in rows]); V = np.array([r["variants"] for r in rows])
    ser = np.array([r["ser"] for r in rows]); rid = np.array([r["ridge"] for r in rows])

    def rule_gain(x, T, rid=rid, ser=ser):
        return np.where(x <= T, rid, ser)

    def best_T(x, rid=rid, ser=ser):
        cand = sorted(set(x.tolist()))[:-1]
        return max(cand, key=lambda T: (rule_gain(x, T, rid, ser).mean(), -T))

    T = int(best_T(S))
    pick_ridge = S <= T
    right = int(((pick_ridge) & (rid > ser)).sum() + ((~pick_ridge) & (ser >= rid)).sum())
    curve = {int(t): {"mean_gain": float(rule_gain(S, t).mean()), "studies_on_ridge": int((S <= t).sum())}
             for t in sorted(set(S.tolist()))[:-1]}
    loso = []
    for i in range(len(S)):
        m = np.arange(len(S)) != i
        Ti = best_T(S[m], rid[m], ser[m])
        loso.append(rid[i] if S[i] <= Ti else ser[i])
    rng = np.random.default_rng(SEED)
    shuf = {}
    for name, x in (("sites", S), ("variants", V)):
        obs = max(rule_gain(x, t).mean() for t in sorted(set(x.tolist()))[:-1])
        perm = []
        for _ in range(N_SHUFFLE):
            xp = rng.permutation(x)                       # one shuffle of the sizes, then the best threshold on it
            perm.append(max(rule_gain(xp, t).mean() for t in sorted(set(x.tolist()))[:-1]))
        perm = np.array(perm)
        shuf[name] = {"best_threshold_mean_gain": float(obs), "share_of_shuffles_reaching_it": float((perm >= obs).mean()),
                      "shuffle_median": float(np.median(perm))}
    adv = rid - ser
    out = {"n_studies": len(rows), "rule": f"RidgeSupports if sites <= {T}, else SER", "threshold": T,
           "mean_gain": {"always_SER": float(ser.mean()), "always_ridge": float(rid.mean()), "rule": float(rule_gain(S, T).mean()),
                         "per_study_best_oracle": float(np.maximum(ser, rid).mean()), "rule_leave_one_study_out": float(np.mean(loso))},
           "studies_where_ridge_beats_SER": int((rid > ser).sum()), "right_picks": right,
           "spearman_ridge_advantage": {"sites": float(spearmanr(S, adv)[0]), "variants": float(spearmanr(V, adv)[0])},
           "threshold_curve": curve, "shuffle_check": shuf, "shuffle_seed": SEED, "n_shuffles": N_SHUFFLE, "studies": rows}
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in out.items() if k not in ("studies", "threshold_curve")}, indent=1))


if __name__ == "__main__":
    main()
