"""Descriptive audit of the four Lockbox C panels. No model is trained and no method error is computed.

Does two things, both required by protocol/AMENDMENT_2026-12-06_LOCKBOX_C.md (procedure steps 4-6):

  1. Variant-name overlap (exact name after removing spaces and a leading 'p.') between each Lockbox C panel and every
     development, Lockbox A and Lockbox B panel of the same gene. Reported only; it excludes nothing (criterion C5/C7).
  2. The descriptive similarity metrics of lockbox_similarity.py (frozen, imported unchanged) for the four panels,
     next to the Lockbox A panels and the three Lockbox B panels.

The frozen configs/panels.json and data_pipeline.py are not edited. The Lockbox C panels are added to an in-memory copy of
the registry under the existing role 'lockbox_B' (the role list in data_pipeline.py has no 'lockbox_C'), with the counts
declared from the built tables, so the frozen loader runs its own validation on them.

    PYTHONPATH=<repo> python3 lockbox_c_audit.py --repo <repo> --archive-root <data> --lockbox-b-root <B> --c-root <LockboxC_Data> --out <LockboxC_Data>
"""
import argparse, copy, csv, json, re, sys
from pathlib import Path

DECLARED = {  # counts from the built tables, checked against the inclusion record by the caller
    "Mologni2015_ALK": {"variants": 8, "sites": 6, "drugs": 6, "budgets": [2, 3]},
    "Nakazawa2025_FLT3": {"variants": 31, "sites": 18, "drugs": 3, "budgets": [2]},
    "Tangpeerachaikul2025_ROS1": {"variants": 28, "sites": 19, "drugs": 6, "budgets": [2, 3]},
    "Lin2024_ALK": {"variants": 21, "sites": 11, "drugs": 7, "budgets": [2, 3]},
}


def norm(s: str) -> str:
    s = re.sub(r"\s+", "", str(s))
    return re.sub(r"^p\.", "", s, flags=re.I).upper()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True)
    ap.add_argument("--archive-root", required=True)
    ap.add_argument("--lockbox-b-root", required=True)
    ap.add_argument("--c-root", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    sys.path.insert(0, a.repo)
    import data_pipeline as dp
    import lockbox_similarity as ls

    registry = dp.load_registry()
    roots = {"archive": a.archive_root, "lockbox_b": a.lockbox_b_root, "lockbox_c": a.c_root}
    reg = copy.deepcopy(registry)
    for name, decl in DECLARED.items():
        reg["panels"][name] = {"role": "lockbox_B", "root": "lockbox_c", "format": "ser_csv", "multi_gene": False,
                               "prior": "drug_median", "declared": decl}
    c_names = list(DECLARED)

    # ---- 1. overlap by variant name, same gene only
    genes_c = {}
    c_labels = {}
    for n in c_names:
        p = dp.load_panel(reg, n, roots, allow_lockbox=True)
        genes_c[n] = str(p.kinase)
        c_labels[n] = {norm(l): l for l in p.labels}
    lines = ["# Lockbox C: variant-name overlap with earlier panels (same gene, exact name after removing spaces)", "",
             "Reported only. Nothing is excluded (C5, C7). Names are compared as printed in each source; a shared name does not mean a shared measurement.", ""]
    overlap = {}
    for n in c_names:
        gene = genes_c[n]
        hits = []
        for other, spec in registry["panels"].items():
            if spec["root"] not in roots:
                continue
            try:
                q = dp.load_panel(registry, other, roots, allow_lockbox=True)
            except Exception as e:                                   # a panel whose folder is not present here
                hits.append((other, f"not loaded: {type(e).__name__}"))
                continue
            gq = [str(g) for g in q.genes]
            shared = sorted({c_labels[n][norm(l)] for l, g in zip(q.labels, gq)
                             if norm(l) in c_labels[n] and (g.upper() == gene.upper() or (not q.multi_gene and str(q.kinase).upper() == gene.upper()))})
            if shared:
                hits.append((other, shared))
        overlap[n] = {k: v for k, v in hits}
        lines.append(f"## {n} ({gene}, {len(c_labels[n])} variants)")
        real = [(o, s) for o, s in hits if isinstance(s, list)]
        if not real:
            lines.append("No variant name is shared with any earlier panel of this gene.")
        for o, s in real:
            lines.append(f"- {registry['panels'][o]['role']} / {o}: {len(s)} shared of {len(c_labels[n])}: {', '.join(s)}")
        for o, s in hits:
            if not isinstance(s, list):
                lines.append(f"- {o}: {s}")
        lines.append("")
    out = Path(a.out)
    (out / "_overlap").mkdir(parents=True, exist_ok=True)
    (out / "_overlap" / "overlap_by_name.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (out / "_overlap" / "overlap_by_name.json").write_text(json.dumps(overlap, indent=2) + "\n", encoding="utf-8")
    print("\n".join(lines))

    # ---- 2. descriptive similarity, as for Lockbox B
    ctx = [n for n in ("Robichaux2021_EGFR", "Estevam2025_MET", "Nakamura2021_FGFR1_FGFR2_FGFR3") if n in reg["panels"]]
    b_names = [n for n in dp.panels_by_role(registry, ("lockbox_B",)) if (Path(a.lockbox_b_root) / n).is_dir()]
    res = ls.audit(reg, roots, c_names + b_names, context_names=ctx)
    res["note"] = ("candidates = the four Lockbox C panels (first four) and the three Lockbox B panels; reference = the Lockbox A panels; "
                   "descriptive only (C5): no panel is excluded or reweighted by this table.")
    (out / "_similarity").mkdir(parents=True, exist_ok=True)
    (out / "_similarity" / "similarity.json").write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    (out / "_similarity" / "similarity_table.md").write_text(ls.markdown_table(res), encoding="utf-8")
    print(ls.markdown_table(res))
    for n in c_names:
        c = res["comparison"][n]
        print(n, "inside the Lockbox A range (slack 25%) on all screened metrics:", c["all_inside"],
              "| outside:", [m for m in ls.SCREENED if not c[m]["inside"]])


if __name__ == "__main__":
    main()
