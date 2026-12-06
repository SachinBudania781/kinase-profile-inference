"""Run the extra comparators with their fixed settings and merge them into the frozen prediction files.

    python ext/run_ext.py predict --archive-root <data> [--lockbox-b-root <dir>] --roles core_dev --out runs/ext_dev
    python ext/run_ext.py merge   --base runs/dev_final/all --ext runs/ext_dev --out runs/dev_merged
    python ext/run_ext.py record  --out protocol/ext_integrity_record.json
    python ext/run_ext.py check   --record protocol/ext_integrity_record.json

Lockbox panels need ``--allow-lockbox``, the frozen integrity record and the extension integrity record, and
refuse a second run into the same output folder, exactly like ``run_study.py``. Nothing here reads a hidden
query response of the episode being predicted (see tests); predictions are written by episode id.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

import data_pipeline as dp  # noqa: E402
from ext import comparators as cmp  # noqa: E402

EXT_MARKER = "LOCKBOX_EXT_RUN_STARTED.json"
SETTINGS_FILE = REPO / "ext" / "settings_fixed.json"


# --------------------------------------------------------------------------------------
# Integrity of the extension code and its fixed settings
# --------------------------------------------------------------------------------------
def ext_files(repo: Path = REPO):
    found = {}
    for pattern in ("ext/*.py", "ext/tests/*.py", "ext/settings_fixed.json", "ext/requirements-ext.txt"):
        for p in sorted(repo.glob(pattern)):
            if p.is_file() and "__pycache__" not in p.parts:
                found[p.relative_to(repo).as_posix()] = p
    return sorted(found.items())


def ext_record(repo: Path = REPO) -> dict:
    files = ext_files(repo)
    return {"schema": 1, "seed": dp.SEED, "ext_bundle_sha256": dp.hash_files(files),
            "files": {rel: dp.sha256_file(p) for rel, p in files}}


def compare_records(recorded: dict, current: dict) -> list:
    problems = []
    if recorded.get("ext_bundle_sha256") != current.get("ext_bundle_sha256"):
        problems.append("extension code/settings bundle hash differs from the record")
    for rel in sorted(set(recorded.get("files", {})) | set(current.get("files", {}))):
        if recorded.get("files", {}).get(rel) != current.get("files", {}).get(rel):
            problems.append(f"file changed, added or missing: {rel}")
    return problems


def load_settings(path: Path = SETTINGS_FILE) -> dict:
    return json.loads(Path(path).read_text())["settings"]


# --------------------------------------------------------------------------------------
# Predict
# --------------------------------------------------------------------------------------
def write_ext_predictions(directory: Path, panel_name: str, k: int, ids, folds, columns: dict) -> str:
    lines = ["episode_id,fold," + ",".join(columns) + "\n"]
    for e, eid in enumerate(ids):
        vals = ",".join(repr(float(columns[m][e])) for m in columns)
        lines.append(f"{eid},{int(folds[e])},{vals}\n")
    path = directory / f"{panel_name}_k{k}_ext_predictions.csv.gz"
    dp.write_gz_deterministic(path, "".join(lines))
    return path.name


def check_lockbox_gate(args, out: Path, roots: dict):
    import integrity as ig
    if not args.allow_lockbox:
        sys.exit("Lockbox roles need --allow-lockbox (curator step after the release freeze).")
    if not args.integrity_record or not args.ext_integrity_record:
        sys.exit("Lockbox runs need --integrity-record (frozen code and data) and --ext-integrity-record (extension).")
    problems = ig.compare(json.loads(Path(args.integrity_record).read_text()),
                          ig.compute(Path(args.repo), roots.get("archive"), roots.get("lockbox_b"), args.registry, args.episode_index))
    problems += compare_records(json.loads(Path(args.ext_integrity_record).read_text()), ext_record(Path(args.repo)))
    if problems:
        sys.exit("Integrity check failed; no extension model was run:\n - " + "\n - ".join(problems))
    marker = out / EXT_MARKER
    if marker.exists():
        sys.exit(f"{marker} exists: the extension comparators already ran once on this lockbox. Reruns are not part of the protocol.")
    out.mkdir(parents=True, exist_ok=True)
    marker.write_text(json.dumps({"ext_bundle_sha256": ext_record(Path(args.repo))["ext_bundle_sha256"], "started_unix": int(time.time())}, indent=2) + "\n")


def cmd_predict(args):
    registry = dp.load_registry(args.registry)
    roots = {"archive": args.archive_root}
    if args.lockbox_b_root:
        roots["lockbox_b"] = args.lockbox_b_root
    roles = args.roles.split(",")
    out = Path(args.out)
    if set(roles) & set(dp.LOCKBOX_ROLES):
        check_lockbox_gate(args, out, roots)
    settings = load_settings(Path(args.settings))
    methods = args.methods.split(",")
    unknown = set(methods) - set(cmp.EXT_METHODS)
    if unknown:
        sys.exit(f"unknown methods: {sorted(unknown)}")
    if "TabPFN" in methods:
        try:
            import tabpfn  # noqa: F401
        except ImportError:
            sys.exit("TabPFN was requested but the tabpfn package is not installed here; nothing was run.")
    names = [n for n in dp.panels_by_role(registry, roles) if not args.panels or n in args.panels.split(",")]
    manifest = {"seed": dp.SEED, "methods": methods, "roles": roles, "runs": [], "settings": {m: settings.get(m) for m in methods}}
    for name in names:
        spec = registry["panels"][name]
        panel = dp.load_panel(registry, name, roots, allow_lockbox=spec["role"] in dp.LOCKBOX_ROLES and args.allow_lockbox)
        for k in panel.budgets():
            t0 = time.time()
            ep = dp.build_episodes(panel, k)
            columns, info = {}, {}
            for m in methods:
                if m == "TabPFN":
                    pred, fb = cmp.run_tabpfn(panel, ep, context_cap=settings["TabPFN"]["context_cap"])
                else:
                    pred, fb = cmp.predict(m, panel, ep, [settings[m]])
                columns[m] = pred[:, 0]
                info[m] = {"setting": settings.get(m), "fallback_episodes": int(fb[:, 0].sum())}
            fname = write_ext_predictions(out, name, k, ep.ids, panel.folds[ep.i], columns)
            (out / f"{name}_k{k}_ext_decisions.json").write_text(json.dumps(info, indent=2) + "\n")
            manifest["runs"].append({"panel": name, "k": k, "file": fname, "episodes": len(ep), "seconds": round(time.time() - t0, 1), "methods": info})
            print(f"{name} k={k}: {len(ep)} episodes in {manifest['runs'][-1]['seconds']} s", flush=True)
    import integrity as ig
    out.mkdir(parents=True, exist_ok=True)
    manifest["predictions_sha256"] = ig.directory_hash(out)["bundle_sha256"]
    (out / "ext_run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


# --------------------------------------------------------------------------------------
# Merge into the frozen prediction files (so the frozen evaluator scores every column)
# --------------------------------------------------------------------------------------
def _read_rows(path: Path):
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        return header, list(reader)


def cmd_merge(args):
    base, ext, out = Path(args.base), Path(args.ext), Path(args.out)
    done = []
    for f in sorted(ext.glob("*_ext_predictions.csv.gz")):
        stem = f.name[: -len("_ext_predictions.csv.gz")]
        b = base / f"{stem}_predictions.csv.gz"
        if not b.exists():
            sys.exit(f"no frozen predictions for {stem} in {base}")
        bh, brows = _read_rows(b)
        eh, erows = _read_rows(f)
        if [r[0] for r in brows] != [r[0] for r in erows] or [r[1] for r in brows] != [r[1] for r in erows]:
            sys.exit(f"{stem}: episode ids or folds differ between the frozen and extension predictions")
        new = eh[2:]
        dup = set(new) & set(bh)
        if dup:
            sys.exit(f"{stem}: columns already present in the frozen file: {sorted(dup)}")
        head = bh[:-1] + new + [bh[-1]]
        lines = [",".join(head) + "\n"]
        for r, e in zip(brows, erows):
            lines.append(",".join(r[:-1] + e[2:] + [r[-1]]) + "\n")
        dp.write_gz_deterministic(out / b.name, "".join(lines))
        done.append(stem)
    for extra in base.glob("*_k*_decisions.json"):                  # decisions stay with the frozen run; copy for convenience
        (out / extra.name).write_bytes(extra.read_bytes())
    print(f"merged {len(done)} prediction files into {out}")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("predict")
    a.add_argument("--archive-root", required=True)
    a.add_argument("--lockbox-b-root", default=None)
    a.add_argument("--roles", default="core_dev,stress_test")
    a.add_argument("--panels", default=None)
    a.add_argument("--methods", default=",".join(cmp.TUNABLE))
    a.add_argument("--settings", default=str(SETTINGS_FILE))
    a.add_argument("--registry", default=None)
    a.add_argument("--repo", default=str(REPO))
    a.add_argument("--episode-index", default=None)
    a.add_argument("--out", required=True)
    a.add_argument("--allow-lockbox", action="store_true")
    a.add_argument("--integrity-record", default=None)
    a.add_argument("--ext-integrity-record", default=None)
    m = sub.add_parser("merge")
    m.add_argument("--base", required=True)
    m.add_argument("--ext", required=True)
    m.add_argument("--out", required=True)
    r = sub.add_parser("record")
    r.add_argument("--out", required=True)
    c = sub.add_parser("check")
    c.add_argument("--record", required=True)
    args = p.parse_args(argv)
    if args.cmd == "predict":
        cmd_predict(args)
    elif args.cmd == "merge":
        cmd_merge(args)
    elif args.cmd == "record":
        Path(args.out).write_text(json.dumps(ext_record(), indent=2) + "\n")
        print("wrote", args.out, ext_record()["ext_bundle_sha256"])
    else:
        problems = compare_records(json.loads(Path(args.record).read_text()), ext_record())
        print("OK: extension code and settings match the record" if not problems else "\n".join(problems))
        sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
