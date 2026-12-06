"""Write the software environment of a run to a JSON file (no data is read).

    python lockbox_c/record_environment.py --out runs/lockbox_C/environment_record.json

Records the Python and package versions that matter for the frozen methods, the extension comparators and TabPFN,
and the two code bundle hashes. It exists because ext/run_ext.py does not record package versions (see the erratum in
protocol/ERRATA_2026-12.md, 6 Dec 2026, second entry). Run it in the same environment, right after each run.
"""
import argparse
import importlib
import json
import platform
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
PACKAGES = ("numpy", "scipy", "pandas", "sklearn", "xgboost", "torch", "tabpfn")


def versions() -> dict:
    out = {}
    for name in PACKAGES:
        try:
            mod = importlib.import_module(name)
            out[name] = getattr(mod, "__version__", "installed, no __version__")
        except Exception as exc:                      # not installed or fails to import: recorded, not hidden
            out[name] = f"not available ({type(exc).__name__})"
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    import integrity as ig
    from ext import run_ext as rx
    rec = {"python": sys.version, "platform": platform.platform(), "machine": platform.machine(), "packages": versions(),
           "frozen_code_bundle_sha256": ig.code_hash(REPO)["bundle_sha256"],
           "ext_bundle_sha256": rx.ext_record(REPO)["ext_bundle_sha256"]}
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(rec, indent=2))


if __name__ == "__main__":
    main()
