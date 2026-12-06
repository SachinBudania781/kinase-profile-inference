"""Compose the Lockbox C run registry (no model, no response value is read).

The frozen run_study.py fits the development pool (SAER-7g, AlignedAddAudit, NestedAligned) from the development
panels of the registry it is given. The build registry lockbox_c/panels_lockbox_C.json holds the four Lockbox C
panels only, so a run with it would have an empty development pool. The run registry adds the development panels,
copied unchanged from configs/panels.json (roles core_dev and stress_test), and the four Lockbox C panels, copied
unchanged from the build registry. Nothing else is added: no Lockbox A or Lockbox B panel.

    python lockbox_c/make_run_registry.py --out lockbox_c/run_registry_lockbox_C.json
"""
import argparse
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def compose() -> dict:
    frozen = json.loads((REPO / "configs" / "panels.json").read_text(encoding="utf-8"))
    build = json.loads((REPO / "lockbox_c" / "panels_lockbox_C.json").read_text(encoding="utf-8"))
    panels = {n: s for n, s in frozen["panels"].items() if s["role"] in ("core_dev", "stress_test")}
    for n, s in build["panels"].items():
        if n in panels:
            raise SystemExit(f"{n} is in both registries")
        panels[n] = s
    return {"schema_version": "1.0",
            "note": ("Lockbox C run registry (protocol/ADDENDUM_2026-12-xx_PART2). Development panels copied unchanged from "
                     "configs/panels.json so that the frozen runner fits its development pool as it did for Lockbox A and B; "
                     "the four Lockbox C panels copied unchanged from lockbox_c/panels_lockbox_C.json under the role name "
                     "lockbox_B (the frozen role list has no other lockbox role). No Lockbox A or Lockbox B panel is listed."),
            "seed": frozen["seed"], "roots": frozen["roots"], "panels": panels}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    reg = compose()
    Path(a.out).write_text(json.dumps(reg, indent=2) + "\n", encoding="utf-8")
    roles = {}
    for s in reg["panels"].values():
        roles[s["role"]] = roles.get(s["role"], 0) + 1
    print("written", a.out, roles)


if __name__ == "__main__":
    main()
