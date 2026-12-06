"""Tests for lockbox_c/score_lockbox_C.py (pure rules; no data, no model)."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import score_lockbox_C as sc  # noqa: E402

# Table of protocol/ADDENDUM_2026-12-06_H3C.md section 2: study -> (sites, SER gain, ridge gain)
TABLE = {
    "Nakamura2021": (3, 0.00, 1.62), "Bahcall2022": (8, 0.90, 7.66), "Gainor2016": (8, 3.51, -5.21),
    "Peng2024": (8, 19.03, 23.75), "Villa2024": (8, 3.00, 15.96), "OKL2026": (11, 4.75, 7.77),
    "Takei2025": (11, 28.32, 28.91), "Fujino2019": (12, -2.17, 1.02), "Zhang2016": (12, 9.57, -9.56),
    "Robichaux2021": (13, 6.69, 4.83), "Wylie2017": (15, 7.43, 3.77), "DuongLy2016": (21, 8.39, 10.67),
    "KiRHub2026": (48, 8.65, 3.57), "Abadie2026": (62, 0.98, -1.05), "An2023": (131, 4.39, 4.46),
    "Chakraborty2024": (246, 1.08, -2.84), "Lee2026": (286, 0.65, -0.74), "Estevam2025": (287, 9.58, -6.85),
    "Jung2025": (322, 1.68, -1.89), "Oh2026": (331, 0.89, 1.08)}


def _tab():
    sites = {s: v[0] for s, v in TABLE.items()}
    ser = {s: v[1] for s, v in TABLE.items()}
    rdg = {s: v[2] for s, v in TABLE.items()}
    return sites, ser, rdg


def test_rule_reproduces_the_addendum_table():
    sites, ser, rdg = _tab()
    r = sc.h3c(ser, rdg, None, None, sites, 11, tol=0.0, with_boot=False)
    assert abs(r["always_ser_mean_gain"] - 5.87) < 0.01
    assert abs(r["always_ridge_mean_gain"] - 4.35) < 0.01
    assert abs(r["rule_mean_gain"] - 6.91) < 0.01
    assert r["right_picks"] == 15 and r["of"] == 20          # "picks the method with the higher gain in 15 of 20"
    assert sum(1 for s in TABLE if rdg[s] > ser[s]) == 10     # "Ridge beats SER in 10 of 20"
    assert abs(sc.h3c(ser, rdg, None, None, sites, 12, tol=0.0, with_boot=False)["rule_mean_gain"] - 6.12) < 0.01
    assert abs(sc.h3c(ser, rdg, None, None, sites, 8, tol=0.0, with_boot=False)["rule_mean_gain"] - 6.73) < 0.01


def test_threshold_picks_for_lockbox_c_site_counts():
    p = sc.picks_at({"Mologni2015_ALK": 6, "Lin2024_ALK": 11, "Nakazawa2025_FLT3": 18, "Tangpeerachaikul2025_ROS1": 19}, 11)
    assert p == {"Mologni2015_ALK": "RidgeSupports", "Lin2024_ALK": "RidgeSupports", "Nakazawa2025_FLT3": "SER", "Tangpeerachaikul2025_ROS1": "SER"}
    p10 = sc.picks_at({"Lin2024_ALK": 11}, 10)
    assert p10["Lin2024_ALK"] == "SER"


def test_right_pick_tolerance_is_one_point():
    sites = {"a": 5, "b": 5, "c": 50}
    ser = {"a": 10.0, "b": 10.0, "c": 3.0}
    rdg = {"a": 9.2, "b": 8.9, "c": 3.5}                    # a: pick ridge, 0.8 behind -> right; b: 1.1 behind -> wrong; c: SER, 0.5 behind -> right
    r = sc.h3c(ser, rdg, None, None, sites, 11, with_boot=False)
    assert r["right_pick"] == {"a": True, "b": False, "c": True} and r["right_picks"] == 2


def test_reading_rule_needs_three_right_and_best_mean():
    base = {"right_picks": 3, "rule_mean_gain": 5.0, "always_ser_mean_gain": 4.0, "always_ridge_mean_gain": 5.0}
    assert sc.h3c_reading(base) == "supported"                                        # equal to the larger fixed mean is enough
    assert sc.h3c_reading({**base, "rule_mean_gain": 4.99}) == "not supported"
    assert sc.h3c_reading({**base, "right_picks": 2, "rule_mean_gain": 9.0}) == "not supported"


def test_h1_reading_rule():
    per = {"a": 3.0, "b": 3.0, "c": 3.0}
    tight = {s: np.full(1000, 3.0) + np.linspace(-0.5, 0.5, 1000) for s in per}
    assert sc.h1c(per, tight)["reading"] == "confirmatory"
    two = {"a": 3.0, "b": 3.0}
    assert sc.h1c(two, {s: tight[s] for s in two})["reading"] == "supportive"          # below three studies: supportive at most
    low = {s: np.full(1000, 1.0) + np.linspace(-0.2, 0.2, 1000) for s in per}
    assert sc.h1c({s: 1.0 for s in per}, low)["reading"] == "supportive"                # above zero but not above 2%
    wide = {s: np.linspace(-4, 8, 1000) for s in per}
    assert sc.h1c({s: 2.5 for s in per}, wide)["reading"] == "supportive"               # above 2% but interval includes zero
    assert sc.h1c({s: -1.0 for s in per}, wide)["reading"] == "not supported"


def test_h2_reading_and_pairing():
    n = 2000
    base = np.linspace(-1, 1, n)
    pb_s = {"a": 5.0 + base, "b": 5.0 + base}
    pb_r = {"a": 1.0 + base, "b": 1.0 + base}            # same draws: difference is exactly 4, no noise
    r = sc.h2c({"a": 5.0, "b": 5.0}, pb_s, {"a": 1.0, "b": 1.0}, pb_r)
    assert abs(r["ser_minus_ridge"] - 4.0) < 1e-9 and r["ci95"][0] > 3.99 and r["reading"] == "SER better"
    r2 = sc.h2c({"a": 1.0, "b": 1.0}, pb_r, {"a": 5.0, "b": 5.0}, pb_s)
    assert r2["reading"] == "ridge better"
    flip = {"a": 0.0 + base * 5}
    assert sc.h2c({"a": 0.0}, flip, {"a": 0.0}, {"a": np.zeros(n)})["reading"] == "no clear difference"


def test_rule_bootstrap_difference_uses_the_picked_draws():
    sites = {"s": 5, "l": 50}
    n = 500
    pb_s = {"s": np.full(n, 2.0), "l": np.full(n, 6.0)}
    pb_r = {"s": np.full(n, 8.0), "l": np.full(n, 1.0)}
    r = sc.h3c({"s": 2.0, "l": 6.0}, {"s": 8.0, "l": 1.0}, pb_s, pb_r, sites, 11)
    assert r["picks"] == {"l": "SER", "s": "RidgeSupports"} and r["right_picks"] == 2
    assert abs(r["rule_mean_gain"] - 7.0) < 1e-12                       # (8 + 6) / 2
    assert abs(r["rule_minus_ser"]["estimate"] - 3.0) < 1e-12 and r["rule_minus_ser"]["ci95"] == [3.0, 3.0]
    assert abs(r["rule_minus_ridge"]["estimate"] - 2.5) < 1e-12 and r["rule_minus_ridge"]["ci95"] == [2.5, 2.5]


def test_sensitivity_without_alk():
    per = {"Mologni2015_ALK": 1.0, "Lin2024_ALK": 2.0, "Nakazawa2025_FLT3": 4.0, "Tangpeerachaikul2025_ROS1": 6.0}
    pb = {s: np.full(100, v) for s, v in per.items()}
    r = sc.sensitivity_without(per, pb, [s for s in per if s.endswith("_ALK")])
    assert r["studies"] == ["Nakazawa2025_FLT3", "Tangpeerachaikul2025_ROS1"] and abs(r["gain_percent"] - 5.0) < 1e-12
    assert r["left_out"] == ["Lin2024_ALK", "Mologni2015_ALK"]
