"""Pins the "The animal or the moment, with intervals" section of the README
to results/icc_intervals_check.json (and the stored exp1 / exp2 numbers it
re-reads).  Runs without the recordings; standard library + pytest only.
Run as a script to print the README table rows."""
import json
import os

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
README = os.path.join(ROOT, "README.md")

LABEL = {
    "bout_rate": "bout rate",
    "ibi_median": "inter-bout interval median",
    "ibi_cv": "inter-bout interval CV",
    "displacement_median": "displacement median",
    "distance_per_s": "distance per second",
    "turn_dispersion": "turn dispersion",
    "turn_abs_median": "median absolute turn",
    "large_turn_fraction": "large-turn fraction",
    "turn_persistence": "turn persistence",
    "centre_distance_median": "centre distance (thigmotaxis)",
    "area_explored": "area explored",
}
RULE = {"population": "population median (the page's rule)",
        "per_fish_half": "each fish on the median of its first half",
        "per_fish_oracle": "each fish on the median of all its recordings"}


def _load(name):
    with open(os.path.join(ROOT, "results", name)) as fh:
        return json.load(fh)


def _readme():
    with open(README, encoding="utf-8") as fh:
        return " ".join(fh.read().split())


def _p(v):
    return "< 0.001" if v < 0.001 else f"{v:.3f}"


def icc_rows(d):
    order = sorted(d["icc"], key=lambda m: -d["icc"][m]["icc"])
    rows = []
    for m in order:
        e = d["icc"][m]
        rows.append(f"| {LABEL[m]} | {e['icc']:.2f} | [{e['ci95'][0]:.2f}, "
                    f"{e['ci95'][1]:.2f}] | {_p(e['perm_p'])} | "
                    f"{e['icc_rank']:.2f} | {e['lofo_min']:.2f}–"
                    f"{e['lofo_max']:.2f} | {e['tail_ratio_3sigma']:.1f}× |")
    return rows


def share_rows(d, dur=None):
    if dur is None:     # the page's minutes column uses exp2's median duration
        dur = _load("exp2_detector.json")["config"]["median_duration_s"]
    rows = []
    for k in d["config"]["pool"]:
        s = d["pooling_share"][str(k)]
        mins = k * dur / 60.0
        rows.append(f"| {k} | {mins:.1f} | {s['point']:.2f} | "
                    f"[{s['lo']:.2f}, {s['hi']:.2f}] |")
    return rows


def rule_rows(d):
    rows = []
    for r in ("population", "per_fish_half", "per_fish_oracle"):
        e = d["per_fish_calibration"][r]
        rows.append(f"| {RULE[r]} | {e['threshold_median']:.2f} | "
                    f"{100*e['false_alarms']:.2f} % | {e['power_1sd']:.3f} | "
                    f"{e['power_3sd']:.3f} |")
    return rows


def gap_rows(d):
    g = d["calibration_gap"]
    na, nh = g["iid"]["n_all"], g["iid"]["n_half"]
    return [
        f"| all training records (~{na['n']}) | the test fish | "
        f"{100*g['all_train_to_test']:.2f} % | "
        f"{100*na['expected_exceedance']:.2f} % |",
        f"| half of the training records (~{nh['n']}) | the other half, same fish | "
        f"{100*g['half_train_to_other_half']:.2f} % | "
        f"{100*nh['expected_exceedance']:.2f} % |",
        f"| half of the training records (~{nh['n']}) | the test fish | "
        f"{100*g['half_train_to_test']:.2f} % | "
        f"{100*nh['expected_exceedance']:.2f} % |",
    ]


@pytest.fixture(scope="module")
def d():
    return _load("icc_intervals_check.json")


def test_iccs_match_exp1(d):
    e1 = _load("exp1_variability.json")["icc"]
    for m, e in d["icc"].items():
        assert abs(e["icc"] - e1[m]["icc"]) < 1e-9
        assert e["ci95"][0] <= e["icc"] <= e["ci95"][1]
        assert e["lofo_min"] <= e["icc"] + 1e-9
    assert d["config"]["n_fish"] == 39 and d["config"]["n_recordings"] == 504


def test_intervals_and_permutation(d):
    icc = d["icc"]
    # the four activity metrics' intervals reach past 0.28; which ones
    above = sorted(m for m in icc if icc[m]["ci95"][1] > 0.28)
    assert above == ["bout_rate", "displacement_median", "distance_per_s",
                     "ibi_median", "large_turn_fraction"]
    assert max(icc[m]["ci95"][1] for m in icc) == icc["displacement_median"]["ci95"][1]
    assert 0.43 <= icc["displacement_median"]["ci95"][1] < 0.44
    assert round(icc["displacement_median"]["boot_share_above_028"], 2) == 0.48
    # turn persistence is the only ICC not distinguishable from zero
    assert sorted(m for m in icc if icc[m]["perm_p"] >= 0.05) == ["turn_persistence"]
    assert icc["area_explored"]["perm_p"] < 0.05
    assert all(icc[m]["perm_p"] < 0.002 for m in icc
               if m not in ("turn_persistence", "area_explored"))
    # the permutation null's 99th percentile is 0.05-0.08 for every metric
    assert all(0.046 <= icc[m]["perm_q99"] <= 0.084 for m in icc)


def test_rank_icc(d):
    icc = d["icc"]
    gain = {m: icc[m]["icc_rank"] - icc[m]["icc"] for m in icc}
    # the three heaviest-tailed metrics gain the most on ranks
    top3 = sorted(gain, key=lambda m: -gain[m])[:3]
    assert set(top3) == {"turn_dispersion", "ibi_cv", "turn_abs_median"}
    assert round(icc["turn_dispersion"]["icc_rank"], 2) == 0.23
    assert round(icc["turn_dispersion"]["icc"], 2) == 0.13
    assert round(d["icc_vs_tail"]["max_rank"], 2) == 0.31
    assert round(d["icc_vs_tail"]["max_raw"], 2) == 0.28
    assert round(d["icc_vs_tail"]["spearman_raw"], 2) == 0.16
    assert round(d["icc_vs_tail"]["spearman_rank_minus_raw_vs_tail"], 2) == 0.49
    # on ranks the eight metrics with an ICC above 0.1 lie within 0.21-0.31
    r = sorted(icc[m]["icc_rank"] for m in icc if icc[m]["icc"] > 0.1)
    assert len(r) == 8 and r[0] >= 0.205 and r[-1] < 0.315


def test_pooling_share(d):
    icc = d["icc"]["bout_rate"]
    for k in d["config"]["pool"]:
        s = d["pooling_share"][str(k)]
        for key, v in (("point", icc["icc"]), ("lo", icc["ci95"][0]),
                       ("hi", icc["ci95"][1])):
            assert abs(s[key] - k * v / (1 + (k - 1) * v)) < 1e-12
    s16 = d["pooling_share"]["16"]
    assert round(s16["point"], 2) == 0.82
    assert round(s16["lo"], 2) == 0.65 and round(s16["hi"], 2) == 0.90


def test_per_fish_calibration(d):
    p = d["per_fish_calibration"]
    assert p["n_splits"] == 200 and p["n_fish_eligible"] == 29
    assert p["n_second_half_records"] == 250
    pop, half, orc = (p[r] for r in ("population", "per_fish_half",
                                     "per_fish_oracle"))
    assert round(100 * pop["false_alarms"], 2) == 2.04
    assert round(100 * half["false_alarms"], 2) == 1.81
    assert round(100 * orc["false_alarms"], 2) == 2.01
    # power unchanged by centring, the oracle slightly lower
    assert abs(pop["power_1sd"] - half["power_1sd"]) < 0.001
    assert abs(pop["power_3sd"] - half["power_3sd"]) < 0.003
    assert orc["power_1sd"] < pop["power_1sd"]
    dd = p["fa_diff_pop_minus_half"]
    assert dd["splits_pop_higher"] == 39 and dd["splits_half_higher"] == 29
    assert abs(dd["mean"]) < dd["sd"]
    assert round(p["first_half_offset_sd_median_abs"], 2) == 0.22
    assert round(p["first_half_offset_sd_p90_abs"], 2) == 0.87


def test_calibration_gap(d):
    g = d["calibration_gap"]
    e2 = _load("exp2_detector.json")["false_alarms"]["single"]
    assert abs(g["all_train_to_test"] - e2["realised_empirical"]) < 1e-12
    iid_all = g["iid"]["n_all"]["expected_exceedance"]
    iid_half = g["iid"]["n_half"]["expected_exceedance"]
    assert g["iid"]["n_all"]["n"] == 296 and g["iid"]["n_half"]["n"] == 148
    # the estimator's own overshoot is the larger part of the 1.5x
    over = g["all_train_to_test"] - 0.01
    est = iid_all - 0.01
    assert round(100 * over, 2) == 0.53 and round(100 * est, 2) == 0.33
    assert round(est / over, 2) == 0.63
    # same-fish other half at n = 148 sits on the iid expectation
    assert abs(g["half_train_to_other_half"] - iid_half) < 0.0005
    assert round(100 * (g["half_train_to_test"]
                        - g["half_train_to_other_half"]), 2) == 0.14
    assert round(100 * g["half_train_to_test"], 2) == 1.83


def test_readme_tables(d):
    text = _readme()
    for row in icc_rows(d) + share_rows(d) + rule_rows(d) + gap_rows(d):
        assert " ".join(row.split()) in text, row


def test_readme_prose(d):
    text = _readme()
    for s in [
        "0.28 [0.15, 0.44]",
        "bout rate's to 0.35",
        "inter-bout interval median's to 0.43",
        "48 % of the fish-level bootstrap resamples",
        "five of the eleven intervals reach past 0.28",
        "turn persistence (0.02, p = 0.17)",
        "0.13 to 0.23",
        "0.21 and 0.31",
        "+0.49",
        "69 % or more",
        "0.82 [0.65, 0.90]",
        "1.33 %",
        "0.33 of the 0.53",
        "1.69 % against 1.65 % expected",
        "0.14 percentage points",
        "2.04 % and 1.81 %",
        "39 splits to 29",
        "0.22 SD",
        "0.87 SD",
        "29 of the 39 fish",
    ]:
        assert s in text, s


if __name__ == "__main__":
    data = _load("icc_intervals_check.json")
    for rows in (icc_rows(data), share_rows(data), rule_rows(data), gap_rows(data)):
        print("\n".join(rows))
        print()
