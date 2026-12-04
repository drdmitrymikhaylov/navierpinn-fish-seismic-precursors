"""The ICC table with intervals, and the per-fish calibration it argues against.

results/exp1_variability.json stores one ICC(1) per metric for 39 fish and
the README reads them as "no metric exceeds 0.28, so a population baseline
is usable and per-animal calibration is not essential".  Neither half of
that sentence has an interval behind it.  This script, on the same 504
recordings:

  1. bootstraps the ICC over fish (2 000 resamples of the 39 fish, each
     drawn fish keeping all its recordings) and permutes fish labels over
     recordings (2 000 relabellings) for every one of the eleven metrics --
     an interval on each ICC and a p-value against "no individual at all";
  2. recomputes each ICC on the ranks of the metric, because the ICC is a
     variance ratio and the tails this page is about sit inside fish, so a
     heavy tail pulls the ICC of that metric down;
  3. carries the bout-rate interval through the pooling arithmetic of the
     README (between-fish share of a mean of k records);
  4. tests per-fish calibration of the single-metric detector on exp2's own
     200 splits: each fish is centred on the median of the first half of its
     own recordings (training fish and test fish alike, threshold recalibrated
     on the training fish's second halves) and false alarms and power are
     read on the second halves, against the population rule on the same
     records.  An oracle variant centres each fish on all its recordings.

The exp1 ICCs are recomputed on the way and must agree with the stored
numbers; the script asserts it.  Writes results/icc_intervals_check.json.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from behaviour import load, state_matrix, valid          # noqa: E402
from exp1_variability import icc_oneway                   # noqa: E402
from exp2_detector import (ALPHA, N_SPLITS, PRIMARY,       # noqa: E402
                           robust_scale, stat_single)

N_BOOT = 2000
N_PERM = 2000
POOL = [1, 2, 4, 8, 16]
EFFECTS = [1.0, 3.0]


def icc_fast(values, groups):
    """icc_oneway without the per-group Python loop (same arithmetic)."""
    g, inv, n_i = np.unique(groups, return_inverse=True, return_counts=True)
    k, N = len(g), len(values)
    sums = np.bincount(inv, weights=values, minlength=k)
    means = sums / n_i
    grand = values.mean()
    ss_b = float(np.sum(n_i * (means - grand) ** 2))
    ss_w = float(np.sum((values - means[inv]) ** 2))
    ms_b, ms_w = ss_b / (k - 1), ss_w / (N - k)
    n0 = (N - np.sum(n_i ** 2) / N) / (k - 1)
    var_b = max((ms_b - ms_w) / n0, 0.0)
    return var_b / (var_b + ms_w) if (var_b + ms_w) > 0 else 0.0


def share_between(icc, k):
    return k * icc / (1 + (k - 1) * icc)


def ranks(v):
    r = np.empty(len(v))
    order = np.argsort(v, kind="stable")
    r[order] = np.arange(1, len(v) + 1)
    # average ties
    u, inv = np.unique(v, return_inverse=True)
    if len(u) < len(v):
        mean_r = np.bincount(inv, weights=r) / np.bincount(inv)
        r = mean_r[inv]
    return r


def main():
    trials = [t for t in load() if valid(t)]
    X, fish, names = state_matrix(trials)
    with open("results/exp1_variability.json") as fh:
        exp1 = json.load(fh)
    fish_ids = np.unique(fish)
    n_per = np.array([np.sum(fish == f) for f in fish_ids])
    out = {"config": {"n_recordings": int(len(X)), "n_fish": int(len(fish_ids)),
                      "recordings_per_fish": {"min": int(n_per.min()),
                                              "median": float(np.median(n_per)),
                                              "max": int(n_per.max())},
                      "n_boot": N_BOOT, "n_perm": N_PERM, "pool": POOL},
           "icc": {}, "pooling_share": {}, "per_fish_calibration": {}}

    rng = np.random.default_rng(0)
    boot_draws = [rng.choice(len(fish_ids), size=len(fish_ids), replace=True)
                  for _ in range(N_BOOT)]
    perm_draws = [rng.permutation(len(fish)) for _ in range(N_PERM)]
    print(f"{'metric':24s} {'ICC':>5s} {'95% CI':>14s} {'perm p':>7s} "
          f"{'rank ICC':>8s} {'LOFO range':>14s}")
    for j, m in enumerate(names):
        v = X[:, j]
        ok = np.isfinite(v)
        v, g = v[ok], fish[ok]
        icc = icc_fast(v, g)
        assert abs(icc - exp1["icc"][m]["icc"]) < 1e-9, (m, icc)
        # bootstrap over fish: each drawn fish keeps its recordings and gets
        # a fresh label, so a fish drawn twice counts as two groups
        bs = []
        for draw in boot_draws:
            vals, grp = [], []
            for new, old in enumerate(draw):
                sel = g == fish_ids[old]
                vals.append(v[sel]); grp.append(np.full(sel.sum(), new))
            bs.append(icc_fast(np.concatenate(vals), np.concatenate(grp)))
        bs = np.array(bs)
        lo, hi = np.percentile(bs, [2.5, 97.5])
        # permute fish labels over the recordings that have this metric
        prng = np.random.default_rng(1)
        perm = np.array([icc_fast(v, g[prng.permutation(len(g))])
                         for _ in range(N_PERM)])
        p_perm = float((np.sum(perm >= icc) + 1) / (N_PERM + 1))
        icc_rank = icc_fast(ranks(v), g)
        lofo = np.array([icc_fast(v[g != f], g[g != f]) for f in fish_ids])
        out["icc"][m] = {
            "icc": float(icc), "ci95": [float(lo), float(hi)],
            "boot_sd": float(bs.std(ddof=1)),
            "boot_share_above_028": float(np.mean(bs > 0.28)),
            "perm_p": p_perm, "perm_q95": float(np.percentile(perm, 95)),
            "perm_q99": float(np.percentile(perm, 99)),
            "icc_rank": float(icc_rank),
            "lofo_min": float(lofo.min()), "lofo_max": float(lofo.max()),
            "n": int(ok.sum()),
            "tail_ratio_3sigma": exp1["tails"][m]["3sigma"]["ratio"],
            "excess_kurtosis": exp1["tails"][m]["excess_kurtosis"],
        }
        print(f"{m:24s} {icc:5.2f} [{lo:5.2f}, {hi:5.2f}] {p_perm:7.3f} "
              f"{icc_rank:8.2f} [{lofo.min():5.2f}, {lofo.max():5.2f}]")

    # is the ICC uncorrelated with the tail, as the page says?  Spearman over
    # the eleven metrics, raw and rank ICC against the 3-sigma exceedance ratio
    tail = np.array([out["icc"][m]["tail_ratio_3sigma"] for m in names])
    raw = np.array([out["icc"][m]["icc"] for m in names])
    rnk = np.array([out["icc"][m]["icc_rank"] for m in names])
    sp = lambda a, b: float(np.corrcoef(ranks(a), ranks(b))[0, 1])
    out["icc_vs_tail"] = {"spearman_raw": sp(raw, tail),
                          "spearman_rank_icc": sp(rnk, tail),
                          "spearman_rank_minus_raw_vs_tail": sp(rnk - raw, tail),
                          "max_raw": float(raw.max()), "max_rank": float(rnk.max())}
    print(f"\nSpearman ICC vs 3-sigma ratio: raw {out['icc_vs_tail']['spearman_raw']:+.2f}, "
          f"rank ICC {out['icc_vs_tail']['spearman_rank_icc']:+.2f}, "
          f"(rank - raw) vs tail {out['icc_vs_tail']['spearman_rank_minus_raw_vs_tail']:+.2f}")

    # pooling arithmetic with the bout-rate interval
    jp = names.index(PRIMARY)
    e = out["icc"][PRIMARY]
    for k in POOL:
        out["pooling_share"][str(k)] = {
            "point": share_between(e["icc"], k),
            "lo": share_between(e["ci95"][0], k),
            "hi": share_between(e["ci95"][1], k)}
    print("\nbetween-fish share of a mean of k records, bout rate:")
    for k in POOL:
        s = out["pooling_share"][str(k)]
        print(f"  k={k:2d}  {s['point']:.2f} [{s['lo']:.2f}, {s['hi']:.2f}]")

    # per-fish calibration of the single-metric detector on exp2's splits
    keep = np.isfinite(X).all(axis=1)
    Xk, fk = X[keep], fish[keep]
    all_fids = np.unique(fk)
    # a fish needs at least four recordings to give two to calibration and
    # two to the test; the others take no part in any of the three rules
    # (the splits themselves are exp2's: the same permutation of all fish)
    fids = np.array([f for f in all_fids if np.sum(fk == f) >= 4])
    order = {f: np.where(fk == f)[0] for f in fids}      # recordings in file order
    first = {f: idx[: len(idx) // 2] for f, idx in order.items()}
    second = {f: idx[len(idx) // 2:] for f, idx in order.items()}
    rules = ["population", "per_fish_half", "per_fish_oracle"]
    fa = {r: [] for r in rules}
    pw = {f"{r}|{ef}": [] for r in rules for ef in EFFECTS}
    thr = {r: [] for r in rules}
    off_sd = []
    for split in range(N_SPLITS):
        srng = np.random.default_rng(split)
        perm = srng.permutation(all_fids)
        tr_fish = set(perm[: int(0.6 * len(perm))].tolist())
        tr = np.array([f in tr_fish for f in fk])
        if tr.sum() < 20 or (~tr).sum() < 20:
            continue
        med, mad = robust_scale(Xk[tr])
        tr_second = np.concatenate([second[f] for f in fids if f in tr_fish])
        te_second = np.concatenate([second[f] for f in fids if f not in tr_fish])
        for rule in rules:
            Y = Xk.copy()
            if rule != "population":
                for f in fids:
                    src = first[f] if rule == "per_fish_half" else order[f]
                    own = np.median(Xk[src, jp])
                    Y[order[f], jp] = Xk[order[f], jp] - (own - med[jp])
            s_tr = stat_single(Y[tr_second], med, mad, jp)
            t = float(np.quantile(s_tr, 1 - ALPHA))
            thr[rule].append(t)
            fa[rule].append(float(np.mean(
                stat_single(Y[te_second], med, mad, jp) > t)))
            for ef in EFFECTS:
                Z = Y[te_second].copy()
                Z[:, jp] = Z[:, jp] + ef * mad[jp]
                pw[f"{rule}|{ef}"].append(
                    float(np.mean(stat_single(Z, med, mad, jp) > t)))
        # how far the first-half median of a test fish sits from its own
        # full median, in population robust SD
        off_sd.extend([(np.median(Xk[first[f], jp])
                        - np.median(Xk[order[f], jp])) / mad[jp]
                       for f in fids if f not in tr_fish])
    out["per_fish_calibration"] = {
        "n_splits": int(len(fa["population"])),
        "n_fish_eligible": int(len(fids)),
        "n_fish_all": int(len(all_fids)),
        "n_second_half_records": int(sum(len(second[f]) for f in fids)),
        "records_tested_per_split": "second half of each eligible fish's recordings",
        "first_half_offset_sd_median_abs": float(np.median(np.abs(off_sd))),
        "first_half_offset_sd_p90_abs": float(np.percentile(np.abs(off_sd), 90)),
    }
    for rule in rules:
        out["per_fish_calibration"][rule] = {
            "threshold_median": float(np.median(thr[rule])),
            "false_alarms": float(np.mean(fa[rule])),
            "ratio_vs_promised": float(np.mean(fa[rule]) / ALPHA),
            **{f"power_{ef:g}sd": float(np.mean(pw[f"{rule}|{ef}"]))
               for ef in EFFECTS}}
    # paired difference population - per_fish_half over splits
    d = np.array(fa["population"]) - np.array(fa["per_fish_half"])
    out["per_fish_calibration"]["fa_diff_pop_minus_half"] = {
        "mean": float(d.mean()), "sd": float(d.std(ddof=1)),
        "splits_pop_higher": int(np.sum(d > 0)),
        "splits_half_higher": int(np.sum(d < 0))}
    print("\nsingle-metric detector, second-half recordings, 200 splits:")
    for rule in rules:
        r = out["per_fish_calibration"][rule]
        print(f"  {rule:16s} thr {r['threshold_median']:.2f}  FA "
              f"{100*r['false_alarms']:.2f}% ({r['ratio_vs_promised']:.2f}x)"
              f"  power 1 SD {r['power_1sd']:.3f}  3 SD {r['power_3sd']:.3f}")
    dd = out["per_fish_calibration"]["fa_diff_pop_minus_half"]
    print(f"  pop - half: {100*dd['mean']:+.2f} pp +- {100*dd['sd']:.2f}, "
          f"pop higher on {dd['splits_pop_higher']}, half higher on "
          f"{dd['splits_half_higher']}")
    pf = out["per_fish_calibration"]
    print(f"  first-half median vs own median: |offset| median "
          f"{pf['first_half_offset_sd_median_abs']:.2f} SD, p90 "
          f"{pf['first_half_offset_sd_p90_abs']:.2f} SD")

    # where the 1.5x comes from: the same 99th-percentile rule calibrated on
    # a random half of the training RECORDS and read on the other half (same
    # fish both sides -- only the quantile estimator is being tested), and
    # calibrated on that same half and read on the test fish (estimator plus
    # the fish gap); exp2's own all-training calibration is reproduced first
    gap = {"all_train_to_test": [], "half_train_to_other_half": [],
           "half_train_to_test": [], "n_cal_half": [], "n_cal_all": []}
    for split in range(N_SPLITS):
        srng = np.random.default_rng(split)
        perm = srng.permutation(all_fids)
        tr_fish = set(perm[: int(0.6 * len(perm))].tolist())
        tr = np.array([f in tr_fish for f in fk])
        if tr.sum() < 20 or (~tr).sum() < 20:
            continue
        med, mad = robust_scale(Xk[tr])
        s_tr = stat_single(Xk[tr], med, mad, jp)
        s_te = stat_single(Xk[~tr], med, mad, jp)
        t_all = float(np.quantile(s_tr, 1 - ALPHA))
        gap["all_train_to_test"].append(float(np.mean(s_te > t_all)))
        hrng = np.random.default_rng(1000 + split)
        idx = hrng.permutation(len(s_tr))
        a, b = idx[: len(idx) // 2], idx[len(idx) // 2:]
        t_half = float(np.quantile(s_tr[a], 1 - ALPHA))
        gap["half_train_to_other_half"].append(float(np.mean(s_tr[b] > t_half)))
        gap["half_train_to_test"].append(float(np.mean(s_te > t_half)))
        gap["n_cal_half"].append(int(len(a)))
        gap["n_cal_all"].append(int(tr.sum()))
    assert abs(np.mean(gap["all_train_to_test"])
               - exp2_fa_single()) < 1e-12
    # the estimator's own overshoot for iid records of any continuous
    # distribution: E[1 - q_hat] for the linear-interpolated sample quantile
    # of n uniforms (distribution-free)
    grng = np.random.default_rng(7)
    n_all = int(round(np.mean(gap["n_cal_all"])))
    n_half = int(round(np.mean(gap["n_cal_half"])))
    iid = {}
    for label, n in (("n_all", n_all), ("n_half", n_half)):
        u = grng.random((20000, n))
        iid[label] = {"n": n, "expected_exceedance":
                      float(np.mean(1 - np.quantile(u, 1 - ALPHA, axis=1)))}
    out["calibration_gap"] = {
        "all_train_to_test": float(np.mean(gap["all_train_to_test"])),
        "half_train_to_other_half": float(np.mean(gap["half_train_to_other_half"])),
        "half_train_to_test": float(np.mean(gap["half_train_to_test"])),
        "iid": iid}
    cg = out["calibration_gap"]
    print("\nsingle-metric 99th-percentile rule, delivered false alarms:")
    print(f"  calibrated on all ~{n_all} training records, test fish:   "
          f"{100*cg['all_train_to_test']:.2f}%   (iid expectation at n={n_all}: "
          f"{100*iid['n_all']['expected_exceedance']:.2f}%)")
    print(f"  calibrated on ~{n_half} training records, other half, same fish: "
          f"{100*cg['half_train_to_other_half']:.2f}%   (iid at n={n_half}: "
          f"{100*iid['n_half']['expected_exceedance']:.2f}%)")
    print(f"  calibrated on ~{n_half} training records, test fish:      "
          f"{100*cg['half_train_to_test']:.2f}%")

    with open("results/icc_intervals_check.json", "w") as fh:
        json.dump(out, fh, indent=1)


def exp2_fa_single():
    with open("results/exp2_detector.json") as fh:
        return json.load(fh)["false_alarms"]["single"]["realised_empirical"]


if __name__ == "__main__":
    main()
