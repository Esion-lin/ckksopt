#!/usr/bin/env python3
"""
Analyze the 6-arm factorial CtS ablation (ablation_6arm.csv) and consumed-level
diagnosis (consumed_diagnosis.csv) to quantitatively disentangle:
  1. Layout effect (R1 64+127 vs W 64+64)
  2. Rounding effect (Naive vs Toeplitz weighted feedback)
  3. Rescale-order effect (Rescale before T vs T before Rescale)
  4. Downstream noise-floor masking & extreme-value amplification mechanism
  5. Consumed-level input root-cause diagnosis & fix
"""

import csv
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path
from paths import OUTPUT


def load_ablation(path: Path):
    rows = []
    with path.open() as f:
        for r in csv.DictReader(f):
            r["key"] = int(r["key"])
            r["trial"] = int(r["trial"])
            r["rmse"] = float(r["rmse"])
            r["max_err"] = float(r["max_err"])
            r["ratio_rmse"] = float(r["ratio_rmse_vs_R1stock"])
            r["ratio_max"] = float(r["ratio_max_vs_R1stock"])
            rows.append(r)
    return rows


def main():
    res_dir = OUTPUT
    rows = load_ablation(res_dir / "ablation_6arm.csv")

    # Separate original 8 scenarios (trials 0..7) vs trial 8 (consumed_rescaled_matched)
    # and passing subset (trials 0,1,2,4,6 + trial 8)
    arms = ["R1_stock", "R1_lateT", "W_naive_earlyT", "W_naive_lateT", "W_toep_earlyT", "W_toep_lateT"]
    stages = ["table", "execution", "cts", "evalmod_diff_vs_R1", "refresh", "square", "cross", "mixed", "chain"]

    summary = {"orig_16pairs": {}, "passing_10pairs": {}, "consumed_comparison": {}}

    print("=== 6-Arm Factorial Ablation: Median Ratios vs R1_stock (Original 16 Pairs: 2 keys x 8 scenarios) ===")
    header = f"{'Arm':16s} | {'Table':>8s} | {'Exec':>8s} | {'CtS':>8s} | {'Refresh':>8s} | {'Sq_Max':>8s} | {'ChainMax':>8s} | {'WorstChM':>8s}"
    print(header)
    print("-" * len(header))

    for arm in arms:
        sub = [r for r in rows if r["arm"] == arm and r["trial"] <= 7]
        by_st = defaultdict(list)
        for r in sub:
            by_st[r["stage"]].append(r)

        arm_stats = {}
        for st in stages:
            rs = [x["ratio_rmse"] for x in by_st[st]]
            ms = [x["ratio_max"] for x in by_st[st]]
            abs_r = [x["rmse"] for x in by_st[st]]
            abs_m = [x["max_err"] for x in by_st[st]]
            arm_stats[st] = {
                "med_rmse_ratio": statistics.median(rs) if rs else 0.0,
                "med_max_ratio": statistics.median(ms) if ms else 0.0,
                "worst_max_ratio": max(ms) if ms else 0.0,
                "med_abs_rmse": statistics.median(abs_r) if abs_r else 0.0,
                "med_abs_max": statistics.median(abs_m) if abs_m else 0.0,
                "improved_rmse_cnt": sum(1 for x in rs if x < 1.0),
                "improved_max_cnt": sum(1 for x in ms if x < 1.0),
                "n": len(rs),
            }
        summary["orig_16pairs"][arm] = arm_stats
        print(
            f"{arm:16s} | "
            f"{arm_stats['table']['med_rmse_ratio']:8.5f} | "
            f"{arm_stats['execution']['med_rmse_ratio']:8.5f} | "
            f"{arm_stats['cts']['med_rmse_ratio']:8.5f} | "
            f"{arm_stats['refresh']['med_rmse_ratio']:8.5f} | "
            f"{arm_stats['square']['med_max_ratio']:8.5f} | "
            f"{arm_stats['chain']['med_max_ratio']:8.5f} | "
            f"{arm_stats['chain']['worst_max_ratio']:8.5f}"
        )

    print("\n=== Passing 10 Pairs Only (trials 0,1,2,4,6 — standard/half/mixed amplitudes) ===")
    print(header)
    print("-" * len(header))
    pass_trials = {0, 1, 2, 4, 6}
    for arm in arms:
        sub = [r for r in rows if r["arm"] == arm and r["trial"] in pass_trials]
        by_st = defaultdict(list)
        for r in sub:
            by_st[r["stage"]].append(r)
        arm_stats = {}
        for st in stages:
            rs = [x["ratio_rmse"] for x in by_st[st]]
            ms = [x["ratio_max"] for x in by_st[st]]
            abs_r = [x["rmse"] for x in by_st[st]]
            arm_stats[st] = {
                "med_rmse_ratio": statistics.median(rs) if rs else 0.0,
                "med_max_ratio": statistics.median(ms) if ms else 0.0,
                "worst_max_ratio": max(ms) if ms else 0.0,
                "med_abs_rmse": statistics.median(abs_r) if abs_r else 0.0,
                "n": len(rs),
            }
        summary["passing_10pairs"][arm] = arm_stats
        print(
            f"{arm:16s} | "
            f"{arm_stats['table']['med_rmse_ratio']:8.5f} | "
            f"{arm_stats['execution']['med_rmse_ratio']:8.5f} | "
            f"{arm_stats['cts']['med_rmse_ratio']:8.5f} | "
            f"{arm_stats['refresh']['med_rmse_ratio']:8.5f} | "
            f"{arm_stats['square']['med_max_ratio']:8.5f} | "
            f"{arm_stats['chain']['med_max_ratio']:8.5f} | "
            f"{arm_stats['chain']['worst_max_ratio']:8.5f}"
        )

    print("\n=== Consumed-Level Comparison: trial 7 (level=0, scale=2^62/Q1) vs trial 8 (level=1, scale-matched) ===")
    for tr, label in [(7, "consumed_level0"), (8, "consumed_level1_matched")]:
        sub = [r for r in rows if r["trial"] == tr and r["arm"] in ("R1_stock", "W_toep_lateT")]
        summary["consumed_comparison"][label] = {}
        for arm in ("R1_stock", "W_toep_lateT"):
            a_rows = {r["stage"]: r for r in sub if r["arm"] == arm and r["key"] == 1}
            if a_rows:
                summary["consumed_comparison"][label][arm] = {
                    st: {"rmse": a_rows[st]["rmse"], "max": a_rows[st]["max_err"]}
                    for st in ("cts", "refresh", "square", "chain") if st in a_rows
                }
                print(
                    f"  {label:24s} {arm:14s}: "
                    f"cts_rmse={a_rows['cts']['rmse']:.3e}, "
                    f"refresh_rmse={a_rows['refresh']['rmse']:.3e}, "
                    f"refresh_max={a_rows['refresh']['max_err']:.3e}, "
                    f"chain_max={a_rows['chain']['max_err']:.3e}"
                )

    out_path = res_dir / "ablation_summary.json"
    out_path.write_text(json.dumps(summary, indent=2))
    print(f"\nSaved ablation summary -> {out_path}")


if __name__ == "__main__":
    main()
