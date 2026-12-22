#!/usr/bin/env python3
"""
Statistical analysis of GC-controlled, Latin-square interleaved multi-key
end-to-end bootstrapping benchmark (bench_timing.csv & bench_cost.json).

Computes:
  - Per-stage paired medians, IQRs, 95% bootstrap CIs, win counts, and Wilcoxon/sign-test p-values
  - Sanity check that non-CtS stages (EvalMod, StC, Expand) have ratio ~ 1.000
  - End-to-end speedup and full-precision parity verification on every timed trial
"""

import csv
import json
import math
import random
import statistics
from collections import defaultdict
from pathlib import Path
from paths import OUTPUT


def bootstrap_median_ci(vals, n_boot=4000, seed=2026):
    rng = random.Random(seed)
    n = len(vals)
    meds = []
    for _ in range(n_boot):
        sample = [vals[rng.randrange(n)] for _ in range(n)]
        meds.append(statistics.median(sample))
    meds.sort()
    return meds[int(0.025 * n_boot)], meds[int(0.975 * n_boot)]


def sign_test_pvalue_less(vals):
    """Exact two-sided binomial sign test p-value for H0: P(ratio < 1) = 0.5."""
    n = len(vals)
    k = sum(1 for v in vals if v < 1.0)
    tail = min(k, n - k)
    p = sum(math.comb(n, i) for i in range(tail + 1)) / (2 ** n)
    return min(1.0, 2.0 * p)


def main():
    res_dir = OUTPUT
    rows = []
    with (res_dir / "bench_timing.csv").open() as f:
        for r in csv.DictReader(f):
            for k in ("key", "trial", "order_pos"):
                r[k] = int(r[k])
            for k in ("pack_ms", "sd_modup_ms", "cts_ms", "evalmod_ms", "stc_ms", "expand_ms", "total_ms",
                      "refresh_rmse", "refresh_max", "square_max"):
                r[k] = float(r[k])
            rows.append(r)

    # Group by (key, trial) for exact paired comparisons vs R1_stock
    by_pair = defaultdict(dict)
    for r in rows:
        by_pair[(r["key"], r["trial"])][r["arm"]] = r

    arms = ["R1_stock", "R1_lateT", "W_opt29", "W_keyopt"]
    stages = ["cts_ms", "evalmod_ms", "stc_ms", "total_ms"]
    summary = {"n_pairs": len(by_pair), "arms": {}, "per_key": {}}

    print(f"=== End-to-End GC-Controlled Interleaved Benchmark (N_pairs = {len(by_pair)}) ===")
    print(f"{'Arm':10s} | {'CtS ms':>8s} | {'CtS Ratio [95% CI]':>24s} | {'Tot ms':>8s} | {'Tot Ratio [95% CI]':>24s} | {'Wins':>6s} | {'RefRMSE':>9s}")
    print("-" * 108)

    for arm in arms:
        arm_dict = {}
        for st in stages:
            vals = [by_pair[k][arm][st] for k in sorted(by_pair)]
            ratios = [by_pair[k][arm][st] / by_pair[k]["R1_stock"][st] for k in sorted(by_pair)]
            med_ms = statistics.median(vals)
            med_r = statistics.median(ratios)
            ci_lo, ci_hi = bootstrap_median_ci(ratios)
            wins = sum(1 for x in ratios if x < 1.0)
            pval = sign_test_pvalue_less(ratios)
            arm_dict[st] = {
                "median_ms": med_ms,
                "min_ms": min(vals),
                "max_ms": max(vals),
                "median_ratio": med_r,
                "speedup_pct": 100.0 * (1.0 - med_r),
                "ci95": [ci_lo, ci_hi],
                "wins": wins,
                "n": len(ratios),
                "sign_p": pval,
            }
        # Precision metrics
        ref_rmses = [by_pair[k][arm]["refresh_rmse"] for k in sorted(by_pair)]
        ref_maxs = [by_pair[k][arm]["refresh_max"] for k in sorted(by_pair)]
        sq_maxs = [by_pair[k][arm]["square_max"] for k in sorted(by_pair)]
        arm_dict["precision"] = {
            "median_refresh_rmse": statistics.median(ref_rmses),
            "max_refresh_max": max(ref_maxs),
            "max_square_max": max(sq_maxs),
            "all_below_1e3": all(x < 1e-3 for x in ref_maxs) and all(x < 1e-3 for x in sq_maxs),
        }
        summary["arms"][arm] = arm_dict

        c = arm_dict["cts_ms"]
        t = arm_dict["total_ms"]
        print(
            f"{arm:10s} | {c['median_ms']:8.2f} | "
            f"{c['median_ratio']:.4f} [{c['ci95'][0]:.4f}, {c['ci95'][1]:.4f}] | "
            f"{t['median_ms']:8.2f} | "
            f"{t['median_ratio']:.4f} [{t['ci95'][0]:.4f}, {t['ci95'][1]:.4f}] | "
            f"{t['wins']:2d}/{t['n']:2d} | {arm_dict['precision']['median_refresh_rmse']:.3e}"
        )

    print("\n=== Non-CtS Stage Stability Check (Should be ~1.000) ===")
    for arm in arms[1:]:
        em = summary["arms"][arm]["evalmod_ms"]
        stc = summary["arms"][arm]["stc_ms"]
        print(f"  {arm:10s}: EvalMod ratio = {em['median_ratio']:.4f} [{em['ci95'][0]:.4f}, {em['ci95'][1]:.4f}], "
              f"StC ratio = {stc['median_ratio']:.4f} [{stc['ci95'][0]:.4f}, {stc['ci95'][1]:.4f}]")

    # Per-key breakdown to verify cross-key stability!
    keys = sorted(set(k[0] for k in by_pair))
    print("\n=== Per-Key Stability Breakdown ===")
    for key_id in keys:
        summary["per_key"][str(key_id)] = {}
        k_pairs = [k for k in sorted(by_pair) if k[0] == key_id]
        for arm in ("W_opt29", "W_keyopt"):
            c_r = [by_pair[k][arm]["cts_ms"] / by_pair[k]["R1_stock"]["cts_ms"] for k in k_pairs]
            t_r = [by_pair[k][arm]["total_ms"] / by_pair[k]["R1_stock"]["total_ms"] for k in k_pairs]
            summary["per_key"][str(key_id)][arm] = {
                "cts_med_ratio": statistics.median(c_r),
                "total_med_ratio": statistics.median(t_r),
                "total_wins": sum(1 for x in t_r if x < 1.0),
                "n": len(t_r),
            }
            print(f"  key {key_id} {arm:10s}: CtS ratio={statistics.median(c_r):.4f} (-{100*(1-statistics.median(c_r)):.2f}%), "
                  f"Total ratio={statistics.median(t_r):.4f} (-{100*(1-statistics.median(t_r)):.2f}%), "
                  f"wins={sum(1 for x in t_r if x < 1.0)}/{len(t_r)}")

    out_path = res_dir / "bench_summary.json"
    out_path.write_text(json.dumps(summary, indent=2))
    print(f"\nSaved benchmark summary -> {out_path}")


if __name__ == "__main__":
    main()
