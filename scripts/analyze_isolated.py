#!/usr/bin/env python3
"""
Analyze all isolated-process benchmarks:
  1. N=32768, GOMAXPROCS=4 (5 arms: R1_stock, R1_inplace, R1_lateT, W_opt29, W_keyopt) + OS Maxrss
  2. N=32768, GOMAXPROCS=1 (single-threaded control, 5 arms) + OS Maxrss
  3. N=65536, H=192 (about 23-bit precision), GOMAXPROCS=4 + OS Maxrss

Computes exact medians, 95% bootstrap CIs, win counts vs BOTH R1_stock and R1_inplace,
and real process RSS / key / table memory totals.
"""

import csv
import json
import math
import random
import statistics
from collections import defaultdict
from pathlib import Path
from paths import OUTPUT

RES = OUTPUT


def boot_ci(vals, n_boot=4000, seed=2026):
    rng = random.Random(seed)
    n = len(vals)
    meds = sorted(statistics.median(vals[rng.randrange(n)] for _ in range(n)) for _ in range(n_boot))
    return meds[int(0.025 * n_boot)], meds[int(0.975 * n_boot)]


def analyze_suite(csv_path: Path, meta_prefix: str, arms, is_65k=False):
    if not csv_path.exists():
        return None
    rows = list(csv.DictReader(csv_path.open()))
    by_arm = defaultdict(list)
    by_key_tr = defaultdict(dict)
    for r in rows:
        for k in ("cts_ms", "evalmod_ms", "stc_ms", "total_ms", "refresh_rmse", "refresh_max"):
            r[k] = float(r[k])
        if is_65k:
            r["refresh_bits"] = float(r["refresh_bits"])
        by_arm[r["arm"]].append(r)
        by_key_tr[(int(r["key"]), int(r["trial"]))][r["arm"]] = r

    # Load meta JSONs (key=1 or average across keys for RSS)
    meta_dir = RES / "isolated_meta"
    meta_by_arm = {}
    for arm in arms:
        files = sorted(meta_dir.glob(f"{meta_prefix}_k*_{arm}.json"))
        if files:
            ms = [json.loads(f.read_text()) for f in files]
            meta_by_arm[arm] = {
                "key_bytes": ms[0]["key_bytes"],
                "table_bytes": ms[0]["table_bytes"],
                "high_keys": ms[0]["high_keys"],
                "total_keys": ms[0]["total_keys"],
                "max_rss_MiB": statistics.median(m["max_rss_MiB"] for m in ms),
                "mults": ms[0]["mults"],
                "body_autos": ms[0]["body_autos"],
                "decomps_with_T": ms[0]["decomps_with_T"],
            }
            if is_65k and "cts_rmse_sample" in ms[0]:
                meta_by_arm[arm]["cts_rmse_sample"] = ms[0]["cts_rmse_sample"]
                meta_by_arm[arm]["logQP"] = ms[0]["logQP"]

    print(f"\n=== {csv_path.name} (N_pairs={len(by_key_tr)}) ===")
    hdr = f"{'Arm':11s} | {'CtS ms':>8s} | {'vs Stock':>8s} | {'vs Inpl':>8s} | {'Tot ms':>8s} | {'Tot/Stk':>8s} | {'Tot/Inp':>8s} | {'EvalMod':>7s} | {'MaxRSS':>8s} | {'RefRMSE':>9s}"
    print(hdr)
    print("-" * len(hdr))

    out = {"n_pairs": len(by_key_tr), "arms": {}}
    base_stk = "R1_stock"
    base_inp = "R1_inplace" if "R1_inplace" in by_arm else "R1_lateT"

    for arm in arms:
        if arm not in by_arm:
            continue
        rs = by_arm[arm]
        cts_med = statistics.median(x["cts_ms"] for x in rs)
        tot_med = statistics.median(x["total_ms"] for x in rs)
        em_med = statistics.median(x["evalmod_ms"] for x in rs)
        stc_med = statistics.median(x["stc_ms"] for x in rs)
        ref_med = statistics.median(x["refresh_rmse"] for x in rs)

        cts_vs_stk = [by_key_tr[k][arm]["cts_ms"] / by_key_tr[k][base_stk]["cts_ms"] for k in sorted(by_key_tr) if arm in by_key_tr[k] and base_stk in by_key_tr[k]]
        tot_vs_stk = [by_key_tr[k][arm]["total_ms"] / by_key_tr[k][base_stk]["total_ms"] for k in sorted(by_key_tr) if arm in by_key_tr[k] and base_stk in by_key_tr[k]]
        cts_vs_inp = [by_key_tr[k][arm]["cts_ms"] / by_key_tr[k][base_inp]["cts_ms"] for k in sorted(by_key_tr) if arm in by_key_tr[k] and base_inp in by_key_tr[k]]
        tot_vs_inp = [by_key_tr[k][arm]["total_ms"] / by_key_tr[k][base_inp]["total_ms"] for k in sorted(by_key_tr) if arm in by_key_tr[k] and base_inp in by_key_tr[k]]
        em_vs_stk = [by_key_tr[k][arm]["evalmod_ms"] / by_key_tr[k][base_stk]["evalmod_ms"] for k in sorted(by_key_tr) if arm in by_key_tr[k] and base_stk in by_key_tr[k]]

        m = meta_by_arm.get(arm, {})
        rss = m.get("max_rss_MiB", 0.0)
        print(
            f"{arm:11s} | {cts_med:8.2f} | {statistics.median(cts_vs_stk):8.4f} | {statistics.median(cts_vs_inp):8.4f} | "
            f"{tot_med:8.2f} | {statistics.median(tot_vs_stk):8.4f} | {statistics.median(tot_vs_inp):8.4f} | "
            f"{statistics.median(em_vs_stk):7.4f} | {rss:6.0f}MB | {ref_med:9.3e}"
        )

        out["arms"][arm] = {
            "cts_med_ms": cts_med,
            "total_med_ms": tot_med,
            "evalmod_med_ms": em_med,
            "stc_med_ms": stc_med,
            "refresh_rmse_med": ref_med,
            "refresh_bits_med": -math.log2(ref_med) if ref_med > 0 else 0.0,
            "cts_ratio_vs_stock": statistics.median(cts_vs_stk),
            "cts_ci95_vs_stock": list(boot_ci(cts_vs_stk)),
            "total_ratio_vs_stock": statistics.median(tot_vs_stk),
            "total_ci95_vs_stock": list(boot_ci(tot_vs_stk)),
            "total_wins_vs_stock": sum(1 for x in tot_vs_stk if x < 1.0),
            "cts_ratio_vs_inplace": statistics.median(cts_vs_inp),
            "total_ratio_vs_inplace": statistics.median(tot_vs_inp),
            "total_wins_vs_inplace": sum(1 for x in tot_vs_inp if x < 1.0),
            "evalmod_ratio_vs_stock": statistics.median(em_vs_stk),
            "meta": m,
        }
    return out


def main():
    summary = {}
    summary["n32768_p4"] = analyze_suite(
        RES / "isolated_n32768_p4.csv", "n32768_p4",
        ["R1_stock", "R1_inplace", "R1_lateT", "W_opt29", "W_keyopt"], False
    )
    summary["n32768_p1"] = analyze_suite(
        RES / "isolated_n32768_p1.csv", "n32768_p1",
        ["R1_stock", "R1_inplace", "R1_lateT", "W_opt29", "W_keyopt"], False
    )
    summary["n65536_p4"] = analyze_suite(
        RES / "isolated_n65536_p4.csv", "n65536_p4",
        ["R1_stock", "R1_lateT", "W_opt29", "W_keyopt"], True
    )
    out = RES / "isolated_summary.json"
    out.write_text(json.dumps(summary, indent=2))
    print(f"\nSaved isolated summary -> {out}")


if __name__ == "__main__":
    main()
