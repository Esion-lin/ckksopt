#!/usr/bin/env python3
"""
Run each configuration in a fresh process and record its peak resident set size.

Runs:
  1. N=32768 (4x1024) at GOMAXPROCS=4: 5 arms x 2 keys x 8 trials (80 runs, balanced process order)
  2. N=32768 (4x1024) at GOMAXPROCS=1: 5 arms x 1 key x 5 trials (single-threaded control)
  3. N=65536 (H=192, about 23-bit precision, 4x1024) at GOMAXPROCS=4:
     4 arms x 1 key x 4 trials (isolated process per arm)
"""

import os
import subprocess
from pathlib import Path
from paths import ROOT, OUTPUT

BIN = str(ROOT / "build" / "bootexp")
RES = OUTPUT


def run_worker(mode, arm, seed, trials, warmup, procs, out_csv, meta_json):
    env = os.environ.copy()
    env["GOMAXPROCS"] = str(procs)
    cmd = [
        BIN,
        f"-mode={mode}",
        f"-arm={arm}",
        f"-seed={seed}",
        f"-trials={trials}",
        f"-warmup={warmup}",
        f"-out={out_csv}",
        f"-meta={meta_json}",
    ]
    print(f"--> Running: GOMAXPROCS={procs} {mode} arm={arm} key={seed} trials={trials}", flush=True)
    subprocess.run(cmd, env=env, check=True)


def main():
    if not Path(BIN).is_file():
        raise FileNotFoundError("Run make build before launching the isolated suite")
    meta_dir = RES / "isolated_meta"
    meta_dir.mkdir(parents=True, exist_ok=True)

    # 1. N=32768, GOMAXPROCS=4 (5 arms x 2 keys x 8 trials, reversed order on key 2!)
    csv_p4 = RES / "isolated_n32768_p4.csv"
    if csv_p4.exists():
        csv_p4.unlink()
    arms_p4 = ["R1_stock", "R1_inplace", "R1_lateT", "W_opt29", "W_keyopt"]
    orders_p4 = [
        arms_p4,
        list(reversed(arms_p4)),
    ]
    for key_idx, order in enumerate(orders_p4, start=1):
        for arm in order:
            run_worker("isolated", arm, key_idx, 8, 2, 4, str(csv_p4),
                       str(meta_dir / f"n32768_p4_k{key_idx}_{arm}.json"))

    # 2. N=32768, GOMAXPROCS=1 (single-threaded control: 5 arms x 1 key x 5 trials)
    csv_p1 = RES / "isolated_n32768_p1.csv"
    if csv_p1.exists():
        csv_p1.unlink()
    for arm in ["R1_stock", "R1_inplace", "R1_lateT", "W_opt29", "W_keyopt"]:
        run_worker("isolated", arm, 1, 5, 1, 1, str(csv_p1),
                   str(meta_dir / f"n32768_p1_k1_{arm}.json"))

    # 3. N=65536, H=192 (about 23-bit precision), GOMAXPROCS=4
    csv_65k = RES / "isolated_n65536_p4.csv"
    if csv_65k.exists():
        csv_65k.unlink()
    for arm in ["R1_stock", "R1_lateT", "W_opt29", "W_keyopt"]:
        run_worker("n65536", arm, 1, 4, 1, 4, str(csv_65k),
                   str(meta_dir / f"n65536_p4_k1_{arm}.json"))

    print("\nALL ISOLATED BENCHMARKS COMPLETE!", flush=True)


if __name__ == "__main__":
    main()
