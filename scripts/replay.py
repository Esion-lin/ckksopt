"""Recompute statistics in scratch space without writing to the published dataset."""
import csv
import json
import math
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import sys
from tempfile import TemporaryDirectory

from paths import ROOT, EVIDENCE

ARCHIVE = EVIDENCE / "measurements"


def compare(a, b, key):
    # Python versions differ slightly in the last digits of some statistics.
    if isinstance(a, dict) and isinstance(b, dict):
        assert a.keys() == b.keys(), key
        for k in a:
            compare(a[k], b[k], key + "/" + k)
    elif isinstance(a, list) and isinstance(b, list):
        assert len(a) == len(b), key
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, key + "/" + str(i))
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        assert math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-18), (key, a, b)
    else:
        assert a == b, (key, a, b)


def check_trials():
    with (ARCHIVE / "ablation_6arm.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 2 * 9 * 6 * 9
    ref = {(r["key"], r["trial"], r["stage"]): r for r in rows if r["arm"] == "R1_stock"}
    assert len(ref) == 2 * 9 * 9
    for row in rows:
        base = ref[row["key"], row["trial"], row["stage"]]
        for metric, ratio in [("rmse", "ratio_rmse_vs_R1stock"), ("max_err", "ratio_max_vs_R1stock")]:
            if float(base[metric]):
                value = float(row[metric]) / float(base[metric])
                assert math.isclose(value, float(row[ratio]), abs_tol=5.1e-9, rel_tol=1e-12)
    with (ARCHIVE / "crossparam_n1024.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    for stage, target in [("cts", 0.2325), ("refresh", 1.0054)]:
        vals = {(int(r["trial"]), r["arm"]):float(r["rmse"]) for r in rows if r["stage"] == stage}
        ratio = statistics.mean(vals[k,"W_toep_lateT"]/vals[k,"R1_stock"] for k in range(4))
        assert round(ratio, 4) == target, (stage, ratio)
    print("OK paired ablation rows and n=1024 means")


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    check_trials()
    with TemporaryDirectory(prefix="ckksopt-") as tmp:
        dest = Path(tmp)
        for file in ARCHIVE.glob("*.csv"):
            shutil.copyfile(file, dest / file.name)
        shutil.copytree(ARCHIVE / "isolated_meta", dest / "isolated_meta")
        for name in ("ablation", "bench", "isolated"):
            script = ROOT / "scripts" / ("analyze_" + name + ".py")
            process = subprocess.run([sys.executable, "-B", str(script)],
                                     env=dict(os.environ, CKKSOPT_RESULTS=str(dest)),
                                     stdout=subprocess.PIPE, text=True)
            if process.returncode:
                print(process.stdout)
                process.check_returncode()
            filename = name + "_summary.json"
            compare(json.loads((dest / filename).read_text()),
                    json.loads((ARCHIVE / filename).read_text()), name)
            print("OK CSV replay for", name)


if __name__ == "__main__":
    main()
