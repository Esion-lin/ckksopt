"""Validate the raw panels and print fresh paired summaries, without pooling hosts."""
import csv
import json
import math
import sys
from fractions import Fraction
from pathlib import Path
from statistics import median

from controls import ARMS, MATCHED, summarize
from new_results import ablation
from paths import EVIDENCE


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def paired(x, y):
    ratios = [a/b for a, b in zip(x, y)]
    half = len(ratios)//2
    return dict(ratios=ratios, median=median(ratios), wins=sum(r < 1 for r in ratios),
                reduction_pct=100*(1-median(ratios)),
                by_key=[median(ratios[:half]), median(ratios[half:])])


def timing(folder, arms):
    summarize(folder, arms)
    raw = read(folder/"controls.csv")
    order = [(a, k, t) for k, seq in enumerate((arms, arms[::-1]), 1)
             for a in seq for t in range(4)]
    assert [(v["arm"], int(v["key"]), int(v["trial"])) for v in raw] == order
    data = dict(zip(order, raw))
    stages = "pack_ms sd_modup_ms cts_ms evalmod_ms stc_ms expand_ms".split()
    for v in raw:
        assert int(v["procs"]) == 4
        # Packing alone can finish in the same Windows timer tick.
        assert 0 <= float(v["pack_ms"]) < math.inf
        assert all(0 < float(v[f]) < math.inf for f in stages[1:]+["refresh_max", "square_max"])
        assert abs(sum(float(v[f]) for f in stages)-float(v["total_ms"])) < 0.0004
    for arm in arms:
        for k in (1, 2):
            name = f"{arm}-{k}.json"
            m = json.loads((folder/name).read_text())
            base = json.loads((EVIDENCE/"measurements"/folder.name/name).read_text())
            for f in ("arm","key","procs","mults","body_autos","decomps_with_T",
                      "total_keys","high_keys","key_bytes","table_bytes"):
                assert m[f] == base[f], (name, f, m[f], base[f])
    result = {}
    for metric in ["cts_ms", "total_ms", "refresh_rmse", "stc_ms", "outside_cts_ms"]:
        def measure(row):
            if metric == "outside_cts_ms":
                return float(row["total_ms"])-float(row["cts_ms"])
            return float(row[metric])
        values = {a:[measure(data[a,k,t]) for k in (1,2) for t in range(4)] for a in arms}
        result[metric] = dict(medians={a:median(x) for a,x in values.items()},
                              vs={a:paired(values[arms[-1]],values[a]) for a in arms[:-1]})
    return result


def precision(folder):
    ablation(folder, "(16,16)")
    rows = read(folder/"ablation_6arm.csv")
    key = lambda r:(r["key"],r["trial"],r["scenario"],r["arm"],r["stage"],r["count"])
    reference = read(EVIDENCE/"measurements"/"matched16"/"ablation_6arm.csv")
    assert set(map(key, rows)) == set(map(key, reference))
    assert all(math.isfinite(float(r[f])) for r in rows for f in ("rmse","max_err"))
    data = {(r["arm"],r["stage"],int(r["key"]),int(r["trial"])):float(r["rmse"]) for r in rows}
    result = {}
    for stage in ("cts","refresh"):
        def values(a):
            return [data[a,stage,k,t] for k in (1,2) for t in range(7)]
        result[stage] = paired(values("W_toep_lateT"),values("R1_lateT"))
    peak = {(r["arm"],int(r["key"]),int(r["trial"])):float(r["max_err"])
            for r in rows if r["stage"]=="chain"}
    pairs = [(k,t) for k in (1,2) for t in range(7)]
    result["table2"] = {}
    for arm in ("R1_stock","R1_lateT","W_naive_earlyT","W_naive_lateT",
                "W_toep_earlyT","W_toep_lateT"):
        stats = {s:median(data[arm,s,k,t]/data["R1_stock",s,k,t] for k,t in pairs)
                 for s in ("table","execution","cts","refresh")}
        ratios = [peak[arm,k,t]/peak["R1_stock",k,t] for k,t in pairs]
        result["table2"][arm] = dict(stats,peak_median=median(ratios),peak_max=max(ratios))
    return result


def check_bounds(path):
    """Recheck outward rounding from the archived rational centres."""
    b = json.loads(path.read_text())
    c = {k:Fraction(v) for k,v in b["centres"].items()}
    assert c["eps"] == Fraction(1,2**108)
    assert c["W_squared"] == c["wa"]+c["direct"]+c["anti"]+c["cross"]
    def upper(x):
        return 1+math.isqrt(x.numerator*10**36//x.denominator)
    r,w = b["R_1e18"],b["W_1e18"]
    for label,pair in (("R",r),("W",w)):
        x = c[label+"_squared"]
        assert pair == [upper(x-c["eps"])-2,upper(x+c["eps"])+1]
    assert 0 < w[0] <= w[1] < r[0] <= r[1]
    print("Frobenius ratio interval from the stored centres:", w[0]/r[1], w[1]/r[0])
    if path.resolve() == (EVIDENCE/"x86_64"/"matched16"/"bound.json").resolve():
        assert 75288*r[1] <= 100000*w[0] and 100000*w[1] <= 75292*r[0]


def report(root):
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    platform = json.loads((root/"matched"/"platform.json").read_text())
    result = {"platform":platform, "matched":timing(root/"matched",MATCHED)}
    if (root/"controls").is_dir():
        assert json.loads((root/"controls"/"platform.json").read_text()) == platform
        result["controls"] = timing(root/"controls",ARMS)
    if (root/"matched16").is_dir():
        result["matched16"] = precision(root/"matched16")
        fingerprints = root/"matched16"/"public.txt"
        if fingerprints.exists():
            current = fingerprints.read_text().splitlines()
            source = (EVIDENCE/"main"/"tuned"/"public.txt").read_text().splitlines()
            assert len(current) == len(source) == 4
            for line, ref in zip(current,source):
                prefix, digest = line.split("sha256=")
                assert prefix == ref.split("sha256=")[0] and len(digest)==64
                assert all(c in "0123456789abcdef" for c in digest)
            matches = [a == b for a,b in zip(current,source)]
            result["tables_matching_archive"] = matches
            print("Public table hashes matching the archived reference (R0,R1,W0,W1):", matches)
        bounds = root/"matched16"/"bound.json"
        if bounds.exists():
            check_bounds(bounds)
    return result


if __name__ == "__main__":
    if len(sys.argv) not in (2,3):
        raise SystemExit("Usage: summarize_x64.py DIRECTORY [OUTPUT.json]")
    summary = report(Path(sys.argv[1]))
    if len(sys.argv) == 3:
        Path(sys.argv[2]).write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
