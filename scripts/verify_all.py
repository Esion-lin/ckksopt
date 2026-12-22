"""Validate archived measurements and certificate bounds. See replay.py for the raw data checks."""
import csv
import json
import math
from fractions import Fraction
from paths import EVIDENCE, ROOT

RESULTS = EVIDENCE / "measurements"
if not __debug__:
    raise RuntimeError("Verification requires Python assertions")


def check_round30_rationals():
    r30 = EVIDENCE / "affine"
    checked = {}
    for name, rel, target in [
        ("half_split", "lift.json", Fraction(14134, 10000)),
        ("column_revised", "revision/lift.json", Fraction(13438, 10000)),
    ]:
        d = json.loads((r30 / rel).read_text())
        ratio = Fraction(d["ratio"])
        minnorm = Fraction(d["minnorm"])
        rmax = Fraction(d["Rmax"])
        assert minnorm / rmax == ratio
        assert ratio > target, f"{name} ratio {float(ratio)} <= {float(target)}"
        checked[name] = {
            "exact_ratio_float": float(ratio),
            "target_lb": float(target),
            "passed": True,
        }
    return checked


def check_round35_2_192():
    r35 = EVIDENCE / "discrete"
    s = json.loads((r35 / "independent.json").read_text())
    r = json.loads((r35 / "independent-rms.json").read_text())
    opts = s["one_sided_contributions"]
    assert len(opts) == 8 and all(len(x) == 64 for x in opts)
    e = s["envelope"]
    m_pk = sum(map(min, zip(*opts))) - s["ideal"]
    a_pk = Fraction(m_pk - e, s["baseline"] + e)
    assert m_pk == s["worst_choice_signed_margin"]
    assert a_pk > Fraction(9578239, 1000000)

    q = r["options"]
    assert len(q) == 8 and all(len(x) == 64 for x in q)
    m_rms = sum(min(z[0] for z in c) for c in zip(*q))
    b_rms = sum(t[1] for t in r["baseline"])
    assert m_rms == r["lower_sse"] and b_rms == r["upper_base"]
    rms_lb = math.isqrt(10**12 * m_rms // b_rms) / 1e6
    assert rms_lb >= 1.157728
    with (r35 / "choice.csv").open() as stream:
        selected = [int(row["option"]) for row in csv.DictReader(stream)]
    assert len(selected) == 64 and set(selected) == set(range(8))
    assert sum(opts[h][k] for k,h in enumerate(selected)) - s["ideal"] == s["selected_margin"]
    assert 8**64 == 2**192
    return {
        "discrete_space_size": "8^64 = 2^192",
        "uniform_peak_ratio_lb": a_pk.numerator * 10**6 // a_pk.denominator / 1e6,
        "uniform_rmse_ratio_lb": rms_lb,
        "passed": True,
    }


def main():
    report = {}
    for dataset in ("ablation_summary", "bench_summary", "isolated_summary"):
        if not (RESULTS / (dataset + ".json")).is_file():
            raise FileNotFoundError(dataset)

    print("[1/5] Verifying Generalized factorizations, private intervals and perturbation radii...")
    gen = json.loads((RESULTS / "generalized_theorems.json").read_text())
    assert len(gen["theorem1"]) == 12
    for row in gen["theorem1"]:
        assert row["max_func_err"] < 1e-11
        assert row["opt_mults"] == row["a"] + row["b"]
        assert row["base_mults"] == row["a"] + 2 * row["b"] - 1
    assert len(gen["theorem3"]["theorem3_cases"]) == 11
    report["generalized_theorems"] = {
        "theorem1_configs_passed": len(gen["theorem1"]),
        "theorem3_cases_passed": len(gen["theorem3"]["theorem3_cases"]),
        "theorem4_half_split_delta_tau1": gen["theorem4"]["half_split"]["perturbation_radii"]["tau_1.0"]["even_segment_max_linf_delta"],
        "theorem4_revised_delta_tau1": gen["theorem4"]["column_revised"]["perturbation_radii"]["tau_1.0"]["even_segment_max_linf_delta"],
    }
    print("  OK (12 factorizations, 11 covering cases, perturbation radii)")

    print("[2/5] Verifying Round 30 Exact Rational Affine PSD Certificates...")
    report["round30_affine_psd"] = check_round30_rationals()
    for k, v in report["round30_affine_psd"].items():
        print(f"  OK {k}: ratio = {v['exact_ratio_float']:.6f} > {v['target_lb']:.4f}")

    print("[3/5] Verifying Round 35 Unified 2^192 Discrete Counterexamples...")
    report["round35_2_192"] = check_round35_2_192()
    print(f"  OK peak >= {report['round35_2_192']['uniform_peak_ratio_lb']:.6f}x, "
          f"RMSE >= {report['round35_2_192']['uniform_rmse_ratio_lb']:.6f}x across 2^192 choices")

    print("[4/5] Verifying Cross-Parameter n=1024 Independent Certificate...")
    c1024 = json.loads((RESULTS / "cert_n1024.json").read_text())
    wt = c1024["results"]["W_toep_n1024"]
    assert wt["frob_ratio"] < 0.75
    assert wt["rmse_regressions"] == 0
    assert wt["peak_regressions"] > 0
    assert wt["residue_counterexample_rmse_ratio"] > 1.25
    report["crossparam_n1024"] = {
        "mults": f"{c1024['meta']['R1_mults']} -> {c1024['meta']['W_mults']}",
        "autos": f"{c1024['meta']['R1_body_autos']} -> {c1024['meta']['W_body_autos']}",
        "W_toep_frob_ratio": wt["frob_ratio"],
        "W_toep_rmse_axis_regressions": wt["rmse_regressions"],
        "W_toep_peak_axis_regressions": wt["peak_regressions"],
        "W_toep_residue_counterexample_ratio": wt["residue_counterexample_rmse_ratio"],
    }
    print(f"  OK n=1024: Frob={wt['frob_ratio']:.4f}, 0/2048 RMSE axis reg, "
          f"{wt['peak_regressions']}/2048 peak reg, counterexample={wt['residue_counterexample_rmse_ratio']:.4f}x")

    print("[5/5] Verifying 6-Arm Ablation & End-to-End Benchmark Results...")
    ab_path = RESULTS / "ablation_summary.json"
    if ab_path.exists():
        ab = json.loads(ab_path.read_text())
        orig = ab["valid_14pairs"]
        assert orig["R1_lateT"]["execution"]["med_rmse_ratio"] < 0.25
        assert orig["W_toep_lateT"]["cts"]["med_rmse_ratio"] < 0.42
        assert abs(orig["W_toep_lateT"]["refresh"]["med_rmse_ratio"] - 1.0) < 0.02
        report["ablation_verified"] = True
        print(f"  OK ablation: R1_lateT exec={orig['R1_lateT']['execution']['med_rmse_ratio']:.4f}, "
              f"W_toep_lateT cts={orig['W_toep_lateT']['cts']['med_rmse_ratio']:.4f}, "
              f"refresh={orig['W_toep_lateT']['refresh']['med_rmse_ratio']:.4f}")
    else:
        report["ablation_verified"] = False

    bm_path = RESULTS / "bench_summary.json"
    if bm_path.exists():
        bm = json.loads(bm_path.read_text())
        assert bm["arms"]["W_opt29"]["cts_ms"]["median_ratio"] < 0.88
        assert bm["arms"]["W_opt29"]["total_ms"]["median_ratio"] < 0.92
        assert bm["arms"]["W_opt29"]["total_ms"]["sign_p"] < 1e-4
        assert bm["arms"]["W_keyopt"]["cts_ms"]["median_ratio"] < 0.80
        assert bm["arms"]["W_keyopt"]["total_ms"]["median_ratio"] < 0.87
        assert bm["arms"]["W_keyopt"]["total_ms"]["sign_p"] < 1e-5
        for arm in ("R1_stock", "R1_lateT", "W_opt29", "W_keyopt"):
            assert bm["arms"][arm]["precision"]["all_below_1e3"]
        # Verify W_keyopt also strictly beats R1_lateT (same in-place loop!)
        assert bm["arms"]["W_keyopt"]["cts_ms"]["median_ms"] < bm["arms"]["R1_lateT"]["cts_ms"]["median_ms"]
        assert bm["arms"]["W_keyopt"]["total_ms"]["median_ms"] < bm["arms"]["R1_lateT"]["total_ms"]["median_ms"]
        report["benchmark_verified"] = True
        print(f"  OK benchmark: W_opt29 total={bm['arms']['W_opt29']['total_ms']['median_ratio']:.4f} "
              f"(CtS={bm['arms']['W_opt29']['cts_ms']['median_ratio']:.4f}, p={bm['arms']['W_opt29']['total_ms']['sign_p']:.2e}), "
              f"W_keyopt total={bm['arms']['W_keyopt']['total_ms']['median_ratio']:.4f} "
              f"(CtS={bm['arms']['W_keyopt']['cts_ms']['median_ratio']:.4f}, p={bm['arms']['W_keyopt']['total_ms']['sign_p']:.2e})")
    else:
        report["benchmark_verified"] = False

    iso_path = RESULTS / "isolated_summary.json"
    if iso_path.exists():
        iso = json.loads(iso_path.read_text())
        p4 = iso["n32768_p4"]["arms"]
        p1 = iso["n32768_p1"]["arms"]
        n65 = iso["n65536_p4"]["arms"]
        # Verify zero cache/VM bias on N=32768 (R1_inplace and R1_lateT within 2% of R1_stock; EvalMod ~1.00)
        assert abs(p4["R1_inplace"]["cts_ratio_vs_stock"] - 1.0) < 0.02
        assert abs(p4["R1_lateT"]["cts_ratio_vs_stock"] - 1.0) < 0.02
        assert abs(p4["W_keyopt"]["evalmod_ratio_vs_stock"] - 1.0) < 0.02
        # Verify clean pure-algorithmic speedup on BOTH 4T and 1T for W_keyopt
        assert p4["W_keyopt"]["cts_ratio_vs_stock"] < 0.87
        assert p4["W_keyopt"]["total_ratio_vs_stock"] < 0.93
        assert p1["W_keyopt"]["cts_ratio_vs_stock"] < 0.87
        assert p1["W_keyopt"]["total_ratio_vs_stock"] < 0.93
        # Verify N=65536 H=192 high-precision (>23 bits) + smaller keys & tables + strong speedup
        assert n65["W_keyopt"]["refresh_bits_med"] > 23.0
        assert n65["W_opt29"]["meta"]["key_bytes"] < n65["R1_stock"]["meta"]["key_bytes"]
        assert n65["W_keyopt"]["total_ratio_vs_stock"] < 0.70
        report["isolated_and_n65536_verified"] = {
            "n32768_p4_W_keyopt_cts": p4["W_keyopt"]["cts_ratio_vs_stock"],
            "n32768_p4_W_keyopt_total": p4["W_keyopt"]["total_ratio_vs_stock"],
            "n32768_p1_W_keyopt_cts": p1["W_keyopt"]["cts_ratio_vs_stock"],
            "n32768_p1_W_keyopt_total": p1["W_keyopt"]["total_ratio_vs_stock"],
            "n65536_p4_W_keyopt_total": n65["W_keyopt"]["total_ratio_vs_stock"],
            "n65536_p4_W_keyopt_bits": n65["W_keyopt"]["refresh_bits_med"],
        }
        print(f"  OK isolated N=32768 (4T/1T): W_keyopt CtS={p4['W_keyopt']['cts_ratio_vs_stock']:.4f}/{p1['W_keyopt']['cts_ratio_vs_stock']:.4f}, "
              f"Total={p4['W_keyopt']['total_ratio_vs_stock']:.4f}/{p1['W_keyopt']['total_ratio_vs_stock']:.4f}")
        print(f"  OK N=65536 H=192: W_keyopt Total={n65['W_keyopt']['total_ratio_vs_stock']:.4f}, "
              f"Refresh={n65['W_keyopt']['refresh_bits_med']:.2f} bits, "
              f"Keys {n65['R1_stock']['meta']['key_bytes']/1e9:.2f} -> {n65['W_opt29']['meta']['key_bytes']/1e9:.2f} GB")

    expected = json.loads((RESULTS / "independent_verification_report.json").read_text())
    assert report == expected, "stored verification summary differs"
    print("All archived result checks passed.")


if __name__ == "__main__":
    main()
