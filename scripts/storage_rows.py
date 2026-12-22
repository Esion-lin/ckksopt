"""Reconstruct Table 4 from measured schedules and the verified NTT block widths."""
import json
from paths import EVIDENCE

root = EVIDENCE / "measurements"
fields = ("mults", "body_autos", "decomps_with_T", "high_keys",
          "total_keys", "key_bytes", "table_bytes")


def row(label, arm, matched=False, compressed=False):
    pattern = f"matched/{arm}-*.json" if matched else f"isolated_meta/n32768_p4_k*_{arm}.json"
    trials = [json.loads(p.read_text()) for p in sorted(root.glob(pattern))]
    if not trials or any(t["arm"] != arm or t["procs"] != 4 for t in trials):
        raise ValueError(f"Missing or inconsistent records for {arm}")
    values = {tuple(t[k] for k in fields) for t in trials}
    if len(values) != 1:
        raise ValueError(f"Configuration changes within {arm}")
    (products, rotations, decomp, high, total, keys, tables), = values
    if compressed:
        # The block equality test is in cmd/bootexp/controls.go (exportPublic).
        # Each diagonal has 18 limbs of 32768 uint64 coefficients.
        unit = 18 * 32768 * 8
        if arm != "R1_stock" or products != 64 + 127 or tables != (64 + 127) * unit:
            raise ValueError("Unexpected dimensions for the compressed reference")
        tables = 64 * (unit // 4) + 127 * (unit // 2)
    sizes = [f"{x / 1e9:.3f}" for x in (keys, tables, keys + tables)]
    columns = [label, products, rotations, decomp, f"{high}/{total}", *sizes]
    columns[4] = "$" + columns[4] + "$"
    print(" & ".join(map(str, columns)) + r"\\")


if __name__ == "__main__":
    row("Standard $(8,16)$", "R1_stock")
    row("Compressed $(8,16)$", "R1_stock", compressed=True)
    row("Dual copy $(8,8)$", "W_opt29")
    row("Dual copy $(8,16)$", "W_keyopt")
    print(r"\midrule")
    row("Standard $(16,16)$", "std66_16_16", matched=True)
    row("Dual copy $(16,16)$", "dual16_16", matched=True)
