"""Compare the article's 30 table rows and 32 plot coordinates with the archives."""
import csv
import statistics
import subprocess
import sys
from paths import ROOT, EVIDENCE


def compact(s):
    return "".join(s.split())


def check_tex():
    sections = ROOT.parent / "sections"
    recorded = (EVIDENCE / "paper_rows.txt").read_text(encoding="utf-8")
    archived = [compact(row) for row in recorded.splitlines()]
    sources = [sections / "05_ablation.tex", sections / "06_performance.tex"]
    if all(p.is_file() for p in sources):
        text = compact("\n".join(p.read_text(encoding="utf-8") for p in sources))
        for row in archived:
            if row not in text:
                raise ValueError(f"Manuscript and archived data disagree: {row}")
        print("Checked numerical rows against the LaTeX sources")
    rendered = []
    for script, expected in (("paper_panels", 14), ("compare_builds", 12), ("storage_rows", 6)):
        output = subprocess.check_output(
            [sys.executable, "-B", str(ROOT / "scripts" / (script + ".py"))], text=True)
        rows = [line for line in output.splitlines() if line.count("&") >= 5 or line.startswith("{(1,")]
        if len(rows) != expected:
            raise ValueError(f"Unexpected {script} output length: {len(rows)}")
        rendered.extend(compact(row) for row in rows)
    if rendered != archived:
        raise ValueError("Regenerated results differ from evidence/paper_rows.txt")
    print("Verified 30 rows in Tables 2-4 and 32 coordinates in Figure 2")


def accuracy(folder):
    with (EVIDENCE / folder / "matched16" / "ablation_6arm.csv").open(newline="") as handle:
        data = {(r["arm"], r["stage"], int(r["key"]), int(r["trial"])): r
                for r in csv.DictReader(handle)}
    for stage, metric in (("cts", "rmse"), ("refresh", "rmse"), ("chain", "max_err")):
        def series(arm):
            return [float(data[arm, stage, k, t][metric]) for k in (1, 2) for t in range(7)]
        x, y = series("R1_lateT"), series("W_toep_lateT")
        ratios = [b/a for a, b in zip(x, y)]
        i = ratios.index(max(ratios))
        print(folder, stage, metric, "median", round(statistics.median(ratios), 6),
              "lower", sum(r < 1 for r in ratios), "of 14", "largest ratio", round(ratios[i], 6),
              "at (key, trial)", (1+i//7, i%7), "standard", x[i], "dual", y[i])


if __name__ == "__main__":
    check_tex()
    for folder in ("measurements", "x86_64"):
        accuracy(folder)
