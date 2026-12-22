"""Recompute the norm interval from a fresh matched16 public-table dump."""
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

from paths import ROOT


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    if len(sys.argv) != 3:
        sys.exit("Usage: verify_x64_tables.py MATCHED16_DIRECTORY NEW_WORK_DIRECTORY")
    data = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2]).resolve()
    out.mkdir(parents=True, exist_ok=False)
    (out/"tmp").mkdir()
    for source in ("bound.py", "interval.py"):
        shutil.copyfile(ROOT/"certificates"/"tables"/"main"/source, out/source)
    records = []
    for name in ("R0", "R1", "W0", "W1"):
        f = name+".bin"
        shutil.copyfile(data/f,out/f)
        digest = hashlib.sha256((out/f).read_bytes()).hexdigest()
        records.append(f"integers tag={name[0]} stage={name[1]} sha256={digest}")
    (out/"cert.log").write_text("\n".join(records)+"\n")
    if (data/"public.txt").exists():
        assert (data/"public.txt").read_text().splitlines() == records
    subprocess.run([sys.executable,"-B","bound.py"],cwd=out,check=True)
    b = json.loads((out/"bound.json").read_text())
    r,w = b["R_1e18"],b["W_1e18"]
    print("Interval:", w[0]/r[1], w[1]/r[0])


if __name__ == "__main__":
    main()
