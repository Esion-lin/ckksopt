"""Inspect a measured executable and verify the generated kernel sources."""
import argparse
import collections
import hashlib
import json
from pathlib import Path
import re
import subprocess

from simd_kernels import OPS
from paths import ROOT

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def inspect(exe,folder):
    h=json.loads((folder/"host.json").read_text())
    if digest(exe)!=h["sha256"]:
        raise ValueError("Executable does not match the measured SHA-256")
    key=h.get("variant","v1")
    code=subprocess.check_output(["go","tool","objdump","-s",
        r"github.com/tuneinsight/lattigo/v6/ring\.",exe],cwd=ROOT).decode("utf8")
    found = {}
    mulx=0
    for section in code.split("TEXT ")[1:]:
        symbol=section.split("(SB)")[0]
        counts=collections.Counter(re.findall(r"\s(VPMULUDQ|VPSRLQ|VPADDQ|VPSUBQ|MULXQ?|VZEROUPPER)\s",section))
        mulx+=counts["MULX"]+counts["MULXQ"]
        if "/ring.avx" in symbol:
            name=symbol.split("/ring.avx")[1].split(".")[0]
            found[name]=dict(counts)
    if key=="avx2":
        assert set(found)==set(OPS.values())
        for k,c in found.items():
            assert c["VZEROUPPER"]==1 and c.get("VPADDQ",0)+c.get("VPSUBQ",0)>0
            if k.startswith("Mul") or k.startswith("Reduce"):
                assert c["VPMULUDQ"]>0
        dep=next(s.split("\t")[2] for s in h["build"].splitlines() if "\t=>\t" in s)
        src=ROOT/dep/"ring"
        if ROOT/"build" not in src.resolve().parents:
            raise ValueError("Expected a local build directory")
        m=json.loads((folder/"kernel_checks.json").read_text())
        for file,want in m["sha256"].items():
            assert hashlib.sha256((src/file).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==want
    else:
        assert not found
    assert "ring." in code
    return dict(variant=key,sha256=h["sha256"],ring_mulx_sites=mulx,vector_routines=found)

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Keep Python assertions enabled")
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("executable",type=Path)
    a.add_argument("measurements",type=Path)
    a.add_argument("--out",type=Path)
    args=a.parse_args()
    result=inspect(args.executable.resolve(),args.measurements.resolve())
    print(result["variant"],"MULX sites in ring:",result["ring_mulx_sites"],
          "linked AVX2 kernels:",len(result["vector_routines"]))
    if args.out:
        args.out.write_text(json.dumps(result,indent=2)+"\n")
