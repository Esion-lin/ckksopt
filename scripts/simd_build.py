"""Construct an isolated Lattigo v6.2.0 copy and validate the AVX2 build."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import secrets

from paths import ROOT
from simd_kernels import generate, OPS

MODULE = "github.com/tuneinsight/lattigo/v6"
VERSION = "v6.2.0"

def output(*cmd):
    return subprocess.check_output(cmd,cwd=ROOT,stderr=subprocess.STDOUT)

def prepare(out):
    if output("go","env","GOAMD64").strip()!=b"v3" or output("go","env","GOARCH").strip()!=b"amd64":
        raise RuntimeError("Use an amd64 compiler targeting GOAMD64=v3")
    output("go","mod","download",MODULE)
    info = json.loads(output("go","list","-mod=readonly","-m","-json",MODULE))
    if "Replace" in info or info["Version"]!=VERSION or not info["Dir"]:
        raise RuntimeError("Need the unmodified module at v6.2.0")
    src = Path(info["Dir"])
    if hashlib.sha256((src/"ring"/"vec_ops.go").read_bytes()).hexdigest() != "094b9a2df29d79908fa754a201e8fbdfcb3563354026a98a93ef308c4b600734":
        raise RuntimeError("Unexpected Lattigo source")
    # The module cache stays read-only. Never change the main module's go.mod.
    (ROOT/"build").mkdir(exist_ok=True)
    base = ROOT/"build"/("simd-"+secrets.token_hex(6))
    base.mkdir()
    local = base/"lattigo"
    shutil.copytree(src,local,copy_function=shutil.copyfile)
    ring=local/"ring"
    generate(ring)
    shutil.copyfile(ROOT/"simd"/"differential_test.go.in",ring/"ckks_avx2_test.go")
    mod = base/"vector.mod"
    shutil.copyfile(ROOT/"go.sum",base/"vector.sum")
    suffix = "\nreplace "+MODULE+" => ./"+local.relative_to(ROOT).as_posix()+"\n"
    mod.write_text((ROOT/"go.mod").read_text()+suffix,encoding="utf8")
    flags = ["-modfile="+str(mod)]
    cmd = ["go","test","-count=1","-mod=readonly",*flags,MODULE+"/ring"]
    print("Checking scalar equivalence and upstream ring tests",flush=True)
    result = subprocess.run(cmd,cwd=ROOT,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    if result.returncode:
        print(result.stdout.decode(errors="replace"))
        result.check_returncode()
    print(result.stdout.decode(),flush=True)
    manifest = dict(module=MODULE, version=VERSION, sum=info.get("Sum"), kernels=list(OPS.values()),
                    tests="go test -count=1 github.com/tuneinsight/lattigo/v6/ring",
                    status="passed", sha256={})
    for name in ["vec_ops.go","ckks_avx2_amd64.s","ckks_avx2_amd64.go","ckks_avx2_test.go"]:
        manifest["sha256"][name]=hashlib.sha256((ring/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
    (out/"kernel_checks.json").write_text(json.dumps(manifest,indent=2)+"\n")
    return flags
