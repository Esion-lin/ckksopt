"""Reproduce the paper's paired comparisons on native Windows x64."""
import argparse
import ctypes
import datetime
import hashlib
import json
import os
import platform
import subprocess
import sys
from pathlib import Path

from paths import ROOT, EVIDENCE


def run(*cmd, **kw):
    print(">", *cmd, flush=True)
    subprocess.run(cmd, cwd=ROOT, check=True, **kw)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path, help="new output directory")
    p.add_argument("--tuning", action="store_true", help="also run the five-arm tuning panel")
    p.add_argument("--precision", action="store_true", help="also run the matched six-arm comparison")
    p.add_argument("--variant", choices=["v1","v3","avx2"], default="v1",
                   help="avx2 uses the same v3 target with vectorized ring arithmetic")
    args = p.parse_args()
    target = "v1" if args.variant=="v1" else "v3"
    if platform.system() != "Windows" or platform.machine().lower() not in ("amd64", "x86_64"):
        p.error("Use Windows x64. For native Linux use scripts/run-x86.sh.")
    if not __debug__ or sys.maxsize < 2**32:
        p.error("Use 64-bit Python with assertions enabled")
    import winreg
    out = args.output.resolve()
    if out == EVIDENCE or EVIDENCE in out.parents:
        p.error("Choose a fresh output directory outside evidence/")
    os.environ.update(GOMAXPROCS="4", GOAMD64=target, CGO_ENABLED="0",
                      PYTHONDONTWRITEBYTECODE="1", CKKSOPT_RESULTS=str(out))
    go = subprocess.check_output(["go", "env", "-json", "GOOS", "GOARCH", "GOAMD64",
                                  "GOVERSION", "GOHOSTARCH", "GOHOSTOS"], cwd=ROOT, text=True)
    env = json.loads(go)
    if (env["GOOS"],env["GOARCH"],env["GOHOSTOS"],env["GOHOSTARCH"]) != ("windows","amd64")*2:
        p.error("A native windows/amd64 Go toolchain is required")
    out.mkdir(parents=True, exist_ok=False)
    exe = ROOT/"build"/("bootexp.exe" if args.variant=="v1" else "bootexp-"+args.variant+".exe")
    exe.parent.mkdir(exist_ok=True)
    os.environ["CKKSOPT_EXE"] = str(exe)
    flags = ["-mod=readonly"]
    if args.variant == "avx2":
        from simd_build import prepare
        flags.extend(prepare(out))
    run("go", "test", *flags, "./cmd/bootexp")
    run("go", "vet", *flags, "./cmd/bootexp")
    run("go", "build", *flags, "-o", exe, "./cmd/bootexp")
    memory = (ctypes.c_uint64*8)()
    memory[0] = ctypes.sizeof(memory)
    if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(memory)):
        raise ctypes.WinError()
    with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,
                        r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as key:
        cpu = winreg.QueryValueEx(key, "ProcessorNameString")[0].strip()
    # Limit setup garbage on 16 GiB machines. The Go driver forces a collection
    # before each timer and disables GC for the whole measured interval.
    os.environ["GOGC"] = "15"
    os.environ.pop("GOMEMLIMIT", None)
    info = dict(variant=args.variant, go=env, cpu=cpu, platform=platform.platform(), python=platform.python_version(),
                logical_processors=os.cpu_count(), physical_bytes=memory[1],
                available_bytes=memory[2], available_commit=memory[4],
                GOGC=15, GOMAXPROCS=4, CGO_ENABLED=0,
                started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),
                build=subprocess.check_output(["go","version","-m",exe], text=True).replace(str(exe),"bootexp.exe"))
    (out/"host.json").write_text(json.dumps(info, indent=2)+"\n")
    run(sys.executable, "-B", "scripts/controls.py", "matched")
    assert hashlib.sha256(exe.read_bytes()).hexdigest()==info["sha256"]
    if args.tuning:
        run(sys.executable, "-B", "scripts/controls.py")
    if args.precision:
        run(exe, "-mode=matched16", "-keys=2",
            env=dict(os.environ, CKKSOPT_RESULTS=str(out/"matched16")))
        tables = out/"matched16"
        fingerprints = []
        for tag in ("R", "W"):
            for stage in (0, 1):
                h = hashlib.sha256((tables/f"{tag}{stage}.bin").read_bytes()).hexdigest()
                fingerprints.append(f"integers tag={tag} stage={stage} sha256={h}")
        (tables/"public.txt").write_text("\n".join(fingerprints)+"\n")
    run(sys.executable, "-B", "scripts/summarize_x64.py", out, out/"summary.json")


if __name__ == "__main__":
    main()
