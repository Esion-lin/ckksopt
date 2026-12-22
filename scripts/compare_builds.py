"""Replay the matched Windows panels and emit the compiler/SIMD table."""
import contextlib
import io
import json
import re
import sys
from pathlib import Path
from paths import EVIDENCE
from summarize_x64 import report, MATCHED
from simd_kernels import OPS


def compare(roots):
    if not __debug__:
        raise RuntimeError("Enable Python assertions for verification")
    assert len(roots)==3
    checks = []
    for variant, root in zip(("v1","v3","avx2"),roots):
        h = json.loads((root/"host.json").read_text())
        assert h.get("variant","v1")==variant and h["GOMAXPROCS"]==4
        assert h["CGO_ENABLED"]==0 and h["GOGC"]==15
        assert h["go"]["GOAMD64"]==("v1" if variant=="v1" else "v3")
        assert "GOAMD64="+h["go"]["GOAMD64"] in h["build"]
        assert "github.com/tuneinsight/lattigo/v6\tv6.2.0" in h["build"]
        assert re.fullmatch("[a-f0-9]{64}",h["sha256"])
        if variant=="avx2":
            k=json.loads((root/"kernel_checks.json").read_text())
            assert k["status"]=="passed" and k["kernels"]==list(OPS.values())
            assert k["version"]=="v6.2.0" and k['sum'] in checks[0][0]['build']
            assert len(k["sha256"])==4 and all(re.fullmatch("[a-f0-9]{64}",s) for s in k["sha256"].values())
            assert "=>\t" in h["build"] and "lattigo" in h["build"].split("=>\t")[1]
        else:
            assert "=>\t" not in h["build"]
        with contextlib.redirect_stdout(io.StringIO()):
            stats = report(root)
        assert stats==json.loads((root/"summary.json").read_text())
        assert stats["platform"]==dict(os="Windows", arch="AMD64",workers=4,
            go="go version "+h["go"]["GOVERSION"]+" windows/amd64")
        checks.append((h,stats["matched"]))
    for field in ("cpu","platform","physical_bytes","logical_processors","python"):
        assert len({h[field] for h,d in checks})==1
    assert len({h["go"]["GOVERSION"] for h,d in checks})==1
    assert len({h["sha256"] for h,d in checks})==3
    return [s for h,s in checks]


def rows(panels):
    with contextlib.redirect_stdout(io.StringIO()):
        apple = report(EVIDENCE/"measurements")["matched"]
    for name,m in zip(("Apple silicon",r"\texttt{v1}",r"\texttt{v3}",r"\texttt{v3} + AVX2"),[apple, *panels]):
        print(r"\midrule")
        for arm,label in zip(MATCHED,("$6+6$","$7+5$","Dual copy")):
            row=[name if arm==MATCHED[0] else "",label]
            for metric in ["cts_ms","total_ms"]:
                v=m[metric]
                row.append(f'{v["medians"][arm]:.1f}')
                row.append(f'{v["vs"][arm]["median"]:.4f}' if arm in v["vs"] else "---")
            row.append(f'{m["refresh_rmse"]["medians"][arm]*1e5:.3f}')
            row.append(f'{v["vs"][arm]["wins"]}/8' if arm in v["vs"] else "---")
            print(" & ".join(row)+r"\\")
    print(r"\bottomrule")


if __name__=="__main__":
    root = EVIDENCE/"x86_64"
    dirs=[Path(p) for p in sys.argv[1:]] or [root,root/"v3",root/"avx2"]
    panels=compare(dirs)
    rows(panels)
    for name,m in zip(("v1","v3","avx2"),panels):
        for ref in MATCHED[:2]:
            for field in ("cts_ms","total_ms","refresh_rmse","outside_cts_ms"):
                v=m[field]["vs"][ref]
                print("%",name,ref,field,"median",round(v["median"],6),"wins",v["wins"],
                      "batches",*[round(x,6) for x in v["by_key"]])
