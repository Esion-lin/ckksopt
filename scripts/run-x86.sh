#!/usr/bin/env bash
# Run from a checkout or an extracted ckksopt.zip on Linux x86-64.
set -euo pipefail
cd "$(dirname "$0")/.."
case "$*" in
  "") full=0 ;;
  --full) full=1 ;;
  -h|--help) echo 'Usage: bash scripts/run-x86.sh [--full]  # add legacy one/four-worker and N=65536 runs'; exit 0 ;;
  *) echo 'Unexpected argument. Use --help.' >&2; exit 2 ;;
esac
if [[ $(uname -s) != Linux || $(uname -m) != x86_64 ]]; then
    echo 'This harness requires native Linux on x86-64.' >&2
    exit 2
fi
for tool in go python3 make; do command -v "$tool" >/dev/null || { echo "Missing $tool" >&2; exit 2; }; done
[[ $(go env GOOS) == linux && $(go env GOARCH) == amd64 ]] || { echo 'Use a native Go toolchain.' >&2; exit 2; }
export GOMAXPROCS=4 PYTHONDONTWRITEBYTECODE=1
mkdir -p build
out=$(mktemp -d "$PWD/build/x86.XXXXXXXX")
export CKKSOPT_RESULTS="$out"
echo "Results $out"
exec > >(tee "$out/run.log") 2>&1
{
    date -u
    uname -srm
    go version
    go env GOAMD64 GOHOSTARCH
    python3 --version
    if command -v lscpu >/dev/null; then LC_ALL=C lscpu; fi
    grep '^MemTotal:' /proc/meminfo
    printf 'GOMAXPROCS=%s\n' "$GOMAXPROCS"
} >"$out/platform.txt"
cat "$out/platform.txt"
make test verify algebra
# Collect latency first, in separate processes without concurrent heavy jobs.
python3 -u scripts/controls.py
python3 -u scripts/controls.py matched
for mode in ablation ablation16 matched16; do
    case "$mode" in
      ablation) dest="$out" ;;
      ablation16) dest="$out/schedule16" ;;
      matched16) dest="$out/matched16" ;;
    esac
    CKKSOPT_RESULTS="$dest" ./build/bootexp -mode="$mode" -keys=2
done
python3 -u scripts/new_results.py "$out" | tee "$out/summary.txt"
if ((full)); then make isolated; fi
echo "Completed $out"
