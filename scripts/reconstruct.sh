#!/usr/bin/env bash
# Regenerate public integer tables, operator tests, and the affine Gram data.
set -euo pipefail
cd "$(dirname "$0")/.."
root=$PWD
export PYTHONDONTWRITEBYTECODE=1
export GOMAXPROCS=4
base=$(mktemp -d "$root/build/cts-verification.XXXXXX")
echo "Output $base"
cp -R certificates/tables/. "$base/"
mkdir -p "$base"/{main/tmp,weight/tmp,affine/tmp,affine/revision/tmp}
if printenv PUBLIC_TABLES >/dev/null && [ -n "$PUBLIC_TABLES" ]; then
    public=$PUBLIC_TABLES
else
    public=$base/public
    CKKSOPT_RESULTS="$public" ./build/bootexp -mode public
fi
cp -R "$base/main" "$base/tuned"
for i in 0 1; do
    cmp "$public/W8_$i.bin" "$public/TW$i.bin"
    cp "$public/TW$i.bin" "$base/tuned/W$i.bin"
    cp "$public/TR$i.bin" "$base/tuned/R$i.bin"
    cmp "$public/W8_$i.bin" "$public/W16_$i.bin"
    cp "$public/W8_$i.bin" "$base/main/W$i.bin"
    cp "$public/R$i.bin" "$base/main/"
done
cp evidence/main/public.txt "$base/main/cert.log"
cd "$base/main"
python3 bound.py >bound.log
clang++ -std=c++17 -O3 axes.cpp -o tmp/axes
tmp/axes >axes.log
python3 verify.py
for f in grams blocks witness selection; do cmp "$f.csv" "$root/evidence/main/$f.csv"; done
echo "Default reference block check passed"
cd "$base/tuned"
cp "$root/evidence/main/tuned/public.txt" cert.log
python3 bound.py >bound.log
"$base/main/tmp/axes" >axes.log
python3 verify.py
for f in grams blocks witness selection; do cmp "$f.csv" "$root/evidence/main/tuned/$f.csv"; done
echo "Tuned reference block check passed"
if [ "$(uname -sm)" != "Darwin arm64" ]; then
    echo "Full Gram regeneration needs Apple Accelerate and ARM NEON. Run make verify for the portable checks."
    exit 0
fi
cd "$base/weight"
ln -s "$base/main/tmp/axes.bin" tmp/axes.bin
clang++ -O3 -std=c++17 -framework Accelerate prep.cpp -o tmp/prep
VECLIB_MAXIMUM_THREADS=1 tmp/prep >prep.log
printf '%s  tmp/Z.bin\n' cc59a48942c2a5ee5379b667e7c71a37ce76dd4801bb95449ee128df1441c798 | shasum -a 256 -c -
cd "$root"
go build -mod=readonly -o "$base/affine/tmp/gen" ./certificates/tables/affine/probe
cd "$base/affine"
ln -s "$base/weight/tmp/Z.bin" tmp/Z.bin
MODE=cert VARIANT=equal tmp/gen >cert.log
MODE=cert VARIANT=route tmp/gen >revision/cert.log
for f in R0 R1; do cmp "$f.bin" "$base/main/$f.bin"; done
python3 bound.py >bound.log
python3 bound.py revision >revision/bound.log
for exe in reference scan window witness; do clang++ -std=c++17 -O3 "$exe.cpp" -o "tmp/$exe"; done
clang++ -std=c++17 -O3 lift.cpp -framework Accelerate -o tmp/lift
tmp/reference >reference.log
cmp reference.log "$root/evidence/affine/reference.txt"
export VECLIB_MAXIMUM_THREADS=4
for d in . revision; do
    if [ "$d" = . ]; then python3 prep.py >prep.log; else python3 prep.py revision >revision/prep.log; fi
    tmp/lift "$d" >"$d/lift.log"
    tmp/scan "$d" >"$d/scan.log"
    tmp/witness "$d" >"$d/witness.txt"
done
tmp/window
cmp revision/window128-64.csv "$root/evidence/affine/revision/window128-64.csv"
python3 lift.py . revision
python3 witness.py . revision
python3 single.py
python3 address.py . revision
python3 - <<'PY'
from fractions import Fraction
import json
for prefix, bound in [("",14134),("revision/",13438)]:
    with open(prefix+"lift.json") as f: assert Fraction(json.load(f)["ratio"])>Fraction(bound,10000)
PY
echo "Verified both regenerated Gram certificates."
