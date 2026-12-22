#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p tmp
job=$(mktemp -d "$PWD/tmp/replicate.XXXXXXXX")
printf 'Output directory  %s\n' "$job"
cp -R probe data *.cpp *.py go.mod go.sum generate.sh menu.sh "$job/"
cd "$job"
mkdir -p tmp iterations/{31,32,33,34,35}
python3 -B roots.py
for name in screen menu family common; do
    clang++ -O3 -std=c++17 "$name.cpp" -o "tmp/$name"
done
for name in rms separate; do
    clang++ -O3 -Wno-deprecated-declarations -std=c++17 "$name.cpp" -framework Accelerate -o "tmp/$name"
done
export VECLIB_MAXIMUM_THREADS=4
for i in 31 32 33 34; do
    bash generate.sh "$i" >"iterations/$i/generate.log"
    tmp/screen "iterations/$i" >"iterations/$i/screen.log"
    grep '^Frob ' "iterations/$i/screen.log"
done
bash menu.sh > iterations/35/menu.log
for x in R0 R1 W0; do cp "iterations/34/$x.bin" "iterations/35/$x.bin"; done
tmp/menu > iterations/35/screen.log
tmp/separate iterations/34 >iterations/34/sep.log
tmp/separate iterations/35 >iterations/35/sep.log
tmp/common > iterations/35/common.log
tmp/family > iterations/35/family.log
tmp/rms > iterations/35/rms.log
python3 -B public_tables.py
python3 -B verify.py 31 32 33 34 35
python3 -B independent_rms.py
python3 -B independent.py
python3 -B check_evidence.py
printf 'Completed in  %s\n' "$job"
