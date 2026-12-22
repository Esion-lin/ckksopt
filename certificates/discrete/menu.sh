#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
for offset in 2048 4096 6144 8192 10240 12288 ; do
 root="iterations/35/s$offset"
 echo "$offset $(date +%T)"
 OFFSET="$offset" bash generate.sh 35 >/dev/null
 cmp iterations/34/W0.bin "$root/W0.bin"
 for name in R0.bin R1.bin; do cmp "iterations/34/$name" "$root/$name"; done
 # Remove only temporary, newly generated duplicate public matrices.
 rm "$root/R0.bin" "$root/R1.bin" "$root/W0.bin"
done
