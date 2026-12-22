#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export GOMAXPROCS=4 GOTOOLCHAIN=local GOCACHE="$PWD/tmp/cache" GOTMPDIR="$PWD/tmp" MODE=cert VARIANT=norm
mkdir -p tmp
export V="${1:?round}" DEST="iterations/$1"
case "$V" in 31|32|33|34|35) ;; *) exit 2;; esac
if [ "$V" = 35 ]; then DEST="$DEST/s${OFFSET:?even coefficient shift}"; fi
mkdir -p "$DEST"
go build -p 3 -mod=readonly -o tmp/gen ./probe
tmp/gen > "$DEST/cert.log"
grep -E 'stage=|encoded 2 |ideal |constant ' "$DEST/cert.log"
