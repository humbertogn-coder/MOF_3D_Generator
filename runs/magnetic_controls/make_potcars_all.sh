#!/bin/bash
# Build the POTCAR of every branch (run on Grace, where the PAW library is; /scratch is shared with
# FASTER, so the jobs of a copy of this folder can then be submitted from FASTER).
# Usage:  bash make_potcars_all.sh
set -euo pipefail
ROOT=$(cd "$(dirname "$0")" && pwd)
cd "$ROOT"
tail -n +2 batch.csv | cut -d, -f1 | while read -r b; do
  [ -s "$b/POTCAR" ] && { echo "[ok]  $b"; continue; }
  bash "$ROOT/make_potcar.sh" "$b"
done
