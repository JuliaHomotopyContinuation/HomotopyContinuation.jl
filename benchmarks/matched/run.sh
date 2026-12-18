#!/bin/bash
set -euo pipefail
A=$(cd "$(dirname "$0")" && pwd); ROOT=$(git -C "$A" rev-parse --show-toplevel)
REV=$(git -C "$ROOT" rev-parse "${REV:-HEAD}^{commit}"); OUT=${OUT:-"$ROOT/.amp/in/matched"}; S="$OUT/$REV"
mkdir -p "$OUT"
if [ ! -d "$S" ]; then
  T=$(mktemp -d "$OUT/freeze.XXXXXX"); git -C "$ROOT" archive "$REV" Project.toml src benchmarks/hc/Project.toml benchmarks/harness/load_system.jl benchmarks/systems | tar -x -C "$T"
  cp "$ROOT/Manifest.toml" "$T/"; cp "$ROOT/benchmarks/hc/Manifest.toml" "$T/benchmarks/hc/"; mv "$T" "$S"
fi
export FAIR_SRC="$S" FAIR_CACHE="$ROOT/benchmarks/cache" OPENBLAS_NUM_THREADS=1
mode=${1:?hc-all hc-none v3-compiled v3-interpreted or certify}; shift
case "$mode" in
hc-all|hc-none|certify) project="$S/benchmarks/hc";;
v3-compiled|v3-interpreted) project="$S";; *) exit 2;; esac
exec julia --startup-file=no --threads=1 --project="$project" "$A/driver.jl" "$mode" "$@"
