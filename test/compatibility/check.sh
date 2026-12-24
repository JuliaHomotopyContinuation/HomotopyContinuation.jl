#!/usr/bin/env bash
# Run from the repository root. The release runs in a separate Julia project.
set -euo pipefail
out=${1:?Supply a directory for the two inventories}
release=7d4a682588ddbfed9a5c92dc3e03cf4459fead26
test "$(git rev-parse 'v2.24.1^{commit}')" = "$release"
mkdir -p "$out"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
git archive "$release" | tar -xf - -C "$tmp"
printf 'v2 %s\nv3 %s\n' "$release" "$(git rev-parse HEAD)" > "$out/revisions.txt"
for version in v2 v3; do
    project=.
    if [[ $version = v2 ]]; then project=$tmp; fi
    julia --project="$project" -e 'using Pkg; Pkg.instantiate()'
    julia --project="$project" test/compatibility/inventory.jl "$out/$version"
    julia --project="$project" test/compatibility/shared.jl 2>&1 | tee "$out/$version/tests.log"
done
julia test/compatibility/compare.jl "$out/v2" "$out/v3" > "$out/comparison.tsv"
julia --project test/compatibility/surface.jl | tee "$out/displays.log"
