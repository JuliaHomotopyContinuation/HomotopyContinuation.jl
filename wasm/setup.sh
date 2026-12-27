#!/bin/sh
# The compiler and its builder are unregistered. Keep both revisions fixed.
set -eu
cd "$(dirname "$0")"
mkdir -p build/deps
tmp=$(mktemp -d build/deps/tmp.XXXXXXXX)
trap 'rm -rf "$tmp"' EXIT

fetch() {
    repo=$1 rev=$2 sha=$3
    name=${repo##*/}
    dir=build/deps/${name%.jl}
    if [ -f "$dir/.revision" ] && [ "$(cat "$dir/.revision")" = "$rev" ]; then
        return
    fi
    curl -fsSL --retry 2 -o "$tmp/source.tar.gz" "https://codeload.github.com/$repo/tar.gz/$rev"
    if command -v sha256sum >/dev/null 2>&1; then
        printf '%s  %s\n' "$sha" "$tmp/source.tar.gz" | sha256sum -c -
    else
        printf '%s  %s\n' "$sha" "$tmp/source.tar.gz" | shasum -a 256 -c -
    fi
    mkdir "$tmp/src"
    tar -xzf "$tmp/source.tar.gz" -C "$tmp/src" --strip-components=1
    printf '%s\n' "$rev" > "$tmp/src/.revision"
    if [ -d "$dir" ]; then mv "$dir" "$tmp/$name"; fi
    mv "$tmp/src" "$dir"
}

fetch JuliaWASM/WasmCodegen.jl 11757379da926406c22a9fe5c6b78c2e097b9190 \
    3639357e2fc242092209c2b57177d4c71c0231f50d29051e284cd32f48b910a5
fetch gbaraldi/WasmBuilder.jl 0664dafc791c74b1f4cca4f72df86e6bd43503d9 \
    fc83d18376ae12d13becd747e004ef2b227dbe00cf72541d1377318ee9998dc6
