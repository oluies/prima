#!/usr/bin/env bash
# Put the site together in OUT, as GitHub Pages serves it.
#
#   .github/scripts/assemble_site.sh OUT
#
# `site/` as it stands, `playground.js` as `primaPlayground/fullLinkJS` left it, and for the
# playground's check against HiGHS, `prima-lp/highs` from `rust/prima-wasm/js` with the `highs`
# package it uses, one version of it.
set -euo pipefail

highs=1.16.1
out=${1:?usage: assemble_site.sh OUT}
root="$(cd "$(dirname "$0")/../.." && pwd)"

js=$(find "$root/target/out" -path '*prima-playground-opt/main.js' | head -n 1)
if [ -z "$js" ]; then
  echo "::error::fullLinkJS left no main.js under target/out" >&2
  exit 1
fi
mkdir -p "$out/highs"
cp "$root"/site/* "$out/"
cp "$js" "$out/playground.js"

packages=$(mktemp -d)
trap 'rm -rf "$packages"' EXIT
npm install --prefix "$packages" --no-audit --no-fund --silent "highs@$highs"
cp "$packages/node_modules/highs/build/highs.mjs" "$packages/node_modules/highs/build/highs.wasm" "$out/highs/"
cp "$packages/node_modules/highs/LICENSE"* "$out/highs/"
cp "$root/rust/prima-wasm/js/highs.js" "$out/highs/linprog.js"
cp "$root/rust/prima-wasm/js/problem.js" "$out/highs/"
