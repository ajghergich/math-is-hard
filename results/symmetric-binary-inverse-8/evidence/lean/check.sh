#!/bin/sh
set -eu
cd "$(dirname "$0")"
build=$(mktemp -d "${TMPDIR:-/tmp}/symmetric8-lean.XXXXXXXX")
trap 'rm -rf "$build"' EXIT
export LEAN_PATH="$build${LEAN_PATH:+:$LEAN_PATH}"
for module in WitnessStatement WitnessControls WitnessData WitnessProof; do
    lean -j1 -DwarningAsError=true -o "$build/$module.olean" "$module.lean"
done
