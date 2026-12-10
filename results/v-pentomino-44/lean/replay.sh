#!/bin/sh
set -eu

here=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
toolchain=$(cat "$here/lean-toolchain")
python3 -B "$here/check-fixture.py"

build_dir=$(mktemp -d "${TMPDIR:-/tmp}/v-pentomino-44-lean.XXXXXX")
trap 'rm -rf "$build_dir"' EXIT
cp "$here/VPentomino44.lean" "$here/Witness383Statement.lean" \
    "$here/Witness383.lean" "$build_dir/"
cd "$build_dir"
export LEAN_PATH="$build_dir"
export LEAN_NUM_THREADS=1

elan run --install "$toolchain" lean --version
for module in VPentomino44 Witness383Statement Witness383; do
    printf '\n%s\n' "Checking $module.lean"
    elan run "$toolchain" lean -j1 -DwarningAsError=true \
        -o "$module.olean" "$module.lean"
done
