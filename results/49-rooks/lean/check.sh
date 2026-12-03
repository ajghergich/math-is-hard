#!/bin/sh
set -eu
cd "$(dirname "$0")"
toolchain=$(cat lean-toolchain)
build=$(mktemp -d "${TMPDIR:-/tmp}/rook49-lean.XXXXXXXX")
trap 'rm -rf "$build"' EXIT
export LEAN_PATH="$build"
export LEAN_NUM_THREADS=1

lean() {
  elan run --install "$toolchain" lean "$@"
}

lean --version
lean -j1 -DwarningAsError=true -o "$build/Rook49Statement.olean" Rook49Statement.lean
lean -j1 -DwarningAsError=true Rook49Controls.lean
lean -j1 -DwarningAsError=true Rook49Proof.lean
