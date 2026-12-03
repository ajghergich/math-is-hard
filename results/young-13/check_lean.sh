#!/bin/sh
# Compile the spanning and corner proofs against the published pinned project.
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
cd "$here/../young-full-span"
export LEAN_NUM_THREADS=1

case "${1:-}" in
  --fetch-cache)
    lake exe cache get \
      Mathlib.Algebra.Group.Prod Mathlib.Data.Finset.Prod Mathlib.Data.Finset.Card \
      Mathlib.Data.Fintype.Card Mathlib.Data.Int.Basic Mathlib.Algebra.Group.Int.Units \
      Mathlib.Algebra.BigOperators.Group.Finset.Sigma Mathlib.Algebra.BigOperators.Ring.Finset \
      Mathlib.Algebra.Order.BigOperators.Group.Finset Mathlib.Tactic.Linarith Mathlib.Tactic.Ring
    ;;
  '') ;;
  *) echo "Usage: sh check_lean.sh [--fetch-cache]" >&2; exit 2 ;;
esac

mkdir -p .lake
build=$(mktemp -d "${TMPDIR:-/tmp}/young-13-lean.XXXXXXXX")
trap 'rm -rf "$build"' EXIT
export build here
python3 -B prepare.py "$build/YoungStatement.lean"
lake env sh -eu -c '
  export LEAN_PATH="$build:$LEAN_PATH"
  lean --version
  lean -j1 -DwarningAsError=true -R "$build" -o "$build/YoungStatement.olean" "$build/YoungStatement.lean"
  for module in YoungSpanStatement YoungProof SpanControls SpanLayout SpanParity \
                SpanAlignment SpanColumns SpanMoments OddFullSpan; do
    lean -j1 -DwarningAsError=true -o "$build/$module.olean" "$module.lean"
  done
  cd "$here/lean"
  for module in YoungCornerStatement YoungCornerProof YoungCornerControls Bar13; do
    lean -j1 -DwarningAsError=true -o "$build/$module.olean" "$module.lean"
  done
'
