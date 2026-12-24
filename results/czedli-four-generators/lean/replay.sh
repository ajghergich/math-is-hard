#!/bin/sh
# Re-check every module's declarations with leanchecker (kernel replay from the
# .olean files), one module at a time, printing time and peak memory.
HERE="$(cd "$(dirname "$0")" && pwd)"
BIN="${LEANBIN:-$HOME/.elan/toolchains/leanprover--lean4---v4.33.1/bin}"
export PATH="$BIN:$PATH" LEAN_PATH="$HERE/build"
cd "$HERE"
for m in Core Quo4Data Quo4Defs Quo4Checks Quo4 Equ7Data Equ7Defs Equ7Checks1 Equ7Checks2 Equ7Checks3 Equ7 Controls; do
  out=$(/usr/bin/time -l "$BIN/leanchecker" -v "Czedli.$m" 2>&1); rc=$?
  echo "== leanchecker Czedli.$m exit $rc, $(echo "$out" | grep ' real' | awk '{print $1}') s, peak $(echo "$out" | grep 'peak memory footprint' | awk '{printf "%.0f MB", $1/1e6}')"
  echo "$out" | grep -v "^ *[0-9]*  [a-z]" | grep -v "^ *[0-9.]* real" | grep -v "^replaying"
  [ $rc -eq 0 ] || exit $rc
done
