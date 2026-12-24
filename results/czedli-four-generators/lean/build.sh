#!/bin/sh
# Compile one module of this development with the pinned core-only toolchain.
# usage: ./build.sh Czedli/Core   (writes build/Czedli/Core.olean)
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
LEAN="${LEAN:-$HOME/.elan/toolchains/leanprover--lean4---v4.33.1/bin/lean}"
mkdir -p "$HERE/build/$(dirname "$1")"
cd "$HERE"
export LEAN_PATH="$HERE/build${LEAN_PATH:+:$LEAN_PATH}"
exec /usr/bin/time -l "$LEAN" -R . -o "build/$1.olean" "$1.lean"
