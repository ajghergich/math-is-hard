#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
disposable=$(mktemp -d)
trap 'rm -rf "$disposable"' EXIT
${CXX:-c++} -std=c++17 -O3 "$here/search.cpp" -o "$disposable/search"
for spec in '5 13 9 4' '6 17 12 5' '7 22 16 5' '7 22 16 6'; do
    set -- $spec
    "$disposable/search" "$1" "$2" "$3" "$4" 60 "$disposable/tree.bin"
    gzip -cd "$here/d$1-r$4.bin.gz" | cmp - "$disposable/tree.bin"
done
