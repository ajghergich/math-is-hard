#!/bin/sh
set -eu

package=$(CDPATH= cd -P "$(dirname "$0")" && pwd)
checks="$package/checks"

check_python() {
    python3 -E -S -B "$checks/$1.py"
}

check_small_bounds() {
    python3 -E -S -B "$package/small-dimensions/check.py"
}

check_orbits() {
    build=$(mktemp -d "${TMPDIR:-/tmp}/boxes8-verify.XXXXXX")
    trap 'rm -rf "$build"' 0
    trap 'exit 1' 1 2 15
    "${CXX:-c++}" -std=c++17 -O2 "$checks/orbits.cpp" -o "$build/orbits"
    "$build/orbits" "$package/data"
}

if [ "$#" -gt 1 ]; then
    echo "usage $0 [small-bounds|basics|orbits|sums|four-holes|twelve-holes|residual]" >&2
    exit 2
fi

case "${1:-all}" in
    all)
        check_small_bounds
        check_python basics
        check_orbits
        check_python sums
        check_python four_holes
        check_python twelve_holes
        check_python residual
        echo "PASS dimension eight: maximum 27; all smaller bounds checked"
        ;;
    small-bounds) check_small_bounds ;;
    basics) check_python basics ;;
    orbits) check_orbits ;;
    sums) check_python sums ;;
    four-holes) check_python four_holes ;;
    twelve-holes) check_python twelve_holes ;;
    residual) check_python residual ;;
    *)
        echo "usage $0 [small-bounds|basics|orbits|sums|four-holes|twelve-holes|residual]" >&2
        exit 2
        ;;
esac
