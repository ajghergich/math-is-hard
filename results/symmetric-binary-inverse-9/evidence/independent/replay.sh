#!/bin/sh
# Build the checker and reproduce both the controls and the order-nine census.
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d "./replay.XXXXXXXX")
trap 'rm -rf "$work"' EXIT
trap 'exit 1' HUP INT TERM
clang++ -std=c++20 -O3 -Wall -Wextra -Werror census.cpp -o "$work/census"
nice -n 10 python3 -B check_controls.py "$work/census" > "$work/controls.txt"
diff -u controls.txt "$work/controls.txt"
cat "$work/controls.txt"
for run in pilot full; do
    if [ "$run" = pilot ]; then
        set -- 1024
    else
        set --
    fi
    nice -n 10 "$work/census" ../data/graph9.g6 "$@" > "$work/$run.txt"
    sed '/^elapsed_seconds /d' "$run.txt" > "$work/expected.txt"
    sed '/^elapsed_seconds /d' "$work/$run.txt" > "$work/actual.txt"
    diff -u "$work/expected.txt" "$work/actual.txt"
    cat "$work/$run.txt"
done
echo "PASS controls, pilot and full census"
