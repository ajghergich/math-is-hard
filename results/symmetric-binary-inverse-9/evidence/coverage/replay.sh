#!/bin/sh
set -eu
cd "$(dirname "$0")"
ulimit -t 600
work=$(mktemp -d "./replay.XXXXXX")
trap 'rm -rf "$work"' EXIT
compiler=${CXX:-c++}
"$compiler" --version
python3 --version
uname -sm
nice -n 10 "$compiler" -O2 -std=c++17 -Wall -Wextra -pedantic check_orbits.cpp -o "$work/check_orbits"
nice -n 10 python3 -B controls.py "$work/check_orbits"
/usr/bin/time -p nice -n 10 "$work/check_orbits" 9 ../data/graph9.g6 "$work/orbits.tsv"
nice -n 10 python3 -B readback.py ../data/graph9.g6 "$work/orbits.tsv"
mv "$work/orbits.tsv" orbits.tsv
shasum -a 256 ../data/graph9.g6 check_orbits.cpp controls.py readback.py replay.sh orbits.tsv
