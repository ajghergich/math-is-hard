#!/bin/sh
# Build every program, one at a time, into the directory given as the only argument.
set -eu
bin=$1
cd "$(dirname "$0")"
nine=../../symmetric-binary-inverse-9/evidence
mkdir -p "$bin"
build() { c++ -std=c++20 -O3 -Wall -Wextra -Wno-deprecated-declarations "$1" -o "$bin/$2"; }
build primary.cpp primary
build independent.cpp independent
build border.cpp border
build coverage/orbits10.cpp orbits10
build moments.cpp moments
c++ -std=c++17 -O2 "$nine/coverage/check_orbits.cpp" -o "$bin/check_orbits9"
