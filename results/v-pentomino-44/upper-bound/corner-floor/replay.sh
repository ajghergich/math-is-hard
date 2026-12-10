#!/bin/sh
set -eu

here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
tmp=$(mktemp -d "${TMPDIR:-/tmp}/vpent44-corner.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
trap 'exit 1' HUP INT TERM

checker_revision=2e3b2dc0ecf938addbd779d42877b6ed69d9a985
if [ "$#" -eq 0 ]; then
    curl -fsSL "https://raw.githubusercontent.com/marijnheule/drat-trim/$checker_revision/drat-trim.c" -o "$tmp/drat-trim.c"
elif [ "$#" -eq 1 ]; then
    cp "$1" "$tmp/drat-trim.c"
else
    echo "Usage: sh replay.sh [path-to-pinned-drat-trim.c]" >&2
    exit 2
fi

python3 - "$here" "$tmp" <<'PY'
from hashlib import sha256
from pathlib import Path
from sys import argv

here, tmp = map(Path, argv[1:])
identities = {
    here / "cc-9-1.cnf": "efe45419b216ef3f22bfb49ab62f0b3ad49bbddd402ce172ccb9f7673c0c1140",
    here / "cc-9-1.drat": "6fd4360e3463d98456f72c9480e398e4e554139013196aba55ce42e51c885db8",
    tmp / "drat-trim.c": "d834b649f437e091597f5347f259b9f681087f89ca0844d0cee250a1a1a0c2ee",
}
for path, expected in identities.items():
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise SystemExit(f"SHA-256 mismatch for {path.name}")
print("PASS: original input, original proof, and pinned checker hashes")
PY

python3 "$here/check-input.py"
${CC:-cc} -O2 "$tmp/drat-trim.c" -o "$tmp/drat-trim"
"$tmp/drat-trim" "$here/cc-9-1.cnf" "$here/cc-9-1.drat" -I > "$tmp/check.log"
tr -d '\015' < "$tmp/check.log" | awk '
    $0 == "s VERIFIED" {ok++; print}
    /^s / {statuses++}
    END {exit !(ok == 1 && statuses == 1)}
'
printf '0\n' > "$tmp/damaged.drat"
bad_exit=0
"$tmp/drat-trim" "$here/cc-9-1.cnf" "$tmp/damaged.drat" -I > "$tmp/bad.log" || bad_exit=$?
test "$bad_exit" -eq 1
tr -d '\015' < "$tmp/bad.log" | grep -Fx 's NOT VERIFIED'
echo "PASS: damaged proof rejected (exit $bad_exit)"
