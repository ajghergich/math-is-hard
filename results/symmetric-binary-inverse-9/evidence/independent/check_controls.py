"""Check the score implementation against public order-eight records and integer minors."""
import gzip
import hashlib
import struct
import sys
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[2] / "symmetric-binary-inverse-8/evidence"
CHECKER = Path(sys.argv[1]).resolve() if len(sys.argv) == 2 else HERE / "census"
INPUT = HERE.parent / "data/graph9.g6"
RECORD = struct.Struct("<iI")


def require(test, message):
    if not test:
        raise RuntimeError(message)


def exact_determinant(rows):
    """Compute det by division-free expansion, with memoized column subsets."""
    from functools import cache

    @cache
    def expansion(cols):
        i = len(rows) - len(cols)
        if not cols:
            return 1
        return sum((-1)**k * expansion(cols[:k] + cols[k+1:])
                   for k, j in enumerate(cols) if rows[i][j])

    return expansion(tuple(range(len(rows))))


def cofactor_score(text, mask):
    bits = "".join(format(c - 63, "06b") for c in text[1:])
    rows = [[0] * 9 for _ in range(9)]
    for bit, (i, j) in zip(bits, ((i, j) for j in range(9) for i in range(j))):
        rows[i][j] = rows[j][i] = int(bit)
    for i in range(9):
        rows[i][i] = (mask >> i) & 1
    d = exact_determinant(rows)
    if not d:
        return 0, 0
    h = sum(exact_determinant([row[:j] + row[j+1:] for row in rows[:i] + rows[i+1:]]) ** 2
            for i in range(9) for j in range(9))
    return d, h


def raw(graph_lines):
    run = subprocess.run([CHECKER, "--records"], input=b"\n".join(graph_lines)+b"\n",
                         stdout=subprocess.PIPE, check=True)
    return list(RECORD.iter_unpack(run.stdout))


def check_order_eight():
    eight = (ARCHIVE / "data/graph8.g6").read_bytes()
    table = ARCHIVE / "reference/scores.txt.gz"
    require(hashlib.sha256(eight).hexdigest() ==
            "546a249902101c97d3aa590f93e53366854bd0a6f405aa59bdb32d25c57f845a", "graph8 hash")
    require(hashlib.sha256(table.read_bytes()).hexdigest() ==
            "162383bc87130a8a2e77c60a57bd3b713b9661dbb2b77e9a424ea4dc8f41c437", "scores hash")
    records = invertible = 0
    graphs = eight.splitlines()
    require(len(graphs)==12346, "graph8 count")
    with gzip.open(table, "rb") as f:
        for start in range(0, len(graphs), 128):
            padded = [b"H" + graph[1:] + b"?" for graph in graphs[start:start+128]]
            got = raw(padded)
            require(len(got)==512*len(padded), "padded record count")
            for k, graph in enumerate(padded):
                block = got[512*k:512*(k+1)]
                for m, entry in enumerate(block[:256]):
                    if entry != (0, 0):
                        raise AssertionError(f"zero-row padding: line {start+k+1} mask {m} got {entry}")
                for m, entry in enumerate(block[256:]):
                    row = next(f)
                    expect = (0, 0)
                    if row != b"S\n":
                        d, h = map(int, row.split(b","))
                        expect = (d, h + d*d)
                        invertible += 1
                    if expect != entry:
                        raise AssertionError(f"identity padding: line {start+k+1} mask {256+m} "
                                             f"got {entry}, expected {expect}")
                    records += 1
        require(not f.read(1), "trailing order-eight scores")
    print(f"PASS {records} order-eight scores under identity padding ({invertible} invertible)")
    print(f"PASS {records} singular zero-row paddings")


def check_nine():
    lines = INPUT.read_bytes().splitlines()
    for i, masks in [(0,[511]), (748,[127,128]), (100000,[24,85,401]),
                     (200000,[381]), (261030,[63,207,62,206]), (274667,[511,16])]:
        calculated = raw([lines[i]])
        for mask in masks:
            slow = cofactor_score(lines[i], mask)
            require(slow==calculated[mask], f"minor mismatch on line {i+1} mask {mask}")
            if i==261030:
                print(f"integer-minor control: line {i+1} mask {mask} det {slow[0]} H {slow[1]}")
    print("PASS 13 order-nine records by expansion of integer minors")


def reject_changes():
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        path = Path(tmp) / "altered.g6"
        altered = bytearray(INPUT.read_bytes())
        altered[1] ^= 1
        path.write_bytes(altered)
        proc = subprocess.run([CHECKER, path], capture_output=True)
        require(proc.returncode==1 and b"input SHA-256 mismatch" in proc.stderr,
                f"damaged input got status {proc.returncode}")
        print(f"PASS changed input: exit {proc.returncode}, {proc.stderr.decode().strip()}")
    proc = subprocess.run([CHECKER,"--records"], input=b"H~\n", capture_output=True)
    require(proc.returncode==1 and b"expected H and six graph6 digits" in proc.stderr, "malformed graph")
    print(f"PASS malformed graph: exit {proc.returncode}, {proc.stderr.decode().strip()}")


if __name__ == "__main__":
    subprocess.run([CHECKER, "--controls"], check=True)
    check_nine()
    reject_changes()
    check_order_eight()
