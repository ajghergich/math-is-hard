"""Reproduce the order-eight census from the graph data or audit its saved records."""

import argparse
import csv
from fractions import Fraction
import gzip
import hashlib
from itertools import permutations
import json
from math import factorial
from pathlib import Path
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
REFERENCE = HERE / "reference"
GRAPHS = HERE / "data/graph8.g6"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_text(encoding="ascii"))


def verify_manifest():
    for line in (HERE / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        expected, name = line.split("  ", 1)
        observed = hashlib.sha256((HERE / name).read_bytes()).hexdigest()
        require(observed == expected, f"SHA-256 mismatch for {name}")


def python(script, *args, **options):
    return subprocess.run([sys.executable, "-B", HERE / script, *args], check=True, **options)


def regenerate(work):
    # Run the three computations sequentially. Each reads the original graph file.
    print("Checking graph orbits and coverage controls...", flush=True)
    python("coverage/test_controls.py")
    result = python("coverage/check_coverage.py", "8", GRAPHS, "--orbits", work / "orbits.tsv",
                    stdout=subprocess.PIPE)
    require(result.stdout == (REFERENCE / "coverage.txt").read_bytes(), "coverage report differs")
    require((work / "orbits.tsv").read_bytes() == (REFERENCE / "orbits.tsv").read_bytes(),
            "orbit table differs")
    print(result.stdout.decode("ascii"), end="", flush=True)

    print("Computing all scores by determinant derivatives...", flush=True)
    python("primary/census.py", "controls")
    python("primary/census.py", "run", GRAPHS, work / "primary")
    require(read_json(work / "primary/summary.json") == read_json(REFERENCE / "primary.json"),
            "primary result differs")

    print("Computing all scores by modular elimination...", flush=True)
    python("scores/replay.py", GRAPHS, work / "independent")
    for name, saved in [("streams.json", "streams.json"), ("winners.json", "winners.json"),
                        ("published.json", "graham-sloane.json")]:
        require(read_json(work / "independent" / name) == read_json(REFERENCE / saved),
                f"independent {name} differs")
    with gzip.open(work / "primary/scores.txt.gz", "rb") as first, \
         gzip.open(work / "independent/scores.txt.gz", "rb") as second, \
         gzip.open(REFERENCE / "scores.txt.gz", "rb") as saved:
        position = 0
        while True:
            data = saved.read(1 << 20)
            require(first.read(1 << 20) == data == second.read(1 << 20),
                    f"score streams differ in chunk at byte {position}")
            position += len(data)
            if not data:
                break
    print(f"Both score streams match all {position} archived bytes.", flush=True)


def verify_witness(witness, expected):
    rows = witness["matrix_rows"]
    require(len(rows) == 8 and all(len(row) == 8 and set(row) <= {"0", "1"} for row in rows),
            "invalid binary witness")
    matrix = [[int(x) for x in row] for row in rows]
    require(matrix == list(map(list, zip(*matrix))), "asymmetric witness")
    inverse = [[Fraction(x) for x in row] for row in witness["inverse"]]
    require(len(inverse) == 8 and all(len(row) == 8 for row in inverse), "invalid inverse dimensions")
    for left, right in ((matrix, inverse), (inverse, matrix)):
        for i in range(8):
            for j in range(8):
                require(sum(left[i][k] * right[k][j] for k in range(8)) == (i == j),
                        f"inverse product failed at ({i},{j})")
    require(sum(x*x for row in inverse for x in row) == Fraction(witness["score"]) == expected,
            "inverse score mismatch")


def decode_row_masks(masks):
    require(isinstance(masks, list) and len(masks) == 8, "expected eight row masks")
    rows = []
    for i, mask in enumerate(masks):
        require(type(mask) is int and 0 <= mask < 256, f"row {i}: expected an integer mask in 0..255")
        rows.append("".join(str((mask >> j) & 1) for j in range(8)))
    require(all(rows[i][j] == rows[j][i] for i in range(8) for j in range(i)),
            "row masks describe an asymmetric matrix")
    return rows


def permute(rows, order):
    return ["".join(rows[i][j] for j in order) for i in order]


def audit():
    """Count singular cases, bound every score and identify the maximizing class."""
    metadata = read_json(REFERENCE / "streams.json")
    coverage = dict(line.split("=", 1) for line in (REFERENCE / "coverage.txt").read_text().splitlines())
    require(coverage["ordered_matrix_stream_sha256"] == metadata["decoded_matrix_stream"],
            "decoded matrices differ between graph coverage and scoring")
    require(hashlib.sha256(GRAPHS.read_bytes()).hexdigest() == metadata["input_graph8.g6"],
            "graph input digest mismatch")
    graphs = GRAPHS.read_text(encoding="ascii").splitlines()
    with (REFERENCE / "orbits.tsv").open(encoding="ascii") as source:
        orbits = list(csv.DictReader(source, delimiter="\t"))
    require(len(graphs) == 12346 and [r["graph6"] for r in orbits] == graphs, "graph order or count")
    require(len({r["canonical"] for r in orbits}) == len(graphs), "duplicate graph key")
    digest = hashlib.sha256()
    singular = labeled_singular = labeled_invertible = labeled_winners = 0
    winners = []
    with gzip.open(REFERENCE / "scores.txt.gz", "rb") as stream:
        for graph_index, orbit in enumerate(orbits):
            weight = int(orbit["orbit_size"])
            require(weight > 0 and weight * int(orbit["automorphisms"]) == factorial(8),
                    f"orbit-stabilizer mismatch on graph {graph_index}")
            for mask in range(256):
                line = stream.readline()
                digest.update(line)
                if line == b"S\n":
                    singular += 1
                    labeled_singular += weight
                    continue
                if not line:
                    raise ValueError(f"score stream ended at graph {graph_index}, mask {mask}")
                det, h = map(int, line.split(b","))
                require(det != 0 and 0 < h <= 2670*det*det,
                        f"invalid score or upper bound at graph {graph_index}, mask {mask}")
                if h == 2670*det*det:
                    winners.append((graph_index, mask))
                    labeled_winners += weight
                labeled_invertible += weight
        require(stream.read(1) == b"", "score stream has extra records")
    require(digest.hexdigest() == metadata["canonical_uncompressed_score_stream"], "score digest mismatch")
    require(singular == 1152662 and labeled_singular == 18748545824 and labeled_invertible == 49970930912,
            "singular or labeled counts differ")
    require(labeled_singular + labeled_invertible == 2**36, "incorrect labeled total")
    require(winners == [(7199, 15), (7199, 23)] and graphs[7199] == "GCRdrs", "winning pairs differ")
    records = read_json(REFERENCE / "winners.json")
    require(winners == [(w["graph_index"], w["mask"]) for w in records], "winner certificates differ")
    for w in records:
        verify_witness(w, 2670)
    verify_witness(read_json(REFERENCE / "graham-sloane.json"), 2646)

    first, second = (w["matrix_rows"] for w in records)
    require(permute(first, [1, 0, 2, 4, 3, 5, 7, 6]) == second, "winning mask permutation failed")
    stabilizer = sum(permute(first, p) == first for p in permutations(range(8)))
    require(stabilizer == 1 and labeled_winners == factorial(8) // stabilizer, "winner orbit size differs")
    mahajan = decode_row_masks(read_json(HERE / "data/mahajan-row-masks.json"))
    require(permute(mahajan, [0, 6, 7, 4, 1, 5, 3, 2]) == first, "Mahajan witness permutation failed")

    total = len(graphs) * 256
    print(f"Graph/mask pairs: {total}, singular {singular}, invertible {total-singular}")
    print(f"Labeled matrices: {2**36}, singular {labeled_singular}, invertible {labeled_invertible}")
    print(f"Maximum 2670. Winning pairs (zero-based): {winners}")
    print(f"One class, stabilizer {stabilizer}, labeled winners {labeled_winners}")
    print("Graham-Sloane (8.2): 2646. Mahajan witness: 2670, equivalent to mask 15.")
    print(f"Uncompressed score SHA-256: {digest.hexdigest()}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--saved-only", action="store_true", help="audit the existing score and orbit records")
    args = parser.parse_args()
    verify_manifest()
    if not args.saved_only:
        with tempfile.TemporaryDirectory(prefix="symmetric-eight-") as directory:
            regenerate(Path(directory))
    audit()
    print("PASS saved evidence audit" if args.saved_only else "PASS full census reproduction")
