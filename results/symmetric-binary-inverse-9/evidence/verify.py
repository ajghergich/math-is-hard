"""Verify the recorded result, optionally rebuilding both complete score streams."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from fractions import Fraction
import math
import struct
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
GRAPH = HERE / "data/graph9.g6"
ORBITS = HERE / "coverage/orbits.tsv"
PRIMARY = HERE / "primary-summary.txt"
INDEPENDENT = HERE / "independent/full.txt"
COUNTS = HERE / "primary-invertible.u16le"
CLASSES = HERE / "classification/classes.json"
PY = [sys.executable, "-B"]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_summary(path):
    fields, winners = {}, []
    for line in path.read_text().splitlines():
        key, *values = line.split()
        if key == "winner":
            if values[0] == "line":
                require(len(values) == 8 and values[2::2] == ["mask", "determinant", "H"], "invalid winning record")
                winners.append((int(values[1]), int(values[3])))
                require(Fraction(int(values[7]), int(values[5])**2) == Fraction(fields["maximum"]), "winner score")
            else:
                require(len(values) == 2, "invalid primary winning record")
                winners.append(tuple(map(int, values)))
        else:
            require(len(values) == 1 and key not in fields, "invalid summary")
            fields[key] = values[0]
    require(len(winners) == len(set(winners)), "duplicate winning record")
    return fields, winners


def quick():
    first, winners = parse_summary(PRIMARY)
    second, other = parse_summary(INDEPENDENT)
    for key in ("maximum", "stream_bytes", "stream_sha256", "input_sha256", "invertible", "singular", "graphs"):
        require(first[key] == second[key], f"scoring methods differ on {key}")
    require(first["input_sha256"] == sha(GRAPH), "graph hash")
    require(first["stream_sha256"] == "8f867a4820183885d945b1787d17d19e3f87828d66094dce182c2dc58bd92366", "score hash")
    require(winners == other and len(winners) == int(first["winners"]) == int(second["winning_records"]), "winner lists")
    require(512*int(first["graphs"]) == int(first["total"]) == int(second["records"]) == int(first["stream_bytes"])//8,
            "number of scores")
    iso = json.loads(CLASSES.read_text())
    refs = {"graph6": GRAPH, "winners": PRIMARY, "coverage": ORBITS}
    require(iso["input_sha256"] == {k: sha(path) for k, path in refs.items()}, "classification input hashes")
    require(sha(COUNTS) == "0e34bc01953603f6fd5579bbb8e318d3ef3e0816880c15e2e4dc905a033ea5bd", "per-graph count hash")
    counts = [v for v, in struct.iter_unpack("<H", COUNTS.read_bytes())]
    graphs = GRAPH.read_text().splitlines()
    require(len(counts) == len(graphs) == int(first["graphs"]), "number of graphs")
    require(sum(counts) == int(first["invertible"]) and len(counts)*512 - sum(counts) == int(first["singular"]), "invertible counts")
    weights = []
    with ORBITS.open() as f:
        for line, row in enumerate(csv.DictReader(f, delimiter="\t"), 1):
            require(int(row["line"]) == line and row["graph6"] == graphs[line-1], "orbit rows out of order")
            weight = int(row["orbit_size"])
            require(weight*int(row["automorphisms"]) == math.factorial(9), "invalid graph stabilizer")
            weights.append(weight)
    require(len(weights) == len(counts) and sum(weights) == 2**36 and max(counts) <= 512, "graph coverage")
    labeled_invertible = sum(weight*good for weight, good in zip(weights, counts))
    labeled_winners = sum(weights[line-1] for line, mask in winners)
    require(Fraction(first["maximum"]) == Fraction(iso["score"]) == 16843, "score")
    require(labeled_winners == iso["weighted_labeled_count"] == math.factorial(9), "labeled winners")
    sim, = iso["simultaneous_classes"]
    ind, = iso["independent_classes"]
    require(sim["stabilizer_size"] == 1 and sim["orbit_size"] == labeled_winners, "simultaneous class")
    require(ind["preserving_pair_count"] == ind["symmetric_row_order_count"] == 1 and
            ind["symmetric_labeled_matrices"] == labeled_winners, "independent class")
    print("labeled_total", 2**45, "labeled_invertible", labeled_invertible, "labeled_singular", 2**45-labeled_invertible)
    print("PASS ninth term", labeled_winners, "maximum", iso["score"], "simultaneous classes 1, independent classes 1", flush=True)


def run(args, **kwargs):
    return subprocess.run([str(a) for a in args], check=True, **kwargs)


def full_replay(temp):
    orbit_check = temp / "check_orbits"
    orbit_file = temp / "orbits.tsv"
    run(["c++", "-std=c++17", "-O2", HERE/"coverage/check_orbits.cpp", "-o", orbit_check])
    run([*PY, HERE/"coverage/controls.py", orbit_check])
    run([orbit_check, "9", GRAPH, orbit_file])
    run([*PY, HERE/"coverage/readback.py", GRAPH, orbit_file])
    require(sha(orbit_file) == sha(ORBITS), "coverage replay")
    run([*PY, HERE/"run_primary.py", "--output-dir", temp])
    require(sha(temp/PRIMARY.name) == sha(PRIMARY) and sha(temp/COUNTS.name) == sha(COUNTS), "primary replay")
    checker = temp / "independent"
    run(["c++", "-std=c++20", "-O3", "-Wno-deprecated-declarations", HERE/"independent/census.cpp", "-o", checker])
    run([checker, "--controls"])
    run([*PY, HERE/"independent/check_controls.py", checker])
    replay = temp / "independent-full.txt"
    with replay.open("w") as out:
        run([checker, GRAPH], stdout=out)
    recorded, winners = parse_summary(INDEPENDENT)
    rebuilt, other = parse_summary(replay)
    del recorded["elapsed_seconds"], rebuilt["elapsed_seconds"]
    require(recorded == rebuilt and winners == other, "independent score replay")
    run([*PY, HERE/"classification/classify.py", "--self-test"])
    result = temp / "classes.json"
    run([*PY, HERE/"classification/classify.py", "--graphs", GRAPH, "--coverage", orbit_file,
         "--winners", temp/PRIMARY.name, "--score", "16843", "--output", result])
    require(sha(result) == sha(CLASSES), "winner classification replay")
    print("PASS complete score streams, graph coverage, labeled count and both winner classifications")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    quick()
    if args.full:
        with tempfile.TemporaryDirectory(prefix="a351984-n9-replay-") as scratch:
            full_replay(Path(scratch))
