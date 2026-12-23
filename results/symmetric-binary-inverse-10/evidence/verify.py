"""Check the recorded order-ten census, or rebuild and rerun all of it.

usage: verify.py                                       check the recorded files (seconds, standard library only)
       verify.py --full --graphs graph10.g6.gz         rebuild every program and rerun the whole census (needs NumPy)
                 [--threads T]

The conclusion printed at the end is computed from the evidence. Nothing here assumes 10!.
"""
import argparse
from fractions import Fraction
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import classify

HERE = Path(__file__).resolve().parent
NINE = HERE.parent.parent / "symmetric-binary-inverse-9/evidence"
RECORDED = HERE / "recorded"
GRAPH_SHA = "923cabf28082cba3ee296251d23eee21b32056b36cf4952e42958d468357df36"
TABLE_SHA = "d98d446978572a786a17a4dc481548cda481ff86d189d3a1c5d71bb9d21a7958"
# Outputs too large to publish. A full replay must reproduce these SHA-256 values.
LARGE = {"A.invertible.u16le": "c316386e97e7b671f436f9411405b996fc8cb100f1fcec0b642e230a68bcd5c1",
         "graph10.orbit.u32le": "05ffe949ae7234a0b2d6731524833238147447c5895588e0cc3d92234bae64be",
         "graph10.key.u64le": "e5471f11d0b37f8c7cadbcb84fd05302e439b11a5abb2c5cf45a4794085be70d"}
ROWS, PAIRS = 12005168, 45
LABELED = ["labeled_total", "labeled_invertible", "labeled_singular", "labeled_odd_determinant", "labeled_determinant_sum",
           "labeled_determinant_square_sum", "maximum", "labeled_winners"]


def need(ok, message):
    if not ok:
        raise SystemExit("FAIL " + message)


def sha(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for piece in iter(lambda: handle.read(1 << 20), b""):
            digest.update(piece)
    return digest.hexdigest()


def summary(path):
    fields, winners = {}, []
    for line in path.read_text().splitlines():
        key, *rest = line.split()
        if key == "winner":
            winners.append(line)
        else:
            need(key not in fields, "repeated summary field")
            fields[key] = rest[0]
    return fields, winners


def blocks(path):
    return [line.split() for line in path.read_text().splitlines()]


def listed_files():
    """Every published evidence file must match SHA256SUMS, and nothing may be missing from the list."""
    listed = dict(reversed(line.split("  ", 1)) for line in (HERE / "SHA256SUMS").read_text().splitlines())
    present = {p.relative_to(HERE).as_posix() for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts
               and p.name not in ("SHA256SUMS", ".DS_Store")}
    need(present == set(listed), f"files differ from SHA256SUMS: {sorted(present ^ set(listed))}")
    for name, digest in listed.items():
        need(sha(HERE / name) == digest, f"changed file {name}")
    print(f"PASS {len(listed)} evidence files match SHA256SUMS")


def outputs(run, moments, classes):
    """Cross-check the census outputs with each other and with values known without a census."""
    first, winners = summary(run / "A.summary.txt")
    second, others = summary(run / "B.summary.txt")
    a, b = blocks(run / "A.blocks.txt"), blocks(run / "B.blocks.txt")
    need(a == b, "score records differ between methods A and B")
    size = int(first["block_size"])
    need([(int(r[0]), int(r[1])) for r in a] == [(i, 1 + size * i) for i in range(len(a))], "block order")
    need(sum(int(r[2]) for r in a) == ROWS and all(int(r[2]) == size for r in a[:-1]), "blocks do not cover the file")
    root = hashlib.sha256(b"".join(bytes.fromhex(r[4]) for r in a)).hexdigest()
    need(root == first["block_digest_root"] == second["block_digest_root"], "digest root")
    need(winners == others and all(first[k] == second[k] for k in second), "summaries A and B")
    need(first["complete"] == second["complete"] == "yes" and int(first["records"]) == ROWS * 1024, "record count")
    need(int(first["stream_bytes"]) == ROWS * 8192, "stream length")
    need(sum(int(r[3]) for r in a) == int(first["invertible"]), "invertible records")
    need(len(winners) == int(first["winning_records"]), "winner list")
    print(f"PASS methods A and B: matching block digests for {first['records']} records in {len(a)} blocks, root {root}")

    third, _ = summary(run / "C.summary.txt")
    need(third["complete"] == "yes" and int(third["base_graphs"]) == 274668 and int(third["cases"]) == 274668 << 19, "method C scope")
    for name in LABELED:
        need(first[name] == third[name], f"methods A and C differ on {name}")
    print(f"PASS method C: {third['cases']} bordered cases give the same labeled totals, maximum and winner count")

    need(int(first["labeled_total"]) == 1 << 55, "labeled total")
    odd = Fraction(1 << 55)
    for i in range(1, 6):
        odd *= 1 - Fraction(1, 1 << (2 * i - 1))
    need(odd == int(first["labeled_odd_determinant"]), "invertible symmetric matrices over GF(2)")
    exact = dict(line.split() for line in moments.read_text().splitlines())
    for name in ("labeled_determinant_sum", "labeled_determinant_square_sum"):
        need(first[name] == exact[name], name)
    print(f"PASS external values: {odd} odd determinants, exact sums of det and det^2")

    # Rebuild and invert every winner here, then count its relabelings again.
    result = json.loads(classes.read_text())
    need(result["input_sha256"] == {"A.summary.txt": sha(run / "A.summary.txt"), "graph10.g6": GRAPH_SHA,
                                    "graph10.orbit.u32le": LARGE["graph10.orbit.u32le"]}, "classification inputs")
    need(len(result["winners"]) == len(winners), "classified winners")
    score, forms = Fraction(first["maximum"]), {}
    need(result["score"] == str(score), "classification score")
    for item, line in zip(result["winners"], winners):
        word = line.split()
        need([item["line"], item["mask"], item["determinant"]] == [int(word[2]), int(word[4]), int(word[6])], "winner record")
        a10 = classify.matrix(item["graph6"], item["mask"])
        det, inverse = classify.inverse(a10)
        need(int(word[8]) == score * det * det, "winner numerator")
        identity = [[int(i == j) for j in range(10)] for i in range(10)]
        need(classify.product(a10, inverse) == identity == classify.product(inverse, a10), "inverse product")
        need(det == item["determinant"] and sum(v * v for row in inverse for v in row) == score, "winner score")
        need(["".join(map(str, row)) for row in a10] == item["matrix"], "winning matrix")
        need([[str(v) for v in row] for row in inverse] == item["inverse"], "recorded inverse")
        forms[item["line"], item["mask"]] = a10
    counted = 0
    for entry in result["simultaneous_classes"]:
        base = forms[entry["representative"], entry["mask"]]
        need(len(classify.simultaneous(base, base)) == entry["stabilizer_size"], "stabilizer")
        for record in entry["records"]:
            need(classify.simultaneous(forms.pop((record["line"], record["mask"])), base), "class member")
        counted += math.factorial(10) // entry["stabilizer_size"]
    need(not forms and counted == result["labeled_winners"] == int(first["labeled_winners"]), "labeled winner count")
    verdict = "equals" if counted == math.factorial(10) else "DIFFERS FROM"
    print(f"PASS {len(winners)} winning record(s) inverted exactly and counted again from their relabelings")
    print(f"RESULT maximum score {score}, attained by {counted} labeled matrices, which {verdict} 10! = {math.factorial(10)}")
    print(f"RESULT simultaneous classes {len(result['simultaneous_classes'])}, recorded independent classes {len(result['independent_classes'])}")


def coverage(run, graphs, cover):
    """Distinct canonical keys whose orbit sizes fill all labeled graphs, and the weighted counts."""
    import numpy as np
    orbit = np.fromfile(f"{cover}.orbit.u32le", dtype="<u4").astype(np.int64)
    key = np.fromfile(f"{cover}.key.u64le", dtype="<u8")
    need(len(orbit) == len(key) == ROWS, "coverage table length")
    need(len(np.unique(key)) == ROWS and int(key.max()) < 1 << PAIRS, "canonical keys are not distinct")
    need(bool((orbit > 0).all()) and bool((math.factorial(10) % orbit == 0).all()), "orbit sizes")
    need(int(orbit.sum()) == 1 << PAIRS, "orbits do not fill the labeled graphs")
    text = np.fromfile(graphs, dtype=np.uint8).reshape(ROWS, 10)
    need(bool((text[:, 0] == 73).all()) and bool((text[:, 9] == 10).all()), "graph6 framing")
    bits = np.unpackbits(np.arange(64, dtype=np.uint8)[:, None], axis=1).sum(axis=1).astype(np.int64)
    edges = bits[text[:, 1:9] - 63].sum(axis=1)
    key_edges = sum(((key >> np.uint64(s)) & np.uint64(1)).astype(np.int64) for s in range(PAIRS))
    need(bool((edges == key_edges).all()), "keys and graphs have different edge counts")
    print(f"PASS coverage: {ROWS} distinct orbits, {1 << PAIRS} labeled graphs, 1024 diagonals, {1 << 55} labeled matrices")

    first, winners = summary(run / "A.summary.txt")
    size = int(first["block_size"])
    good = np.fromfile(run / "A.invertible.u16le", dtype="<u2").astype(np.int64)
    need(len(good) == ROWS and int(good.max()) <= 1024 and int(good.sum()) == int(first["invertible"]), "per-graph counts")
    rows = blocks(run / "A.blocks.txt")
    need([int(good[i * size:(i + 1) * size].sum()) for i in range(len(rows))] == [int(r[3]) for r in rows], "per-block counts")
    need(int((good * orbit).sum()) == int(first["labeled_invertible"]), "weighted invertible count")
    need(sum(int(orbit[int(w.split()[2]) - 1]) for w in winners) == int(first["labeled_winners"]), "weighted winners")
    print("PASS orbit weights give the labeled invertible count and the labeled winner count")


def full(archive, threads):
    def run(*args, **options):
        sys.stdout.flush()
        subprocess.run([str(x) for x in args], check=True, **options)

    need(sha(NINE / "coverage/orbits.tsv") == TABLE_SHA, "order-nine orbit table")
    with tempfile.TemporaryDirectory(prefix="order-ten-") as name:
        temp = Path(name)
        binary, out, cover, graphs = temp / "bin", temp / "out", temp / "graph10", temp / "graph10.g6"
        out.mkdir()
        with gzip.open(archive, "rb") as source, graphs.open("wb") as target:
            shutil.copyfileobj(source, target, 1 << 20)
        need(sha(graphs) == GRAPH_SHA, "graph list")
        run("sh", HERE / "build.sh", binary)
        run(sys.executable, "-B", HERE / "controls.py", binary, temp / "controls")
        run(binary / "orbits10", "check", 10, graphs, cover, threads)
        orbits = f"{cover}.orbit.u32le"
        run(binary / "primary", 10, graphs, orbits, out / "A", 4096, threads)
        run(binary / "independent", 10, graphs, out / "B", 4096, threads)
        run(binary / "border", 9, NINE / "coverage/orbits.tsv", out / "C", threads)
        with (temp / "moments.txt").open("w") as handle:
            run(binary / "moments", 10, stdout=handle)
        run(sys.executable, "-B", HERE / "classify.py", out / "A.summary.txt", graphs, orbits, temp / "classes.json")
        for item in ("A.summary.txt", "A.blocks.txt", "A.determinants.txt", "B.summary.txt", "B.blocks.txt", "C.summary.txt"):
            need(sha(out / item) == sha(RECORDED / item), f"replay differs from recorded {item}")
        for item in ("moments.txt", "classes.json"):
            need(sha(temp / item) == sha(RECORDED / item), f"replay differs from recorded {item}")
        for item, digest in LARGE.items():
            need(sha((temp if item.startswith("graph10") else out) / item) == digest, f"replay differs from recorded {item}")
        coverage(out, graphs, cover)
        outputs(out, temp / "moments.txt", temp / "classes.json")
        print("PASS full replay matches every recorded output")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--graphs", type=Path, help="McKay's graph10.g6.gz")
    parser.add_argument("--threads", type=int, default=5)
    options = parser.parse_args()
    listed_files()
    if options.full:
        need(options.graphs is not None and options.graphs.is_file(), "--full needs --graphs graph10.g6.gz")
        full(options.graphs, options.threads)
    else:
        outputs(RECORDED, RECORDED / "moments.txt", RECORDED / "classes.json")
