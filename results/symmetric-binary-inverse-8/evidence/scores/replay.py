"""Rebuild the independent score census and write evidence into a fresh directory."""

import argparse
import functools
import gzip
import hashlib
import json
import shutil
import subprocess
import tempfile
from fractions import Fraction
from pathlib import Path


SOURCE = Path(__file__).resolve().parent
INPUT_HASH = "546a249902101c97d3aa590f93e53366854bd0a6f405aa59bdb32d25c57f845a"
PRINTED = (
    "01111000", "10110110", "11100101", "11011001",
    "10011111", "01101011", "01001100", "00111101",
)
IDENTITY = tuple("".join(str(int(i == j)) for j in range(8)) for i in range(8))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 ** 2), b""):
            digest.update(chunk)
    return digest.hexdigest()


def run(args, status=0):
    proc = subprocess.run(args, capture_output=True, text=True)
    require(proc.returncode == status, f"{args}: status {proc.returncode}: {proc.stderr}")
    return (proc.stdout if status == 0 else proc.stderr).strip()


def binary(rows):
    return [[int(x) for x in row] for row in rows]


def cofactor_inverse(rows):
    """Use row expansion of exact integer minors, then divide by the determinant."""
    a = binary(rows)
    indices = tuple(range(8))

    @functools.lru_cache(None)
    def determinant(rs, cs):
        if not rs:
            return 1
        return sum((-1) ** j * determinant(rs[1:], cs[:j] + cs[j + 1:])
                   for j, col in enumerate(cs) if a[rs[0]][col])

    det = determinant(indices, indices)
    if det == 0:
        return 0, []
    deletions = [indices[:i] + indices[i + 1:] for i in indices]
    adj = [[(-1) ** (i + j) * determinant(deletions[j], deletions[i])
            for j in indices] for i in indices]
    return det, adj


def product(left, right):
    return [[sum(a * b for a, b in zip(row, col)) for col in zip(*right)] for row in left]


def verify_inverse(rows, inverse):
    identity = binary(IDENTITY)
    for side, matrix in [("A*inverse", product(binary(rows), inverse)),
                         ("inverse*A", product(inverse, binary(rows)))]:
        for i in range(8):
            for j in range(8):
                require(matrix[i][j] == identity[i][j],
                        f"{side}[{i},{j}] = {matrix[i][j]}, expected {identity[i][j]}")


def witness(checker, rows):
    result = run([checker, "matrix", *rows]).splitlines()
    det, adj = cofactor_inverse(rows)
    require(result[0] == f"det {det}", "signed determinant mismatch")
    record = {"matrix_rows": rows, "determinant": det}
    if det == 0:
        require(len(result) == 1, "singular matrix reported additional arithmetic")
        return record
    h = sum(x * x for row in adj for x in row)
    require(result[1] == f"H {h}", "adjugate squared norm mismatch")
    require(result[2:] == ["adj " + " ".join(map(str, r)) for r in adj], "adjugate mismatch")
    inverse = [[Fraction(value, det) for value in row] for row in adj]
    verify_inverse(rows, inverse)
    record.update(H=h, score=str(Fraction(h, det * det)),
                  inverse=[[str(x) for x in row] for row in inverse],
                  product_A_times_inverse=binary(IDENTITY), product_inverse_times_A=binary(IDENTITY))
    return record


def controls(checker, output):
    def checked(label, rows, expected_det, expected_h):
        record = witness(checker, rows)
        require((record["determinant"], record.get("H")) == (expected_det, expected_h), label)
        return f"{label}: det {expected_det}, H {expected_h}, score {record.get('score')}"

    logs = [checked("identity", IDENTITY, 1, 8)]
    swap = (IDENTITY[1], IDENTITY[0], *IDENTITY[2:])
    logs.append(checked("transposition", swap, -1, 8))
    complete = tuple("".join(str(int(i != j)) for j in range(8)) for i in range(8))
    logs.append(checked("complete, zero diagonal", complete, -7, 344))
    logs.append(checked("zero", ("0" * 8,) * 8, 0, None))
    logs.append(checked("all ones", ("1" * 8,) * 8, 0, None))
    logs.append(checked("rank seven", (*IDENTITY[:7], "0" * 8), 0, None))
    printed = witness(checker, PRINTED)
    require(printed["score"] == "2646", "printed matrix score mismatch")
    (output / "published.json").write_text(json.dumps(printed, indent=2) + "\n")
    logs.append(f"published (8.2): det {printed['determinant']}, H {printed['H']}, score 2646")

    expected_rows = ("11000000", "10000000", "00001000", "00000000",
                     "00100000", "00000000", "00000001", "00000011")
    require(tuple(run([checker, "decode", "G_G??C", "129"]).splitlines()) == expected_rows,
            "graph6 edge positions or diagonal bits are incorrect")
    logs.append("graph6 first, interior, last edge and diagonal endpoints: passed")
    for args, failure in [
        (["matrix", "11000000", *IDENTITY[1:]], "matrix is asymmetric"),
        (["matrix", "20000000", *IDENTITY[1:]], "expected eight binary entries per row"),
        (["decode", "G_G??D", "129"], "nonzero graph6 padding"),
        (["decode", "F?????", "129"], "expected size-8 graph6"),
        (["decode", "G_G??C", "256"], "expected mask 0..255"),
    ]:
        error = run([checker, *args], status=1)
        require(error == failure, error)
        logs.append(f"broken input: exit 1, {error}")

    adj_broken = [[Fraction(x) for x in row] for row in printed["inverse"]]
    adj_broken[0][0] += 1
    try:
        verify_inverse(PRINTED, adj_broken)
    except ValueError as error:
        logs.append(f"altered inverse rejected: {error}")
    else:
        raise AssertionError("accepted the altered inverse")
    (output / "controls.txt").write_text("\n".join(logs) + "\n")
    print("\n".join(logs), flush=True)


def check_stream(path, summary):
    best_num, best_den = 0, 1
    winners = []
    total = singular = 0
    with path.open("rb") as f:
        for line in f:
            position = divmod(total, 256)
            total += 1
            if line == b"S\n":
                singular += 1
                continue
            det, h = map(int, line.split(b","))
            require(det != 0 and h > 0, f"invalid score at {position}")
            den = det * det
            difference = h * best_den - best_num * den
            if difference > 0:
                best_num, best_den = h, den
                winners.clear()
            if difference >= 0:
                winners.append(position)
    best = Fraction(best_num, best_den)
    expected = [
        "graphs 12346", "masks_per_graph 256", f"total {total}", f"singular {singular}",
        f"invertible {total - singular}", f"maximum {best.numerator}/{best.denominator}",
        f"winners {len(winners)}", *(f"winner {g} {m}" for g, m in winners),
    ]
    require(total == 12346 * 256 and summary.splitlines() == expected,
            "stream recount disagrees with census summary")
    return best, winners


def census(checker, graph_file, output, temp):
    score_stream = temp / "scores.txt"
    matrix_stream = temp / "matrices.bin"
    summary = run([checker, "census", graph_file, score_stream, matrix_stream])
    (output / "summary.txt").write_text(summary + "\n")
    best, winners = check_stream(score_stream, summary)
    require(matrix_stream.stat().st_size == 12346 * 256 * 8, "incorrect matrix stream length")
    graphs = graph_file.read_text().splitlines()
    records = []
    with matrix_stream.open("rb") as matrices:
        for graph, mask in winners:
            matrices.seek((graph * 256 + mask) * 8)
            rows = [f"{byte:08b}"[::-1] for byte in matrices.read(8)]
            require(rows == run([checker, "decode", graphs[graph], str(mask)]).splitlines(),
                    "winner matrix bytes differ from graph and mask")
            record = witness(checker, rows)
            require(record["score"] == str(best), "winner fails exact cofactor check")
            records.append(dict(graph_index=graph, graph6=graphs[graph], mask=mask, **record))
    (output / "winners.json").write_text(json.dumps(records, indent=2) + "\n")
    with score_stream.open("rb") as src, (output / "scores.txt.gz").open("wb") as dst:
        with gzip.GzipFile(filename="", mode="wb", compresslevel=6, fileobj=dst, mtime=0) as gz:
            shutil.copyfileobj(src, gz)
    digests = {
        "canonical_uncompressed_score_stream": sha(score_stream),
        "decoded_matrix_stream": sha(matrix_stream),
        "input_graph8.g6": sha(graph_file),
        "score_stream_bytes": score_stream.stat().st_size,
        "matrix_stream_bytes": matrix_stream.stat().st_size,
    }
    (output / "streams.json").write_text(json.dumps(digests, indent=2) + "\n")
    print(summary, json.dumps(digests, indent=2), sep="\n", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("graphs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--controls-only", action="store_true")
    args = parser.parse_args()
    require(sha(args.graphs) == INPUT_HASH, "graph input SHA-256 differs from the assigned input")
    args.output.mkdir(parents=True, exist_ok=False)
    with tempfile.TemporaryDirectory(dir=args.output) as scratch:
        temp = Path(scratch)
        checker = temp / "checker"
        run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-pedantic",
             SOURCE / "check.cpp", "-o", checker])
        controls(checker, args.output)
        if not args.controls_only:
            census(checker, args.graphs, args.output, temp)
    print("PASS", flush=True)


if __name__ == "__main__":
    main()
