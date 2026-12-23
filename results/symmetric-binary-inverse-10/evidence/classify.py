"""Check every winning record exactly and count its labeled copies without graph orbit tables.

usage: classify.py SUMMARY.txt GRAPHS.g6 ORBITS.u32le OUTPUT.json

For each winning graph and mask: rebuild the matrix, invert it with rational elimination, multiply back
on both sides, and recompute the score. Then sort the winners into classes under simultaneous
relabeling (P A P^T) and under independent row and column permutations (P A Q). Class sizes come from
exhaustive backtracking for the permutations that fix the matrix.
"""
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import struct
import sys


def need(ok, message):
    if not ok:
        raise SystemExit("FAIL " + message)


def matrix(graph6, mask):
    n = ord(graph6[0]) - 63
    bits = "".join(format(ord(c) - 63, "06b") for c in graph6[1:])
    a = [[0] * n for _ in range(n)]
    k = 0
    for j in range(n):
        for i in range(j):
            a[i][j] = a[j][i] = int(bits[k])
            k += 1
        a[j][j] = mask >> j & 1
    need("1" not in bits[k:], "graph6 padding")
    return a


def inverse(a):
    n = len(a)
    m = [[Fraction(v) for v in row] + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(a)]
    det = Fraction(1)
    for k in range(n):
        p = next((i for i in range(k, n) if m[i][k]), None)
        need(p is not None, "winner is singular")
        if p != k:
            m[p], m[k] = m[k], m[p]
            det = -det
        pivot = m[k][k]
        det *= pivot
        m[k] = [v / pivot for v in m[k]]
        for i in range(n):
            if i != k and m[i][k]:
                f = m[i][k]
                m[i] = [x - f * y for x, y in zip(m[i], m[k])]
    return det, [row[n:] for row in m]


def product(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def simultaneous(a, b):
    """All permutations p with b[p[i]][p[j]] == a[i][j]."""
    n, found, p = len(a), [], []

    def extend():
        i = len(p)
        if i == n:
            found.append(tuple(p))
            return
        for x in range(n):
            if x not in p and b[x][x] == a[i][i] and all(b[x][p[j]] == a[i][j] for j in range(i)):
                p.append(x)
                extend()
                p.pop()

    extend()
    return found


def independent(a, b):
    """All pairs (p, q) with b[p[i]][q[j]] == a[i][j]. Rows of b must be distinct (b is nonsingular)."""
    n, found = len(a), []
    columns = {tuple(b[i][j] for i in range(n)): j for j in range(n)}
    need(len(columns) == n, "repeated column")
    p = []

    def extend():
        i = len(p)
        if i == n:
            inverse_p = [0] * n
            for k, x in enumerate(p):
                inverse_p[x] = k
            q = [columns.get(tuple(a[inverse_p[x]][j] for x in range(n))) for j in range(n)]
            if None not in q:
                found.append((tuple(p), tuple(q)))
            return
        for x in range(n):
            if x in p:
                continue
            # The multiset of column prefixes must match after adding this row.
            p.append(x)
            if sorted(zip(*(a[k] for k in range(i + 1)))) == sorted(zip(*(b[y] for y in p))):
                extend()
            p.pop()

    extend()
    return found


def symmetric_row_orders(a):
    """Row permutations r for which the matrix with rows a[r[0]], a[r[1]], ... is symmetric."""
    n, found, r = len(a), [], []

    def extend():
        i = len(r)
        if i == n:
            found.append(tuple(r))
            return
        for x in range(n):
            if x not in r and all(a[x][j] == a[r[j]][i] for j in range(i)):
                r.append(x)
                extend()
                r.pop()

    extend()
    return found


def main():
    summary, graph_path, orbit_path, output = map(Path, sys.argv[1:5])
    text = summary.read_text().splitlines()
    fields = dict(l.split() for l in text if not l.startswith("winner"))
    need(fields["complete"] == "yes", "summary is not a complete census")
    records = [l.split() for l in text if l.startswith("winner ")]
    need(len(records) == int(fields["winning_records"]), "winner list is incomplete")
    score, width = Fraction(fields["maximum"]), len(graph_path.open().readline())
    raw, orbits = graph_path.read_bytes(), orbit_path.read_bytes()
    n = int(fields["order"])
    items, weighted = [], 0
    for r in records:
        line, mask, d, h = int(r[2]), int(r[4]), int(r[6]), int(r[8])
        graph6 = raw[(line - 1) * width:line * width - 1].decode()
        a = matrix(graph6, mask)
        det, inv = inverse(a)
        identity = [[int(i == j) for j in range(n)] for i in range(n)]
        need(product(a, inv) == identity == product(inv, a), "inverse product")
        need(all(a[i][j] == a[j][i] and a[i][j] in (0, 1) for i in range(n) for j in range(n)), "not symmetric binary")
        total = sum(v * v for row in inv for v in row)
        need(det == d and total == score == Fraction(h, d * d), "winner score")
        orbit, = struct.unpack_from("<I", orbits, 4 * (line - 1))
        weighted += orbit
        items.append({"line": line, "graph6": graph6, "mask": mask, "determinant": d, "graph_orbit": orbit,
                      "matrix": ["".join(map(str, row)) for row in a], "inverse": [[str(v) for v in row] for row in inv], "a": a})
    classes, counted = [], 0
    for item in items:
        for c in classes:
            maps = simultaneous(item["a"], c["a"])
            if maps:
                c["records"].append({"line": item["line"], "mask": item["mask"], "relabeling_to_representative": maps[0]})
                break
        else:
            fixed = simultaneous(item["a"], item["a"])
            need(math.factorial(n) % len(fixed) == 0, "stabilizer order")
            size = math.factorial(n) // len(fixed)
            counted += size
            classes.append({"a": item["a"], "representative": item["line"], "mask": item["mask"], "stabilizer_size": len(fixed),
                            "labeled_matrices": size, "ones_on_diagonal": sum(item["a"][i][i] for i in range(n)),
                            "records": [{"line": item["line"], "mask": item["mask"], "relabeling_to_representative": list(range(n))}]})
    need(counted == weighted == int(fields["labeled_winners"]), "labeled winner counts differ")
    wide = []
    for c in classes:
        for w in wide:
            if independent(c["a"], w["a"]):
                w["simultaneous_classes"].append(c["representative"])
                break
        else:
            pairs, rows = independent(c["a"], c["a"]), symmetric_row_orders(c["a"])
            need(math.factorial(n) * len(rows) % len(pairs) == 0, "independent class size")
            wide.append({"a": c["a"], "simultaneous_classes": [c["representative"]], "preserving_pairs": len(pairs),
                         "symmetric_row_orders": len(rows), "symmetric_labeled_matrices": math.factorial(n) * len(rows) // len(pairs)})
    need(sum(w["symmetric_labeled_matrices"] for w in wide) == counted, "independent class count")
    deletions = {}
    for item in items:
        for k in range(n):
            keep = [i for i in range(n) if i != k]
            b = [[item["a"][i][j] for j in keep] for i in keep]
            try:
                _, inv = inverse(b)
                value = sum(v * v for row in inv for v in row)
            except SystemExit:
                value = None
            deletions.setdefault(f"{item['line']}:{item['mask']}", []).append(None if value is None else str(value))
    for group in (items, classes, wide):
        for entry in group:
            entry.pop("a")
    result = {"order": n, "score": str(score), "factorial": math.factorial(n), "labeled_winners": counted,
              "weighted_by_graph_orbits": weighted, "winners": items, "simultaneous_classes": classes, "independent_classes": wide,
              "principal_deletion_scores": deletions,
              "input_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (summary, graph_path, orbit_path)}}
    output.write_text(json.dumps(result, indent=1) + "\n")
    print(f"PASS {len(items)} winning records verified by rational inversion, score {score}")
    print(f"PASS labeled winners {counted} from stabilizers = {weighted} from graph orbits; {n}! = {math.factorial(n)}")
    print("simultaneous classes", [(c["representative"], c["stabilizer_size"], c["labeled_matrices"]) for c in classes])
    print("independent classes", [(w["simultaneous_classes"], w["preserving_pairs"], w["symmetric_row_orders"], w["symmetric_labeled_matrices"]) for w in wide])


if __name__ == "__main__":
    main()
