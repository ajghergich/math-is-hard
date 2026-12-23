"""Run every order-ten program at orders 1 to 9 and on damaged inputs.

usage: controls.py BIN_DIR WORK_DIR

Expected maxima and counts for orders 1 to 9 come from the published census records. A direct
enumeration of all labeled matrices with integer cofactors, sharing no code with the C++ programs,
checks orders 1 to 5 completely. At most three single-threaded jobs run at once.
"""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import csv
import hashlib
import itertools
import math
from pathlib import Path
import struct
import subprocess
import sys

HERE = Path(__file__).resolve().parent
NINE = HERE.parent.parent / "symmetric-binary-inverse-9/evidence"
BIN, WORK = (Path(p).resolve() for p in sys.argv[1:3])
MAXIMA = {1: 1, 2: 3, 3: 7, 4: 16, 5: 46, 6: 138, 7: 624, 8: 2670, 9: 16843}
GRAPHS = {1: 1, 2: 2, 3: 4, 4: 11, 5: 34, 6: 156, 7: 1044, 8: 12346, 9: 274668}
NINE_STREAM = "8f867a4820183885d945b1787d17d19e3f87828d66094dce182c2dc58bd92366"


def need(ok, message):
    if not ok:
        raise SystemExit("FAIL " + message)


def run(*args, ok=True):
    done = subprocess.run([str(a) for a in args], text=True, capture_output=True)
    if ok:
        need(done.returncode == 0, f"{args}: {done.stderr}")
    return done


def summary(prefix):
    fields, winners = {}, []
    for line in Path(f"{prefix}.summary.txt").read_text().splitlines():
        key, *rest = line.split()
        if key == "winner":
            winners.append(rest)
        else:
            fields[key] = rest[0]
    return fields, winners


def det(rows):
    if not rows:
        return 1
    return sum((-1) ** j * v * det([r[:j] + r[j + 1:] for r in rows[1:]]) for j, v in enumerate(rows[0]) if v)


def brute(n):
    cells = [(i, j) for i in range(n) for j in range(i, n)]
    best, count, good, odd, first, second = Fraction(0), 0, 0, 0, 0, 0
    for bits in itertools.product((0, 1), repeat=len(cells)):
        a = [[0] * n for _ in range(n)]
        for (i, j), b in zip(cells, bits):
            a[i][j] = a[j][i] = b
        d = det(a)
        first, second, odd = first + d, second + d * d, odd + d % 2
        if not d:
            continue
        good += 1
        h = sum(det([r[:j] + r[j + 1:] for k, r in enumerate(a) if k != i]) ** 2 for i in range(n) for j in range(n))
        score = Fraction(h, d * d)
        if score > best:
            best, count = score, 0
        count += score == best
    return best, count, good, odd, first, second


def odd_formula(n):
    value = Fraction(2) ** (n * (n + 1) // 2)
    for i in range(1, (n + 1) // 2 + 1):
        value *= 1 - Fraction(1, 2 ** (2 * i - 1))
    return int(value)


def order(n):
    graphs = NINE / "data/graph9.g6" if n == 9 else WORK / f"g{n}.g6"
    prefix = WORK / f"n{n}"
    need(len(graphs.read_text().split()) == GRAPHS[n], f"graph count at order {n}")
    run(BIN / "orbits10", "check", n, graphs, prefix, 1)
    table = WORK / f"n{n}.orbits.tsv"
    run(BIN / "check_orbits9", n, graphs, table)
    with table.open() as handle:
        old = list(csv.DictReader(handle, delimiter="\t"))
    new = [v for v, in struct.iter_unpack("<I", Path(f"{prefix}.orbit.u32le").read_bytes())]
    need([int(r["orbit_size"]) for r in old] == new, f"orbit programs differ at order {n}")
    block = GRAPHS[n] if n == 9 else 7
    run(BIN / "primary", n, graphs, f"{prefix}.orbit.u32le", f"{prefix}.A", block, 1)
    run(BIN / "independent", n, graphs, f"{prefix}.B", block, 1)
    need(Path(f"{prefix}.A.blocks.txt").read_bytes() == Path(f"{prefix}.B.blocks.txt").read_bytes(), f"A and B differ at {n}")
    a, wa = summary(f"{prefix}.A")
    b, wb = summary(f"{prefix}.B")
    need(wa == wb and all(a[k] == b[k] for k in b), f"A and B summaries differ at {n}")
    need(a["maximum"] == f"{MAXIMA[n]}/1" and int(a["labeled_winners"]) == math.factorial(n), f"known maximum at {n}")
    need(int(a["labeled_total"]) == 2 ** (n * (n + 1) // 2), f"coverage at {n}")
    need(int(a["labeled_odd_determinant"]) == odd_formula(n), f"GF(2) count at {n}")
    exact = dict(l.split() for l in run(BIN / "moments", n).stdout.splitlines())
    for key in ("labeled_determinant_sum", "labeled_determinant_square_sum"):
        need(a[key] == exact[key], f"{key} at {n}")
    return n, a


def border(n):
    run(BIN / "border", n - 1, WORK / f"n{n - 1}.orbits.tsv", WORK / f"n{n}.C", 1)
    return n, summary(WORK / f"n{n}.C")[0]


def reject(name, text, *args):
    done = run(*args, ok=False)
    need(done.returncode == 1 and text in done.stderr, f"damaged input accepted ({name}): {done.stderr}")
    print(f"PASS rejected {name}: {done.stderr.strip()}")


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    (WORK / "g1.g6").write_text("@\n")
    for n in range(2, 9):
        run(BIN / "orbits10", "extend", n, WORK / f"g{n - 1}.g6", WORK / f"g{n}.g6")
    with ThreadPoolExecutor(3) as pool:
        first = dict(pool.map(order, range(9, 0, -1)))
        third = dict(pool.map(border, range(9, 1, -1)))
        direct = dict(zip(range(1, 6), pool.map(brute, range(1, 6))))
    shared = ["labeled_total", "labeled_invertible", "labeled_singular", "labeled_odd_determinant", "labeled_determinant_sum",
              "labeled_determinant_square_sum", "maximum", "labeled_winners"]
    for n in range(2, 10):
        need(all(first[n][k] == third[n][k] for k in shared), f"A and C differ at order {n}")
    for n, (best, count, good, odd, m1, m2) in direct.items():
        a = first[n]
        need((Fraction(a["maximum"]), int(a["labeled_winners"]), int(a["labeled_invertible"]), int(a["labeled_odd_determinant"]),
              int(a["labeled_determinant_sum"]), int(a["labeled_determinant_square_sum"])) == (best, count, good, odd, m1, m2),
             f"direct enumeration at {n}")
    for n in range(1, 10):
        a = first[n]
        print(f"PASS order {n}: maximum {a['maximum']} labeled_winners {a['labeled_winners']} labeled_invertible "
              f"{a['labeled_invertible']} of {a['labeled_total']}")
    need((WORK / "n9.A.blocks.txt").read_text().split()[4] == NINE_STREAM, "published order-nine stream hash")
    need(first[9]["labeled_invertible"] == "27618771417328", "published order-nine invertible count")
    counts = (WORK / "n9.A.invertible.u16le").read_bytes()
    need(counts == (NINE / "primary-invertible.u16le").read_bytes(), "published order-nine per-graph counts")
    print("PASS order 9 stream hash, per-graph counts and labeled invertible count equal the published record")
    print("PASS direct enumeration of every labeled matrix at orders 1 to 5; methods A, B, C agree at orders 2 to 9")

    # Damaged inputs. Row 500 of the order-seven list is replaced, dropped, or altered.
    rows = (WORK / "g7.g6").read_text().split()
    bad = WORK / "bad.g6"

    def damaged(new):
        bad.write_text("\n".join(new) + "\n")
        return bad

    orbit_check = (BIN / "orbits10", "check", 7, bad, WORK / "bad", 1)
    damaged(rows[:499] + [rows[498]] + rows[500:])
    reject("repeated graph", "duplicate canonical key", *orbit_check)
    damaged(rows[:499] + rows[500:])
    reject("missing graph", "labeled graph count", *orbit_check)
    damaged(rows[:499] + [rows[499][:-1] + chr(ord(rows[499][-1]) + 1)] + rows[500:])
    reject("nonzero padding", "padding", *orbit_check)
    damaged(rows[:499] + [" " + rows[499][1:]] + rows[500:])
    reject("wrong header", "graph6 order", *orbit_check)
    bad.write_text("\n".join(rows))
    reject("missing final newline", "whole number of records", *orbit_check)
    table = (WORK / "n7.orbits.tsv").read_text().splitlines()
    (WORK / "bad.tsv").write_text("\n".join(table[:500] + table[501:]) + "\n")
    reject("orbit table with a missing row", "orbit table arithmetic", BIN / "border", 7, WORK / "bad.tsv", WORK / "bad", 1)
    # One changed edge must change exactly its own block digest.
    digit = ord(rows[499][1]) - 63
    damaged(rows[:499] + [rows[499][0] + chr(63 + (digit ^ 32)) + rows[499][2:]] + rows[500:])
    run(BIN / "independent", 7, bad, WORK / "bad", 7, 1)
    before, after = ((WORK / f).read_text().splitlines() for f in ("n7.B.blocks.txt", "bad.blocks.txt"))
    need([i for i, (x, y) in enumerate(zip(before, after)) if x != y] == [499 // 7], "digest does not localize one changed edge")
    print("PASS one changed edge changes exactly one block digest")
    script = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    print("controls.py sha256", script)


if __name__ == "__main__":
    main()
