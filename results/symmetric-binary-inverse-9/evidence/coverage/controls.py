"""Compare the C++ checker with a full order-four enumeration and a prior order-eight table."""
import csv
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile

here = pathlib.Path(__file__).resolve().parent
eight = here.parents[2] / "symmetric-binary-inverse-8/evidence"
graph8 = eight / "data/graph8.g6"
checker = pathlib.Path(sys.argv[1]).resolve()


def graph6(n, edges):
    pairs = [(i, j) for j in range(n) for i in range(j)]
    bits = "".join("1" if (i, j) in edges else "0" for i, j in pairs)
    bits += "0" * (-len(bits) % 6)
    return chr(63 + n) + "".join(chr(63 + int(bits[k:k+6], 2)) for k in range(0, len(bits), 6))


def labeled_orbits(n):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    unused = set()
    for flags in itertools.product((False, True), repeat=len(pairs)):
        unused.add(frozenset(p for p, present in zip(pairs, flags) if present))
    classes = []
    while unused:
        graph = min(unused, key=lambda edges: graph6(n, edges))
        orbit = {frozenset(tuple(sorted((perm[i], perm[j]))) for i, j in graph)
                 for perm in itertools.permutations(range(n))}
        unused.difference_update(orbit)
        classes.append(sorted(graph6(n, g) for g in orbit))
    return classes


def run(n, path, output):
    return subprocess.run([checker, str(n), path, output], text=True, capture_output=True)


def table(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    n = 4
    classes = labeled_orbits(n)
    assert len(classes) == 11 and sum(map(len, classes)) == 64
    with tempfile.TemporaryDirectory(dir=here) as temp:
        temp = pathlib.Path(temp)
        input_file, output = temp / "control.g6", temp / "control.tsv"
        rows = [group[-1] for group in classes]
        keys = []
        for pick in (0, -1):
            input_file.write_text("".join(group[pick] + "\n" for group in classes))
            good = run(n, input_file, output)
            assert good.returncode == 0, good.stderr
            records = table(output)
            assert len(classes) == len(records)
            for line, (group, record) in enumerate(zip(classes, records), start=1):
                assert (int(record["line"]), record["graph6"]) == (line, group[pick])
                assert int(record["orbit_size"]) == len(group)
                assert int(record["automorphisms"]) == math.factorial(n) // len(group)
            keys.append([r["canonical_key"] for r in records])
        assert keys[0] == keys[1]
        print("PASS n=4 two differently labeled representative lists match all 64 independent labeled graphs and all 11 orbit/stabilizer sizes.")
        group = next(g for g in classes if len(g) > 1)
        invalid = [
            ("isomorphic duplicate with different graph6", rows + [group[0]], "duplicate canonical key"),
            ("missing representative", rows[1:], "labeled graph count"),
            ("malformed character", rows[:-1] + ['C '], "invalid graph6 character"),
        ]
        for label, bad_rows, expected in invalid:
            input_file.write_text("\n".join(bad_rows) + "\n")
            bad = run(n, input_file, output)
            assert bad.returncode != 0 and expected in bad.stderr, bad
            print(f"PASS rejected {label}: {bad.stderr.strip()}")
        input_file.write_text("B@\n")
        bad = run(3, input_file, output)
        assert bad.returncode != 0 and "nonzero graph6 padding" in bad.stderr
        print("PASS rejected nonzero padding:", bad.stderr.strip())
        good = run(8, graph8, output)
        assert good.returncode == 0, good.stderr
        reference = table(eight / "reference/orbits.tsv")
        records = table(output)
        assert len(records) == len(reference) == 12346
        for record, prior in zip(records, reference):
            for key in ("line", "graph6", "automorphisms", "orbit_size"):
                assert record[key] == prior[key], (key, record, prior)
        print("PASS n=8 matched 12,346 published input lines, automorphism counts and labeled orbit sizes.")
        print(good.stdout.strip())


if __name__ == "__main__":
    main()
