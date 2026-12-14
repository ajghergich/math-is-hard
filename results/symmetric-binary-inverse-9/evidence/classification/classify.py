"""Check the scores and permutation classes of the supplied winning matrices."""

import argparse
import csv
import hashlib
import itertools
import json
import math
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path


HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def decode(code):
    """Read graph6 edges one column at a time, with the highest bit first."""
    n = ord(code[0]) - 63
    require(1 <= n <= 62, "Unsupported graph6 order")
    bits = "".join(format(ord(c) - 63, "06b") for c in code[1:])
    edge_count = n * (n - 1) // 2
    require(all(63 <= ord(c) <= 126 for c in code) and
            len(bits) == 6 * ((edge_count + 5) // 6) and
            "1" not in bits[edge_count:], "Invalid graph6 data or padding")
    a = [[0] * n for _ in range(n)]
    for k, (j, i) in enumerate((j, i) for j in range(n) for i in range(j)):
        a[i][j] = a[j][i] = int(bits[k])
    return tuple(map(tuple, a))


def with_diagonal(graph, mask):
    require(0 <= mask < 1 << len(graph), "Diagonal mask outside range")
    return tuple(tuple((mask >> i) & 1 if i == j else x for j, x in enumerate(row))
                 for i, row in enumerate(graph))


def determinant(a):
    """Expand by the first remaining row, caching by remaining columns."""
    @lru_cache(None)
    def expand(cols):
        if not cols:
            return 1
        i = len(a) - len(cols)
        return sum((-1)**k * a[i][j] * expand(cols[:k] + cols[k + 1:])
                   for k, j in enumerate(cols) if a[i][j])

    return expand(tuple(range(len(a))))


def inverse(a):
    """Gauss-Jordan reduction with exact fractions."""
    n = len(a)
    rows = [[Fraction(x) for x in row] + [Fraction(i == j) for j in range(n)]
            for i, row in enumerate(a)]
    for i in range(n):
        pivot = next((j for j in range(i, n) if rows[j][i]), None)
        require(pivot is not None, "Singular candidate")
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for j in range(n):
            if j != i and rows[j][i]:
                rows[j] = [x - rows[j][i] * y for x, y in zip(rows[j], rows[i])]
    return tuple(tuple(row[n:]) for row in rows)


def verify_inverse(a, b):
    for left, right in [(a, b), (b, a)]:
        n = len(a)
        for i in range(n):
            for j in range(n):
                require(sum(left[i][t] * right[t][j] for t in range(n)) == (i == j),
                        f"Inverse product differs from identity at ({i},{j})")


def exact_witness(a):
    det = determinant(a)
    require(det != 0, "Singular candidate")
    b = inverse(a)
    verify_inverse(a, b)
    score = sum(x*x for row in b for x in row)
    return {"rows": row_strings(a), "determinant": det, "score": str(score),
            "inverse": [[str(x) for x in row] for row in b]}


def row_strings(a):
    return ["".join(map(str, row)) for row in a]


def permute(a, rows, columns):
    return tuple(tuple(a[i][j] for j in columns) for i in rows)


def inverse_order(p):
    return tuple(p.index(i) for i in range(len(p)))


def equal_color_orders(colors, target):
    """Generate all orders that take the source color sequence to the target."""
    keys = sorted(set(colors))
    choices = [itertools.permutations(i for i, c in enumerate(colors) if c == k)
               for k in keys]
    for parts in itertools.product(*choices):
        order = [None] * len(colors)
        for k, part in zip(keys, parts):
            for pos, vertex in zip((i for i, c in enumerate(target) if c == k), part):
                order[pos] = vertex
        yield tuple(order)


def canonical(a):
    colors = [(row[i], sum(row)) for i, row in enumerate(a)]
    best = None
    order = None
    for p in equal_color_orders(colors, sorted(colors)):
        m = permute(a, p, p)
        if best is None or m < best:
            best, order = m, p
    return best, order


def simultaneous_symmetries(a):
    colors = [(row[i], sum(row)) for i, row in enumerate(a)]
    return [p for p in equal_color_orders(colors, colors) if permute(a, p, p) == a]


def preserving_pairs(a):
    """Once the row order is fixed, distinct columns force the column order."""
    sums = list(map(sum, a))
    columns = tuple(zip(*a))
    require(len(set(columns)) == len(columns), "Duplicate columns in candidate")
    pairs = []
    for r in equal_color_orders(sums, sums):
        source = {tuple(col[i] for i in r): j for j, col in enumerate(columns)}
        if all(col in source for col in columns):
            c = tuple(source[col] for col in columns)
            require(permute(a, r, c) == a, "Incorrect preserving pair")
            pairs.append([r, c])
    return pairs


def symmetric_row_orders(a):
    """Extend a row order only if the new entries agree across the diagonal."""
    n = len(a)
    def extend(prefix):
        i = len(prefix)
        if i == n:
            yield prefix
            return
        for k in range(n):
            if k not in prefix and all(a[k][j] == a[old][i]
                                       for j, old in enumerate(prefix)):
                yield from extend(prefix + (k,))
    return list(extend(()))


def divide(a, b):
    q, r = divmod(a, b)
    require(r == 0, "Nonintegral orbit size")
    return q


def classify(candidates, graph_codes, coverage, expected_score=None):
    require(candidates and len(candidates) == len(set(candidates)),
            "Empty or duplicate candidate list")
    n = len(decode(graph_codes[candidates[0][0]]))
    fac = math.factorial(n)
    need_masks = defaultdict(set)
    members = defaultdict(list)
    simultaneous = {}
    weighted = 0
    table = []
    scores = set()
    for line, mask in sorted(candidates):
        code = graph_codes[line]
        graph = decode(code)
        require(len(graph) == n, "Mixed graph orders")
        a = with_diagonal(graph, mask)
        exact = exact_witness(a)
        scores.add(Fraction(exact["score"]))
        key, order = canonical(a)
        members[key].append([line, mask])
        need_masks[line].add(mask)
        weighted += int(coverage[line]["orbit_size"])
        table.append(dict(line=line, graph6=code, mask=mask, exact=exact, order_to_representative=order))
    require(len(scores) == 1, "Candidate scores differ")
    score, = scores
    if expected_score is not None:
        require(score == expected_score, f"Candidate score {score} differs from {expected_score}")

    graphs = []
    for line, masks in sorted(need_masks.items()):
        graph = decode(graph_codes[line])
        sym = simultaneous_symmetries(graph)
        oracle = coverage[line]
        weight = divide(fac, len(sym))
        require(oracle["graph6"] == graph_codes[line] and
                int(oracle["automorphisms"]) == len(sym) and
                int(oracle["orbit_size"]) == weight, "Coverage row disagrees with graph")
        for mask in masks:
            images = {sum(((mask >> j) & 1) << i for i, j in enumerate(p)) for p in sym}
            require(images <= masks, "Candidate list omits a graph-symmetric diagonal")
        graphs.append(dict(line=line, graph6=graph_codes[line], masks=sorted(masks),
                           graph_automorphisms=len(sym), graph_weight=weight))

    labels = {k: j for j, k in enumerate(sorted(members), 1)}
    for key, label in labels.items():
        sym = simultaneous_symmetries(key)
        orbit = divide(fac, len(sym))
        local_weight = sum(int(coverage[line]["orbit_size"]) for line, _ in members[key])
        require(local_weight == orbit, "Mask weights disagree with simultaneous orbit size")
        simultaneous[label] = dict(id=label, exact=exact_witness(key), members=members[key],
                                   stabilizer_orders=sym, stabilizer_size=len(sym), orbit_size=orbit)
    first_candidates = {}
    for row in table:
        matrix = with_diagonal(decode(row["graph6"]), row["mask"])
        order = row["order_to_representative"]
        key = permute(matrix, order, order)
        row["simultaneous_class"] = labels[key]
        first, first_order, first_id = first_candidates.setdefault(
            key, (matrix, order, [row["line"], row["mask"]]))
        mapping = tuple(first_order[i] for i in inverse_order(order))
        require(permute(first, mapping, mapping) == matrix, "Incorrect candidate mapping")
        row["map_from_first_candidate"] = dict(first=first_id, order=mapping)
    require(sum(cls["orbit_size"] for cls in simultaneous.values()) == weighted,
            "Total mask weights disagree with simultaneous orbit sum")

    independent = []
    assigned = set()
    for key, label in labels.items():
        if label in assigned:
            continue
        pairs = preserving_pairs(key)
        row_orders = symmetric_row_orders(key)
        images = {}
        for r in row_orders:
            b = tuple(key[i] for i in r)
            rep, p = canonical(b)
            require(rep in labels, "Candidate list omits a symmetric class in the independent orbit")
            target = labels[rep]
            rows, cols = tuple(r[i] for i in p), p
            require(permute(key, rows, cols) == rep, "Incorrect independent class mapping")
            images.setdefault(target, dict(target=target, rows=rows, columns=cols))
        require(not assigned.intersection(images), "Independent classes overlap")
        assigned.update(images)
        orbit_size = divide(fac * len(row_orders), len(pairs))
        require(orbit_size == sum(simultaneous[t]["orbit_size"] for t in images),
                "Independent orbit size disagrees with simultaneous classes")
        independent.append(dict(representative_class=label, preserving_pairs=pairs,
                                preserving_pair_count=len(pairs), symmetric_row_orders=row_orders,
                                symmetric_row_order_count=len(row_orders),
                                symmetric_labeled_matrices=orbit_size,
                                independent_labeled_matrices=divide(fac * fac, len(pairs)),
                                symmetric_class_maps=list(images.values())))
    require(sum(x["symmetric_labeled_matrices"] for x in independent) == weighted,
            "Independent orbit totals disagree with mask-weight sum")
    return dict(order=n, score=str(score), weighted_labeled_count=weighted,
                graph_weights=graphs, candidates=table,
                simultaneous_classes=list(simultaneous.values()), independent_classes=independent)


def read_inputs(graph_file, winner_file, coverage_file):
    candidates = []
    maximum = None
    count = None
    for line in winner_file.read_text().splitlines():
        words = line.split()
        if words[:1] == ["winner"]:
            require(len(words) == 3, "Invalid winner record")
            candidates.append(tuple(map(int, words[1:])))
        elif words[:1] == ["maximum"]:
            require(len(words) == 2 and maximum is None, "Invalid maximum record")
            maximum = Fraction(words[1])
        elif words[:1] == ["winners"]:
            require(len(words) == 2 and count is None, "Invalid winners count")
            count = int(words[1])
    require(count is None or len(candidates) == count, "Wrong number of winner records")
    lines = {i for i, _ in candidates}
    with graph_file.open() as stream:
        codes = {i: row.strip() for i, row in enumerate(stream, 1) if i in lines}
    with coverage_file.open() as stream:
        coverage = {int(row["line"]): row for row in csv.DictReader(stream, delimiter="\t")
                    if int(row["line"]) in lines}
    require(lines == set(codes) == set(coverage), "Missing graph or coverage record")
    return candidates, codes, coverage, maximum


def self_test():
    # Order-three exhaustive control: 64 symmetric zero-one matrices.
    codes = {1: "B?", 2: "B_", 3: "BW", 4: "Bw"}
    require(decode("BW") == ((0, 0, 1), (0, 0, 1), (1, 1, 0)), "graph6 column order")
    coverage = {i: dict(graph6=c, automorphisms=s, orbit_size=6//s)
                for (i, c), s in zip(codes.items(), [6, 2, 2, 6])}
    winners = [(3, 7), (4, 1), (4, 2), (4, 4)]
    result = classify(winners, codes, coverage, Fraction(7))
    scores = []
    for upper in itertools.product(range(2), repeat=6):
        a = tuple(tuple(upper[max(i, j)*(max(i, j)+1)//2 + min(i, j)] for j in range(3))
                  for i in range(3))
        if determinant(a):
            scores.append(Fraction(exact_witness(a)["score"]))
    require(max(scores) == 7 and scores.count(7) == result["weighted_labeled_count"] == 6,
            "Lower-order direct enumeration disagrees")
    require([cl["orbit_size"] for cl in result["simultaneous_classes"]] == [3, 3],
            "Lower-order simultaneous classes")
    ind, = result["independent_classes"]
    require(ind["preserving_pair_count"] == ind["symmetric_row_order_count"] == 2,
            "Lower-order independent class")
    identity = tuple(tuple(int(i == j) for j in range(3)) for i in range(3))
    require(len(preserving_pairs(identity)) == 6 and len(symmetric_row_orders(identity)) == 4,
            "Lower-order control for unequal group and symmetry counts")
    require(determinant(((0,1),(1,0))) == -1, "Determinant sign")
    require(Fraction(1, 2) in set(itertools.chain.from_iterable(
        inverse(((1,1,0),(1,0,1),(0,1,1))))), "Nonintegral inverse control")
    failures = []
    for label, check, expected in [
        ("altered inverse", lambda: verify_inverse(identity, ((2,0,0),) + identity[1:]),
         "Inverse product differs"),
        ("missing mask", lambda: classify(winners[:-1], codes, coverage), "omits a graph-symmetric diagonal"),
        ("missing class", lambda: classify(winners[1:], codes, coverage), "omits a symmetric class"),
        ("altered mask", lambda: classify([(3, 7), (4, 0)], codes, coverage), "Candidate scores differ"),
        ("altered score", lambda: classify(winners, codes, coverage, Fraction(8)), "score 7 differs from 8")]:
        try:
            check()
        except ValueError as e:
            require(expected in str(e), "Unexpected test failure: " + str(e))
            failures.append(f"{label} rejected")
        else:
            raise ValueError("Broken control passed: " + label)
    print("PASS order 3: 64 matrices, maximum 7, 6 labeled winners, orbit sizes 3+3, G=T=2")
    print("PASS identity control: G=6, T=4")
    print("PASS " + ", ".join(failures))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--graphs", type=Path, default=HERE.parent/"data/graph9.g6")
    parser.add_argument("--winners", type=Path, default=HERE.parent/"primary-summary.txt")
    parser.add_argument("--coverage", type=Path, default=HERE.parent/"coverage/orbits.tsv")
    parser.add_argument("--score", type=Fraction)
    parser.add_argument("--output", type=Path, default=HERE/"classes.json")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return
    candidates, codes, coverage, maximum = read_inputs(args.graphs, args.winners, args.coverage)
    if maximum is not None and args.score is not None:
        require(args.score == maximum, "Expected score differs from supplied maximum")
    result = classify(candidates, codes, coverage, maximum if maximum is not None else args.score)
    result["input_sha256"] = {key: hashlib.sha256(path.read_bytes()).hexdigest() for key, path in
                              [("graph6", args.graphs), ("winners", args.winners), ("coverage", args.coverage)]}
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print("Order", result["order"], "candidate score", result["score"])
    print("Labeled count from graph weights:", result["weighted_labeled_count"])
    for cl in result["simultaneous_classes"]:
        print("Simultaneous class", cl["id"], "rows", "/".join(cl["exact"]["rows"]),
              "det", cl["exact"]["determinant"], "stabilizer", cl["stabilizer_size"],
              "labeled matrices", cl["orbit_size"])
    for ind in result["independent_classes"]:
        print("Independent class based at", ind["representative_class"],
              "G", ind["preserving_pair_count"], "T", ind["symmetric_row_order_count"],
              "symmetric labeled matrices", ind["symmetric_labeled_matrices"])
    print("PASS exact scores, inverse products, graph weights and both orbit counts")


if __name__ == "__main__":
    main()
