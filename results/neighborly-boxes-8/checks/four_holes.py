"""Independently recover every four-hole placement and check its partition tree."""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product

from common import catalog, popcount, records

BINARY_CUBE = (1 << 256) - 1
PAIRS = tuple(combinations(range(8), 2))
SIGN = tuple((-1) ** popcount(i) for i in range(256))

# This order also defines the order of the children in each partition tree.
WORDS = tuple("".join(w) for w in product("*01", repeat=8) if w.count("*") in (3, 4))
BITS = tuple(1 << i for i in range(len(WORDS)))
ALL = (1 << len(WORDS)) - 1
ZEROS = [sum(bit for w, bit in zip(WORDS, BITS) if w[j] == "0") for j in range(8)]
ONES = [sum(bit for w, bit in zip(WORDS, BITS) if w[j] == "1") for j in range(8)]
SUPPORT_FOUR = sum(bit for w, bit in zip(WORDS, BITS) if w.count("*") == 4)


@lru_cache(maxsize=None)
def points(word):
    choices = ["01" if c == "*" else c for c in word]
    return sum(1 << int("".join(reversed(bits)), 2) for bits in product(*choices))


def possible_at(point):
    result = ALL
    for j in range(8):
        result &= ~(ZEROS[j] if point & (1 << j) else ONES[j])
    return result


@lru_cache(maxsize=None)
def compatible(word):
    exact = [ALL, 0, 0]
    for j, symbol in enumerate(word):
        opposite = ONES[j] if symbol == "0" else ZEROS[j] if symbol == "1" else 0
        exact = [(exact[k] & ~opposite) | (exact[k - 1] & opposite if k else 0)
                 for k in range(3)]
    return exact[1] | exact[2]


CONTAINS = [possible_at(point) for point in range(256)]


def six_coordinate_signature(anchors):
    demand = [0] * len(PAIRS)
    for word in anchors:
        stars = tuple(j for j, bit in enumerate(word) if bit == "*")
        demand[PAIRS.index(stars)] -= (-1) ** word.count("1")
    return tuple(demand)


def recover_holes(cases):
    demands = {name: six_coordinate_signature(marks) for name, marks in cases.items()}
    wanted = set(demands.values())
    shapes = defaultdict(set)
    even = [x for x in range(256) if SIGN[x] == 1]
    pair_sign = [[SIGN[x & ((1 << i) | (1 << j))] for x in range(256)] for i, j in PAIRS]

    # Choose both even holes and all odd divisions of their differing bits.
    # This enumerates every possible rectangle without using the bound on its axes.
    for x, y in combinations(even, 2):
        different = x ^ y
        flips = different
        while flips:
            p, q = x ^ flips, y ^ flips
            if SIGN[p] == -1 and p < q:
                signature = tuple(
                    (sgn[x] + sgn[y] - sgn[p] - sgn[q]) // 4 for sgn in pair_sign
                )
                if signature in wanted:
                    shapes[signature].add(tuple(sorted((x, y, p, q))))
            flips = (flips - 1) & different

    expected = set()
    for name, marks in cases.items():
        occupied = sum(map(points, marks))
        for holes in shapes[demands[name]]:
            if not occupied & sum(1 << point for point in holes):
                expected.add((name, holes))
    assert len(expected) == 5602 and len({name for name, _ in expected}) == 298
    return expected


def verify_tree(tree, position, missing, allowed, count_four, count_five):
    assert missing, "partition filled all points"
    assert position < len(tree), "tree ended before all children were checked"
    point = tree[position]
    position += 1
    assert (missing >> point) & 1, "tree points to a filled point"

    # Every completion uses exactly one cube through the pivot point.
    branches = allowed & CONTAINS[point]
    while branches:
        bit = branches & -branches
        branches ^= bit
        word = WORDS[bit.bit_length() - 1]
        remaining_four = count_four - int(bool(bit & SUPPORT_FOUR))
        remaining_five = count_five - int(not (bit & SUPPORT_FOUR))
        assert min(remaining_four, remaining_five) >= 0
        covered = points(word)
        assert covered & missing == covered

        next_allowed = allowed & compatible(word)
        if not remaining_four:
            next_allowed &= ~SUPPORT_FOUR
        if not remaining_five:
            next_allowed &= SUPPORT_FOUR
        position = verify_tree(tree, position, missing ^ covered, next_allowed,
                               remaining_four, remaining_five)
    return position


def complete_inventory(proofs, expected):
    assert proofs.keys() == expected, "four-hole proof list differs from generated cases"


def controls(proofs, expected):
    incomplete = dict(proofs)
    del incomplete[next(iter(incomplete))]
    try:
        complete_inventory(incomplete, expected)
    except AssertionError as error:
        assert "differs from generated" in str(error)
    else:
        raise ValueError("missing tree accepted")
    word = WORDS[0]
    covered = points(word)
    point = (covered & -covered).bit_length() - 1
    tree = bytes([point])
    four = int(bool(BITS[0] & SUPPORT_FOUR))
    assert verify_tree(tree, 0, covered, 0, four, 1 - four) == 1
    try:
        verify_tree(tree, 0, covered, BITS[0], four, 1 - four)
    except AssertionError as error:
        assert "partition filled" in str(error)
    else:
        raise ValueError("accepted a claimed exclusion of a known cover")
    print("PASS missing tree and exclusion of a known cover rejected")


def main():
    cases = catalog("quintets", 5)
    assert len(cases) == 951
    expected = recover_holes(cases)
    proofs = records("four-hole-trees", lambda row: (row["case"], tuple(row["holes"])))
    complete_inventory(proofs, expected)
    controls(proofs, expected)
    total_nodes = 0
    for (name, holes), proof in proofs.items():
        marks = cases[name]
        allowed = ALL
        occupied = sum(map(points, marks))
        for mark in marks:
            allowed &= compatible(mark)
        for point in holes:
            allowed &= ~CONTAINS[point]
        missing = BINARY_CUBE & ~occupied & ~sum(1 << point for point in holes)
        assert popcount(missing) == 232
        tree = bytes.fromhex(proof["points"])
        nodes = verify_tree(tree, 0, missing, allowed, 6, 17)
        assert len(tree) == nodes, (name, holes)
        total_nodes += nodes
    assert total_nodes == 121135
    print(f"PASS four holes: {len(cases)} quintets, {len(proofs)} placements, {total_nodes} nodes")


if __name__ == "__main__":
    main()
