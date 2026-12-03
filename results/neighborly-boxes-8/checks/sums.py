"""Verify weighted integer contradictions on the full compatible word sets."""

import json
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product

from common import DATA, catalog, distance, indexes, is_code, is_word, records

WORDS = tuple(map("".join, product("01*", repeat=8)))
INDEX = {w: i for i, w in enumerate(WORDS)}
SUPPORT = tuple(8 - w.count("*") for w in WORDS)
SMALL = (1, 2, 4, 6, 9, 12, 16, 21)
FLIP = str.maketrans("01", "10")
ALL = (1 << len(WORDS)) - 1


def set_of(word_ids):
    return sum(1 << i for i in word_ids)


BITS = {
    (j, symbol): set_of(i for i, w in enumerate(WORDS) if w[j] == symbol)
    for j in range(8) for symbol in "01"
}
REGULAR = set_of(i for i, n in enumerate(SUPPORT) if 3 <= n <= 6)
EXACT_SIX_EXTRA = set_of(i for i, n in enumerate(SUPPORT) if n <= 5)
LONG = set_of(i for i, n in enumerate(SUPPORT) if n >= 5)
SIX = set_of(i for i, n in enumerate(SUPPORT) if n == 6)


@lru_cache(maxsize=None)
def conflicts(word):
    """The sets of words at distance zero, one and two from word."""
    levels = [ALL, 0, 0]
    for j, symbol in enumerate(word):
        if symbol == "*":
            continue
        opposite = BITS[j, symbol.translate(FLIP)]
        levels = [
            (levels[0] & ~opposite),
            (levels[1] & ~opposite) | (levels[0] & opposite),
            (levels[2] & ~opposite) | (levels[1] & opposite),
        ]
    return levels


def compatible_with(marks, domain):
    for mark in marks:
        _, one, two = conflicts(mark)
        domain &= one | two
    return domain


@lru_cache(maxsize=None)
def slice_cut(pattern):
    assert is_word(pattern) and pattern.count("*") < 8, pattern
    return conflicts(pattern)[0], SMALL[pattern.count("*")]


@lru_cache(maxsize=None)
def antipode_cut(point):
    assert is_word(point) and "*" not in point, point
    return (LONG & conflicts(point)[0]) | (SIX & conflicts(point.translate(FLIP))[0])


@lru_cache(maxsize=None)
def vertex_cut(first, second, minimum_first, minimum_second):
    assert is_word(first) and is_word(second) and "*" not in first and "*" not in second
    differing = tuple(j for j in range(8) if first[j] != second[j])
    h = len(differing)
    assert type(minimum_first) is int and type(minimum_second) is int
    assert 1 <= minimum_first <= h and 1 <= minimum_second <= h
    assert minimum_first + minimum_second >= h + 3
    mask = 0
    for point, threshold in ((first, minimum_first), (second, minimum_second)):
        mask |= set_of(i for i in indexes(conflicts(point)[0])
                       if sum(WORDS[i][j] != "*" for j in differing) >= threshold)
    return mask


def certificate(record, label, marks, exact_six=False):
    assert is_code(marks)
    if exact_six:
        assert record["case"] == label and type(record["level"]) is int
        assert record["level"] in (0, 1) and len(marks) == 6, label
    else:
        assert record["name"] == label and tuple(record["anchors"]) == marks
        assert record["n"] == 28
    domain = EXACT_SIX_EXTRA if exact_six else REGULAR
    optional = compatible_with(marks, domain)
    anchor_ids = tuple(INDEX[w] for w in marks)
    selection = optional | set_of(anchor_ids)
    assert not optional & set_of(anchor_ids)

    bounds = defaultdict(int)
    rhs = 0
    size_weight = 0
    fixed_weight = 0
    uses_smaller_dimension = False
    for weight, tag in record["cuts"]:
        assert type(weight) is int and weight > 0 and type(tag) is list and tag
        kind = tag[0]
        if exact_six:
            assert kind in ("size", "opp", "slice", "clique"), (label, kind)
        if kind in ("size", "nsize"):
            assert tag in (["size", -1], ["nsize"])
            size_weight -= weight
            rhs -= 28 * weight
        elif kind == "fixed-total":
            assert tag == ["fixed-total"]
            fixed_weight += weight
            rhs += 153 * weight
        elif kind in ("slice", "opposite", "opp"):
            _, raw = tag
            patterns = [raw] if isinstance(raw, str) else raw
            assert type(patterns) is list and patterns
            for pattern in patterns:
                if kind == "slice":
                    mask, cap = slice_cut(pattern)
                    uses_smaller_dimension |= "*" in pattern
                else:
                    mask, cap = antipode_cut(pattern), 1
                bounds[mask] += weight
                rhs += cap * weight
        elif kind == "private":
            _, mark, columns = tag
            assert mark in marks and type(columns) is list
            assert len(columns) == len(set(columns)) and all(
                type(j) is int and 0 <= j < 8 and mark[j] != "*" for j in columns
            )
            opposite_here = 0
            for j in columns:
                opposite_here |= BITS[j, mark[j].translate(FLIP)]
            bounds[conflicts(mark)[1] & opposite_here] -= weight
            rhs -= len(columns) * weight
        elif kind in ("incompatible", "clique"):
            if kind == "incompatible":
                _, group = tag
            else:
                group = tag[1:]
            assert type(group) is list and all(map(is_word, group))
            assert len(group) == len(set(group))
            assert all(distance(a, b) not in (1, 2) for a, b in combinations(group, 2))
            bounds[set_of(INDEX[w] for w in group)] += weight
            rhs += weight
        elif kind == "vertices":
            _, first, second, minimum_first, minimum_second = tag
            bounds[vertex_cut(first, second, minimum_first, minimum_second)] += weight
            rhs += weight
        else:
            raise ValueError(f"unknown cut in {label}: {kind!r}")
    if exact_six and record["level"] != int(uses_smaller_dimension):
        raise ValueError(f"slice level mismatch in {label}")
    if fixed_weight:
        coefficients = [size_weight + fixed_weight * n for n in SUPPORT]
    else:
        coefficients = [size_weight] * len(WORDS)
    for mask, weight in bounds.items():
        for i in indexes(mask & selection):
            coefficients[i] += weight

    lower = sum(coefficients[i] for i in anchor_ids)
    lower += sum(min(0, coefficients[i]) for i in indexes(optional))
    gap = lower - rhs
    if type(record["gap"]) is not int or not (gap > 0 and gap == record["gap"]):
        raise ValueError(f"invalid contradiction in {label}: recomputed gap {gap}")
    return gap


def check_index(label, actual, expected):
    missing = expected - actual
    extra = actual - expected
    if missing or extra:
        raise ValueError(f"{label} missing {sorted(missing)} and has extras {sorted(extra)}")


def partition(stage, marks, excluded, retained):
    full = catalog(stage + "s", marks)
    survivors = catalog(stage + "-survivors", marks)
    assert len(survivors) == retained and all(full.get(k) == w for k, w in survivors.items())
    proofs = records(stage + "-sums", lambda c: c["name"])
    required = full.keys() - survivors.keys()
    check_index(stage, proofs.keys(), required)
    assert len(required) == excluded
    gaps = [certificate(proofs[name], name, full[name]) for name in sorted(required)]
    print(f"PASS {stage} sums {len(gaps)}; retained {retained}; minimum gap {min(gaps)}")


def check_partners():
    proofs = records("partner-sums", lambda c: c["name"])
    splits = json.loads((DATA / "partner-splits.json").read_text(encoding="ascii"))
    assert set(splits) == {"q102", "q225"}
    quartets = catalog("quartet-survivors", 4)
    required = set()
    for label, want_partners, want_reps in (("q102", 86, 63), ("q225", 30, 22)):
        split = splits[label]
        marks = quartets[label]
        assert split["name"] == label and tuple(split["anchor"]) == marks
        j, row = split["coordinate"], split["row"]
        assert type(j) is int and 0 <= j < 8 and type(row) is int and 0 <= row < 4
        mark = marks[row]
        assert mark[j] != "*"
        opposite = BITS[j, mark[j].translate(FLIP)]
        private_partners = conflicts(mark)[1] & opposite
        assert not private_partners & set_of(INDEX[w] for w in marks)

        possible = compatible_with(marks, REGULAR) & private_partners
        want = {WORDS[i] for i in indexes(possible)}
        assert len(want) == want_partners == split["partners"]
        representatives = split["reps"]
        assert len(set(representatives)) == len(representatives) == want_reps
        assert set(representatives) <= want

        covered = set()
        for move in split["maps"]:
            assert sorted(source for source, flip in move) == list(range(8))
            assert move[j][0] == j and all(type(flip) is int and flip in (0, 1)
                                           for source, flip in move)

            def image(word):
                return "".join(word[source].translate(FLIP) if flip else word[source]
                               for source, flip in move)

            assert image(mark) == mark and set(map(image, marks)) == set(marks)
            covered.update(map(image, representatives))
        assert covered == want

        gaps = []
        for number, word in enumerate(representatives):
            name = f"{label}-p{number:03}"
            required.add(name)
            gaps.append(certificate(proofs[name], name, marks + (word,)))
        print(f"PASS {label} partners {len(want)}; sums {len(gaps)}; minimum gap {min(gaps)}")
    check_index("partners", proofs.keys(), required)


def check_exact_six():
    full = catalog("sextets", 6)
    proofs = records("exact-six-sums", lambda c: c["case"])
    check_index("exact-six", proofs.keys(), full.keys())
    gaps = [certificate(proofs[name], name, marks, True) for name, marks in full.items()]
    levels = Counter(proof["level"] for proof in proofs.values())
    assert len(gaps) == 37 and levels == {0: 32, 1: 5}
    print(f"PASS exact-six sums {len(gaps)}; {levels[1]} use slices; minimum gap {min(gaps)}")


def controls():
    proofs = records("triple-sums", lambda c: c["name"])
    label = next(iter(proofs))
    proof = proofs[label]
    marks = catalog("triples", 3)[label]
    assert certificate(proof, label, marks) > 0
    try:
        certificate(dict(proof, cuts=[]), label, marks)
    except ValueError as error:
        assert "invalid contradiction" in str(error)
    else:
        raise ValueError("accepted a zeroed sum")
    try:
        check_index("triple", proofs.keys() - {label}, proofs.keys())
    except ValueError as error:
        assert label in str(error)
    else:
        raise ValueError("accepted an incomplete proof list")
    print("PASS zeroed sum and missing sum rejected")


def main():
    stages = {
        "triples": lambda: partition("triple", 3, 8, 66),
        "quartets": lambda: partition("quartet", 4, 1223, 419),
        "partners": check_partners,
        "quintets": lambda: partition("quintet", 5, 816, 135),
        "sextets": lambda: partition("sextet", 6, 27, 10),
        "exact-six": check_exact_six,
    }
    names = sys.argv[1:] or stages
    if set(names) - stages.keys():
        raise SystemExit("unrecognized sums stage")
    controls()
    for name in names:
        stages[name]()


if __name__ == "__main__":
    main()
