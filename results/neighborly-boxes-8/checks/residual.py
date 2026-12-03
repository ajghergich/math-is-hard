"""Replay a separate word-graph exclusion on the final ten six-mark cases."""

from functools import lru_cache
from itertools import combinations, permutations, product

from common import DATA, catalog, distance, is_code, popcount, records

WORDS = tuple(map("".join, product("*01", repeat=8)))
FLIP = str.maketrans("01", "10")
HALVES = tuple(map("".join, product("*01", repeat=4)))
HALF_DIST = {(a, b): distance(a, b) for a in HALVES for b in HALVES}
PROFILES = tuple((short, middle, 22 - short - middle, 6)
                 for short in range(23) for middle in range(23 - short)
                 if 32 * short + 16 * middle + 8 * (22 - short - middle) + 24 <= 256
                 and 12 * (22 - short - middle) + 48 <= 256)


def decode(index):
    assert type(index) is int and 0 <= index < len(WORDS)
    return WORDS[index]


def column_sizes(rows):
    return tuple(sorted(tuple(sorted((col.count("0"), col.count("1")))) for col in zip(*rows)))


def deletion_sizes(rows):
    return tuple(sorted(column_sizes(rows[:i] + rows[i + 1:]) for i in range(len(rows))))


def four_mark_sizes(rows):
    return tuple(sorted(map(column_sizes, combinations(rows, 4))))


def column_pattern(rows):
    strings = map("".join, zip(*rows))
    return tuple(sorted(min(s, s.translate(FLIP)) for s in strings))


def orbit_membership(families):
    filters = (column_sizes, deletion_sizes, four_mark_sizes)
    signatures = [set(map(f, families)) for f in filters]

    @lru_cache(maxsize=None)
    def included(rows):
        for f, allowed in zip(filters, signatures):
            if f(rows) not in allowed:
                return False
        columns = column_pattern(rows)
        return any(
            columns == column_pattern(order)
            for family in families if column_sizes(family) == column_sizes(rows)
            for order in permutations(family)
        )

    return included


def replay(label, marks, proof, orbit_member):
    possible = [word for word in WORDS if 2 <= word.count("*") <= 5
                and all(distance(word, mark) in (1, 2) for mark in marks)]
    seventh = [word for word in possible if word.count("*") == 2]
    remaining = [word for word in seventh
                 if all(orbit_member(tuple(sorted(subset + (word,))))
                        for subset in combinations(marks, 5))]
    assert not remaining, (label, "possible seventh mark")
    candidates = [word for word in possible if word.count("*") > 2]
    all_live = (1 << len(candidates)) - 1
    bits = {word: 1 << i for i, word in enumerate(candidates)}

    graph = {}
    for word in candidates:
        a, b = word[:4], word[4:]
        graph[word] = sum(bits[other] for other in candidates
                          if HALF_DIST[a, other[:4]] + HALF_DIST[b, other[4:]] in (1, 2))

    @lru_cache(maxsize=None)
    def quota(tag):
        if tag == "all":
            return 28, all_live, len(marks)
        if tag[0] == "b":
            assert len(tag) == 3 and tag[1] in "01234567" and tag[2] in "01"

            def qualifies(word):
                return word[int(tag[1])] == tag[2]

            required = 7
        elif tag[0] == "s":
            group = int(tag[1:])
            assert 1 <= group < 15

            def qualifies(word):
                return bool(group & (1 << (5 - word.count("*"))))

            required = min(sum(n for i, n in enumerate(profile) if group & (1 << i))
                           for profile in PROFILES)
        elif tag[0] == "p":
            word_id, column = map(int, tag[1:].split(","))
            mark = decode(word_id)
            assert 0 <= column < 8 and mark[column] != "*"

            def qualifies(word):
                return word[column] == mark[column].translate(FLIP) and distance(word, mark) == 1

            required = 1
        else:
            raise ValueError(f"unknown quota: {tag}")
        domain = sum(bits[word] for word in candidates if qualifies(word))
        return required, domain, sum(qualifies(word) for word in marks)

    def verify(tree, live, chosen, selected):
        nodes = 1
        pivots, tag = tree
        for index, child in pivots:
            word = decode(index)
            bit = bits.get(word, 0)
            assert live & bit, "pivot outside available set"
            live ^= bit
            nodes += verify(child, live & graph[word], chosen | bit, selected + (word,))
        if tag.startswith("p"):
            assert decode(int(tag[1:].split(",")[0])) in selected, "private quota on unselected word"
        required, domain, n_marks = quota(tag)
        needed = required - n_marks - popcount(chosen & domain)
        assert needed > 0, "quota already satisfied"
        live_domain = live & domain
        if popcount(live_domain) < needed:
            return nodes

        # Greedy coloring in ascending literal order. Adjacent words
        # lie in different classes. A clique can use each class at most once.
        classes = []
        while live_domain:
            bit = live_domain & -live_domain
            live_domain ^= bit
            word = candidates[bit.bit_length() - 1]
            for i, color in enumerate(classes):
                if not graph[word] & color:
                    classes[i] |= bit
                    break
            else:
                classes.append(bit)
                assert len(classes) < needed, "coloring did not prove the quota impossible"
        return nodes

    if label == "s4":
        try:
            verify([[], "all"], all_live, 0, marks)
        except AssertionError as error:
            assert "coloring" in str(error)
        else:
            raise ValueError("accepted an emptied graph tree")
        print("PASS emptied residual graph tree rejected")
    return len(seventh), verify(proof, all_live, 0, marks)


def main():
    eight = (DATA / "graph-control.txt").read_text(encoding="ascii").splitlines()
    assert len(eight) == 8 and is_code(eight)
    assert not is_code(eight[:-1] + [eight[0]])
    assert PROFILES == ((0, 5, 17, 6), (0, 6, 16, 6), (0, 7, 15, 6), (1, 4, 17, 6))
    print("PASS 8-word graph control; duplicate rejected")
    cases = catalog("sextet-survivors", 6)
    proofs = records("residual-graph-trees", lambda row: row["case"])
    assert cases.keys() == proofs.keys() and len(proofs) == 10
    included = orbit_membership(tuple(cases.values()))
    inputs = nodes = 0
    for label, marks in cases.items():
        count, checked = replay(label, marks, proofs[label]["tree"], included)
        inputs += count
        nodes += checked
    assert (inputs, nodes) == (1179, 7935)
    print(f"PASS residual graph: {inputs} seventh candidates, 0 survive; {len(cases)} trees, {nodes} nodes")


if __name__ == "__main__":
    main()
