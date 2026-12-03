"""Check the published witness, support profiles and full-tiling proof controls."""

from collections import Counter
from itertools import combinations, product

from common import DATA, distance, is_code


def witness():
    rows = (DATA / "witness27.txt").read_text(encoding="ascii").splitlines()
    assert len(rows) == 27 and is_code(rows)
    h = ("00", "01", "1*")
    assert rows == [pattern.format(a, b)
                    for pattern in ("0{}0{}**", "0{}1**{}", "1***{}{}")
                    for a, b in product(h, repeat=2)]
    counts = Counter(distance(a, b) for a, b in combinations(rows, 2))
    assert counts == {1: 135, 2: 216}
    print("PASS witness: 27 words, 351 pairs, 135 at distance one and 216 at distance two")

    bad = ["********"] + rows[1:]
    assert len(set(bad)) == 27
    assert sum(distance(a, b) == 0 for a, b in combinations(bad, 2)) == 26
    assert not is_code(bad)
    assert not is_code(["00000000", "11100000"])
    assert not is_code(rows[:-1] + rows[:1])
    print("PASS distinct zero-distance, three-conflict and duplicate controls rejected")


def profiles():
    found = {}
    for six in (4, 5, 6):
        found[six] = [
            (three, four, 28 - six - three - four, six)
            for three in range(29 - six) for four in range(29 - six - three)
            if 32 * three + 16 * four + 8 * (28 - six - three - four) + 4 * six <= 256
            and 12 * (28 - six - three - four) + 8 * six <= 256
        ]
    assert found == {
        4: [(0, 6, 18, 4)],
        5: [(0, 5, 18, 5), (0, 6, 17, 5)],
        6: [(0, 5, 17, 6), (0, 6, 16, 6), (0, 7, 15, 6), (1, 4, 17, 6)],
    }
    small_side = []
    for b in range(14):
        n4_small, n5_small, n4_large, n5_large = 16 - b, 2 * b - 16, b - 10, 34 - 2 * b
        if min(n4_small, n5_small, n4_large, n5_large) >= 0:
            if n4_small >= 4 and 16 * n4_large >= 4 * n5_small:
                small_side.append(b)
    assert small_side == [12] and 12 + 3 * 7 + 2 * (2 * 7 - 4) == 53 > 48
    print("PASS support profiles at four, five and six marks: 1, 2, 4; tiling count 53 > 48")


def tiling_controls():
    points = tuple(map("".join, product("01", repeat=8)))
    chain = ("1**", "01*", "001", "000")
    square = [a + b + "**" for a, b in product(chain, repeat=2)]
    mixed = ["0" * i + "1" + "*" * (7 - i) for i in range(4)]
    mixed += ["00000" + bit + "**" for bit in "01"]
    mixed += ["00001*" + bit + "*" for bit in "01"]

    def tiles(words):
        return all(sum(distance(w, p) == 0 for w in words) == 1 for p in points)

    for family in (square, mixed):
        assert is_code(family) and tiles(family) and not tiles(family[1:])
        assert any(all(w[j] != "*" for w in family) for j in range(8))
        words = list(family)
        while len(words) > 1:
            nstars = min(w.count("*") for w in words)
            a, b = next((a, b) for a, b in combinations(words, 2)
                        if a.count("*") == nstars and distance(a, b) == 1
                        and all((x == "*") == (y == "*") for x, y in zip(a, b)))
            words.remove(a)
            words.remove(b)
            words.append("".join(x if x == y else "*" for x, y in zip(a, b)))
            assert is_code(words) and tiles(words)
        assert words == ["********"]
    bad = [p[:3] + "*****" for p in points[::32]]
    assert tiles(bad) and not is_code(bad)
    print("PASS two tilings merge to one cube; missing cubes and a distance-three tiling rejected")


if __name__ == "__main__":
    witness()
    profiles()
    tiling_controls()
