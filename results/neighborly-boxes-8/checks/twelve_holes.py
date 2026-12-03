"""Replay the complete 12-hole check by single-word and pair deletions."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, product

from common import catalog, indexes, popcount


def masks(word):
    fixed = int("".join("0" if c == "*" else "1" for c in word), 2)
    ones = int(word.replace("*", "0"), 2)
    return fixed, ones


def compatible(a, b):
    return popcount(a[0] & b[0] & (a[1] ^ b[1])) in (1, 2)


def covers(word, point):
    return point & word[0] == word[1]


def bitset(ids):
    return sum(1 << i for i in ids)


WORDS = tuple(masks("".join(w)) for w in product("01*", repeat=8) if w.count("*") == 3)
ALL = (1 << len(WORDS)) - 1
POINTS = [bitset(i for i, word in enumerate(WORDS) if covers(word, x)) for x in range(256)]
GLOBAL = [POINTS[x] | POINTS[x ^ 255] for x in range(128)]
LOCAL = []
for word in WORDS:
    stars = 255 ^ word[0]
    hit = [POINTS[x ^ 255] | POINTS[x ^ stars ^ 255]
           for x in range(256) if covers(word, x) and x < (x ^ stars)]
    assert len(hit) == 4
    LOCAL.append(hit)
assert len(WORDS) == 1792


@lru_cache(maxsize=None)
def neighbors(word):
    return bitset(i for i, other in enumerate(WORDS) if compatible(word, other))


def global_demands(anchors):
    return [GLOBAL[x] for x in range(128)
            if all(not (covers(word, x) or covers(word, x ^ 255)) for word in anchors)]


def supports(candidates, demands):
    return all(candidates & demand for demand in demands)


def retains_eighteen(candidates, demands):
    return popcount(candidates) >= 18 and supports(candidates, demands)


def pair_pass(live, demands):
    closed = {i: live & neighbors(WORDS[i]) | (1 << i) for i in indexes(live)}
    for i in closed:
        for j in indexes(closed[i]):
            if j <= i:
                continue
            joint = closed[i] & closed[j]
            if not retains_eighteen(joint, demands + LOCAL[i] + LOCAL[j]):
                closed[i] &= ~(1 << j)
                closed[j] &= ~(1 << i)
    return bitset(i for i, available in closed.items()
                  if retains_eighteen(available, demands + LOCAL[i]))


def exclude(anchors):
    live = ALL
    for anchor in anchors:
        live &= neighbors(anchor)
    demands = global_demands(anchors)
    if not supports(live, demands):
        return "initial missing pair"
    while True:
        remove = bitset(
            i for i in indexes(live)
            if not retains_eighteen((live & neighbors(WORDS[i])) | (1 << i), demands + LOCAL[i])
        )
        if not remove:
            # If this final pass leaves a viable set, the case has no proof here.
            remain = pair_pass(live, demands)
            if not retains_eighteen(remain, demands):
                return "pair check"
            return "open"
        live ^= remove
        if popcount(live) < 18:
            return "too few words"
        if not supports(live, demands):
            return "lost pair"


def controls():
    mark = masks("00000***")
    i = WORDS.index(mark)
    partners = [masks("11***" + s) for s in ("000", "001", "010", "011")]
    assert all(compatible(mark, word) for word in partners)
    assert all(compatible(a, b) for a, b in combinations(partners, 2))
    good = bitset(WORDS.index(word) for word in partners)
    damaged = good & ~(1 << WORDS.index(partners[0]))
    assert supports(good, LOCAL[i])
    assert sum(not (d & damaged) for d in LOCAL[i]) == 1
    assert len(global_demands([masks("000000**")])) == 124
    print("PASS four antipode demands; removal makes one demand fail")


def main():
    controls()
    cases = catalog("quintets", 5)
    totals = Counter()
    for label, marks in cases.items():
        outcome = exclude(tuple(map(masks, marks)))
        if outcome == "open":
            raise ValueError(f"12-hole case remains open: {label}")
        totals[outcome] += 1
    assert len(cases) == 951
    assert totals == {"initial missing pair": 44, "lost pair": 806, "too few words": 92, "pair check": 9}
    print(f"PASS twelve holes: {len(cases)} quintets; outcomes {dict(totals)}")


if __name__ == "__main__":
    main()
