"""Regenerate the 19 balanced leaves and their two subdivisions."""

from collections import Counter
from itertools import combinations, product

from geometry import CELLS, CORNERS, QUADRANTS, box_tiles, hole, require, square_action, touching
from inputs import reject


WINDOWS = tuple(frozenset(p for p in q if max(abs(p[0]-r), abs(p[1]-c)) < 16)
                for q, (r,c) in zip(QUADRANTS, CORNERS))
TRUE = 8993


def clause(literals):
    return (" ".join(str(x) for x in (*literals, 0)) + "\n").encode("ascii")


def count_step(new, bit, high, low):
    return ((-high, new), (-bit, -low, new), (-new, high, bit), (-new, high, low))


class BalancedCNF:
    def __init__(self, tiles):
        touching = {cell: [] for cell in CELLS}
        for number, tile in sorted(tiles.items()):
            for cell in tile:
                touching[cell].append(number)
        base = [clause((TRUE,))]
        clashes = set()
        for cell in CELLS:
            p = hole(cell)
            cover = touching[cell]
            base.append(clause((p, *cover)))
            base.extend(clause((-p, -t)) for t in cover)
            clashes.update(combinations(cover, 2))
        base.extend(clause((-a, -b)) for a, b in sorted(clashes))
        require(len(base) == 247_871, "base geometry clause count")
        self.base = b"".join(base)
        self.rows = len(base)

    def formula(self, profile, quadrant_counts=(4, 4, 4, 4)):
        extras = []
        highest = TRUE
        for c, q, k, total in zip(WINDOWS, QUADRANTS, profile, quadrant_counts):
            for region, target in ((c, k), (q - c, total - k)):
                require(0 <= target <= len(region), "corner or remainder hole quota")
                prev = (TRUE,) + (-TRUE,) * (target + 1)
                for cell in sorted(region):
                    current = (TRUE, *range(highest + 1, highest + target + 2))
                    highest += target + 1
                    for j in range(1, target + 2):
                        extras.extend(clause(c) for c in count_step(current[j], hole(cell),
                                                                     prev[j], prev[j - 1]))
                    prev = current
                extras.extend((clause((-prev[target + 1],)), clause((prev[target],))))
        return (f"p cnf {highest} {self.rows + len(extras)}\n".encode("ascii")
                + self.base + b"".join(extras))


def with_units(data, literals):
    header, _, rows = data.partition(b"\n")
    _, _, variables, count = header.split()
    units = [clause((i,)) for i in literals]
    return f"p cnf {int(variables)} {int(count) + len(units)}\n".encode("ascii") + rows + b"".join(units)


def masks():
    outside = QUADRANTS[0] - WINDOWS[0]
    representatives = {min(p, p[::-1]) for p in outside}
    groups = {f"strip-corner-rows-{start:02}-{start+3:02}": set(product(range(start, start+4), (16, 17)))
              for start in range(0, 16, 4)}
    groups["interior"] = {p for p in representatives if p[0] >= 16}
    groups["strip-middle"] = set(product(range(16), (18, 19)))
    groups["strip-midline"] = set(product(range(16), (20, 21)))
    require(len(outside) == 228 and len(representatives) == 117, "wrong outside-window site orbit")
    return outside, representatives, groups


def check_masks(groups, representatives):
    require(Counter(p for group in groups.values() for p in group) == Counter(representatives),
            "deficient corner masks overlap or omit a site")


def check(inputs):
    tiles = box_tiles()
    actions = square_action(tiles)
    orbits = Counter(min(tuple(p[i] for i in action) for action in actions) for p in product(range(5), repeat=4))
    survivors = {p: size for p, size in orbits.items() if min(p) >= 2}
    require(len(orbits) == 120 and len(survivors) == 21, "wrong balanced orbit count")
    f = BalancedCNF(dict(enumerate(tiles, 1)))
    direct = inputs.manifests["historical-balanced"]["cases"]
    seen = set()
    for row in direct:
        profile = tuple(row["clockwise_window_holes"])
        label = "384-c" + "".join(map(str, profile))
        require(label == row["label"] and row["orbit_size"] == survivors[profile],
                f"{label}: wrong direct orbit")
        require(row["clockwise_quadrant_holes"] == [4] * 4, f"{label}: quadrant caps differ")
        inputs.match(label, f.formula(profile))
        seen.add(profile)
    require(len(direct) == 19 and set(survivors) - seen == {(3, 4, 4, 4), (4, 4, 4, 4)},
            "surviving profiles omit or repeat a direct case")
    print("BALANCED 120 window orbits, 21 survive the corner floor, 19 exact direct CNFs")

    outside, reps, groups = masks()
    check_masks(groups, reps)
    reduced = {k: v for k, v in groups.items() if k != "strip-corner-rows-04-07"}
    reject(lambda: check_masks(reduced, reps), "omitted deficient corner row group")
    parent = f.formula((3, 4, 4, 4))
    regenerated_mids = {}
    corner_strip = set(product(range(16), (16, 17)))
    for name, allow in groups.items():
        label = "384-c3444/" + name
        require(inputs.cases[label]["representatives"] == len(allow), f"{label}: wrong declared mask count")
        if name.startswith("strip-corner-rows"):
            # First restrict the full strip. Then turn off the rows of the strip outside this group.
            excluded = sorted(outside - corner_strip) + sorted(corner_strip - allow)
        else:
            excluded = sorted(outside - allow)
        regenerated = with_units(parent, [-hole(p) for p in excluded])
        inputs.match(label, regenerated)
        if name in ("strip-middle", "strip-midline"):
            regenerated_mids[name] = regenerated
    reject(lambda: inputs.match("384-c3444/strip-midline", regenerated_mids["strip-middle"]),
           "middle strip substituted for the midline strip")

    take = (0, 21)
    require(all(take not in window for window in WINDOWS), "required edge cell is in a hole window")
    matches = sorted(touching(tiles, {take}))
    require(matches == [77, 78, 80, 81, 82, 85, 86, 87], "wrong mandatory edge tile IDs")
    parent = f.formula((4, 4, 4, 4))
    for t in matches:
        label = f"384-c4444/edge-{t}"
        require(inputs.cases[label]["edge_tile_variable"] == t, "declared edge tile differs")
        inputs.match(label, with_units(parent, [t]))
    print("BALANCED c3444 seven disjoint masks, 117 transpose representatives; c4444 eight edge units")
