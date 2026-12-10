"""Rebuild the selected 3445/3535 corner, interface, and elbow refutations."""

from itertools import product

from formula import Formula, add_selectors, full_parent, project
from geometry import BOARD, CELLS, QUADRANTS, box_tiles, half_turn, hole, require, square, touching, transpose
from inputs import load_data, reject
from interfaces import TILES, control_sign, read_cores


QUOTAS = (3, 5, 3, 5)
ORIGIN, A, B, C, D = map(hole, ((0, 0), (0, 2), (2, 0), (0, 1), (1, 0)))
FLAGS = {"P01": (-A, B), "P10": (A, -B), "P11": (A, B)}
FLAGS.update({f"N{i}{j}": (-A, -B, C if i else -C, D if j else -D)
              for i, j in product((0, 1), repeat=2)})
LOCAL = ("N01", "N10", "N11", "P11")


def clone(source):
    copy = Formula(source.top)
    copy.clauses = source.clauses.copy()
    return copy


def units(formula, literals):
    for v in literals:
        formula.add(v)
    return formula


def choices(owned, quotas=QUOTAS):
    region = frozenset.union(*(QUADRANTS[k] for k in owned))
    retained, rows = project(region, TILES, CELLS, {p: hole(p) for p in region})
    f = Formula(8992)
    f.clauses = rows
    for k in owned:
        values = [hole(p) for p in sorted(QUADRANTS[k])]
        cap = quotas[k]
        f.at_most(values, cap)
        if len(owned) > 1 or k == 2:
            f.at_most([-x for x in values], len(values) - cap)
    return retained, f


def local_side(side, lexicographic=False):
    owned = square(side)
    tiles = [t for t in box_tiles(side + 2) if owned.intersection(t)]
    if lexicographic:
        tiles.sort()
    require(set(tiles) == {TILES[i - 1] for i in touching(TILES, owned)}, "local footprints differ")
    holes = {p: len(tiles) + i for i, p in enumerate(sorted(owned), 1)}
    ids, rows = project(owned, tiles, sorted(square(side + 2)), holes)
    require(len(ids) == len(tiles), "local tile count differs")
    f = Formula(len(tiles) + len(owned))
    f.clauses = rows
    return f, holes


def corner_flags(numbered):
    require(touching(numbered, {(0, 0)}) == {1, 2, 3}, "wrong three corner tiles")
    require(touching(numbered, {(0, 1)}) - touching(numbered, {(0, 0)}) == {4, 5, 6},
            "wrong three N00 cover tiles")
    require(transpose(numbered[1]) == numbered[2], "transpose does not exchange the two tips")
    require(tuple(sorted(map(half_turn, numbered[0]))) == numbered[7055],
            "half-turn does not exchange the two elbows")
    swap_ids = {A: B, B: A, C: D, D: C}
    require({(1 if k > 0 else -1) * swap_ids[abs(k)] for k in FLAGS["P01"]} == set(FLAGS["P10"]),
            "transpose does not exchange P01 and P10")
    for bits in product((False, True), repeat=4):
        assignment = dict(zip((A, B, C, D), bits))
        matching = [tag for tag, flags in FLAGS.items() if all(assignment[abs(v)] == (v > 0) for v in flags)]
        require(len(matching) == 1, "missing or repeated corner flag assignment")


def points(profiles):
    return [tuple(map(tuple, profile)) for profile in profiles]


def pruning(inputs, data):
    retained, local = choices((0,))
    require(len(retained) == 1932, "wrong NW quadrant tile count")
    for tag in LOCAL:
        inputs.match("3535/local-" + tag, units(clone(local), (ORIGIN, *FLAGS[tag])))
    forbidden = tuple(map(hole, map(tuple, data["P01_forbidden"])))
    require(len(forbidden) == len(set(forbidden)) == 192, "wrong P01 pruning count")
    require(set(forbidden) <= set(map(hole, QUADRANTS[0])) - {ORIGIN, A, B}, "P01 pruning outside its quadrant")
    units(local, (ORIGIN, *FLAGS["P01"]))
    local.add(*forbidden)
    inputs.match("3535/local-forbidden-P01", local)
    return forbidden


def check_3445(inputs, forbidden):
    parent = full_parent("3445", strengthened=True)
    require(parent.clauses[0] == (1, 2, 3, ORIGIN), "3445 wrong NW cover clause")
    for k in range(3):
        inputs.match(f"3445/3445-{k}", units(clone(parent), (k + 1,)))
    units(parent, (ORIGIN,))
    inputs.match("3445/full-P10", units(clone(parent), FLAGS["P10"]))
    for i in range(1, 4):
        inputs.match(f"3445/full-N00t{i}", units(clone(parent), (*FLAGS["N00"], i + 3)))
    units(parent, (*FLAGS["P01"], *(-v for v in forbidden)))
    zone = tuple(sorted(set(map(hole, square(15))) - set(forbidden) - {ORIGIN, A, B}))
    require(len(zone) == 85, "wrong P01 near/far split")
    near = clone(parent)
    near.add(*zone)
    inputs.match("3445/full-znear-P01", near)
    inputs.match("3445/full-zfar-P01", units(parent, (-v for v in zone)))
    print("3445 exact terminal CNFs; 3 covering tiles, 7 hole flags, 3 N00 tiles and 85-site P01 split")


def check_n00_profiles(pool, reps):
    full_set = {tuple(sorted(p)) for p in pool}
    rep_set = {tuple(sorted(p)) for p in reps}
    images = {transpose(p) for p in rep_set}
    require(len(full_set) == len(pool) == 32 and len(rep_set) == len(reps) == 16,
            "wrong N00 profile counts")
    require(full_set == rep_set | images and not rep_set & images,
            "N00 transpose representatives do not partition all profiles")
    allowed = square(12) - {(0, 0), (0, 1), (1, 0), (0, 2), (2, 0)}
    require(all(len(set(p)) == 2 and set(p) <= allowed for p in full_set), "invalid N00 profile")


def check_3535_hole(inputs, parent, data, forbidden, row, col):
    se, peer = choices((2,))
    rest, drive = choices((0, 1, 3))
    shared = se & rest
    expected = touching(TILES, QUADRANTS[2]) & touching(TILES, BOARD - QUADRANTS[2])
    require(shared == expected and len(shared) == 332 and len(shared & row & col) == 12,
            "wrong southeast interface")
    pcores = read_cores("3535-P01.cores", shared, 5522)
    ncores = read_cores("3535-N00.cores", shared, 3955)
    control_sign(pcores, row & col, "3535 P01")
    control_sign(ncores, row & col, "3535 N00")
    ppeer = clone(peer)
    add_selectors(ppeer, pcores)
    inputs.match("3535/P01-static-peer", ppeer)
    selector, literal = ppeer.clauses[-2]
    ppeer.clauses[-2] = (selector, -literal)
    reject(lambda: inputs.match("3535/P01-static-peer", ppeer), "reversed literal in the 3535 peer")
    del ppeer
    pdriver = units(clone(parent), (ORIGIN, *FLAGS["P01"], *(-v for v in forbidden)))
    pdriver.clauses.extend(tuple(-v for v in c) for c in pcores)
    inputs.match("3535/P01-static-full", pdriver)
    del pdriver

    add_selectors(peer, ncores)
    inputs.match("3535/join-N00-peer", peer)
    del peer
    pool, reps = (points(data[k]) for k in ("N00", "N00_representatives"))
    check_n00_profiles(pool, reps)
    reject(lambda: check_n00_profiles(pool, reps[1:]), "omitted N00 transpose representative")
    local, holes = local_side(12)
    local.at_most(list(holes.values()), 3)
    units(local, (holes[0, 0], *(-holes[p] for p in ((0, 1), (1, 0), (0, 2), (2, 0)))))
    for pair in pool:
        local.add(*(-holes[p] for p in pair))
    inputs.match("3535/local12-N00-negation", local)

    units(drive, (ORIGIN, -B, -A, -C, -D))
    drive.clauses.extend(tuple(-v for v in c) for c in ncores)
    add_selectors(drive, (tuple(map(hole, p)) for p in reps))
    inputs.match("3535/N00-profiles-drive", drive)
    print("3535 hole: 332 shared SE tile IDs, 12 cross both midlines; 5,522 P01 and 3,955 N00 cores; 32/16 N00 profiles")


def constrain_corner(f, numbering, width, single):
    patch = sorted(square(width))
    if single:
        units(f, (numbering(p) if p == (0, 3) else -numbering(p) for p in patch))
    else:
        f.at_most([-numbering(p) for p in patch], len(patch) - 2)


def check_elbows(inputs, parent, data):
    f, holes = local_side(5, lexicographic=True)
    f.add(1)
    f.at_most(list(holes.values()), 1)
    units(f, (-holes[0, 3], -holes[3, 0]))
    inputs.match("3535/elbow-5x5-negation", f)

    singleton, multiple = (points(data[k]) for k in ("singleton", "multiple"))
    one = {tuple(sorted(p)) for p in singleton}
    many = {tuple(sorted(p)) for p in multiple}
    patch = square(5)
    require(len(singleton) == len(one) == 5 and len(multiple) == len(many) == 344,
            "wrong local elbow counts")
    require(all(len(set(p)) == 2 and set(p) <= QUADRANTS[0] - patch for p in one),
            "invalid extra holes in a singleton profile")
    require(all(len(set(p)) == 3 and set(p) <= QUADRANTS[0] and len(patch.intersection(p)) >= 2 for p in many),
            "invalid multiple-hole profile")
    require({transpose(p) for p in many} == many, "multiple-hole profiles not closed under transpose")
    many_rep = sorted(p for p in many if p < transpose(p))
    require(len(many_rep) == 172 and set(many_rep) | {transpose(p) for p in many_rep} == many,
            "multiple-hole representative set differs")
    one_triples = {tuple(sorted(((0, 3), *p))) for p in one}
    peer_any = sorted(one_triples | {transpose(p) for p in one_triples} | many)
    require(len(peer_any) == 354, "singleton SE peer list is incomplete")

    for single, data_order, reps, peers in (
        (True, singleton, sorted(one), peer_any), (False, multiple, many_rep, sorted(many)),
    ):
        tag = "one" if single else "many"
        f, holes = local_side(22)
        f.add(1)
        constrain_corner(f, holes.__getitem__, 5, single)
        f.at_most(list(holes.values()), 3)
        if not single:
            f.at_most([-v for v in holes.values()], len(holes) - 3)
        for profile in data_order:
            f.add(*(-holes[p] for p in profile))
        inputs.match(f"3535/{tag}-profile-22", f)

        joined = clone(parent)
        joined.add(1)
        constrain_corner(joined, hole, 5, single)
        add_selectors(joined, (tuple(map(hole, p)) for p in reps))
        joined.add(7056)
        add_selectors(joined, (tuple(hole(half_turn(q)) for q in p) for p in peers))
        inputs.match(f"3535/both-{tag}", joined)
    print("3535 elbows: 5 and 344 local profiles, 5/172 NW and all 354/344 rotated SE choices")


def dependencies():
    out = {}
    common = {tag: {f"3535/local-{tag}"} for tag in LOCAL}
    for profile in ("3445", "3535"):
        branches = {}
        if profile == "3445":
            n = {f"3445/full-N00t{i}" for i in range(1, 4)}
            p = {"3445/full-znear-P01", "3445/full-zfar-P01", "3535/local-forbidden-P01"}
            branches.update({"NW-elbow": {"3445/3445-0"}, "NW-tip-elbow-at-0-2": {"3445/3445-1"},
                             "NW-tip-elbow-at-2-0": {"3445/3445-2"}})
            branches.update({f"NW-hole/N00/tile-{i+3}": {f"3445/full-N00t{i}"} for i in range(1, 4)})
            holes = {**common, "N00": n, "P01": p, "P10": {"3445/full-P10"}}
        else:
            n = {"3535/N00-profiles-drive", "3535/join-N00-peer", "3535/local12-N00-negation"}
            p = {"3535/P01-static-full", "3535/P01-static-peer", "3535/local-forbidden-P01"}
            holes = {**common, "N00": n, "P01": p, "P10": p}
            arm = {"3535/cover-arm"}
            shared_elbow = {"3535/elbow-5x5-negation", "3535/many-profile-22"}
            one = shared_elbow | {"3535/both-one", "3535/one-profile-22"}
            many = shared_elbow | {"3535/both-many"}
            branches.update({"NW-tip-elbow-at-0-2": arm, "NW-tip-elbow-at-2-0": arm,
                             "opposite-elbows/at-least-two-at-both": many,
                             "opposite-elbows/one-hole-window-at-either": one,
                             "NW-elbow": arm | one | many | set().union(*holes.values())})
        branches["NW-hole"] = set().union(*holes.values())
        branches.update({f"NW-hole/{tag}": leaves for tag, leaves in holes.items()})
        out[profile] = set().union(*branches.values())
        out.update({f"{profile}/{tag}": leaves for tag, leaves in branches.items()})
    return out


def branch_check(branches, expected):
    require(all(len(v) == len(set(v)) for v in branches.values()), "repeated premise")
    require(set(branches) == set(expected), "branch list differs")
    for group, needed in expected.items():
        require(set(branches[group]) == needed, f"{group}: required premises differ")


def check(inputs, row, col):
    corner_flags(TILES)
    data = load_data("corner-profiles.json")
    forbidden = pruning(inputs, data)
    check_3445(inputs, forbidden)
    parent = full_parent("3535", strengthened=True)
    require(parent.clauses[0] == (1, 2, 3, ORIGIN), "3535 wrong NW cover clause")
    inputs.match("3535/cover-arm", units(clone(parent), (2,)))
    check_3535_hole(inputs, parent, data, forbidden, row, col)
    check_elbows(inputs, parent, data)

    expected = dependencies()
    selected = inputs.manifests["selected-3445-3535"]
    branches = selected["branches"]
    branch_check(branches, expected)
    require(len(expected["3445"]) == 14 and len(expected["3535"]) == 16,
            "wrong 3445/3535 dependency counts")
    require(expected["3445"] & expected["3535"] == set(selected["shared_local_pairs"]),
            "wrong shared local dependencies")
    modified = dict(branches)
    tag = "3535/opposite-elbows/one-hole-window-at-either"
    modified[tag] = [case for case in branches[tag] if case != "3535/many-profile-22"]
    reject(lambda: branch_check(modified, expected), "omitted many-profile proof from the singleton branch")
    print("3445/3535 dependencies: 14 and 16, five local pairs shared")
