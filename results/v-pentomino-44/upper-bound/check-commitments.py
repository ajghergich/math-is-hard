"""Check the public proof indexes and their finite case partitions."""

from collections import Counter
from copy import deepcopy
from itertools import product
import json
from pathlib import Path
import re


HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load(name):
    return json.loads((HERE / name).read_bytes())


def orbit(profile):
    result = set()
    for cycle in (profile, profile[::-1]):
        for i in range(4):
            result.add(cycle[i:] + cycle[:i])
    return result


def index(rows, verdict_key):
    cases = {}
    for row in rows:
        label = row["label"]
        require(label not in cases, f"duplicate label {label}")
        require(row[verdict_key] == "s VERIFIED", f"{label}: expected successful verdict")
        for name, value in row.items():
            if name.endswith("_sha256"):
                require(bool(re.fullmatch("[0-9a-f]{64}", value)), f"{label}: invalid {name}")
            if name.endswith("_bytes"):
                require(type(value) is int and value > 0, f"{label}: invalid {name}")
        require(row["proof_raw_bytes"] > 0, f"{label}: missing proof size")
        cases[label] = row
    formulas = {row["cnf_sha256"] for row in rows}
    require(len(formulas) == len(cases), "duplicate CNF digest in proof index")
    return cases


def check_profiles():
    sizes = {
        (3, 3, 3, 7): 4, (3, 3, 4, 6): 8, (3, 3, 5, 5): 4,
        (3, 4, 3, 6): 4, (3, 4, 4, 5): 8, (3, 4, 5, 4): 4,
        (3, 5, 3, 5): 2, (4, 4, 4, 4): 1,
    }
    observed = Counter(min(orbit(p)) for p in product(range(3, 8), repeat=4) if sum(p) == 16)
    require(observed == sizes, "incorrect minimum-three and balanced quadrant split")


def check_historical(data):
    cases = index(data["cases"], "original_checker_verdict")
    all_windows = {min(orbit(p)) for p in product(range(5), repeat=4)}
    surviving = {p for p in all_windows if min(p) >= 2}
    require(len(all_windows) == 120 and len(surviving) == 21, "wrong balanced profile count")
    require(len(cases) == 19, "expected 19 historical balanced cases")
    require(sum(r["proof_raw_bytes"] for r in cases.values()) == 16_592_778_389,
            "wrong historical byte total")
    require(sum(r["earlier_independent_replay"] for r in cases.values()) == 5,
            "wrong count of additional historical replays")
    expected = surviving - {(3, 4, 4, 4), (4, 4, 4, 4)}
    observed = set()
    for label, row in cases.items():
        p = tuple(row["clockwise_window_holes"])
        require(label == "384-c" + "".join(map(str, p)), "historical profile label mismatch")
        require(row["clockwise_quadrant_holes"] == [4] * 4, f"{label}: wrong quadrant counts")
        require(p == min(orbit(p)) and row["orbit_size"] == len(orbit(p)), f"{label}: wrong orbit")
        require(row["original_checker_exit"] == 0, f"{label}: checker failed")
        observed.add(p)
    require(observed == expected, "missing historical balanced orbit")


def check_selected(data):
    cases = index(data["cases"], "replay_verdict")
    branches = data["branches"]
    require(len(cases) == 25 and len(branches) == 29, "wrong selected roster size")
    require(sum(r["proof_raw_bytes"] for r in cases.values()) == 21_017_319_968,
            "wrong selected byte total")
    left, right = (set(branches[k]) for k in ("3445", "3535"))
    shared = {"3535/local-" + k for k in ("P11", "N01", "N10", "N11", "forbidden-P01")}
    require((len(left), len(right)) == (14, 16), "wrong dependency count by profile")
    require(left | right == set(cases), "incomplete selected roster")
    require(left & right == shared == set(data["shared_local_pairs"]), "wrong shared local dependencies")
    for label, dependencies in branches.items():
        require(len(dependencies) == len(set(dependencies)), f"{label}: repeated dependency")
        require(set(dependencies) <= set(branches[label[:4]]), f"{label}: out-of-scope dependency")
    singleton = {"3535/" + k for k in ("both-one", "elbow-5x5-negation", "one-profile-22", "many-profile-22")}
    require(set(branches["3535/opposite-elbows/one-hole-window-at-either"]) == singleton,
            "missing dependency for the singleton opposite-elbow branch")


def check_other(data):
    groups = data["groups"]
    require({k: len(v) for k, v in groups.items()} == {
        "corner-and-two-hole-prerequisites": 7, "two-hole-direct": 24,
        "minimum-three-early": 2, "3355-signed-interface": 8,
        "minimum-three-whole": 2, "balanced-subdivision": 15,
    }, "wrong count for additional proof commitments")
    cases = index([row for rows in groups.values() for row in rows], "checked_verdict")

    rows = data["two_hole_budget_map"]
    keys = {(r["pattern"], r["top"], r["left"]) for r in rows}
    expected = {(a, x, y) for a, x, y in product("AB", range(6, 11), range(6, 11)) if x + y <= 16}
    require(len(rows) == 30 and keys == expected, "incomplete ordered two-hole budget split")
    require(len({r["leaf"] for r in rows}) == 26, "wrong distinct two-hole budget leaf count")
    for r in rows:
        x, y, label = r["top"], r["left"], r["leaf"]
        require(r["quadrants_clockwise_NW_NE_SE_SW"] == [2, x - 2, 18 - x - y, y - 2],
                f"{label}: wrong clockwise counts")
        require(cases[label]["cnf_sha256"] == r["cnf_sha256"], f"{label}: budget digest mismatch")

    interface = groups["3355-signed-interface"]
    driver = [r for r in interface if r["group"] is None]
    require(len(driver) == 1, "expected one 3355 driver")
    residue_sets = []
    for row in interface:
        if row["group"] is not None:
            residue, modulus = row["group"]
            residue_sets.append(set(range(residue, 2262, modulus)))
    require(Counter(i for group in residue_sets for i in group) == Counter(range(2262)),
            "3355 residue groups miss or repeat signed conjunctions")

    prefix = "384-c3444/"
    corner = set(product(range(16), repeat=2))
    outside = set(product(range(22), repeat=2)) - corner
    reps = {min((r, c), (c, r)) for r, c in outside}
    masks = {f"strip-corner-rows-{r:02}-{r+3:02}": set(product(range(r, r+4), (16, 17)))
             for r in range(0, 16, 4)}
    masks["interior"] = {(r, c) for r, c in reps if r >= 16}
    masks["strip-middle"] = set(product(range(16), (18, 19)))
    masks["strip-midline"] = set(product(range(16), (20, 21)))
    require(len(outside) == 228 and len(reps) == 117, "wrong deficient-corner orbit size")
    require(Counter(p for mask in masks.values() for p in mask) == Counter(reps),
            "deficient-corner masks overlap or miss representatives")
    for name, mask in masks.items():
        require(cases[prefix + name]["representatives"] == len(mask), f"{name}: wrong site count")
    require(cases[prefix + "strip-middle"]["cnf_sha256"] != cases[prefix + "strip-midline"]["cnf_sha256"],
            "middle and midline require distinct formulas")

    touching = set()
    tiles = set()
    horizontal = vertical = both = 0
    for i, (r, c, bottom, right) in enumerate(product(range(42), range(42), (0, 2), (0, 2)), 1):
        cells = frozenset({(r + bottom, c + j) for j in range(3)}
                          | {(r + j, c + right) for j in range(3)})
        tiles.add(cells)
        across_row = len({a // 22 for a, _ in cells}) == 2
        across_col = len({b // 22 for _, b in cells}) == 2
        horizontal += across_row
        vertical += across_col
        both += across_row and across_col
        if (0, 21) in cells:
            touching.add(i)
    edges = {r["edge_tile_variable"] for r in groups["balanced-subdivision"] if "edge_tile_variable" in r}
    require((len(tiles), horizontal, vertical, both) == (7056, 336, 336, 16),
            "wrong whole-board placement or crossing census")
    require(edges == touching and len(touching) == 8, "wrong mandatory edge split")
    for tile in touching:
        require(cases[f"384-c4444/edge-{tile}"]["edge_tile_variable"] == tile, "wrong edge label")


def reject(check, broken, message):
    try:
        check(broken)
    except ValueError:
        print("PASS: rejected " + message)
    else:
        raise ValueError("accepted " + message)


if __name__ == "__main__":
    historical = load("historical-balanced.json")
    selected = load("selected-3445-3535.json")
    other = load("other-pairs.json")
    check_profiles()
    check_historical(historical)
    check_selected(selected)
    check_other(other)
    print("PASS: 19 historical, 25 selected and 58 additional proof commitments")
    print("PASS: quadrant profiles, 30 two-hole budgets, 117 corner sites and eight edge cases")
    broken = deepcopy(historical)
    broken["cases"].pop()
    reject(check_historical, broken, "a missing historical balanced case")
    broken = deepcopy(selected)
    broken["branches"]["3535/opposite-elbows/one-hole-window-at-either"].remove("3535/many-profile-22")
    reject(check_selected, broken, "a missing singleton-branch dependency")
    broken = deepcopy(other)
    wrong = {r["label"]: r for r in broken["groups"]["balanced-subdivision"]}
    wrong["384-c3444/strip-midline"]["cnf_sha256"] = wrong["384-c3444/strip-middle"]["cnf_sha256"]
    reject(check_other, broken, "a substituted midline formula")
