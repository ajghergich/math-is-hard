#!/usr/bin/env python3
"""Independent check of the table literals in AngellAC/Defs.lean and the map lists in AngellAC/Upper.lean.

1. Rebuilds FDE, AC2, NC and N7 from their textbook definitions (no tables typed in) and compares cell for cell.
2. If a spec file is given (LEAN-SPEC.md), parses its tables and maps and compares those too.

usage: python3 check_tables.py [SPEC.md]
"""
import ast
import itertools
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def lean_lists(path):
    """Map `def NAME ... := <literal>` to the parsed list literal, for list-valued defs."""
    text = Path(path).read_text()
    text = re.sub(r"--[^\n]*", "", text)
    out = {}
    for m in re.finditer(r"def\s+([\w.]+)\s*:\s*List[^:]*:=\s*(\[)", text):
        i, depth = m.start(2), 0
        for j in range(i, len(text)):
            depth += {"[": 1, "]": -1}.get(text[j], 0)
            if depth == 0:
                out[m.group(1)] = ast.literal_eval(text[i:j + 1])
                break
    for m in re.finditer(r"def\s+(\w+)\s*:\s*Fin[^\n]*\n?\s*mapOf\s+\w+\s+\w+\s+\(by decide\)\s*(\[[^\]]*\])", text):
        out["map." + m.group(1)] = ast.literal_eval(m.group(2))
    return out


def table(vals, op):
    return [[vals.index(op(a, b)) for b in vals] for a in vals]


def build():
    # FDE as (told true, told false); order B T F N.
    fde = [(1, 1), (1, 0), (0, 1), (0, 0)]
    f_meet = lambda a, b: (a[0] & b[0], a[1] | b[1])
    f_join = lambda a, b: (a[0] | b[0], a[1] & b[1])
    f_neg = lambda a: (a[1], a[0])
    FDE = dict(meet=table(fde, f_meet), join=table(fde, f_join), neg=[fde.index(f_neg(a)) for a in fde],
               des=[i for i, a in enumerate(fde) if a[0] == 1])
    # AC2: t b n f, join-semilattice with n identity, b absorbing, t.f = b; neg swaps t, f; designated n, f.
    ac = ["t", "b", "n", "f"]

    def a_op(x, y):
        if x == y:
            return x
        if x == "n":
            return y
        if y == "n":
            return x
        return "b"
    a_neg = {"t": "f", "f": "t", "b": "b", "n": "n"}
    AC2 = dict(op=table(ac, a_op), neg=[ac.index(a_neg[x]) for x in ac], des=[ac.index("n"), ac.index("f")])
    # NC: K x K, weak Kleene, twist operations (Ferguson Def. 4); designated {t} x K; neg swaps coordinates.
    K = ["f", "u", "t"]

    def wk_and(x, y):
        return "u" if "u" in (x, y) else ("t" if x == y == "t" else "f")

    def wk_or(x, y):
        return "u" if "u" in (x, y) else ("f" if x == y == "f" else "t")
    nc = [(a, b) for a in K for b in K]
    NC = dict(meet=table(nc, lambda p, q: (wk_and(p[0], q[0]), wk_or(p[1], q[1]))),
              join=table(nc, lambda p, q: (wk_or(p[0], q[0]), wk_and(p[1], q[1]))),
              neg=[nc.index((b, a)) for a, b in nc], des=[i for i, p in enumerate(nc) if p[0] == "t"])
    # N7: compute in FC = FDE x AC2, then collapse (x, y) -> (x, y) if x = N else (x, b).
    names = "BTFN"
    fc = [(x, y) for x in range(4) for y in range(4)]
    col = lambda p: p if names[p[0]] == "N" else (p[0], ac.index("b"))
    n7 = [(names.index(x), ac.index(y)) for x, y in
          [("F", "b"), ("N", "b"), ("B", "b"), ("T", "b"), ("N", "n"), ("N", "t"), ("N", "f")]]
    fc_meet = lambda p, q: (FDE["meet"][p[0]][q[0]], AC2["op"][p[1]][q[1]])
    fc_join = lambda p, q: (FDE["join"][p[0]][q[0]], AC2["op"][p[1]][q[1]])
    fc_neg = lambda p: (FDE["neg"][p[0]], AC2["neg"][p[1]])
    # N7 is closed under the FC operations, so col leaves these results unchanged.
    N7 = dict(meet=table(n7, lambda p, q: col(fc_meet(p, q))), join=table(n7, lambda p, q: col(fc_join(p, q))),
              neg=[n7.index(col(fc_neg(p))) for p in n7],
              des=[i for i, (x, y) in enumerate(n7)
                   if (names[x] != "N" and x in FDE["des"]) or (names[x] == "N" and y in AC2["des"])])
    FCneg = [fc.index(fc_neg(p)) for p in fc]
    FCdes = [i for i, p in enumerate(fc) if p[0] in FDE["des"] and p[1] in AC2["des"]]
    return FDE, AC2, NC, N7, FCneg, FCdes


def parse_spec(path):
    text = Path(path).read_text()
    sections = re.split(r"\n## ", text)
    spec = {}
    for sec in sections:
        head = sec.split("\n", 1)[0]
        key = head.split()[0]
        body = sec.split("\n", 1)[1] if "\n" in sec else ""
        for line in body.splitlines():
            m = re.match(r"\s*(meet = join|meet|join|neg|\w+)\s*(?::\s*\S+\s*->\s*\S+\s*)?(?:index list\s*)?.*?(\[\[.*?\]\]|\[[\d,\s]+\])", line)
            if not m:
                continue
            name = m.group(1)
            lit = re.search(r"(\[\[.*?\]\]|\[[\d,\s]+\])", line[len(name):]).group(1)
            spec[(key, name)] = ast.literal_eval(lit)
        md = re.search(r"designated .*?= \{([\d,\s]+)\}", head + "\n" + body)
        if md:
            spec[(key, "des")] = [int(t) for t in md.group(1).split(",")]
    return spec


def main():
    lean = lean_lists(HERE / "AngellAC/Defs.lean")
    lean.update(lean_lists(HERE / "AngellAC/Upper.lean"))
    FDE, AC2, NC, N7, FCneg, FCdes = build()
    fails = 0

    def cmp(label, a, b):
        nonlocal fails
        ok = a == b
        fails += not ok
        print(("ok   " if ok else "FAIL ") + label)
        if not ok:
            print("   lean:", a, "\n   ref: ", b)

    print("-- Lean literals vs rebuild from definitions")
    for nm, ref in [("FDE", FDE), ("AC2", AC2), ("AngNC", NC), ("N7", N7)]:
        for f in ref:
            cmp(f"{nm}.{f}", lean[f"{nm}.{f}T"], ref[f])
    # AngFC neg/des literal inside AngFC_matches_spec
    up = re.sub(r"--[^\n]*", "", (HERE / "AngellAC/Upper.lean").read_text())
    m = re.search(r"theorem AngFC_matches_spec.*?(\[[\d,\s]+\]).*?(\[[\d,\s]+\])\.contains", up, re.S)
    cmp("AngFC.neg (spec literal in Upper.lean)", ast.literal_eval(m.group(1)), FCneg)
    cmp("AngFC.des (spec literal in Upper.lean)", ast.literal_eval(m.group(2)), FCdes)

    if len(sys.argv) > 1:
        print("-- Lean literals vs spec file", sys.argv[1])
        spec = parse_spec(sys.argv[1])
        pairs = [(("FDE", "meet"), "FDE.meetT"), (("FDE", "join"), "FDE.joinT"), (("FDE", "neg"), "FDE.negT"),
                 (("FDE", "des"), "FDE.desT"), (("AC2", "meet = join"), "AC2.opT"), (("AC2", "neg"), "AC2.negT"),
                 (("AC2", "des"), "AC2.desT"), (("NC", "meet"), "AngNC.meetT"), (("NC", "join"), "AngNC.joinT"),
                 (("NC", "neg"), "AngNC.negT"), (("NC", "des"), "AngNC.desT"), (("N7", "meet"), "N7.meetT"),
                 (("N7", "join"), "N7.joinT"), (("N7", "neg"), "N7.negT"), (("N7", "des"), "N7.desT"),
                 (("Maps", "pi1"), "map.pi1"), (("Maps", "pi2"), "map.pi2"), (("Maps", "iota1"), "map.iota1"),
                 (("Maps", "iota2"), "map.iota2"), (("Maps", "h"), "map.h"), (("Maps", "s"), "map.s"),
                 (("Maps", "j1"), "map.j1"), (("Maps", "j2"), "map.j2")]
        for sk, lk in pairs:
            if sk not in spec:
                print("FAIL spec entry not found:", sk)
                fails += 1
                continue
            cmp(f"{lk} vs spec {sk}", lean[lk], spec[sk])
        cmp("AngFC.neg vs spec FC neg", FCneg, spec[("FC", "neg")])
        cmp("AngFC.des vs spec FC des", FCdes, spec[("FC", "des")])
    print("TABLES PASS" if fails == 0 else f"TABLES FAIL ({fails})")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
