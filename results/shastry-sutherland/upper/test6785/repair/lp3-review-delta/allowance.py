"""Check exact state and coverage metadata before adding the lp3 bounds."""

import argparse
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path
import json


SOURCE = "bd14bb7606b78eda2987fe97603159d143cd5000d530f482b30a4e911687fb47"
ALPHA = "16777215/16777216"
COUPLING = "1357/2000"
DOWN = Q(1,250)
UP = Q(1,200)
COUNTS = dict(zip(range(4,19,2),(1,2,7,28,124,588,2938,15268)))
CLASSES = (0,6,12,18)
FILES = ("local","cycles-explicit16","cycles-explicit18","cycles-tail",
         *(f"branch-{start}" for start in CLASSES),"bridges")


def require(condition,message):
    if not condition:
        raise ValueError(message)


def load(folder,key):
    path = folder/f"{key}.log"
    lines = path.read_text().splitlines()
    require(lines and lines[-1].startswith("Light exit 0,"),f"incomplete check {key}")
    return [json.loads(line) for line in lines if line.startswith("{")]


def select(rows,stage):
    return [row for row in rows if row["stage"]==stage]


def unique(rows,stage):
    hits = select(rows,stage)
    require(len(hits)==1,f"expected exactly one {stage!r} entry")
    return hits[0]


def R(x):
    return Q.from_float(float(x))


def add(rows,key):
    return sum(R(row[key]) for row in rows)


def printable(x):
    return dict(decimal=float(x),rational=str(x))


def assemble(records):
    require(set(records)==set(FILES),"incomplete batch list")
    contexts = {}
    for key,rows in records.items():
        ctx = unique(rows,"coverage configuration")
        contexts[key] = ctx
        require(ctx["source_sha256"]==SOURCE and ctx["a"]==ALPHA and ctx["coupling"]==COUPLING,
                "source, repair, or coupling mismatch")
        state = unique(rows,"exact positive local state")
        require(state["source_sha256"]==SOURCE and state["a"]==ALPHA,
                "state evidence differs from configuration")
    states = {r["state_sha256"] for r in contexts.values()}
    require(len(states)==1,"exact ket/chart/repair identifier mismatch")
    require(contexts["local"]["role"]=="local" and contexts["local"]["square_requested"]
            and contexts["local"]["controls"],"required local checks absent")

    def check_q(key,role):
        ctx = contexts[key]
        require(ctx["role"]==role and Q(ctx["q_down"])==DOWN,f"wrong role or q_down in {key}")
        if role!="bridges":
            require(Q(ctx["q_up"])==UP,f"wrong q_up in {key}")
        return ctx

    explicit = []
    used = []
    for key,expected in (("cycles-explicit16",list(range(4,17,2))),("cycles-explicit18",[18])):
        c = check_q(key,"cycles")
        require(c["explicit_perimeters"]==expected and c["first_tail_perimeter"] is None
                and c["finite_tail_limit"] is None,f"misplaced explicit perimeter or tail in {key}")
        out = select(records[key],"certified explicit simple cycles")
        require([r["perimeter"] for r in out]==expected,f"missing or duplicate entries in {key}")
        require(all(r["count"]==COUNTS[r["perimeter"]] for r in out),"wrong shape count")
        require(not select(records[key],"certified quadratic map and simple tail"),
                "explicit batch also includes tail data")
        used.extend(expected)
        explicit.extend(out)
    require(used==list(COUNTS),"uncovered explicit perimeters")

    tail = check_q("cycles-tail","cycles")
    first,limit = tail["first_tail_perimeter"],tail["finite_tail_limit"]
    require(tail["explicit_perimeters"]==[] and not
            select(records["cycles-tail"],"certified explicit simple cycles"),
            "tail batch repeats explicit data")
    require(first==max(used)+2 and limit==54,"missing or overlapping tail coverage")
    far = select(records["cycles-tail"],"certified quadratic map and simple tail")
    require([r["spin"] for r in far]==[0,1,2],"missing or repeated spin tail")
    for row in far:
        require(row["first_perimeter"]==first and row["finite_limit"]==limit,
                "tail record conflicts with configuration")
        expected = 3*Q(row["quadratic_rate"])/(1-DOWN)**2
        upper_square = R(row["weighted_geometric_rate_upper"])**2
        require(expected<=upper_square<expected+Q(1,10**10),"inconsistent weighted rate")

    shape_ids = []
    edge_sizes = []
    for start in CLASSES:
        key = f"branch-{start}"
        branch = check_q(key,"branches")
        require((branch["first_index"],branch["stop_index"],branch["total_classes"])==(start,start+6,24),
                "branch batch coverage mismatch")
        rows = select(records[key],"certified short branch")
        require([r["index"] for r in rows]==list(range(start,start+6)),"branch row coverage mismatch")
        shape_ids.extend(r["index"] for r in rows)
        edge_sizes.extend(r["edges"] for r in rows)
        budget = unique(records[key],"short branch budget")
        require((budget["start"],budget["stop"])==(start,start+6),"branch summary coverage mismatch")
        explicit.append(budget)
    require(shape_ids==list(range(24)) and [edge_sizes.count(k) for k in (7,8,9)]==[2,2,20],
            "short branching census mismatch")

    bridge = check_q("bridges","bridges")
    require((bridge["first_explicit_link_length"],bridge["last_explicit_link_length"],
             bridge["first_tail_internal_vertices"],bridge["one_edge_already_counted"])
            ==(1,5,5,True),"missing bridge length or one-edge overlap")
    lengths = select(records["bridges"],"certified square bridges of fixed length")
    require([(r["length"],r["placements"]) for r in lengths]==
            list(enumerate((8,20,60,156,440),start=1)),"bridge length census mismatch")
    bridge_summary = unique(records["bridges"],"certified square bridges excluding length one")
    require(bridge_summary["explicit_length_max"]==5,"bridge range mismatch")

    ordinary_tail = add(far,"finite_norm_upper")+add(far,"far_norm_upper")
    ordinary_tail += R(bridge_summary["rooted_absolute_upper"])
    derivative_tail = add(far,"finite_derivative_upper")+add(far,"far_derivative_upper")
    derivative_tail += R(bridge_summary["absolute_energy_upper"])
    base = unique(records["local"],"verified local reference and responses")
    require(base["g"]==COUPLING,"tree coupling mismatch")
    energy = R(base["tree_energy_plus_3_over_2"][1])
    boundary = R(unique(records["local"],"boundary operator bounds")
                 ["full_boundary_coefficient_per_tile_side_upper"])
    return dict(source_sha256=SOURCE,state_sha256=states.pop(),a=ALPHA,
                g=COUPLING,q_down=str(DOWN),q_up=str(UP),explicit=used,
                tail_first=first,finite_tail_limit=limit,branches=len(shape_ids),
                bridge_first_tail_link=6,
                positive_rooted=printable(UP-ordinary_tail-add(explicit,"rooted_positive_upper")),
                negative_rooted=printable(DOWN-ordinary_tail-add(explicit,"rooted_negative_upper")),
                energy_per_cell=printable(-energy-derivative_tail-add(explicit,"energy_upper")),
                boundary_coefficient=printable(boundary+add(explicit,"boundary_coefficient_upper")))


def controls(records):
    def reject(edit,diagnostic):
        test = deepcopy(records)
        edit(test)
        try:
            assemble(test)
        except ValueError as err:
            require(diagnostic in str(err),f"unexpected rejection for {diagnostic}")
        else:
            raise ValueError(f"bad coverage accepted {diagnostic}")

    def tail_edit(rows,first):
        unique(rows["cycles-tail"],"coverage configuration")["first_tail_perimeter"] = first

    reject(lambda rows:tail_edit(rows,22),"missing or overlapping tail")
    reject(lambda rows:tail_edit(rows,18),"missing or overlapping tail")
    reject(lambda rows:rows["cycles-explicit18"].remove(
        unique(rows["cycles-explicit18"],"certified explicit simple cycles")),"missing or duplicate")
    reject(lambda rows:unique(rows["branch-6"],"coverage configuration").update(q_up="1/100"),
           "wrong q_up")
    reject(lambda rows:unique(rows["branch-12"],"coverage configuration").update(state_sha256="0"*64),
           "identifier mismatch")
    reject(lambda rows:unique(rows["bridges"],"coverage configuration").update(first_tail_internal_vertices=6),
           "missing bridge length")
    print(json.dumps(dict(stage="negative controls",gap=True,overlap=True,dropped_perimeter=True,
                          wrong_q=True,wrong_state=True,missed_bridge_length=True)))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--logs",type=Path,default=Path("logs"))
    p.add_argument("--controls",action="store_true")
    a = p.parse_args()
    records = {key:load(a.logs,key) for key in FILES}
    print(json.dumps(assemble(records),indent=2))
    if a.controls:
        controls(records)


if __name__=="__main__":
    main()
