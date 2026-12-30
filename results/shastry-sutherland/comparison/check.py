"""Calculate widths for the documented LTS snapshot. No network or third-party dependencies."""
from decimal import Decimal
from fractions import Fraction as Q
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
data = json.loads((ROOT / "proposals.json").read_text())
records = data["open_proposals"]
assert len(records) == len({r["pr"] for r in records}) == 31
assert sum(r["draft"] for r in records) == 2
for record in records:
    a, b = map(Q, record["interval"])
    assert 0 <= a <= b
    assert record["path"].startswith("evidence/physics/" + data["problem"] + "/")
    assert record["path"].endswith("/claim.json")
    assert len(record["head"]) == 40 and int(record["head"], 16) > 0


def strongest(rows):
    return max(Q(r["interval"][0]) for r in rows), min(Q(r["interval"][1]) for r in rows)


def width(pair):
    lower, upper = pair
    assert lower < upper
    return upper - lower


def reduction(pair, base):
    return 100 * (1 - width(pair) / width(base))


def display(value, digits):
    return format(Decimal(value.numerator) / Decimal(value.denominator), f".{digits}f")


def compact(side):
    f = ROOT.parent / "lts" / side / "claim.json"
    return tuple(map(Q, json.loads(f.read_text())["interval"]))


others = [r for r in records if r["author"] != "ajghergich"]
for rows in (records, others):
    assert strongest(rows) == strongest([r for r in rows if not r["draft"]])
original = tuple(map(Q, data["launch_thresholds"]))
external = strongest(others)
snapshot = strongest(records)
assert external == (Q("0.65227935"), Q("0.67918"))
assert [(r["pr"], r["author"]) for r in others if Q(r["interval"][0]) == external[0]] == [(324850, "magnusbjorklof")]
assert [(r["pr"], r["author"]) for r in others if Q(r["interval"][1]) == external[1]] == [(383949, "green87945")]
assert snapshot == (external[0], Q("0.6785"))
compact_pair = compact("lower")[0], compact("upper")[1]
full = Q(131414493, 200000000), Q(67763, 100000)
assert width(full) == Q("0.020557535")
assert external[0] < compact_pair[0] < full[0] < full[1] < compact_pair[1] < external[1]
print("Open proposals as of", data["as_of_utc"])
print("Interval | Lower | Upper | Width | Reduction from LTS thresholds")
for label, pair in (("LTS thresholds", original), ("Other authors", external),
                    ("All open at snapshot", snapshot), ("Compact programs", compact_pair),
                    ("Research bounds", full)):
    print(label, *(display(q, 9) for q in (*pair, width(pair))),
          display(reduction(pair, original), 6) + "%", sep=" | ")
print("Reduction relative to other authors:", display(reduction(full, external), 6) + "%")
print("Changes at lower and upper ends:", display(full[0] - external[0], 9),
      display(external[1] - full[1], 9))
print("Percentage points on original scale:", display(reduction(full, original) - reduction(external, original), 6))
by_pr = {r["pr"]: tuple(map(Q, r["interval"])) for r in records}
prior, first = by_pr[258009], by_pr[262576]
assert width(prior) == Q("0.03199") and width(first) == Q("0.02856")
print("Earlier comparison relative to #258009:", display(reduction(first, prior), 6) + "%")
print("Full calculations relative to #258009:", display(reduction(full, prior), 6) + "%")
print("This compares intervals. It does not verify the underlying proofs.")
