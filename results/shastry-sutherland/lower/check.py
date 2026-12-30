"""Check both traces and combine their outward integer bounds with exact arithmetic."""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import product
from math import ceil, lcm
from pathlib import Path
import ast
import json
import re
import sys

if not __debug__:
    raise SystemExit("Enable Python assertions.")
ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT), str(ROOT / "controls")]
import geometry
import replay
import strict
import trace_bounds

OUTPUTS = {
    "primary.stdout": "81ee36a8a28accc2ddaedf1c70c0c648370fab64ebb5fef6713d2344bed2b862",
    "local.stdout": "aa7d0d35001c233059350751abdfcaed011865ae453e030c966c58ab424e1631",
}
INPUT_HASH = "3ba45359b149b4ffd98b542ad5536ad4d214d794ef3463305717145e1feccd2e"
SIZES = (6194, 6066, 5996, 6124, 6031, 6159, 6089, 5961)
PPB, PPT = 10**9, 10**12
B, T, C = F(6523, 10000), F(238, 32853), F(8964, 8963)
TARGET = F(131414493, 200000000)


def charge(text, primary, args):
    """Check the input binding, trial order and all eight local charges."""
    lines = text.splitlines()
    packet = [(Path(name).name, h) for name, h in replay.inputs().items()
              if name.startswith("packet/")]
    assert ast.literal_eval(lines[0].removeprefix("files ")) == packet
    assert int(args[0]) == 8963
    assert lines[1:6] == [
        f"multiple of K {C}", "null site offsets " + args[1], "matching weights " + args[2],
        "108 invariant coefficients, zero signed inventory on both placements",
        "four copies per dimer class at every position on both placements, stabilizer invariant",
    ]
    assert lines[6:9] == primary.splitlines()[:3]
    assert lines[9] == "additional local cushion 1/33554432"
    steps = list(map(int, args[3:]))
    d = lcm(15728640000, 840 * 78643200)
    assert d == 330301440000
    row = 10
    charges = []
    for i, key in enumerate(product((1, -1), repeat=3)):
        for trial in steps:
            line = lines[row]
            row += 1
            if line.startswith(f"trial failed {key} {trial} "):
                continue
            k = ceil(F(trial * d, 18 * PPB))
            prefix = f"accepted {key} ppb {trial} k {k} den {d} extra ppt "
            assert line.startswith(prefix)
            extra = F(int(line[len(prefix):]), PPT)
            m, M = (4, 8) if i < 7 else (8, 8)
            assert 0 <= extra < (F(m, 2**25) - F(SIZES[i], d)) / M
            charges.append(F(18 * k, d) + extra)
            break
        else:
            raise ValueError(f"No successful local trial for {key}")
    alpha = min(charges)
    assert T + alpha < C
    direct = B * C / (C - T - alpha)
    assert lines[row:] == [
        f"local occupation price {alpha} direct endpoint {direct} floor ppb {direct * PPB // 1}",
        "local comparison only. Require the matching whole primary calculation.",
    ]
    return alpha


def combine(primary, local, args):
    """Use the strict pair price and the replacement local charge exactly once."""
    assert primary.splitlines()[-1] == (ROOT / "packet/claim.json").read_text().strip()
    g, r, _, weaker, _ = trace_bounds.verify(primary)
    assert g == B / (1 - T) == F(32853, 50000)
    _, upper, lam, price, base, _ = strict.extract(primary)
    shift, = re.findall(r"effective shift at least (\d+)", primary)
    whitening, = re.findall(r"sum of squared whitening bounds at most (\d+)", primary)
    assert upper == F(int(whitening), PPT)
    assert base == g and lam == (1 - F(r, PPT)**2) / upper
    assert price == T + lam * (F(int(shift), PPT) - T)
    alpha = charge(local, primary, args)
    assert 0 < T < price < C - alpha
    joint = B * C / (C - price - alpha)
    assert joint == B / (1 - (price + alpha) / C) < 1
    # Check the floor again with the looser bound reconstructed from all 20 sectors.
    safe = T + (1 - F(weaker, PPT)**2) * (F(int(shift), PPT) - T) / upper
    assert T < safe <= price
    floor = F(joint * PPB // 1, PPB)
    assert C * (1 - B / floor) <= safe + alpha
    assert price + alpha < C * (1 - B / (floor + F(1, PPB)))
    return r, weaker, price, alpha, joint, floor


def negative_tests(primary, local, args):
    # Test the content checks even if a damaged file has a new digest.
    missing = "\n".join(line for line in primary.splitlines()
                        if not line.startswith(("Reflected Schur test at spin and parity (1, -1)",
                                                "Mixed Gram (1, -1)", "Exact units 1e-12 at (1, -1)")))
    cases = [
        ("missing sector", missing, local),
        ("wrong slab count", primary.replace("packed in 25 slabs", "packed in 26 slabs"), local),
        ("nonpositive reserve", re.sub(r"reserve at least \d+", "reserve at least 0", primary, count=1), local),
        ("wrong aggregate", primary.replace("999985127017", "999985127010"), local),
        ("wrong witness", primary, local.replace(replay.inputs()[replay.WITNESS], "0" * 64)),
        ("missing character", primary, local.replace("accepted (", "missing (", 1)),
        ("wrong charge scale", primary, local.replace("k 349441", "k 349440", 1)),
        ("excessive local reserve", primary, local.replace("extra ppt 1730", "extra ppt 16000", 1)),
        ("wrong direct result", primary, local.replace("floor ppb 657072068", "floor ppb 657072069")),
    ]
    for label, p, q in cases:
        assert (p, q) != (primary, local)
        try:
            combine(p, q, args)
        except (AssertionError, ValueError):
            continue
        raise ValueError(f"Accepted damaged record: {label}")
    print("Rejected", len(cases), "damaged trace pairs")


def main(out):
    assert replay.digest(ROOT / "INPUTS.sha256") == INPUT_HASH
    for name, digest in replay.inputs().items():
        if name != replay.WITNESS:
            assert replay.digest(ROOT / name) == digest, name
    args = json.loads((ROOT / "local-args.json").read_text())
    geometry.check(*[list(map(int, arg.split(","))) for arg in args[1:3]])
    folder = out if out else ROOT / "records"
    if out:
        replay.verify(out, out / replay.WITNESS)
        for tag in ("primary", "local"):
            assert not (out / (tag + ".stderr")).read_bytes()
    for name, expected in OUTPUTS.items():
        actual = replay.digest(folder / name)
        if not out:
            assert actual == expected, name
        print(name, actual, "matches published bytes" if actual == expected else "new output")
    primary, local = [(folder / name).read_text(encoding="ascii") for name in OUTPUTS]
    r, weaker, price, alpha, joint, floor = combine(primary, local, args)
    if not out:
        negative_tests(primary, local, args)
        assert floor == TARGET
    print("8 primary characters, 20 signed sectors, 295771 columns per side, 8 local characters")
    print("Cross ceilings in trillionths, reported and reconstructed", r, weaker)
    print("Strict pair price", price)
    print("Replacement local charge", alpha)
    print("Combined lower endpoint", joint)
    print("Rounded down to billionths", floor, f"({floor * PPB // 1 / PPB:.9f})")
    if floor < TARGET:
        raise SystemExit("The new bounds do not reach the published endpoint.")
    print(json.dumps({"interval": [str(floor), "1"]}))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?", help="fresh output from replay.py")
    main(parser.parse_args().output)
