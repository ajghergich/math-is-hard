"""Hand-computed forests for the corner reader, independent of any search."""
import json
from pathlib import Path
import struct
import subprocess
import sys

HERE = Path(__file__).resolve().parent
READER = Path(sys.argv[1]).resolve()
FIXTURES = Path(sys.argv[2]).resolve()
FIXTURES.mkdir(exist_ok=True)
ZERO = (0, 0, 0)
SAME_POINT = (1, 2, 3)
checks = 0


def run(name, n, h, w, color, triples, words, expected, message, literal=False):
    global checks
    manifest = FIXTURES / (name + ".txt")
    cert = FIXTURES / (name + ".raw")
    manifest.write_text("".join("%d %d %d\n" % t for t in triples))
    cert.write_bytes(b"".join(struct.pack("<H", k) for k in words))
    args = [READER, str(n), str(h), str(w), str(color), manifest.name, cert.name]
    if literal:
        args.append("--show-first")
    proc = subprocess.run(args, cwd=FIXTURES, capture_output=True, text=True)
    output = proc.stdout + proc.stderr
    print(name, "exit", proc.returncode, output.strip())
    if proc.returncode != expected or message not in output:
        raise RuntimeError(name)
    checks += 1
    if literal:
        witness = json.loads(proc.stdout.splitlines()[0])
        witness_file = FIXTURES / (name + ".json")
        witness_file.write_text(json.dumps({"n": n, "placements": witness["copies"]}) + "\n")
        args = [sys.executable, "-B", HERE / "check_literal.py", witness_file.name]
        proc = subprocess.run(args, cwd=FIXTURES, capture_output=True, text=True)
        print("literal", "exit", proc.returncode, proc.stdout.strip(), proc.stderr.strip())
        if proc.returncode != 0:
            raise RuntimeError("literal checker rejected control tiling")
        checks += 1
        damaged = json.loads(witness_file.read_text())
        damaged["placements"][1][0] = damaged["placements"][0][0]
        path = FIXTURES / "damaged.json"
        path.write_text(json.dumps(damaged) + "\n")
        args[-1] = path.name
        proc = subprocess.run(args, cwd=FIXTURES, capture_output=True, text=True)
        print("damaged literal", "exit", proc.returncode, proc.stdout.strip(), proc.stderr.strip())
        if proc.returncode == 0:
            raise RuntimeError("literal checker accepted damaged tiling")
        checks += 1


# The four 2x2 quadrant poses partition the 4x4 square. All four prototype
# cells are forced with zero codes; (1,2,3) forces only the origin.
run("four-square", 4, 2, 2, 0, [ZERO, SAME_POINT],
    [65534, 1, 4, 5, 65534], 3, "solutions=2", literal=True)
run("false-invalid", 4, 2, 2, 0, [ZERO], [65532], 1, "bad pivot")
run("hidden-solution", 4, 2, 2, 0, [ZERO], [65535], 1, "no counting rule")
run("early-solution", 4, 2, 2, 0, [SAME_POINT], [65534], 1, "wrong number")
run("interior-invalid", 4, 2, 2, 0, [SAME_POINT], [1, 65532], 1, "bad pivot")
run("missing-root", 4, 2, 2, 0, [ZERO, SAME_POINT], [65534], 1, "ends before")
run("trailing-word", 4, 2, 2, 0, [ZERO], [65534, 65534], 1, "trailing")
run("duplicate-root", 4, 2, 2, 0, [ZERO, ZERO], [65534, 65534], 1, "duplicate manifest")
# Each of the corner poses can occur without an image collision on the single
# forced point, but n=3 permits only three placements.
run("too-many-poses", 3, 2, 2, 0, [SAME_POINT], [65532], 0, "invalid=1")
# With color disabled, four forced corners overlap at the 3x3 boxes' boundaries.
run("collision", 5, 3, 3, 0, [ZERO], [65532], 0, "invalid=1")
run("missing-invalid", 5, 3, 3, 0, [ZERO], [65535], 1, "needs word 65532")
# With color enabled the four (even,even) source corners also exceed the cap.
run("odd-color-cap", 5, 3, 3, 1, [ZERO], [65532], 0, "invalid=1")
# Three singletons cover all possible extra prototype cells. Four cells
# total are too few on side five. Omitting any singleton gaps the proof.
packing = [65533, 0, 3, 1, 1, 1, 2, 1, 3]
run("packing", 5, 2, 2, 1, [SAME_POINT], packing, 0, "closed=1")
run("packing-gap", 5, 2, 2, 1, [SAME_POINT], [65533, 0, 2, 1, 1, 1, 2], 1, "omits")
run("counting", 5, 2, 2, 1, [ZERO], [65535], 0, "closed=1")
print("PASS", checks, "corner-forest and literal checks")
