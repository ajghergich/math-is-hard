"""Verify the G20 package and check the saved numerical results."""
import argparse
import hashlib
import json
import os
from fractions import Fraction as F
from pathlib import Path
import re
import shlex
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
RUN = ROOT / "calculation"
HIGH = "methods/highrank/d20"
TABLE = HIGH + "/runs/d20/g20/patched"
STATE = "25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780"
ENV = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONINTMAXSTRDIGITS="200000",
           PYTHONHASHSEED="0", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1",
           NUMEXPR_NUM_THREADS="1")
HASH = re.compile(rb"(?<![a-f0-9])[0-9a-f]{64}(?![a-f0-9])")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def verify():
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise SystemExit("Enable Python assertions.")
    seen = {}
    for row in (ROOT / "SHA256SUMS").read_text().splitlines():
        checksum, name = row.split("  ", 1)
        path = ROOT / name
        assert name not in seen and ROOT in path.resolve().parents and not path.is_symlink(), name
        assert digest(path.read_bytes()) == checksum, name
        seen[name] = checksum
    assert "relocated.json" in seen and "calculation/review3/paths.json" in seen
    # Every source and data edit for relocation must be a digest substitution.
    changed = json.loads((ROOT / "relocated.json").read_text())
    old = {after.encode(): before.encode() for before, after in changed.values()}
    for name, (before, after) in changed.items():
        assert seen[name] == after
        p = ROOT / name
        if p.suffix not in (".log", ".txt"):
            original = HASH.sub(lambda m: old.get(m.group(), m.group()), p.read_bytes())
            assert digest(original) == before, name
    for left, right in [
        ("methods/highrank/d20/direct42.json", "small/higher/atoms/direct42.json"),
        ("ordinary/d20/g20/manifest.json", "ordinary/d20/proofcopy3/manifest.json"),
        ("lead/exact-g20.json", "ordinary/d20/g20/state.json"),
    ]:
        assert (RUN / left).read_bytes() == (RUN / right).read_bytes()
    source = (RUN / "independent/finite.py").read_bytes()
    body = source[source.index(b"sys.path.insert(0,str(D))"):]
    assert digest(body) == "9fa8366714ce360e0fe76d797552e32b5958dd9b6d7c764569b66344ab066f2b"
    print("PASS", len(seen), "file hashes and all relocated source and data references", flush=True)


def endpoint(row):
    assert row["state"] == STATE
    final = row["cases"]["all"]
    assert sorted(final["keys"]) == sorted(row["lower_gains"]) and len(final["keys"]) == 11
    m = F(row["prior_floor"]) + sum(map(F, row["lower_gains"].values()))
    assert m == F(final["millionths"]) == F(38951947923, 10**8)
    g, d, t = (F(final[key]) for key in ("g", "D", "endpoint"))
    assert (g, d, t) == (F(3389, 5000), F(7, 625), F(67763, 100000))
    def gap(x):
        return (x*m - 4*10**6*(g-x)*(d+F(3, 8))) / (4*g)
    assert gap(F(final["threshold"])) == 0
    assert gap(t) == F(final["spin_slack"]) == F(13340847106249, 27112000000000)
    assert gap(t) > F("0.49206429") and gap(t-F(1, 10**6)) < 0
    return gap(t)


def quick():
    verify()
    data = (RUN / "review3/paths.json").read_text()
    gap = endpoint(json.loads(data))
    for key, value in [("endpoint", "677629/1000000"), ("D", "1/8"), ("spin_slack", "1")]:
        wrong = json.loads(data)
        wrong["cases"]["all"][key] = value
        try:
            endpoint(wrong)
        except AssertionError:
            continue
        raise AssertionError("accepted altered " + key)
    print("PASS 0.677630, deficit in millionths per spin", gap, "and 3 rejection controls", flush=True)


def receipts(legacy, independent=False):
    def run(command, exe=sys.executable, warnings=()):
        print("Checking", command, flush=True)
        subprocess.run([exe, "-B", *warnings, *shlex.split(command)], cwd=RUN, env=ENV, check=True)
    if independent:
        for name in ("ledger", "geometry", "norms", "audit", "finite", "theta"):
            exe = sys.executable if name in ("finite", "theta") else legacy
            run(f"independent/{name}.py", exe)
        print("PASS six additional G20 checks")
        return
    run("ordinary/d20/receipts20.py")
    run("ordinary/d20/audit20.py g20")
    run("small/higher/g20/check25.py")
    run("review2/receipt.py g20")
    run(f"{HIGH}/reader.py 20 g20 --folder patched --caps caps44.npz --groups patched.jsonl --pairs low.jsonl high.jsonl")
    run(f"{HIGH}/check_patch.py g20 --folder patched --measured controls.jsonl light.jsonl top.jsonl --partial or.jsonl")
    run("review/arithmetic.py d20/runs/d20/g20/patched")
    run("review2/prefix.py 6")
    run("review2/proofgeom.py 6")
    run("ordinary/d20/audit20.py proofcopy3 --log ordinary/d20/njoin-proofcopy3-both.log")
    run("review2/drift.py")
    run(f"{HIGH}/joint_check.py joint --log {HIGH}/joint-g20.log --merge small/higher/atoms/g38.json")
    run("review2/verify38.py")
    run(f"{HIGH}/saved.py {HIGH}/finite-cuts17.json --direct {HIGH}/direct42.json")
    run(f"shift/endmerge.py g20 {TABLE}/minimum-fit.json {TABLE}/minimum-meta.json shift/g20-end1-0.json shift/g20-end1-1.json")
    run("slope/audit.py")
    run("slope/collect.py g20")
    run("review2/balance.py g20/best6.json g20/rbest6.json")
    run("review2/endpoint.py g20/best6.json g20/ibest6.json --check g20/tbest6.json")
    run("review2/affine.py g20/best6.json g20/ibest6.json --check g20/dbest6.json")
    run("polar/rotation_check.py")
    run("geometric/crosscheck.py X", warnings=("-W", "error::RuntimeWarning"))
    run("geometric/patterns.py")
    run("geometric/strips.py")
    run("tailgain/three.py", legacy, ("-W", "ignore::RuntimeWarning"))
    run(f"{HIGH}/cfinal_credit.py best6")
    run(f"{HIGH}/cfinal_short.py best6 --with-finite")
    run("review3/score.py --check review3/pre6.json")
    run("review2/prefix.py 8")
    run("review2/proofgeom.py 8")
    run("review3/score.py --eight --check review3/full8.json")
    run("review3/compare.py")
    run(f"{HIGH}/frontier/read.py paths")
    run("review3/pathscore.py")
    run("independent/ledger.py", legacy)
    print("PASS G20 saved numerical results and rational comparisons through 0.677630")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--independent", action="store_true", help="run the six separate supplementary checks")
    mode.add_argument("--quick", action="store_true", help="check hashes and the final inequality only")
    parser.add_argument("--legacy", default=sys.executable, help="Python executable for the legacy workers")
    args = parser.parse_args()
    quick()
    if not args.quick:
        receipts(os.path.abspath(args.legacy) if os.sep in args.legacy else args.legacy, args.independent)
