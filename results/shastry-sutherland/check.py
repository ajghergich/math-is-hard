"""Check the saved evidence for the two research bounds and their LTS comparisons."""
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
ID = "shastry-sutherland-dimer-phase-boundary"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def get(path):
    return json.loads((ROOT / path).read_text(encoding="utf-8"))


def inventory():
    seen = set()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ", 1)
        path = ROOT / name
        assert name not in seen and ROOT in path.resolve().parents, name
        assert not path.is_symlink() and sha(path) == expected, name
        seen.add(name)
    assert {"README.md", "check.py", "shastry-sutherland-bounds.pdf",
            "upper/SHA256SUMS", "lower/SHA256SUMS", "comparison/proposals.json",
            "lts/hosted.json"}.issubset(seen)
    print("PASS", len(seen), "release file digests")


def run(*args):
    p = subprocess.run([sys.executable, "-IBu", *args], cwd=ROOT,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if p.returncode or p.stderr:
        sys.stdout.buffer.write(p.stdout)
        sys.stderr.buffer.write(p.stderr)
        raise SystemExit(f"Could not verify {args[0]}")
    return p.stdout.decode("utf-8")


def check_hosted():
    data = get("lts/hosted.json")
    assert set(data) == {"lower", "upper"}
    for name, number, claimed in (("lower", 405940, ["32753/50000", "1"]),
                                  ("upper", 402548, ["1/2", "1357/2000"])):
        item = data[name]
        folder = ROOT / "lts" / name
        assert set(item["sha256"]) == {"run.py", "claim.json", "README.md"}
        for path, digest in item["sha256"].items():
            assert sha(folder / path) == digest, path
        result = ROOT / "lts" / (name + "-result.json")
        assert sha(result) == item["result_sha256"]
        saved = get(result)
        assert saved["pr"] == number == item["pr"]
        assert saved["head_sha"] == item["head"] and saved["problem"] == ID
        assert saved["author"] == "ajghergich" and saved["dir"] == item["directory"]
        assert json.loads(saved["output"]) == get(folder / "claim.json") == {"interval": claimed}
        assert 0 < item["seconds"] <= 600
        print("PASS saved hosted output", number, claimed)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    inventory()
    lower = run("lower/check.py")
    assert json.loads(lower.splitlines()[-1]) == {"interval": ["131414493/200000000", "1"]}
    assert lower == (ROOT / "lower/records/check.stdout").read_text(encoding="utf-8")
    print("PASS lower deduction from the saved traces")
    upper = run("upper/check.py", "--quick")
    assert "PASS 0.677630, deficit in millionths per spin" in upper
    case = get("upper/calculation/review3/paths.json")["cases"]["all"]
    endpoints = (Q(json.loads(lower.splitlines()[-1])["interval"][0]), Q(case["endpoint"]))
    assert endpoints == (Q("0.657072465"), Q("0.677630"))
    assert endpoints[1] - endpoints[0] == Q("0.020557535")
    print("PASS upper inequality from the saved totals")
    check_hosted()
    widths = run("comparison/check.py")
    assert widths == (ROOT / "comparison/widths.txt").read_text(encoding="utf-8")
    print(widths, end="")
    print("PASS saved deductions for 0.657072465 to 0.677630")
    print("For numerical regeneration and assumptions see lower/README.md and upper/REPLAY.md.")


if __name__ == "__main__":
    main()
