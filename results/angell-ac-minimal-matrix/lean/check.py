#!/usr/bin/env python3
"""Reproduce the build and the axiom report for the AngellAC Lean modules.

Needs only a Lean 4.33.1 binary (no Mathlib, no lake).  Uses $LEAN if set, else the
pinned toolchain where Elan installs it, else `lean` on PATH.

usage: python3 check.py [SPEC.md]
Writes build/ (oleans) and AXIOMS.txt.  Ends with PASS or FAIL.
"""
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ELAN = Path(os.environ.get("ELAN_HOME", Path.home() / ".elan"))
PINNED = ELAN / "toolchains/leanprover--lean4---v4.33.1/bin/lean"
LEAN = os.environ.get("LEAN") or (str(PINNED) if PINNED.exists() else shutil.which("lean"))
MODULES = ["Defs", "Statements", "Separation", "Upper", "Controls", "Lower"]
FINISHED_OK = {"propext", "Classical.choice", "Quot.sound"}
UNPROVED = {"claimS_lower", "claimM_lower", "claimM_lowerP"}
EXPECTED_WARNINGS = {  # the declared sorrys, and nothing else
    "AngellAC/Lower.lean:34:8: warning: declaration uses `sorry`",
    "AngellAC/Lower.lean:50:8: warning: declaration uses `sorry`",
}
fails = []


def run(args):
    env = dict(os.environ, LEAN_PATH=str(HERE / "build"))
    p = subprocess.run(args, cwd=HERE, env=env, capture_output=True, text=True)
    return p.returncode, (p.stdout + p.stderr).strip()


def main():
    if not LEAN:
        sys.exit("Lean was not found. Install Elan (https://github.com/leanprover/elan), then run:\n"
                 "  elan toolchain install leanprover/lean4:v4.33.1")
    rc, ver = run([LEAN, "--version"])
    print(ver)
    if "4.33.1" not in ver:
        print("note: pinned toolchain is leanprover/lean4:v4.33.1 (see lean-toolchain)")
    shutil.rmtree(HERE / "build", ignore_errors=True)
    (HERE / "build/AngellAC").mkdir(parents=True)
    seen_warnings = set()
    for m in MODULES:
        rc, out = run([LEAN, "-R", ".", "-o", f"build/AngellAC/{m}.olean", f"AngellAC/{m}.lean"])
        print(f"== AngellAC/{m}.lean exit {rc}")
        if out:
            print(out)
        for line in out.splitlines():
            if re.match(r"AngellAC/\S+:\d+:\d+: (warning|error)", line):
                if line in EXPECTED_WARNINGS:
                    seen_warnings.add(line)
                else:
                    fails.append(f"unexpected message: {line}")
        if rc != 0:
            fails.append(f"{m} failed to compile")
            return
    if seen_warnings != EXPECTED_WARNINGS:
        fails.append("expected sorry warnings missing")
    rc, out = run([LEAN, "-R", ".", "-o", "build/AngellAC.olean", "AngellAC.lean"])
    if rc != 0 or out:
        fails.append(f"root module: exit {rc} {out}")
    # Upper and Separation must not import Lower.
    for m in ["Defs", "Statements", "Separation", "Upper", "Controls"]:
        if "AngellAC.Lower" in (HERE / f"AngellAC/{m}.lean").read_text():
            fails.append(f"{m} mentions AngellAC.Lower")
    rc, out = run([LEAN, "Axioms.lean"])
    (HERE / "AXIOMS.txt").write_text(out + "\n")
    print("== Axioms.lean exit", rc)
    print(out)
    if rc != 0:
        fails.append("Axioms.lean failed")
    # Parse "'AngellAC.x' depends on axioms: [a, b]" (possibly wrapped) and "does not depend on any axioms".
    flat = re.sub(r"\s+", " ", out)
    found = {}
    for m in re.finditer(r"'AngellAC\.(\w+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)", flat):
        found[m.group(1)] = {a.strip() for a in (m.group(2) or "").split(",") if a.strip()}
    want = set(re.findall(r"^#print axioms (\w+)", (HERE / "Axioms.lean").read_text(), re.M))
    if set(found) != want:
        fails.append(f"axiom report incomplete: missing {sorted(want - set(found))}")
    for name, ax in found.items():
        if name in UNPROVED:
            if "sorryAx" not in ax:
                fails.append(f"{name} should report sorryAx")
        elif not ax <= FINISHED_OK:
            fails.append(f"{name} uses {sorted(ax - FINISHED_OK)}")
    print(f"== axioms: {len(found)} declarations, {len(found) - len(UNPROVED & set(found))} finished, "
          f"{len(UNPROVED & set(found))} sorry")
    spec = sys.argv[1] if len(sys.argv) > 1 else None
    if spec is None and (HERE / "../notes/LEAN-SPEC.md").exists():
        spec = str(HERE / "../notes/LEAN-SPEC.md")
    p = subprocess.run([sys.executable, "-B", str(HERE / "check_tables.py")] + ([spec] if spec else []),
                       capture_output=True, text=True)
    print(p.stdout.strip().splitlines()[-1] if p.stdout else p.stderr)
    if p.returncode != 0:
        print(p.stdout)
        fails.append("table check failed")


if __name__ == "__main__":
    main()
    for f in fails:
        print("  -", f)
    print("FAIL" if fails else "PASS")
    sys.exit(1 if fails else 0)
