#!/usr/bin/env python3
"""Build the Czedli Lean development from scratch and check its axioms.

Needs only a Lean 4.33.1 binary (core Lean, no Mathlib, no lake).  Uses $LEAN
if set, else the toolchain where Elan installs it.  Builds every module in
order into ./build, records time and peak memory per module (from
/usr/bin/time -l), runs Axioms.lean, and fails unless every listed theorem
depends only on propext, Classical.choice and Quot.sound, no declaration uses
sorry, and no module prints a warning other than the expected
"is a proposition" notes for the kernel-check `def`s.

Run from anywhere:  python3 -B check.py      (about three minutes)
"""
import os, re, shutil, subprocess, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = os.environ.get("LEAN") or str(Path.home() / ".elan/toolchains/leanprover--lean4---v4.33.1/bin/lean")
MODULES = ["Core", "Quo4Data", "Quo4Defs", "Quo4Checks", "Quo4", "Equ7Data", "Equ7Defs",
           "Equ7Checks1", "Equ7Checks2", "Equ7Checks3", "Equ7", "Controls"]
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
BUILD = HERE / "build"


def run(args):
    env = dict(os.environ, LEAN_PATH=str(BUILD))
    p = subprocess.run(["/usr/bin/time", "-l"] + args, cwd=HERE, env=env,
                       capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def stats(out):
    real = re.search(r"([\d.]+) real", out)
    peak = re.search(r"(\d+)\s+peak memory footprint", out)
    return (float(real.group(1)) if real else None,
            int(peak.group(1)) / 1e6 if peak else None)


def main():
    fails = []
    print("lean:", subprocess.run([LEAN, "--version"], capture_output=True, text=True).stdout.strip())
    if BUILD.exists():
        shutil.rmtree(BUILD)
    (BUILD / "Czedli").mkdir(parents=True)
    total = 0.0
    for m in MODULES:
        rc, out = run([LEAN, "-R", ".", "-o", f"build/Czedli/{m}.olean", f"Czedli/{m}.lean"])
        real, peak = stats(out)
        total += real or 0
        warns = [l for l in out.splitlines() if "warning" in l and "is a proposition" not in l]
        errs = [l for l in out.splitlines() if "error" in l]
        print(f"== Czedli/{m}.lean exit {rc}, {real} s, peak footprint {peak:.0f} MB")
        for l in warns + errs:
            print("   ", l)
        if rc != 0 or warns or errs:
            fails.append(m)
            break
    if not fails:
        rc, out = run([LEAN, "Axioms.lean"])
        real, peak = stats(out)
        print(f"== Axioms.lean exit {rc}, {real} s, peak footprint {peak:.0f} MB")
        want = re.findall(r"^#print axioms (\w+)", (HERE / "Axioms.lean").read_text(), re.M)
        got = {}
        for name, ax in re.findall(r"'Czedli\.(\w+)' depends on axioms: \[([^\]]*)\]", out):
            got[name] = {a.strip() for a in ax.split(",") if a.strip()}
        for name in re.findall(r"'Czedli\.(\w+)' does not depend on any axioms", out):
            got[name] = set()
        for name in want:
            if name not in got:
                fails.append(f"no axiom line for {name}")
            elif not got[name] <= ALLOWED:
                fails.append(f"{name} uses {sorted(got[name] - ALLOWED)}")
        print(f"   {len(got)} of {len(want)} theorems report axioms within {sorted(ALLOWED)}")
        if rc != 0:
            fails.append("Axioms.lean failed")
    srcs = "".join((HERE / "Czedli" / f"{m}.lean").read_text() for m in MODULES)
    if re.search(r"\bsorry\b|\badmit\b|native_decide|implemented_by|extern", srcs):
        fails.append("source mentions sorry/admit/native_decide/implemented_by/extern")
    print(f"total module build time {total:.0f} s")
    if fails:
        print("FAIL:", fails)
        return 1
    print("OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
