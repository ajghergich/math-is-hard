"""Run both numerical checks from the published inputs in a new directory."""
from argparse import ArgumentParser
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from time import monotonic

ROOT = Path(__file__).resolve().parent
THREADS = ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "SOLVER_THREADS", "OMP_NUM_THREADS", "OMP_THREAD_LIMIT")
WITNESS = "packet/witness.npz"


def digest(path):
    h = sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def inputs():
    return {name: h for h, name in (line.split() for line in
            (ROOT / "INPUTS.sha256").read_text().splitlines())}


def verify(root, witness):
    for name, expected in inputs().items():
        path = witness if name == WITNESS else root / name
        if digest(path) != expected:
            raise ValueError(f"SHA-256 mismatch for {name}")


def run(witness, out):
    verify(ROOT, witness)
    out.mkdir()
    for name in inputs():
        dest = out / name
        dest.parent.mkdir(exist_ok=True)
        if name == WITNESS:
            dest.symlink_to(witness)
        else:
            shutil.copyfile(ROOT / name, dest)
    verify(out, out / WITNESS)
    env = dict(os.environ, **dict.fromkeys(THREADS, "1"))
    py = [sys.executable, "-IBu"]
    version = subprocess.check_output(
        [*py, "-c", "import numpy; print(numpy.__version__)"], env=env, text=True).strip()
    print("Python", platform.python_version(), "NumPy", version, platform.system(),
          platform.machine(), flush=True)
    args = json.loads((out / "local-args.json").read_text())
    for tag, command in (("primary", ["packet/run.py"]),
                         ("local", ["controls/tight_local.py", "packet", *args])):
        stdout = out / (tag + ".stdout")
        stderr = out / (tag + ".stderr")
        print("Starting", tag, flush=True)
        start = monotonic()
        with stdout.open("xb") as output, stderr.open("xb") as errors:
            subprocess.run([*py, *command], cwd=out, env=env, stdout=output, stderr=errors,
                           check=True)
        if stderr.stat().st_size:
            raise ValueError(f"unexpected output on {tag}.stderr")
        verify(out, out / WITNESS)
        print(tag, "seconds", round(monotonic() - start, 2), "stdout SHA-256",
              digest(stdout), flush=True)
    print("Both programs exited successfully. Run check.py on this output directory.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("witness", type=Path)
    parser.add_argument("output", type=Path, help="new directory under an existing parent")
    options = parser.parse_args()
    run(options.witness.resolve(strict=True), options.output.resolve())
