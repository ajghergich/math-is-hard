"""Run a one-thread numerical check with this assignment's time and RSS limits."""

import os
import resource
import subprocess
import sys
from time import monotonic, sleep


def main():
    environment = os.environ.copy()
    for name in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        environment[name] = "1"
    environment["PYTHONWARNINGS"] = "ignore"
    child = subprocess.Popen(sys.argv[1:], env=environment)
    start = monotonic()
    sampled = 0
    while child.poll() is None:
        status = subprocess.run(["/bin/ps", "-o", "rss=", "-p", str(child.pid)],
                                capture_output=True, text=True)
        value = status.stdout.strip()
        if value:
            sampled = max(sampled, int(value) * 1024)
        if sampled >= 635_000_000 or monotonic() - start >= 38.5:
            child.terminate()
            try:
                child.wait(timeout=.4)
            except subprocess.TimeoutExpired:
                child.kill()
                child.wait()
            print(f"Light guard stopped the run at {sampled:,} bytes and {monotonic() - start:.3f} seconds.")
            raise SystemExit(1)
        sleep(.055)
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    print(f"Light exit {child.returncode}, sampled RSS {sampled:,}, max RSS {peak:,}, "
          f"wall time {monotonic() - start:.3f} seconds.")
    if peak > 650 * (1 << 20):
        raise SystemExit(2)
    raise SystemExit(child.returncode)


if __name__ == "__main__":
    main()
