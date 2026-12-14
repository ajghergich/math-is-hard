"""Run the exact census and hash its full score stream without storing it."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile
import time


HERE = Path(__file__).resolve().parent
INPUT = HERE / "data" / "graph9.g6"
INPUT_HASH = "839f67ecc73b1f539128694badebe27adf4f0fb1ee6d0663b7ad9868100d5123"
GRAPHS = 274_668


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=GRAPHS)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    if not 1 <= args.limit <= GRAPHS:
        parser.error("choose a graph count between 1 and 274668")
    if hashlib.sha256(INPUT.read_bytes()).hexdigest() != INPUT_HASH:
        raise ValueError("the graph input does not match the pinned version")
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    if args.limit != GRAPHS and output == HERE:
        parser.error("write a partial run to a separate directory")
    with tempfile.TemporaryDirectory(dir=output, prefix=".primary-") as folder:
        temp = Path(folder)
        binary = temp / "primary"
        compile_cmd = ["c++", "-O3", "-std=c++17", "-Wall", "-Wextra", str(HERE / "primary.cpp"), "-o", str(binary)]
        subprocess.run(compile_cmd, check=True)
        subprocess.run([str(binary), "controls"], check=True)
        summary = temp / "primary-summary.txt"
        counts = temp / "primary-invertible.u16le"
        start = time.monotonic()
        digest = hashlib.sha256()
        size = 0
        with subprocess.Popen([str(binary), str(INPUT), str(args.limit), str(summary), str(counts)],
                              stdout=subprocess.PIPE) as process:
            with process.stdout as stream:
                for chunk in iter(lambda: stream.read(1024*1024), b""):
                    size += len(chunk)
                    digest.update(chunk)
            if process.wait():
                raise RuntimeError("primary census failed")
        if size != args.limit * 512 * 8 or counts.stat().st_size != 2*args.limit:
            raise ValueError("short score or count stream")
        with summary.open("a") as handle:
            print("stream_bytes", size, file=handle)
            print("stream_sha256", digest.hexdigest(), file=handle)
            print("input_sha256", INPUT_HASH, file=handle)
        for item in (summary, counts):
            dest = output / item.name
            if dest.exists() and dest.read_bytes() != item.read_bytes():
                raise ValueError(f"replay differs from existing {dest}")
        for item in (summary, counts):
            os.replace(item, output / item.name)
        print((output / summary.name).read_text(), end="")
        print(f"elapsed_seconds {time.monotonic() - start:.2f}")


if __name__ == "__main__":
    main()
