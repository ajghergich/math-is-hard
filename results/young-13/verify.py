"""Verify the published certificate for Young's square tiling problem at side 13."""
import argparse
from contextlib import contextmanager
import hashlib
import json
import lzma
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile
import time

sys.dont_write_bytecode = True

from readers.corner.manifest import representatives
from readers.shape.root_count import count_before

HERE = Path(__file__).resolve().parent
SIDE = 13
PART_LIMIT = 4 << 20
BLOCK = 1 << 20
BATCH_LIMIT = 128 << 20
READER_COUNTS = {"joint": 23, "shape": 6, "packing": 1, "corner": 29}
SPAN_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def check_small_files():
    for line in (HERE / "SHA256SUMS").read_text().splitlines():
        checksum, name = line.split("  ", 1)
        check(digest((HERE / name).read_bytes()) == checksum, f"SHA-256 mismatch: {name}")


def get_inventory():
    metadata = json.loads((HERE / "manifest.json").read_text())
    check((metadata["format"], metadata["side"], metadata["orientation_mask"],
           metadata["odd_color_rule"]) == (1, SIDE, 255, True), "bad manifest header")
    nonbars = {(h, w) for h in range(2, SIDE + 1) for w in range(h, SIDE + 1)
               if h * w >= SIDE}
    spans = {box for box in nonbars if box[1] == SIDE}
    finite = nonbars - spans
    check((len(nonbars), len(spans), len(finite)) == (71, 12, 59), "wrong box partition")
    orbits = {square: representatives(square)[0] for square in (False, True)}
    check((len(orbits[False]), len(orbits[True])) == (154, 92), "wrong orbit census")

    counts = dict.fromkeys(READER_COUNTS, 0)
    cases = {}
    streams = parts = raw_size = archive_size = nodes = 0
    for case in metadata["cases"]:
        h, w = case["box"]
        box = h, w
        kind = case["reader"]
        packets = case["streams"]
        check(box in finite and box not in cases, f"missing or duplicate box: {box}")
        check(kind in counts and packets, f"missing reader or proof for {box}")
        check(kind == "corner" or len(packets) == 1, f"more than one stream at {box}")
        counts[kind] += 1
        cursor = 0
        for packet in packets:
            marker = f"{h}x{w}"
            if kind == "corner":
                first, stop = packet["root_range"]
                check(first == cursor and first < stop <= len(orbits[h == w]),
                      f"overlapping or missing corner roots for {box}")
                cursor = stop
                marker += f"-{first:03}-{stop:03}"
            check(packet["name"] == marker, f"wrong stream name for {box}")
            check(packet["nodes"] > 0 and packet["bytes"] > 0, f"empty proof for {marker}")
            archives = packet["parts"]
            check(bool(archives), f"missing parts for {marker}")
            for i, part in enumerate(archives, start=1):
                suffix = f".part{i:03}.xz" if len(archives) > 1 else ".xz"
                check(part["file"] == f"certificates/{kind}/{marker}{suffix}",
                      f"part out of sequence for {marker}")
                check(0 < part["bytes"] <= PART_LIMIT, f"wrong length for {part['file']}")
                archive_size += part["bytes"]
                parts += 1
            streams += 1
            raw_size += packet["bytes"]
            nodes += packet["nodes"]
        if kind == "corner":
            check(cursor == len(orbits[h == w]), f"incomplete corner orbit coverage for {box}")
        cases[box] = case
    check(set(cases) == finite and counts == READER_COUNTS, "finite proof inventory is incomplete")
    check((streams, raw_size, nodes) == (125, 1717995599, 696947959),
          "unexpected size or node total from the manifest")
    print("PARTITION 71 nonbar boxes = 12 full-span + 59 finite", flush=True)
    print("READERS " + " ".join(f"{kind}={counts[kind]}" for kind in counts), flush=True)
    print(f"INVENTORY streams={streams} parts={parts} xz_bytes={archive_size} raw_bytes={raw_size}",
          flush=True)
    return cases, orbits


def unpack(packet, cert_dir, raw):
    sha = hashlib.sha256()
    size = 0
    with raw.open("wb") as out:
        for part in packet["parts"]:
            path = cert_dir / Path(part["file"]).relative_to("certificates")
            with path.open("rb") as archive:
                payload = archive.read(part["bytes"] + 1)
            check(len(payload) == part["bytes"] and digest(payload) == part["sha256"],
                  f"archive SHA-256 or length mismatch: {path.name}")
            decoder = lzma.LZMADecompressor(format=lzma.FORMAT_XZ, memlimit=64 << 20)
            while True:
                data = decoder.decompress(payload, max_length=BLOCK)
                payload = b""
                size += len(data)
                check(size <= packet["bytes"], f"oversize stream: {packet['name']}")
                sha.update(data)
                out.write(data)
                if decoder.eof:
                    break
                check(not decoder.needs_input, f"incomplete XZ member: {path.name}")
            check(decoder.check == lzma.CHECK_CRC64 and not decoder.unused_data,
                  f"invalid checksum type or trailing XZ data: {path.name}")
    check(size == packet["bytes"] and sha.hexdigest() == packet["sha256"],
          f"raw proof SHA-256 or length mismatch: {packet['name']}")


def build_readers(scratch):
    directory = HERE / "readers"
    joint = directory / "joint/replay.c"
    packing = directory / "packing-reader/extended.c"
    expected = joint.read_text().replace(
        "static void visit(void) {",
        '#include "packing_check.h"\n\nstatic void visit(void) {',
    ).replace(
        "    if (b == CLOSURE) {",
        "    if (b == 65533) { verify_packing(); ++closures; return; }\n    if (b == CLOSURE) {",
    )
    check(expected == packing.read_text(), "packing reader differs from its single-rule extension")
    cc = shlex.split(os.environ.get("CC", "cc"))
    cxx = shlex.split(os.environ.get("CXX", "c++"))
    inputs = [
        ("joint", joint, cc, "c11"),
        ("packing", packing, cc, "c11"),
        ("corner", directory / "corner/replay.c", cc, "c11"),
        ("shape", directory / "shape/replay.cpp", cxx, "c++17"),
    ]
    for name, source, compiler, standard in inputs:
        subprocess.run([*compiler, f"-std={standard}", "-O3", "-Wall", "-Wextra",
                        "-Werror", "-pedantic", source, "-o", scratch / name], check=True)


def run_controls(scratch):
    control = HERE / "controls"
    checker = [sys.executable, "-B", control / "check_literal.py"]
    for fixture, flags, status, message in [
        ("bar13.json", ["--expected-n", "13"], 0, "covered_once=169 components=1 bar=true"),
        ("damaged-bar13.json", ["--expected-n", "13"], 1, "coverage 2, expected 1"),
        ("diagonals.json", ["--expected-n", "2", "--require-disconnected"], 0,
         "covered_once=4 components=2 bar=false"),
    ]:
        result = subprocess.run([*checker, control / fixture, *flags], capture_output=True, text=True)
        output = (result.stdout + result.stderr).strip()
        check(result.returncode == status and message in output, f"{fixture}: {output}")
        print(f"CONTROL {fixture} {output}", flush=True)
    for kind in READER_COUNTS:
        extra = [scratch / "corner-controls"] if kind == "corner" else []
        subprocess.run([sys.executable, "-B", control / f"{kind}.py", scratch / kind, *extra],
                       check=True)
    subprocess.run([sys.executable, "-B", HERE / "readers/corner/affine_controls.py"], check=True)


def verify_lean(fetch):
    command = ["sh", HERE / "check_lean.sh"]
    if fetch:
        command.append("--fetch-cache")
    output = subprocess.check_output(command, text=True)
    print(output.rstrip(), flush=True)
    check("Lean (version 4.27.0," in output, "unexpected Lean version")
    reports = {}
    for theorem, report in re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", output):
        axioms = set(report.split(", ")) if report else set()
        check(axioms <= SPAN_AXIOMS, f"unexpected axioms for {theorem}: {report}")
        reports[theorem.rsplit(".", 1)[-1].rstrip("'")] = axioms
    for name in ("oddFullSpan", "cornerNormalization", "cornerBoxFits", "bar13Direct"):
        check(reports.get(name) == SPAN_AXIOMS, f"missing or changed axiom report for {name}")


def verify_box(case, orbits, cert_dir, scratch):
    h, w = case["box"]
    kind = case["reader"]
    raw = scratch / "proof.raw"
    seed_file = scratch / "roots.txt"
    node_count = root_count = 0
    for packet in case["streams"]:
        unpack(packet, cert_dir, raw)
        args = [scratch / kind, str(SIDE), str(h), str(w)]
        if kind == "corner":
            first, stop = packet["root_range"]
            seeds = orbits[h == w][first:stop]
            seed_file.write_text("".join(f"{a} {b} {c}\n" for a, b, c in seeds), encoding="ascii")
            out = subprocess.check_output([*args, "1", seed_file, raw], text=True).strip()
            match = re.fullmatch(
                rf"ACCEPTED-NO-TILING n={SIDE} box={h}x{w} orient=255 color=1 seeds={len(seeds)} "
                r"invalid=\d+ nodes=(\d+) pivots=\d+ closed=\d+ dead=\d+ solutions=0", out)
            root_count += len(seeds)
        elif kind == "shape":
            expected_roots = count_before(SIDE, h, w, 1 << (h * w))
            check(expected_roots == packet["roots"], f"shape root count mismatch for {h}x{w}")
            out = subprocess.check_output([*args, raw], text=True).strip()
            match = re.fullmatch(
                rf"VERIFIED n={SIDE} h={h} w={w} roots={expected_roots} "
                r"nodes=(\d+) solutions=0 seconds=[\d.e+-]+", out)
            root_count += expected_roots
            check(packet["nodes"] == packet["bytes"], "shape tree uses one byte per node")
        else:
            out = subprocess.check_output([*args, "255", "1", raw], text=True).strip()
            match = re.fullmatch(
                rf"ACCEPTED-NO-TILING n={SIDE} box={h}x{w} orient=255 color=1 moves=\d+ "
                r"\{'nodes': (\d+), 'pivots': \d+, 'closed': \d+, 'dead': \d+, 'solutions': 0\}",
                out)
            root_count += 1
        check(match is not None, f"unexpected reader result for {packet['name']}: {out}")
        n = int(match[1])
        check(n == packet["nodes"], f"wrong node count for {packet['name']}")
        node_count += n
        raw.unlink()
    return root_count, node_count


@contextmanager
def work_lock(lock_file):
    if lock_file is None:
        yield
    else:
        import fcntl
        with lock_file.open("rb") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            yield


def batches(cases):
    batch = []
    size = 0
    for box, case in sorted(cases.items()):
        raw_size = sum(stream["bytes"] for stream in case["streams"])
        if batch and size + raw_size > BATCH_LIMIT:
            yield batch
            batch = []
            size = 0
        batch.append((box, case))
        size += raw_size
    if batch:
        yield batch


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--inventory", action="store_true", help="check the declared box and stream inventory")
    mode.add_argument("--controls", action="store_true", help="build readers and run small controls")
    mode.add_argument("--finite-only", action="store_true", help="replay the 59 finite boxes and controls")
    mode.add_argument("--box", metavar="HxW", help="replay one finite box")
    parser.add_argument("--fetch-cache", action="store_true",
                        help="prepare the pinned Lean and mathlib dependencies for a full replay")
    parser.add_argument("--cert-dir", type=Path, default=HERE / "certificates",
                        help="path to the extracted certificates directory")
    parser.add_argument("--lock-file", type=Path,
                        help="share an existing Unix flock lock for Lean and batches of boxes")
    args = parser.parse_args()
    if args.fetch_cache and any((args.inventory, args.controls, args.finite_only, args.box)):
        parser.error("--fetch-cache requires a full replay")
    start = time.monotonic()
    check_small_files()
    cases, orbits = get_inventory()
    if args.inventory:
        return
    full = not any((args.controls, args.finite_only, args.box))
    if args.box:
        labels = {f"{h}x{w}": (h, w) for h, w in cases}
        if args.box not in labels:
            parser.error(f"{args.box} is not a finite proof box")
        box = labels[args.box]
        cases = {box: cases[box]}
    if not args.controls:
        check(args.cert_dir.is_dir(), f"extract the certificate archive first: {args.cert_dir}")
    with tempfile.TemporaryDirectory(prefix="young-13-") as tmp:
        scratch = Path(tmp)
        build_readers(scratch)
        if not args.box:
            run_controls(scratch)
        if args.controls:
            print("PASS all four reader controls and literal witnesses", flush=True)
            return
        if full:
            with work_lock(args.lock_file):
                verify_lean(args.fetch_cache)
        nodes = 0
        for batch in batches(cases):
            with work_lock(args.lock_file):
                for (h, w), case in batch:
                    roots, count = verify_box(case, orbits, args.cert_dir, scratch)
                    nodes += count
                    print(f"PASS {h}x{w} {case['reader']} roots={roots} nodes={count}", flush=True)
        if args.box:
            return
        check(nodes == 696947959, "full finite node count differs")
        elapsed = time.monotonic() - start
        if full:
            print(f"PASS side=13 nonbar_boxes=71 open=0 finite_boxes=59 "
                  f"nodes={nodes} bar_cells=169 elapsed={elapsed:.3f}", flush=True)
        else:
            print(f"PASS side=13 finite_boxes=59 nodes={nodes} elapsed={elapsed:.3f}", flush=True)


if __name__ == "__main__":
    try:
        main()
    except (KeyError, ValueError, OSError, lzma.LZMAError, subprocess.CalledProcessError) as exc:
        sys.exit(f"FAIL {exc}")
