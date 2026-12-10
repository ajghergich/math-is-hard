#!/usr/bin/env python3
"""Replay selected certificates from the V-pentomino 44 upper-bound catalogue."""

import argparse
from dataclasses import dataclass
import gzip
from hashlib import sha256
from http.client import HTTPException
import io
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory
from typing import Optional
from urllib.error import HTTPError
from urllib.parse import urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener
from zipfile import BadZipFile, ZipFile
from zlib import error as ZlibError


HERE = Path(__file__).resolve().parent
CATALOGUES = {
    "historical-balanced.json": "01ab29c9b19106f69cf5e9eec3c75c288debcf0247c59e9f641f89b8583d56be",
    "other-pairs.json": "4db93466ad5d4afd90d1c21865c865a502bd3a46d5d0cdf114100d733af3cd2a",
    "selected-3445-3535.json": "9f8eb514203078e5a3ec9db1a8d56e86b87c350cecc076428e8d504ee41c7c38",
}
CHECKER_REVISION = "2e3b2dc0ecf938addbd779d42877b6ed69d9a985"
CHECKER_SHA = "d834b649f437e091597f5347f259b9f681087f89ca0844d0cee250a1a1a0c2ee"
CHECKER_URL = f"https://raw.githubusercontent.com/marijnheule/drat-trim/{CHECKER_REVISION}/drat-trim.c"
INPUTS = "v-pentomino-44-cnf-inputs-v1.zip"
INPUTS_SHA = "e04f884df3b498bc54add557ead4431d4706317efcbeb91e61f81262c6d2aad6"
INPUTS_BYTES = 66_430_513
ASCII_CASES = frozenset({
    "cc-9-1", "quadrant2-patterns", "backbone-certificate-0,0_2,0", "backbone-certificate-2,3_3,0",
})
BLOCK = 1024 * 1024


class ReplayError(ValueError):
    pass


class Unavailable(ReplayError):
    pass


@dataclass(frozen=True)
class Part:
    name: str
    size: Optional[int] = None
    digest: Optional[str] = None
    url: Optional[str] = None


def require(condition, message):
    if not condition:
        raise ReplayError(message)


def catalogue(directory):
    cases = {}
    for name, expected in CATALOGUES.items():
        payload = (directory / name).read_bytes()
        require(sha256(payload).hexdigest() == expected, f"frozen catalogue SHA-256 mismatch for {name}")
        data = json.loads(payload)
        groups = data["groups"].values() if name == "other-pairs.json" else [data["cases"]]
        for rows in groups:
            for row in rows:
                cases[row["label"]] = row
    require(len(cases) == 102, "expected 102 certificate labels")
    return cases


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, f"duplicate asset manifest key {key!r}")
        result[key] = value
    return result


def https_url(value):
    require(isinstance(value, str) and not any(c.isspace() for c in value), "expected a public HTTPS URL")
    url = urlsplit(value)
    require(url.scheme == "https" and url.hostname and not url.username and not url.password
            and not url.fragment, "expected a public HTTPS URL")
    return url


def asset_manifest(path, cases):
    manifest = json.loads(path.read_bytes(), object_pairs_hook=unique_object)
    require(isinstance(manifest, dict) and set(manifest) == {"schema", "proofs"}
            and manifest["schema"] == "vpent44-proof-assets-v1" and isinstance(manifest["proofs"], dict),
            "invalid proof asset manifest")
    known = {row["proof_raw_sha256"] for row in cases.values()}
    assets = {}
    for digest, rows in manifest["proofs"].items():
        require(digest in known, f"asset manifest contains an unknown proof SHA-256 {digest!r}")
        require(isinstance(rows, list) and rows, f"empty asset list for {digest}")
        parts = []
        for number, row in enumerate(rows, 1):
            name = digest + ".drat.gz"
            if len(rows) > 1:
                name += f".part{number:03d}"
            require(isinstance(row, dict) and {"name", "bytes", "sha256"} <= set(row)
                    and set(row) <= {"name", "bytes", "sha256", "url"} and row["name"] == name,
                    f"expected asset {name} in manifest order")
            require(type(row["bytes"]) is int and row["bytes"] > 0, f"invalid byte count for {name}")
            require(isinstance(row["sha256"], str) and re.fullmatch(r"[0-9a-f]{64}", row["sha256"]),
                    f"invalid SHA-256 for {name}")
            if "url" in row:
                https_url(row["url"])
            parts.append(Part(name, row["bytes"], row["sha256"], row.get("url")))
        assets[digest] = parts
    return assets


def verified_blocks(source, name, digest, size=None):
    hashed = sha256()
    count = 0
    while block := source.read(BLOCK):
        count += len(block)
        require(size is None or count <= size, f"{name}: exceeds committed byte count {size}")
        hashed.update(block)
        yield block
    require(size is None or count == size, f"{name}: expected {size} bytes, read {count}")
    require(digest is None or hashed.hexdigest() == digest, f"{name}: SHA-256 mismatch")


def copy_verified(source, destination, name, digest, size=None):
    with destination.open("wb") as target:
        for block in verified_blocks(source, name, digest, size):
            target.write(block)


class HTTPSRedirects(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        https_url(newurl)
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def download(url):
    try:
        https_url(url)
        request = Request(url, headers={"User-Agent": "vpent44-replay/1", "Accept-Encoding": "identity"})
        return build_opener(HTTPSRedirects()).open(request, timeout=120)
    except HTTPError as exc:
        exc.close()
        if exc.code in (404, 410):
            raise Unavailable(f"HTTP {exc.code} for {url}") from exc
        raise


def asset_url(args, name):
    return args.base_url.rstrip("/") + "/" + name if args.base_url else None


def proof_locations(case, assets, args):
    digest = case["proof_raw_sha256"]
    bundled = case["label"] == "cc-9-1" and (args.catalogue_dir / "corner-floor/cc-9-1.drat").is_file()
    parts = assets.get(digest)
    if parts:
        supplied = any((args.proof_dir / part.name).is_file() for part in parts)
        remote = args.fetch and (args.base_url or all(part.url for part in parts))
        if not bundled or supplied or remote:
            return parts
    part = Part(digest + ".drat.gz")
    if (args.proof_dir / part.name).is_file():
        return [part]
    if bundled:
        return []
    return None


def part_blocks(parts, args):
    for part in parts:
        path = args.proof_dir / part.name
        url = part.url or asset_url(args, part.name)
        if path.is_file():
            source = path.open("rb")
        elif args.fetch and url:
            source = download(url)
        else:
            raise Unavailable(f"missing asset {part.name}")
        with source:
            yield from verified_blocks(source, part.name, part.digest, part.size)


class ConcatenatedParts(io.RawIOBase):
    """Expose the ordered part iterator as one readable gzip stream."""

    def __init__(self, blocks):
        self.blocks = blocks
        self.pending = memoryview(b"")

    def readable(self):
        return True

    def readinto(self, destination):
        if not self.pending:
            self.pending = memoryview(next(self.blocks, b""))
        size = min(len(destination), len(self.pending))
        destination[:size] = self.pending[:size]
        self.pending = self.pending[size:]
        return size

    def close(self):
        self.blocks.close()
        super().close()


def stage_proof(case, parts, args, proof, prefix):
    if parts:
        compressed = io.BufferedReader(ConcatenatedParts(part_blocks(parts, args)))
        with compressed, gzip.GzipFile(fileobj=compressed) as source:
            stage_raw(case, source, proof, prefix)
    else:
        with (args.catalogue_dir / "corner-floor/cc-9-1.drat").open("rb") as source:
            stage_raw(case, source, proof, prefix)


def stage_raw(case, source, proof, prefix):
    with proof.open("wb") as target:
        if prefix is not None:
            target.write(prefix.read_bytes())
        for block in verified_blocks(source, "raw proof", case["proof_raw_sha256"], case["proof_raw_bytes"]):
            target.write(block)


def extract_member(archive, member, destination, digest, size):
    matches = [info for info in archive.infolist() if info.filename == member]
    if not matches:
        raise Unavailable(f"input ZIP lacks {member}")
    require(len(matches) == 1, f"input ZIP has repeated member {member}")
    with archive.open(matches[0]) as source:
        copy_verified(source, destination, member, digest, size)


def stage_inputs(case, args, scratch, cnf, prefix):
    bundled = args.catalogue_dir / "corner-floor/cc-9-1.cnf"
    if args.inputs is None and case["label"] == "cc-9-1" and bundled.is_file():
        with bundled.open("rb") as source:
            copy_verified(source, cnf, bundled.name, case["cnf_sha256"])
        return
    if args.inputs is None:
        archive = HERE / INPUTS
        url = asset_url(args, INPUTS)
        if not archive.is_file():
            if not (args.fetch and url):
                raise Unavailable(f"missing {INPUTS}; supply --inputs or --fetch with --base-url")
            archive = scratch / INPUTS
            with download(url) as source:
                copy_verified(source, archive, INPUTS, INPUTS_SHA, INPUTS_BYTES)
        args.inputs = archive
    with ZipFile(args.inputs) as archive:
        digest = case["cnf_sha256"]
        extract_member(archive, f"cnf/{digest}.cnf", cnf, digest, case.get("cnf_bytes"))
        if prefix is not None:
            digest = case["proof_prefix_sha256"]
            extract_member(archive, f"prefix/{digest}.drat", prefix, digest, case["proof_prefix_bytes"])


def build_checker(args, scratch):
    source = args.checker_source or HERE / "drat-trim.c"
    if source.is_file():
        payload = source.read_bytes()
    elif args.checker_source is None and args.fetch:
        with download(CHECKER_URL) as response:
            payload = response.read(BLOCK)
        require(len(payload) < BLOCK, "pinned checker source exceeds 1 MiB")
    else:
        raise Unavailable("supply --checker-source or use --fetch to download the pinned source")
    require(sha256(payload).hexdigest() == CHECKER_SHA, "pinned DRAT-trim source SHA-256 mismatch")
    pinned = scratch / "drat-trim.c"
    pinned.write_bytes(payload)
    executable = scratch / "drat-trim"
    compiled = scratch / "drat-trim.build"
    compiler = shlex.split(os.environ.get("CC", "cc"))
    require(compiler, "CC is empty")
    subprocess.run([*compiler, "-O2", "-std=gnu99", str(pinned), "-o", str(compiled), "-lm"], check=True)
    compiled.replace(executable)


def run_checker(executable, cnf, trace, flags, verdict, exit_status, read_bytes):
    log = trace.with_suffix(".log")
    with log.open("w+", encoding="utf-8", errors="replace") as output:
        run = subprocess.run([str(executable), str(cnf), str(trace), *flags],
                             stdin=subprocess.DEVNULL, stdout=output, stderr=subprocess.STDOUT)
        output.seek(0)
        statuses = []
        parsed = []
        for line in output:
            line = line.rstrip("\n")
            if line.startswith("s "):
                statuses.append(line)
            if line.startswith("c finished parsing, read "):
                parsed.append(line)
    require(run.returncode == exit_status and statuses == [verdict],
            f"{trace.name}: DRAT-trim exit {run.returncode}, verdicts {statuses!r}; expected {verdict}, exit {exit_status}")
    if read_bytes is not None:
        require(parsed == [f"c finished parsing, read {read_bytes} bytes from proof file"],
                f"{trace.name}: DRAT-trim did not report reading all {read_bytes} bytes")


def verify_case(case, assets, args, scratch, checker):
    parts = proof_locations(case, assets, args)
    if parts is None:
        raise Unavailable("no proof asset listed or supplied")
    for part in parts:
        if not (args.proof_dir / part.name).is_file() and not (args.fetch and (part.url or args.base_url)):
            raise Unavailable(f"missing asset {part.name}; supply locally or use --fetch with its public URL")
    with TemporaryDirectory(prefix="case-", dir=scratch) as temporary:
        work = Path(temporary)
        cnf, proof = work / "input.cnf", work / "proof.drat"
        prefix = work / "prefix.drat" if "proof_prefix_sha256" in case else None
        stage_inputs(case, args, scratch, cnf, prefix)
        stage_proof(case, parts, args, proof, prefix)
        if not checker.is_file():
            build_checker(args, scratch)
        flags = ["-t", str(args.time_limit)] if args.time_limit is not None else []
        if prefix is not None:
            run_checker(checker, cnf, prefix, ["-f", "-i", "-U", "-w", *flags],
                        "s DERIVATION", 1, case["proof_prefix_bytes"])
        ascii_mode = case["label"] in ASCII_CASES
        raw_bytes = case["proof_raw_bytes"]
        read_bytes = None if ascii_mode else raw_bytes + case.get("proof_prefix_bytes", 0)
        mode = ["-I"] if ascii_mode else ["-i", "-w"]
        run_checker(checker, cnf, proof, [*mode, *flags], "s VERIFIED", 0, read_bytes)
    print(f"VERIFIED {case['label']} {raw_bytes} raw proof bytes {case['proof_raw_sha256']}", flush=True)


def print_catalogue(cases, assets, args):
    print("CASE\tASSET\tDRAT\tRAW_BYTES\tPREFIX_BYTES\tRAW_SHA256")
    for label, case in sorted(cases.items()):
        parts = proof_locations(case, assets, args)
        if parts is None:
            status = "unavailable"
        elif not parts:
            status = "bundled"
        elif all((args.proof_dir / part.name).is_file() for part in parts):
            status = "local"
        else:
            status = "listed"
        mode = "ascii" if label in ASCII_CASES else "binary"
        print(label, status, mode, case["proof_raw_bytes"], case.get("proof_prefix_bytes", 0),
              case["proof_raw_sha256"], sep="\t")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("list", "verify"))
    parser.add_argument("labels", nargs="*")
    parser.add_argument("--all", action="store_true", help="verify all 102 cases")
    parser.add_argument("--catalogue-dir", type=Path, default=HERE, help="directory of the frozen JSON indexes")
    parser.add_argument("--assets", type=Path, help="proof asset manifest (default: proof-assets.json beside this script)")
    parser.add_argument("--proof-dir", type=Path, default=HERE, help="directory of local proof assets")
    parser.add_argument("--inputs", type=Path, help="local ZIP of exact CNFs and prefixes")
    parser.add_argument("--checker-source", type=Path, help="local copy of the pinned drat-trim.c")
    parser.add_argument("--fetch", action="store_true", help="allow downloads for selected cases")
    parser.add_argument("--base-url", help="HTTPS directory for named proof assets and the input ZIP")
    parser.add_argument("--scratch-dir", type=Path, help="existing directory for temporary replay files")
    parser.add_argument("--time-limit", type=int, help="DRAT-trim time limit in seconds per invocation")
    args = parser.parse_args()
    if args.command == "verify" and args.all == bool(args.labels):
        parser.error("give one or more case labels, or --all")
    if args.command == "list" and (args.all or args.labels):
        parser.error("list takes no case labels or --all")
    if args.time_limit is not None and not 0 < args.time_limit < 2**31:
        parser.error("--time-limit must be a positive 32-bit integer")

    if args.base_url:
        require(not https_url(args.base_url).query, "--base-url must be a directory URL without a query")
    cases = catalogue(args.catalogue_dir)
    manifest = args.assets or HERE / "proof-assets.json"
    assets = asset_manifest(manifest, cases) if args.assets is not None or manifest.exists() else {}
    if args.command == "list":
        print_catalogue(cases, assets, args)
        return 0

    labels = sorted(cases) if args.all else list(dict.fromkeys(args.labels))
    require(all(label in cases for label in labels), "unknown case label; use list for the catalogue")
    results = {0: 0, 1: 0, 2: 0}
    with TemporaryDirectory(prefix="vpent44-replay-", dir=args.scratch_dir) as temporary:
        scratch = Path(temporary).resolve()
        for label in labels:
            try:
                verify_case(cases[label], assets, args, scratch, scratch / "drat-trim")
                results[0] += 1
            except (Unavailable, FileNotFoundError) as exc:
                print(f"UNAVAILABLE {label}: {exc}", file=sys.stderr, flush=True)
                results[2] += 1
            except (OSError, ValueError, EOFError, BadZipFile, ZlibError, HTTPException,
                    RuntimeError, subprocess.CalledProcessError) as exc:
                print(f"ERROR {label}: {exc}", file=sys.stderr, flush=True)
                results[1] += 1
    print(f"{results[0]} verified, {results[2]} unavailable, {results[1]} failed", flush=True)
    return 1 if results[1] else 2 if results[2] else 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(1)
