"""Check or extract the exact public V44 refutation inputs."""

import argparse
from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from typing import Optional
from zipfile import BadZipFile, ZipFile


COMMITMENTS = {
    "historical-balanced.json": (
        "vpent44-historical-balanced-v1",
        "01ab29c9b19106f69cf5e9eec3c75c288debcf0247c59e9f641f89b8583d56be",
    ),
    "other-pairs.json": (
        "vpent44-other-proof-pairs-v1",
        "4db93466ad5d4afd90d1c21865c865a502bd3a46d5d0cdf114100d733af3cd2a",
    ),
    "selected-3445-3535.json": (
        "vpent44-selected-3445-3535-v1",
        "9f8eb514203078e5a3ec9db1a8d56e86b87c350cecc076428e8d504ee41c7c38",
    ),
}
GROUP_COUNTS = {
    "historical-balanced": 19,
    "selected-3445-3535": 25,
    "3355-signed-interface": 8,
    "balanced-subdivision": 15,
    "corner-and-two-hole-prerequisites": 7,
    "minimum-three-early": 2,
    "minimum-three-whole": 2,
    "two-hole-direct": 24,
}
MAX_INPUT_BYTES = 8 * 1024 * 1024
DIGEST = re.compile(r"[0-9a-f]{64}")


@dataclass(frozen=True)
class Case:
    group: str
    label: str
    cnf_sha256: str
    cnf_bytes: Optional[int]
    variables: Optional[int]
    clauses: Optional[int]
    proof_prefix_sha256: Optional[str]
    proof_prefix_bytes: Optional[int]

    @property
    def cnf_member(self):
        return f"cnf/{self.cnf_sha256}.cnf"

    @property
    def prefix_member(self):
        if self.proof_prefix_sha256 is None:
            return None
        return f"prefix/{self.proof_prefix_sha256}.drat"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return sha256(data).hexdigest()


def load_cases(commitments):
    cases = {}
    for name, (schema, expected_hash) in COMMITMENTS.items():
        data = (commitments / name).read_bytes()
        require(digest(data) == expected_hash, f"{name}: commitment file SHA-256 differs")
        data = json.loads(data)
        require(data["schema"] == schema, f"{name}: wrong schema")
        groups = data["groups"] if name == "other-pairs.json" else {name[:-5]: data["cases"]}
        for group, rows in groups.items():
            for row in rows:
                label = row["label"]
                cnf_hash = row["cnf_sha256"]
                prefix_hash = row.get("proof_prefix_sha256")
                prefix_bytes = row.get("proof_prefix_bytes")
                require(label not in cases, f"duplicate case label {label}")
                require(DIGEST.fullmatch(cnf_hash), f"{label}: invalid CNF hash")
                require((prefix_hash is None and prefix_bytes is None)
                        or (DIGEST.fullmatch(prefix_hash or "") and 0 < prefix_bytes <= MAX_INPUT_BYTES),
                        f"{label}: invalid prefix commitment")
                cases[label] = Case(
                    group, label, cnf_hash, row.get("cnf_bytes"),
                    row.get("cnf_variables"), row.get("cnf_clauses"), prefix_hash, prefix_bytes,
                )
    require(Counter(case.group for case in cases.values()) == GROUP_COUNTS, "case counts differ")
    require(len({case.cnf_member for case in cases.values()}) == len(cases), "duplicate CNF hash")
    require(sum(case.prefix_member is not None for case in cases.values()) == 6, "prefix use count differs")
    return cases


def check_inventory(archive, cases):
    expected = {case.cnf_member for case in cases.values()}
    expected.update(case.prefix_member for case in cases.values() if case.prefix_member)
    observed = set()
    for member in archive.infolist():
        name = member.filename
        require(name not in observed, f"{name}: duplicate archive member")
        require(name in expected, f"{name}: unexpected archive member")
        require(0 < member.file_size <= MAX_INPUT_BYTES, f"{name}: invalid archive member size")
        observed.add(name)
    missing = sorted(expected - observed)
    require(not missing, f"{missing[0] if missing else ''}: missing archive member")


def verify_cnf(case, cnf):
    require(digest(cnf) == case.cnf_sha256, f"{case.label}: CNF SHA-256 differs")
    if case.cnf_bytes is not None:
        require(len(cnf) == case.cnf_bytes, f"{case.label}: wrong CNF byte count")
    header, _, body = cnf.partition(b"\n")
    match = re.fullmatch(rb"p cnf ([1-9][0-9]*) ([1-9][0-9]*)", header)
    require(match is not None, f"{case.label}: invalid DIMACS header")
    variables, clauses = map(int, match.groups())
    require(body.endswith(b"\n") and body.count(b"\n") == clauses,
            f"{case.label}: wrong DIMACS clause line count")
    require(case.variables is None or variables == case.variables,
            f"{case.label}: wrong DIMACS variable count")
    require(case.clauses is None or clauses == case.clauses,
            f"{case.label}: wrong DIMACS clause count")


def verify_prefix(case, prefix):
    require(len(prefix) == case.proof_prefix_bytes, f"{case.label}: prefix byte count differs")
    require(digest(prefix) == case.proof_prefix_sha256, f"{case.label}: prefix SHA-256 differs")


def read_case(archive, case):
    cnf = archive.read(case.cnf_member)
    verify_cnf(case, cnf)
    prefix = None
    if case.prefix_member:
        prefix = archive.read(case.prefix_member)
        verify_prefix(case, prefix)
    return cnf, prefix


def extract_case(case, archive, cnf_out, prefix_out):
    cnf, prefix = read_case(archive, case)
    require(prefix_out is None or prefix is not None, f"{case.label}: no prefix for this case")
    outputs = [(file, blob) for file, blob in ((cnf_out, cnf), (prefix_out, prefix)) if file is not None]
    require(len({file.resolve() for file, _ in outputs}) == len(outputs), "output paths must differ")
    for file, _ in outputs:
        require(not (file.exists() or file.is_symlink()), f"{file}: output already exists")
    for file, blob in outputs:
        with file.open("xb") as stream:
            stream.write(blob)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="ZIP with exact CNFs and binary DRAT prefixes")
    parser.add_argument("--commitments", type=Path, default=Path(__file__).resolve().parent,
                        help="directory with the three frozen commitment JSON files")
    parser.add_argument("--case", help="check only this case's input bytes")
    parser.add_argument("--cnf-out", type=Path, help="extract the selected CNF to this new file")
    parser.add_argument("--prefix-out", type=Path, help="extract the selected prefix to this new file")
    args = parser.parse_args()
    if args.case is None and (args.cnf_out is not None or args.prefix_out is not None):
        parser.error("--case is required with --cnf-out or --prefix-out")
    try:
        cases = load_cases(args.commitments)
        with ZipFile(args.archive) as archive:
            check_inventory(archive, cases)
            if args.case is not None:
                require(args.case in cases, f"{args.case}: unknown case")
                case = cases[args.case]
                extract_case(case, archive, args.cnf_out, args.prefix_out)
                suffix = " and prefix" if case.prefix_member else ""
                print(f"PASS {case.label}: exact CNF{suffix}")
            else:
                for case in cases.values():
                    read_case(archive, case)
                for group, count in GROUP_COUNTS.items():
                    print(f"PASS {group}: {count}")
                print("PASS 102 exact CNFs and six exact prefix uses")
    except (ValueError, TypeError, KeyError, BadZipFile, OSError) as exc:
        print(f"FAIL {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
