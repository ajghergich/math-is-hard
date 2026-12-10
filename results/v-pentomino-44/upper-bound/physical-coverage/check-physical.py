"""Check geometric coverage and rebuild the 102 published V44 CNFs."""

import argparse
from pathlib import Path
import sys
from zipfile import BadZipFile, ZipFile

import balanced
from census import check_census
import corner_branches
from formula import check_counter_controls, full_parent
from geometry import box_tiles, check_geometry, check_invariants
from inputs import Inputs, reject
from interfaces import check_3355
import two_holes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="published CNF input ZIP")
    parser.add_argument("--commitments", type=Path, default=Path(__file__).resolve().parent.parent,
                        help="directory with the three published proof-commitment JSONs")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run with assertions enabled")
    try:
        with ZipFile(args.archive) as archive:
            inputs = Inputs(args.commitments, archive)
            row, col = check_geometry()
            reject(lambda: check_invariants(box_tiles(), lambda ax, p: 2*p[ax] + 1),
                   "weighted stripe formula with the wrong coordinate")
            check_census()
            check_counter_controls()
            two_holes.check(inputs)
            check_3355(inputs, row, row & col)
            for profile in ("3436", "3454"):
                inputs.match(profile, full_parent(profile))
            print("MINIMUM THREE exact 3436 and 3454 parity and corner-classification CNFs")
            corner_branches.check(inputs, row, col)
            balanced.check(inputs)
            inputs.complete()
    except (AssertionError, ValueError, KeyError, BadZipFile, OSError) as error:
        print(f"FAIL {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
