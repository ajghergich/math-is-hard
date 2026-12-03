"""Shared input readers and basic word checks."""

import gzip
import json
from itertools import combinations
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run the checkers with assertions enabled")

DATA = Path(__file__).resolve().parent.parent / "data"


def is_word(word):
    return isinstance(word, str) and len(word) == 8 and set(word) <= set("01*")


def distance(left, right):
    return sum(a != b and a != "*" and b != "*" for a, b in zip(left, right))


def is_code(words):
    return (
        len(set(words)) == len(words)
        and all(map(is_word, words))
        and all(distance(a, b) in (1, 2) for a, b in combinations(words, 2))
    )


def catalog(name, marks):
    cases = {}
    for line in (DATA / (name + ".txt")).read_text(encoding="ascii").splitlines():
        label, *words = line.split()
        assert label not in cases and len(words) == marks, (name, label)
        assert all(is_word(w) and w.count("*") == 2 for w in words), (name, label)
        assert is_code(words), (name, label)
        cases[label] = tuple(words)
    return cases


def records(name, key):
    result = {}
    with gzip.open(DATA / (name + ".jsonl.gz"), "rt", encoding="ascii") as source:
        for line in source:
            row = json.loads(line)
            label = key(row)
            assert label not in result, (name, label)
            result[label] = row
    return result


if hasattr(int, "bit_count"):
    popcount = int.bit_count
else:
    def popcount(mask):
        return bin(mask).count("1")


def indexes(mask):
    """Enumerate the set bits in increasing order."""
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit
