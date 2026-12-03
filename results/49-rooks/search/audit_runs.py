"""Check the case coverage of the archived or fresh 49-rook search output."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "archive"
BOARD_SIDE = 49
ENDPOINT_GAP = BOARD_SIDE - 1
CORNER_WIDTH = BOARD_SIDE - 2
CORNER_SHARDS = CORNER_WIDTH ** 2
CAP = 25

NUMBER = r"[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?"
SHARD_LINE = re.compile(r"CLOSED shard=(\d+) p1=(\d+) p_penultimate=(\d+)"
                        rf" nodes=(\d+) elapsed={NUMBER}")
COMPLETE_LINE = re.compile(r"COMPLETE shards=\[(\d+),(\d+)\)"
                           rf" nodes=(\d+) trials=(\d+) elapsed={NUMBER}")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rank_labels(n):
    return [(g, t)
            for g in range(1, n)
            for t in range(g - n + 1, n)
            if t not in (0, g) and (n % 2 == 0 or 2 * t <= g)]


def unique_keys(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, f"duplicate JSON key {key!r}")
        result[key] = value
    return result


def json_records(path):
    return [json.loads(line, object_pairs_hook=unique_keys)
            for line in path.read_text(encoding="utf-8").splitlines()]


def check_builds(path):
    builds = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique_keys)
    require((builds["board_side"], builds["maximum_distances"]) == (BOARD_SIDE, CAP),
            "archive has the wrong board size or cap")
    for name in ("checker", "corner_replay"):
        source = ROOT / "search" / f"{name}.cpp"
        source_digest = hashlib.sha256(source.read_bytes()).hexdigest()
        require(source_digest == builds[name]["source_sha256"],
                f"{source.name} differs from the archived source")
        require(re.fullmatch(r"[0-9a-f]{64}", builds[name]["historical_binary_sha256"]),
                f"{name} historical executable hash is malformed")


def check_rank_output(output, begin, end):
    require(output == f"CLOSED {begin} {end}\n",
            f"ranks [{begin},{end}) did not close: {output[:160]!r}")


def check_noncorner_archive(path, rank_end):
    seen = set()
    pilot = 0
    for line, record in enumerate(json_records(path), 1):
        command = record["command"]
        require(len(command) == 7 and command[:4] == ["./checker", "run", "49", "25"],
                f"noncorner record {line}: wrong command or scope")
        begin, end = map(int, command[4:6])
        require(0 <= begin < rank_end and end == begin + 1,
                f"noncorner record {line}: wrong rank interval")
        require(begin not in seen, f"duplicate closure for rank {begin}")
        seen.add(begin)
        require(type(record["pilot"]) is bool, f"rank {begin}: missing pilot flag")
        pilot += record["pilot"]
        expected_limit = "4.000000" if record["pilot"] else "15.000000"
        require(command[4:] == [str(begin), str(end), expected_limit],
                f"rank {begin}: wrong launch arguments")
        require(type(record["returncode"]) is int and record["returncode"] == 0
                and record["externally_timed_out"] is False
                and record["driver_requested_kill"] is False,
                f"rank {begin}: did not exit normally")
        elapsed = record["elapsed_seconds"]
        require(type(elapsed) in (int, float) and math.isfinite(elapsed) and elapsed >= 0,
                f"rank {begin}: invalid elapsed time")
        check_rank_output(record["stdout"], begin, end)
    missing = sorted(set(range(rank_end)) - seen)
    require(not missing, f"missing noncorner ranks: {missing}")
    require(pilot == 117, f"wrong number of pilot ranks: {pilot}")
    return len(seen), pilot


def check_corner_block(lines, begin, end):
    require(len(lines) == end - begin + 1, f"corner block [{begin},{end}) is incomplete")
    total_nodes = 0
    nonempty = 0
    for shard, line in enumerate(lines[:-1], begin):
        a = 1 + shard // CORNER_WIDTH
        b = 1 + shard % CORNER_WIDTH
        match = SHARD_LINE.fullmatch(line)
        require(match and tuple(map(int, match.groups()[:3])) == (shard, a, b),
                f"wrong or missing closure for corner shard {shard}")
        total_nodes += int(match[4])
        nonempty += a != b
    match = COMPLETE_LINE.fullmatch(lines[-1])
    require(match and tuple(map(int, match.groups()[:3])) == (begin, end, total_nodes),
            f"wrong or missing completion record for corner block [{begin},{end})")
    return nonempty, total_nodes, int(match[4])


def check_corner_archive(launch_path, log_path):
    launches = json_records(launch_path)
    lines = log_path.read_text(encoding="utf-8").splitlines()
    block_length = CORNER_WIDTH + 1
    require(len(launches) == CORNER_WIDTH and len(lines) == CORNER_WIDTH * block_length,
            "corner archive needs one complete launch and output block per interior column")
    nonempty, nodes, trials = 0, 0, 0
    for i, record in enumerate(launches):
        begin, end = i * CORNER_WIDTH, (i + 1) * CORNER_WIDTH
        command = ["./corner_replay", "49", "25", str(begin), str(end), "7.5", "0"]
        require(record["command"] == command
                and type(record["returncode"]) is int and record["returncode"] == 0,
                f"wrong launch or exit for corner block [{begin},{end})")
        count, visits, placements = check_corner_block(
            lines[i * block_length:(i + 1) * block_length], begin, end)
        nonempty += count
        nodes += visits
        trials += placements
    return nonempty, nodes, trials


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    modes.add_parser("archive", help="audit the bundled launch and completion records")
    fresh = modes.add_parser("fresh", help="audit stdout after both documented searches exit 0")
    fresh.add_argument("noncorner_log", type=Path)
    fresh.add_argument("corner_log", type=Path)
    args = parser.parse_args()

    labels = rank_labels(BOARD_SIDE)
    rank_end = sum(g < ENDPOINT_GAP for g, _ in labels)
    corner_ranks = labels[rank_end:]
    require(rank_end == 1680 and corner_ranks == [(48, t) for t in range(1, 25)],
            "wrong rank split")
    if args.mode == "archive":
        check_builds(ARCHIVE / "builds.json")
        closed, pilot = check_noncorner_archive(ARCHIVE / "noncorner.jsonl", rank_end)
        nonempty, nodes, trials = check_corner_archive(ARCHIVE / "corner-launches.jsonl",
                                                        ARCHIVE / "corner.log")
        print(f"Noncorner ranks: {closed} ({pilot} pilot, {closed - pilot} later)")
    else:
        check_rank_output(args.noncorner_log.read_text(encoding="utf-8"), 0, rank_end)
        nonempty, nodes, trials = check_corner_block(
            args.corner_log.read_text(encoding="utf-8").splitlines(), 0, CORNER_SHARDS)
        print(f"Noncorner ranks: {rank_end}")
    require(nonempty == CORNER_WIDTH * (CORNER_WIDTH - 1), "wrong nonempty corner shard count")
    print(f"Corner shards: {CORNER_SHARDS} closed ({nonempty} nonempty, {CORNER_SHARDS - nonempty} empty)")
    print(f"Corner search: {nodes:,} nodes, {trials:,} placement trials")
    print(f"Coverage: {len(labels)}/{len(labels)} ranks ({len(corner_ranks)} opposite-corner ranks)")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, TypeError, KeyError, OverflowError) as error:
        sys.exit(f"FAIL: {error}")
