"""Compare the rank search with direct scoring of small boards."""
import argparse
import itertools
import json
import math
import re
import subprocess
import sys
from pathlib import Path

from audit_runs import rank_labels

def expect(condition, detail):
    if not condition:
        raise AssertionError(detail)


def literal_value(board):
    # Collect the multiplicity of each distance and account for every pair.
    coordinates = list(enumerate(board))
    counts = {}
    for (x, y), (u, v) in itertools.combinations(coordinates, 2):
        d = (u-x)*(u-x) + (v-y)*(v-y)
        counts[d] = counts.get(d, 0) + 1
    expect(sum(counts.values()) == math.comb(len(board), 2), "wrong pair count")
    return len(counts)


def reference(n):
    """Retain absolute boards in the specified orientation. No search or bound."""
    buckets = {}
    kept = 0
    for board in itertools.permutations(range(n)):
        g = board[-1] - board[0]
        t = board[n // 2] - board[0]
        if g < 0 or (n % 2 and 2*t > g):
            continue
        kept += 1
        value = literal_value(board)
        if (g, t) not in buckets or value < buckets[g, t][0]:
            buckets[g, t] = (value, board)
    expect(sorted(buckets) == rank_labels(n), f"N={n} literal rank set differs")
    return buckets, kept


def call(checker, *args):
    cmd = [str(checker), *map(str, args)]
    try:
        return subprocess.run(cmd, text=True, capture_output=True, timeout=12, check=False)
    except subprocess.TimeoutExpired as exc:
        raise AssertionError(f"small control exceeded 12 s: {cmd}") from exc


def csv(p):
    return ",".join(map(str, p))


def check_path(checker, board, cap, rc, label):
    response = call(checker, "path", len(board), cap, csv(board))
    lines = response.stdout.splitlines()
    expect(response.returncode == rc and lines and lines[0] == label,
           (response.args, response.returncode, response.stdout, response.stderr))


def validate_hit(lines, n, cap, g, t):
    expect(len(lines) == 2 and lines[0] == "HIT" and lines[1].startswith("WITNESS "), lines)
    p = tuple(map(int, lines[1].split(" ", 1)[1].split(",")))
    expect(sorted(p) == list(range(n)) and literal_value(p) <= cap, ("bad literal hit", p))
    # The run can translate or reflect its literal board to represent the rank.
    normalized = tuple(y - p[0] for y in p)
    if normalized[-1] < 0:
        normalized = tuple(-y for y in normalized)
    mid = normalized[n//2]
    if n % 2 and 2*mid > normalized[-1]:
        mid = normalized[-1] - mid
    expect((normalized[-1], mid) == (g, t), ("hit in wrong rank", p, g, t))


def compare_ranks(checker, n):
    buckets, kept = reference(n)
    labels = sorted(buckets)
    result = call(checker, "count", n)
    expect(result.returncode == 0 and result.stdout.splitlines() == [f"CASES {len(labels)}"],
           (result.args, result.returncode, result.stdout, result.stderr))
    for rank, (g, t) in enumerate(labels):
        best, board = buckets[g, t]
        check_path(checker, board, best, 0, "HIT")
        check_path(checker, board, best-1, 1, "MISS")
        for cap in (best-1, best):
            result = call(checker, "run", n, cap, rank, rank+1, 3)
            lines = result.stdout.splitlines()
            expect(result.returncode == 0, (result.args, result.returncode, lines, result.stderr))
            if cap == best:
                validate_hit(lines, n, cap, g, t)
            else:
                expect(lines == [f"CLOSED {rank} {rank+1}"], (result.args, lines))
    print(f"PASS N={n} all {math.factorial(n)} literal boards, {kept} retained, "
          f"{len(labels)} rank minima, adjacent thresholds and witness checks")


def damaged(checker):
    path = Path(__file__).resolve().parent.parent / "board.json"
    grid = json.loads(path.read_text())["permutation"]
    expect(sorted(grid) == list(range(49)) and literal_value(grid) == 26, "stored grid is damaged")
    diagonal = list(range(49))
    expect(literal_value(diagonal) == 48, "diagonal distance count")
    for board, value in ((grid, 26), (diagonal, 48), (list(reversed(grid)), 26)):
        check_path(checker, board, value, 0, "HIT")
        check_path(checker, board, value-1, 1, "MISS")
    for invalid in (grid[1:], [grid[0], *grid[:-1]], [49, *grid[1:]],
                    [-1, *grid[1:]], ["garbage", *grid[1:]]):
        result = call(checker, "path", 49, 26, csv(invalid))
        expect(result.returncode == 64, (result.args, result.returncode, result.stdout))
    for args in (("run", 5, 3, -1, 1, 1), ("run", 5, 3, 0, 999, 1),
                 ("run", 5, 3, 4, 2, 1)):
        result = call(checker, *args)
        expect(result.returncode != 0 and "CLOSED" not in result.stdout
               and "HIT" not in result.stdout,
               (result.args, result.returncode, result.stdout))
    case = call(checker, "count", 49)
    expect(case.returncode == 0 and case.stdout.splitlines() == ["CASES 1704"],
           (case.args, case.returncode, case.stdout))
    cut = call(checker, "run", 49, 25, 37, 39, 0)
    expect(cut.returncode == 2 and cut.stdout.splitlines() == ["INTERRUPTED 37 37 39"],
           (cut.args, cut.returncode, cut.stdout, cut.stderr))
    print("PASS 49-rook grid and diagonal, malformed boards/ranges, count and zero-time interruption")


def signal_control(checker):
    # The child inherits the driver's nice level. Its own limit guards lost signals.
    cmd = [str(checker), "run", "49", "25", "0", "1680", "10"]
    sent = False
    with subprocess.Popen(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE) as child:
        try:
            try:
                child.wait(timeout=0.2)
            except subprocess.TimeoutExpired:
                child.terminate()
                sent = True
            out, err = child.communicate(timeout=2)
        except subprocess.TimeoutExpired:
            child.kill()
            out, err = child.communicate()
        finally:
            if child.poll() is None:
                child.kill()
                child.communicate()
    match = re.fullmatch(r"INTERRUPTED 0 ([0-9]+) 1680\n?", out)
    expect(sent and child.returncode == 2 and match and 0 <= int(match[1]) < 1680,
           ("SIGTERM produced no clean interruption", cmd, child.returncode, out, err))
    print("PASS live SIGTERM and interruption rank", match[1])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("checker", type=Path)
    ap.add_argument("--smoke", action="store_true", help="test N=5 and the 49-rook controls")
    ap.add_argument("--also-seven", action="store_true", help="add complete N=7 controls")
    args = ap.parse_args()
    checker = args.checker.resolve()
    damaged(checker)
    compare_ranks(checker, 5)
    if not args.smoke:
        signal_control(checker)
        compare_ranks(checker, 6)
    if args.also_seven:
        compare_ranks(checker, 7)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, AssertionError) as exc:
        sys.exit(f"CONTROL FAILURE {exc}")
