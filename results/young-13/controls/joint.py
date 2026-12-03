"""Small independent controls for a C reader supplied on the command line."""
from itertools import product
import json
from pathlib import Path
import re
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

READER = Path(sys.argv[1]).resolve()
LITERAL = Path(__file__).resolve().with_name('check_literal.py')
CLOSE = 65535
TILE = 65534


def reference_tree(n, h, w, color):
    # Build maps as literal coordinates and then translate the minima to 0.
    cells = list(product(range(h), range(w)))
    maps = []
    for swap, negrow, negcol in product((False, True), repeat=3):
        pairs = [(c, r) if swap else (r, c) for r, c in cells]
        signed = [(-r if negrow else r, -c if negcol else c) for r, c in pairs]
        a = min(r for r, c in signed)
        b = min(c for r, c in signed)
        base = [(r-a, c-b) for r, c in signed]
        for row in range(n - max(r for r, c in base)):
            for col in range(n - max(c for r, c in base)):
                move = tuple((r+row)*n+c+col for r, c in base)
                if move not in maps:
                    maps.append(move)

    tokens = []
    def descend(prototype, moves):
        used = {maps[t][q] for t in moves for q in prototype}
        full_shape = len(prototype) == n
        spans_box = (any(cells[q][0] == h-1 for q in prototype) and
                     any(cells[q][1] == w-1 for q in prototype))
        if full_shape and not spans_box:
            tokens.append(CLOSE)
            return
        if len(used) == n*n:
            tokens.append(TILE)
            return
        # Use the last free square. No pruning by counts of feasible moves/cells.
        pivot = max(set(range(n*n)) - used)
        tokens.append(pivot)
        for t, move in enumerate(maps):
            for q, value in enumerate(move):
                if value != pivot:
                    continue
                new_p = prototype | {q}
                new_m = moves | {t}
                if max(len(new_p), len(new_m)) > n:
                    continue
                if color and any(sum((sum(cells[v]) % 2 == parity) for v in new_p) > (n+1)//2
                                 for parity in (0, 1)):
                    continue
                image_count = len({maps[s][v] for s in new_m for v in new_p})
                if image_count == len(new_p)*len(new_m):
                    descend(new_p, new_m)
    descend({0}, {0})
    return tokens


def pack(tokens):
    return b''.join(struct.pack('<H', x) for x in tokens)


with TemporaryDirectory() as directory:
    cert = Path(directory) / 'case.bin'
    def check(label, case, data, code, expected):
        cert.write_bytes(data)
        result = subprocess.run([str(READER), *map(str, case), '255', str(color), str(cert), '--show-first'],
                                text=True, capture_output=True, timeout=1)
        output = result.stdout + result.stderr
        if result.returncode != code or expected not in output:
            raise RuntimeError((label, result.returncode, output))
        print(label, 'exit', result.returncode, output.strip().splitlines()[-1])
        return output

    for case, color, should_tile in [((2, 2, 2), 0, True), ((3, 1, 3), 1, True),
                                     ((3, 3, 1), 1, True), ((3, 2, 2), 1, False),
                                     ((3, 2, 3), 1, False), ((3, 3, 2), 0, False)]:
        n, h, w = case
        tokens = reference_tree(n, h, w, color)
        if (TILE in tokens) != should_tile:
            raise RuntimeError(f"reference generator disagrees for {case}")
        summary = 'ACCEPTED-WITH-SOLUTIONS' if should_tile else 'ACCEPTED-NO-TILING'
        out = check(f'complete-{n}-{h}x{w}', case, pack(tokens), 3 if should_tile else 0, summary)
        if int(re.search(r"'solutions': (\d+)", out).group(1)) != tokens.count(TILE):
            raise RuntimeError(f"unexpected solution count for {case}")
        if not should_tile:
            continue
        witness = json.loads(out.splitlines()[0])
        if witness['n'] != n or witness['prototype'] != witness['copies'][0]:
            raise RuntimeError(f"unexpected literal witness for {case}")
        path = Path(directory) / 'witness.json'
        path.write_text(json.dumps({'n': n, 'placements': witness['copies']}))
        flags = ['--require-disconnected'] if n == 2 else []
        result = subprocess.run([sys.executable, '-B', str(LITERAL), str(path), '--expected-n', str(n), *flags],
                                capture_output=True, text=True, check=True, timeout=1)
        print('literal', result.stdout.strip())
        idx = tokens.index(TILE)
        edited = tokens.copy()
        edited[idx] = CLOSE
        check(f'concealed-tiling-{n}-{h}x{w}', case, pack(edited), 1, 'no counting rule permits closure')

    case = (3, 2, 2)
    color = 1
    good = pack(reference_tree(*case, color))
    for label, data, reason in [('cut-token', good[:-1], 'ends inside a two-byte token'),
                                ('cut-child', good[:-2], 'ends before next node'),
                                ('extra-byte', good+b'\x00', 'trailing bytes'),
                                ('false-root-close', pack([CLOSE]), 'no counting rule permits closure'),
                                ('false-root-solution', pack([TILE]), 'wrong number of cells or copies'),
                                ('used-pivot', pack([0]), 'bad pivot'),
                                ('out-of-bounds-pivot', pack([9]), 'bad pivot')]:
        check(label, case, data, 1, reason)
    check('13-square-eight-moves', (13, 13, 13), pack([CLOSE]), 0, 'moves=8 ')
    check('13-small-area', (13, 2, 6), pack([CLOSE]), 0, 'ACCEPTED-NO-TILING')
    check('13-open-root', (13, 2, 7), pack([CLOSE]), 1, 'no counting rule permits closure')
