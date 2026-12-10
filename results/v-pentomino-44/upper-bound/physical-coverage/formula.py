"""Reconstruct the full-board cardinality and arithmetic encodings."""

from itertools import combinations, product

from geometry import CELLS, SIDE as N, box_tiles, cell_id as serial, require

QUADRANT_FLAGS = ((0, 0), (0, 1), (1, 1), (1, 0))
CORNER_PAIRS = (
    ((0, 0), (0, 2)), ((0, 0), (2, 0)),
    ((0, 3), (3, 2)), ((2, 3), (3, 0)),
)

class Formula:
    def __init__(self, top):
        self.top = top
        self.clauses = []

    def fresh(self):
        self.top += 1
        return self.top

    def add(self, *literals):
        self.clauses.append(literals)

    def at_most(self, literals, limit, guard=None):
        # Extend a legal assignment by using each state's prefix threshold.
        # State (i,j) means j+1 true inputs within the first i+j+1 inputs.
        # At the r-th true input at position p, propagation reaches row
        # p-(r-1), column r-1, for zero-based p. For r=limit+1 the same
        # propagation instead triggers the overflow clause in column limit-1.
        rows = len(literals) - limit
        assert rows >= 2 and limit > 0
        states = {}

        def state(i, j):
            key = (i, j)
            if key not in states:
                states[key] = self.fresh()
            return states[key]

        prefix = () if guard is None else (-guard,)
        for i in range(rows):
            self.add(*prefix, -literals[i], state(i, 0))
            for j in range(limit):
                current = state(i, j)
                if i + 1 < rows:
                    self.add(*prefix, -current, state(i + 1, j))
                advance = (*prefix, -literals[i + j + 1], -current)
                if j + 1 < limit:
                    self.add(*advance, state(i, j + 1))
                else:
                    self.add(*advance)

    def xor(self, x, y):
        output = self.fresh()
        for clause in ((-x, -y, -output), (x, y, -output),
                       (-x, y, output), (x, -y, output)):
            self.add(*clause)
        return output

    def conjunction(self, x, y):
        output = self.fresh()
        self.add(-x, -y, output)
        self.add(x, -output)
        self.add(y, -output)
        return output

    def dimacs(self):
        return (f"p cnf {self.top} {len(self.clauses)}\n" +
                "".join(" ".join(map(str, row)) + " 0\n" for row in self.clauses)).encode()


def verify_local_gates():
    for name, expected in (("xor", lambda x, y: x ^ y),
                           ("conjunction", lambda x, y: x & y)):
        test = Formula(2)
        assert getattr(test, name)(1, 2) == 3
        for x, y, result in product((False, True), repeat=3):
            assignment = {1: x, 2: y, 3: result}
            satisfied = all(any(assignment[abs(lit)] == (lit > 0) for lit in row)
                            for row in test.clauses)
            assert satisfied == (result == expected(x, y))
    for x, y in product(range(4), repeat=2):
        low = (x & 1) ^ (y & 1)
        high = (x >> 1) ^ (y >> 1) ^ ((x & 1) & (y & 1))
        assert low + 2 * high == (x + y) % 4


def corner_ids(row_side, col_side, coordinates):
    return sorted(serial((N - 1 - r if row_side else r, N - 1 - c if col_side else c))
                  for r, c in coordinates)


def parity_parent(tiles, holes, by_quadrant, quotas):
    formula = Formula(holes[-1])
    incident = [[] for _ in CELLS]
    for var, tile in enumerate(tiles, 1):
        for cell in tile:
            incident[cell].append(var)
    for i, candidates in enumerate(incident):
        choices = (*candidates, holes[i])
        formula.add(*choices)
        if len(choices) <= 5:
            for x, y in combinations(choices, 2):
                formula.add(-x, -y)
        else:
            formula.at_most(choices, 1)
    for cells, quota in zip(by_quadrant, quotas):
        formula.at_most([holes[i] for i in cells], quota)

    for (row, col), cells, quota in zip(QUADRANT_FLAGS, by_quadrant, quotas):
        inner = set(corner_ids(row, col, product(range(9), repeat=2)))
        window = corner_ids(row, col, product(range(15), repeat=2))
        formula.at_most([holes[i] for i in cells if i not in inner], quota - 2)
        triple = formula.fresh()
        formula.at_most([-holes[i] for i in window], len(window) - 3, guard=triple)
        selectors = [triple]
        for pair in CORNER_PAIRS:
            selector = formula.fresh()
            selectors.append(selector)
            marked = set(corner_ids(row, col, pair))
            for i in window:
                formula.add(-selector, holes[i] if i in marked else -holes[i])
        formula.add(*selectors)

    for axis, residue in product((0, 1), range(3)):
        stripe = [holes[i] for i, p in enumerate(CELLS) if p[axis] % 3 == residue]
        out = stripe[0]
        for new_bit in stripe[1:]:
            out = formula.xor(out, new_bit)
        formula.add(-out)
    return formula


def add_weighted_counts(formula, holes, by_quadrant, quotas):
    zero = formula.fresh()
    formula.add(-zero)

    def plus(first, second):
        x0, x1 = first
        y0, y1 = second
        low = formula.xor(x0, y0)
        upper = formula.xor(x1, y1)
        carry = formula.conjunction(x0, y0)
        return low, formula.xor(upper, carry)

    for axis in (0, 1):
        weights = [(p[axis] % 3, (2 * p[1 - axis] + 1) % 4) for p in CELLS]
        sums = []
        for group in range(3):
            bits = [(holes[i], holes[i] if w == 3 else zero)
                    for i, (j, w) in enumerate(weights) if j == group]
            while len(bits) > 1:
                pairs = [plus(bits[i], bits[i + 1]) for i in range(0, len(bits) - 1, 2)]
                bits = pairs + (bits[-1:] if len(bits) % 2 else [])
            sums.append(bits[0])
        for other in sums[1:]:
            for lhs, rhs in zip(sums[0], other):
                formula.add(-lhs, rhs)
                formula.add(lhs, -rhs)

    for cells, quota in zip(by_quadrant, quotas):
        assert len(cells) == 484
        formula.at_most([-holes[i] for i in cells], 484 - quota)


def full_parent(profile, strengthened=False):
    tiles = sorted(tuple(map(serial, t)) for t in box_tiles())
    holes = tuple(range(len(tiles) + 1, len(tiles) + len(CELLS) + 1))
    quarters = [[i for i, (r, c) in enumerate(CELLS) if (r >= 22, c >= 22) == side]
                for side in QUADRANT_FLAGS]
    quotas = tuple(map(int, profile))
    result = parity_parent(tiles, holes, quarters, quotas)
    if strengthened:
        add_weighted_counts(result, holes, quarters, quotas)
    return result


def project(owned, tiles, all_cells, holes):
    """Keep each touching whole footprint and retain its overlaps on every cell."""
    through = {p: [] for p in all_cells}
    identifiers = set()
    for i, t in enumerate(tiles, 1):
        if owned.intersection(t):
            identifiers.add(i)
            for p in t:
                through[p].append(i)
    rows = []
    for p, options in through.items():
        if p in holes:
            options = options + [holes[p]]
        if p in owned:
            rows.append(tuple(options))
        rows.extend((-a, -b) for a, b in combinations(options, 2))
    return identifiers, rows


def add_selectors(formula, signed_rows):
    selectors = []
    for row in signed_rows:
        selector = formula.fresh()
        selectors.append(selector)
        for term in row:
            formula.add(-selector, term)
    require(bool(selectors), "selector list is empty")
    formula.add(*selectors)


def check_counter_controls():
    """Test the threshold extension and the guarded overflow clauses."""
    for n, bound in ((3, 1), (5, 1), (5, 2), (6, 3)):
        for guard in (None, n + 1):
            f = Formula(n + 1)
            f.at_most(list(range(1, n + 1)), bound, guard)
            states = []
            next_var = n + 2
            allocated = {}

            def allocate(r, k):
                nonlocal next_var
                if (r, k) not in allocated:
                    allocated[r, k] = next_var
                    states.append((r + k + 1, k + 1, next_var))
                    next_var += 1

            for row in range(n - bound):
                allocate(row, 0)
                for rank in range(bound):
                    allocate(row, rank)
                    if row + 1 < n - bound:
                        allocate(row + 1, rank)
                    if rank + 1 < bound:
                        allocate(row, rank + 1)
            require(next_var == f.top + 1, "counter state allocation differs")
            for inputs in product((False, True), repeat=n):
                for enabled in ((True,) if guard is None else (False, True)):
                    values = dict(enumerate(inputs, 1))
                    values[n + 1] = enabled
                    for prefix, k, number in states:
                        values[number] = sum(inputs[:prefix]) >= k
                    valid = all(any(values[abs(x)] == (x > 0) for x in row) for row in f.clauses)
                    require(valid == (not enabled or sum(inputs) <= bound),
                            "counter threshold extension or overflow differs")
    verify_local_gates()
    print("COUNTERS threshold witnesses, guard, Boolean gates and two-bit addition controls")
