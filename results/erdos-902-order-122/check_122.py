"""Replay the counts in the order-122 hand proof and test the tournament conventions."""
from itertools import combinations
from math import comb


def circulant(order, forward_steps):
    """Return each vertex's in-neighborhood as a bit mask."""
    incoming = [0] * order
    for winner in range(order):
        for step in forward_steps:
            loser = (winner + step) % order
            incoming[loser] |= 1 << winner
    for a, b in combinations(range(order), 2):
        assert bool(incoming[a] & (1 << b)) != bool(incoming[b] & (1 << a))
    assert all(not (edges & (1 << vertex)) for vertex, edges in enumerate(incoming))
    return incoming


def check_counts():
    order = 122
    four_minimum = 6
    thirteen = 2 * four_minimum + 1
    demand = four_minimum * comb(thirteen, 4)
    outside_vertices = order - 3 - thirteen
    capacity = thirteen * comb(four_minimum, 4) + outside_vertices * comb(thirteen - four_minimum, 4)
    assert (outside_vertices, demand, capacity) == (106, 4290, 3905)
    print(f"Triple with 13 dominators: {demand} required, at most {capacity}.")

    triple_minimum = thirteen + 1
    tight_size = 2 * triple_minimum + 1
    target = triple_minimum * comb(tight_size - 1, 2)
    internal = triple_minimum * comb(triple_minimum - 1, 2)
    per_outside = comb(tight_size - triple_minimum - 1, 2)
    bound = [internal + (d - triple_minimum) * per_outside for d in range(triple_minimum, order)]
    first_feasible = next(d for d in range(triple_minimum, order) if bound[d - triple_minimum] >= target)
    cap60, cap61 = bound[60 - triple_minimum], bound[61 - triple_minimum]
    assert (target, internal, per_outside, cap60, cap61, first_feasible) == (5292, 1092, 91, 5278, 5369, 61)
    print(f"Fixed player: {target} required, capacities {cap60} at 60 losses and {cap61} at 61.")

    minimum = 2 * tight_size + 1
    upper = comb(minimum, 2) + (order - minimum - 1) * (minimum - tight_size) - minimum ** 2
    lower = minimum * (first_feasible - minimum)
    assert (minimum, lower, upper) == (59, 118, 90)
    print(f"Minimum 59: excess in its 59 in-neighbors is at least {lower} and at most {upper}.")

    minimum += 1
    global_excess = comb(order, 2) - order * minimum
    low_floor = order - global_excess
    local_excess = comb(minimum, 2) - minimum * tight_size
    tight_floor = minimum - local_excess
    possible = set()
    tested = 0
    for a in range(tight_floor, minimum + 1):
        for q in range(minimum - a + 1):
            # Above one excess unit at each non-tight vertex there are a-30 units left.
            required_extra = q * (a - tight_size - 1) + comb(q, 2)
            available_extra = local_excess - (minimum - a)
            if required_extra <= available_extra:
                possible.add(q)
            tested += 1
    assert (global_excess, low_floor, local_excess, tight_floor, tested, possible) == (61, 61, 30, 30, 496, {0, 1})
    local_low_cap = 1 + max(possible)
    compatible = [l for l in range(1, order + 1) if comb(l, 2) <= l * local_low_cap]
    assert compatible == [1, 2, 3, 4, 5] and max(compatible) < low_floor
    print(f"Minimum 60: {tested} integer pairs, q in {sorted(possible)}, at most {local_low_cap} losses "
          f"within L per vertex. Size of L at least {low_floor} and at most {max(compatible)}.")


def check_controls():
    # A 121-vertex regular tournament plus a vertex beaten by all 121 old vertices.
    old = circulant(121, range(1, 61))
    control = old + [(1 << 121) - 1]
    scores = [bin(mask).count("1") for mask in control]
    assert scores == [60] * 121 + [121] and sum(scores) == comb(122, 2)
    assert control[0] & control[60] == 0
    print("Mean control: 121 vertices have 60 losses, one has 121. Vertices 0 and 60 have no common winner.")

    # QR331 uses x -> y when y-x is a nonzero square. Every edge maps to 0 -> 1
    # by subtracting its tail and dividing by its (square) difference. It suffices
    # to test all five-sets containing vertices 0 and 1.
    prime = 331
    assert all(prime % p for p in range(2, 19))
    squares = {x * x % prime for x in range(1, prime)}
    incoming = circulant(prime, squares)
    assert 1 in squares
    fixed_pair = incoming[0] & incoming[1]
    checked = 0
    saw_single_winner = False
    for i, j, k in combinations(range(2, prime), 3):
        winners = fixed_pair & incoming[i] & incoming[j] & incoming[k]
        assert winners
        checked += 1
        if winners & (winners - 1) == 0:
            saw_single_winner = True
    assert saw_single_winner and checked == comb(prime - 2, 3)
    print(f"QR331: {checked:,} five-sets through the normalized edge, minimum one outside winner.")

    # Reuse the previous pilot's labelled deletion witness as a broken control.
    witnesses = (1 << prime) - 1
    for vertex in (68, 69, 71, 81, 146):
        witnesses &= incoming[vertex]
    assert witnesses == 1
    assert witnesses & ~(1 << 0) == 0
    print("Deletion control: {68,69,71,81,146} has sole winner 0. Deleting 0 leaves this set uncovered.")


if __name__ == "__main__":
    check_counts()
    check_controls()
