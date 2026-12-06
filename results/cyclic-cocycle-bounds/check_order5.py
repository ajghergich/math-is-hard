"""Check the order-five witness and construct a collision for every pair."""

from collections import Counter
from itertools import combinations, product


N = 5
PAIRS = tuple(product(range(N), repeat=2))


def boundary(triple):
    a, b, c = triple
    result = Counter([(b, c), (a, (b + c) % N)])
    result.subtract([((a + b) % N, c), (a, b)])
    return result


def weight(triple):
    a, b, c = triple
    return a * ((b + c) // N)


def correction(rows, target):
    """Solve two equations over F5 with at most two nonzero coordinates."""
    if target == (0, 0):
        return {}

    columns = tuple(tuple(row[pair] % N for row in rows) for pair in PAIRS)
    pivot = next((i for i, column in enumerate(columns) if column != (0, 0)), None)
    if pivot is None:
        return None

    a, b = columns[pivot]
    u, v = target
    scale = (u * pow(a, -1, N) if a else v * pow(b, -1, N)) % N
    if (scale * a % N, scale * b % N) == target:
        return {PAIRS[pivot]: scale}

    for i, (c, d) in enumerate(columns):
        determinant = (a * d - b * c) % N
        if determinant:
            inverse = pow(determinant, -1, N)
            return {
                PAIRS[pivot]: (u * d - v * c) * inverse % N,
                PAIRS[i]: (a * v - b * u) * inverse % N,
            }
    return None


def main():
    triples = tuple(product(range(N), repeat=3))
    rows = {triple: boundary(triple) for triple in triples}
    weights = {triple: weight(triple) for triple in triples}

    for a, b, c, d in product(range(N), repeat=4):
        assert (
            weights[b, c, d]
            - weights[(a + b) % N, c, d]
            + weights[a, (b + c) % N, d]
            - weights[a, b, (c + d) % N]
            + weights[a, b, c]
        ) % N == 0

    witness = ((1, 1, 1), (1, 2, 1), (3, 3, 3))
    assert all(sum(rows[triple][pair] for triple in witness) == 0 for pair in PAIRS)
    assert sum(weights[triple] for triple in witness) % N == 3
    bad_witness = ((1, 1, 1), (1, 2, 1), (3, 3, 2))
    assert any(sum(rows[triple][pair] for triple in bad_witness) != 0 for pair in PAIRS)
    print(f"C5: {witness} is a determining set with carry weight 3")
    print(f"C5: changed-triple control {bad_witness} does not give the claimed cycle")

    assert correction((rows[1, 1, 1], rows[1, 1, 1]), (0, 1)) is None
    counts = Counter()
    for s, t in combinations(triples, 2):
        solution = correction((rows[s], rows[t]), (weights[s] % N, weights[t] % N))
        assert solution is not None, (s, t)
        for triple in (s, t):
            value = sum(rows[triple][pair] * scale for pair, scale in solution.items())
            assert value % N == weights[triple] % N
        counts[sum(scale != 0 for scale in solution.values())] += 1
    assert sum(counts.values()) == 7750
    print("C5: class 1 can agree with class 0 on each of the 7750 unordered pairs")
    print(f"  Nonzero coordinates in the corrections: {dict(sorted(counts.items()))}")


if __name__ == "__main__":
    main()
