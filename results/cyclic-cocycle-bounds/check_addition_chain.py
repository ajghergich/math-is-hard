"""Build and check a sparse generator cycle for an arbitrary cyclic order."""

import argparse
from collections import Counter


def binary_chain(n):
    """Return the 2-chain for n+1, using the binary addition chain."""
    chain = Counter()
    current = 1
    for bit in bin(n + 1)[3:]:
        chain = Counter({pair: 2 * coeff for pair, coeff in chain.items()})
        chain[current % n, current % n] += 1
        current *= 2
        if bit == "1":
            chain[1, current % n] += 1
            current += 1
    assert current == n + 1
    return chain


def build_and_check(n):
    two_chain = binary_chain(n)
    two_boundary = Counter()
    shuffled = Counter()
    for (x, y), coeff in two_chain.items():
        two_boundary[x] += coeff
        two_boundary[y] += coeff
        two_boundary[(x + y) % n] -= coeff
        shuffled[1, x, y] += coeff
        shuffled[x, 1, y] -= coeff
        shuffled[x, y, 1] += coeff
    assert {x: coeff for x, coeff in two_boundary.items() if coeff} == {1: n}

    three_chain = {triple: coeff for triple, coeff in shuffled.items() if coeff}
    three_boundary = Counter()
    carry = 0
    for (a, b, c), coeff in three_chain.items():
        three_boundary[b, c] += coeff
        three_boundary[(a + b) % n, c] -= coeff
        three_boundary[a, (b + c) % n] += coeff
        three_boundary[a, b] -= coeff
        carry += coeff * a * ((b + c) // n)
    assert all(value == 0 for value in three_boundary.values())
    assert carry == 1
    doublings = (n + 1).bit_length() - 1
    increments = bin(n + 1).count("1") - 1
    assert len(three_chain) <= 3 * doublings + increments - 2
    return three_chain


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("order", nargs="?", type=int, help="print the cycle for this order")
    args = parser.parse_args()
    if args.order is None:
        for n in range(2, 257):
            build_and_check(n)
        print("Binary-chain construction: 255 cycles checked for orders 2 through 256")
    else:
        if args.order < 2:
            parser.error("order must be at least 2")
        chain = build_and_check(args.order)
        print(f"C{args.order}: {len(chain)} triples, zero boundary, carry weight 1")
        for triple, coefficient in sorted(chain.items()):
            print(f"  {coefficient:+d} {triple}")


if __name__ == "__main__":
    main()
