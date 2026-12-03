"""Check small cases of the one-uncovered-point theorem by its literal rules."""

from collections import Counter
from itertools import combinations, product


def binary_points(dimension):
    return tuple("".join(bits) for bits in product("01", repeat=dimension))


def covers(word, point):
    return all(symbol == "*" or symbol == bit for symbol, bit in zip(word, point))


def valid_pair(first, second):
    conflicts = sum((a, b) in (("0", "1"), ("1", "0")) for a, b in zip(first, second))
    return 1 <= conflicts <= 2


def census(dimension):
    points = binary_points(dimension)
    hole = "0" * dimension
    remaining = frozenset(points) - {hole}
    options = {point: [] for point in remaining}
    for symbols in product("01*", repeat=dimension):
        word = "".join(symbols)
        if covers(word, hole):
            continue
        covered = frozenset(point for point in points if covers(word, point))
        for point in covered:
            options[point].append((word, covered))

    counts = Counter()

    def search(uncovered, chosen):
        if not uncovered:
            counts[len(chosen)] += 1
            return
        for word, covered in options[min(uncovered)]:
            if covered <= uncovered and all(valid_pair(word, other) for other in chosen):
                search(uncovered - covered, chosen + (word,))

    search(remaining, ())
    return counts


def first_one_words(length):
    return ["0" * length] + [
        "0" * index + "1" + "*" * (length - index - 1) for index in range(length)
    ]


def check_construction(dimension):
    points = binary_points(dimension)
    zeros = "0" * dimension
    left_size = dimension // 2
    full_family = [
        left + right
        for left in first_one_words(left_size)
        for right in first_one_words(dimension - left_size)
    ]
    family = [word for word in full_family if word != zeros]
    assert len(family) == dimension + dimension * dimension // 4
    assert all(valid_pair(first, second) for first, second in combinations(full_family, 2))
    assert {point for point in points if not any(covers(word, point) for word in family)} == {zeros}
    assert all(any(covers(word, point) for word in full_family) for point in points)
    return len(family)


def main():
    expected = {1: (1, 1, 1), 2: (3, 3, 1), 3: (32, 5, 12), 4: (794, 8, 36)}
    print("Dimension | Families | Maximum | At the maximum")
    for dimension, expected_row in expected.items():
        counts = census(dimension)
        maximum = max(counts)
        row = sum(counts.values()), maximum, counts[maximum]
        assert row == expected_row, (dimension, row, expected_row)
        assert maximum == dimension + dimension * dimension // 4
        print(dimension, *row, sep=" | ")

    for dimension in range(1, 10):
        size = check_construction(dimension)
        print(f"Construction d={dimension} has size {size} and leaves one point uncovered.")

    assert not valid_pair("0*", "*0")
    assert not valid_pair("000", "111")
    print("Full-cover and invalid-pair checks passed.")


if __name__ == "__main__":
    main()
