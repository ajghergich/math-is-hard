"""Check the small cases and stress-test both general constructions."""

from collections import Counter
from itertools import combinations, product
from math import gcd, lcm, prod
from random import Random


def faces(word, n):
    yield 1, word[1:]
    for i in range(len(word) - 1):
        face = word[:i] + ((word[i] + word[i + 1]) % n,) + word[i + 2 :]
        yield (-1) ** (i + 1), face
    yield (-1) ** len(word), word[:-1]


def boundary(chain, n):
    coefficients = Counter()
    for word, coefficient in chain.items():
        for sign, face in faces(word, n):
            coefficients[face] += sign * coefficient
    return {word: value for word, value in coefficients.items() if value}


def carry(word, n):
    return word[0] * (sum(word[1:]) // n)


def weight(chain, n):
    return sum(coefficient * carry(word, n) for word, coefficient in chain.items())


def pair_gcd(left, right, w_left, w_right, n):
    # Kernel of the two integer columns, using a primitive proportionality vector.
    if not left and not right:
        return gcd(n, w_left, w_right)
    if not left:
        return gcd(n, w_left)
    if not right:
        return gcd(n, w_right)
    face = next(iter(left))
    a, b = left[face], right.get(face, 0)
    if any(a * right.get(f, 0) != b * left.get(f, 0) for f in left.keys() | right.keys()):
        return n
    divisor = gcd(a, b)
    return gcd(n, (b * w_left - a * w_right) // divisor)


def check_small_orders():
    witnesses = {
        2: {(1, 0, 1): 1, (1, 1, 1): 1},
        3: {(1, 1, 1): 1, (2, 2, 2): 1},
        4: {(1, 1, 1): 1, (2, 1, 2): -1, (3, 3, 3): -1},
        5: {(1, 1, 1): 1, (1, 2, 1): 1, (3, 3, 3): 1},
    }
    expected = {2: {1: 1, 2: 27}, 3: {1: 1, 3: 350}, 4: {2: 2, 4: 2014}, 5: {5: 7750}}
    for n, witness in witnesses.items():
        words = list(product(range(n), repeat=3))
        columns = {word: boundary({word: 1}, n) for word in words}
        assert all(column or gcd(n, carry(word, n)) == n for word, column in columns.items())
        census = Counter(
            pair_gcd(columns[s], columns[t], carry(s, n), carry(t, n), n)
            for s, t in combinations(words, 2)
        )
        assert census == expected[n], (n, census)
        assert not boundary(witness, n) and gcd(n, weight(witness, n)) == 1
        print(f"C{n}: {len(words)} singletons fail, pair gcd census {dict(sorted(census.items()))}, "
              f"witness support {len(witness)}, carry {weight(witness, n)}")

    changed = {(1, 1, 1): 1, (1, 2, 1): 1, (3, 3, 2): 1}
    assert boundary(changed, 5)
    assert pair_gcd({(1, 1): 2}, {(1, 1): 4}, 1, 1, 5) == 1
    print("Negative controls: the changed C5 witness is not a cycle and a synthetic dependent pair is detected.")


def insert_one(word):
    terms = Counter()
    for i in range(len(word) + 1):
        terms[word[:i] + (1,) + word[i:]] += (-1) ** i
    return dict(terms)


def check_local_identities():
    quadruples = 0
    for n in range(2, 11):
        for word in product(range(n), repeat=4):
            assert sum(s * carry(face, n) for s, face in faces(word, n)) % n == 0
            quadruples += 1
    pairs = 0
    for n in range(2, 25):
        for pair in product(range(n), repeat=2):
            total = Counter(boundary(insert_one(pair), n))
            for word, coefficient in boundary({pair: 1}, n).items():
                for inserted, sign in insert_one(word).items():
                    total[inserted] += coefficient * sign
            assert not any(total.values())
            assert weight(insert_one(pair), n) == sum(pair) // n
            pairs += 1
    print(f"Local identities: {quadruples} cocycle quadruples and {pairs} shuffle pairs, including identity coordinates.")


def check_binary_paths():
    orders = set(range(2, 2049))
    for exponent in (12, 20, 64, 127, 257):
        orders.update(2**exponent + offset for offset in range(-3, 3))
    orders.add(10**100)
    largest_support = 0
    for n in sorted(orders):
        digits = f"{n + 1:b}"
        chain = Counter()
        # The multiplicity of a step is two to the number of later doublings.
        for i in range(1, len(digits)):
            prefix = int(digits[:i], 2)
            coefficient = 1 << (len(digits) - 1 - i)
            addends = [(prefix % n, prefix % n)]
            if digits[i] == "1":
                addends.append((2 * prefix % n, 1))
            for pair in addends:
                for word, sign in insert_one(pair).items():
                    chain[word] += coefficient * sign
        support = sum(value != 0 for value in chain.values())
        d = len(digits) - 1
        assert not boundary(chain, n) and weight(chain, n) == 1
        assert (n - 1).bit_length() <= support <= 3 * d + digits.count("1") - 3 <= 4 * d - 2
        largest_support = max(support, largest_support)
    print(f"Binary paths: {len(orders)} verified cycles, largest test order uses {max(orders).bit_length()} bits, "
          f"maximum support {largest_support}.")


def diagonal_presentation(rows, generators):
    matrix = [row[:] for row in rows]
    operations = []
    pivots = []
    for i in range(min(len(matrix), generators)):
        pivot = next(((j, k) for j in range(i, len(matrix)) for k in range(i, generators) if matrix[j][k]), None)
        if pivot is None:
            break
        j, k = pivot
        matrix[i], matrix[j] = matrix[j], matrix[i]
        if i != k:
            for row in matrix:
                row[i], row[k] = row[k], row[i]
            operations.append((i, k, None))
        while True:
            j = next((j for j in range(i + 1, len(matrix)) if matrix[j][i]), None)
            if j is not None:
                quotient = matrix[j][i] // matrix[i][i]
                matrix[j] = [a - quotient * b for a, b in zip(matrix[j], matrix[i])]
                if matrix[j][i]:
                    matrix[i], matrix[j] = matrix[j], matrix[i]
                continue
            k = next((k for k in range(i + 1, generators) if matrix[i][k]), None)
            if k is None:
                break
            quotient = matrix[i][k] // matrix[i][i]
            for row in matrix:
                row[k] -= quotient * row[i]
            operations.append((i, k, quotient))
            if matrix[i][k]:
                for row in matrix:
                    row[i], row[k] = row[k], row[i]
                operations.append((i, k, None))
        pivots.append(abs(matrix[i][i]))
    assert all(not value or i == j for i, row in enumerate(matrix) for j, value in enumerate(row))
    return pivots, operations


def check_lift(n, samples):
    rows = []
    for _, b, c in samples:
        raw = Counter([b, c])
        raw[(b + c) % n] -= 1
        rows.append([raw[x] for x in range(1, n)])
    pivots, operations = diagonal_presentation(rows, n - 1)
    exponent = lcm(*pivots)
    assert exponent <= prod(pivots) <= 2 ** len(pivots)
    images = list(range(1, n))
    for i, j, quotient in operations:
        if quotient is None:
            images[i], images[j] = images[j], images[i]
        else:
            images[i] += quotient * images[j]
    assert all(pivot * images[i] % n == 0 for i, pivot in enumerate(pivots))
    lift = [0 if i < len(pivots) else exponent * image for i, image in enumerate(images)]
    for i, j, quotient in reversed(operations):
        if quotient is None:
            lift[i], lift[j] = lift[j], lift[i]
        else:
            lift[i] -= quotient * lift[j]
    assert all(sum(x * y for x, y in zip(row, lift)) == 0 for row in rows)
    quotients = [0]
    for vertex, value in enumerate(lift, 1):
        quotient, remainder = divmod(exponent * vertex - value, n)
        assert remainder == 0
        quotients.append(quotient)
    for word in samples:
        coboundary = sum(-sign * x * quotients[y] for sign, (x, y) in faces(word, n))
        assert (coboundary - exponent * carry(word, n)) % n == 0
    return exponent, len(pivots)


def check_lower_bound_samples():
    rng = Random(478508)
    census = Counter()
    for n in range(2, 33):
        assert check_lift(n, ()) == (1, 0)
        assert check_lift(n, [(0, x, 0) for x in range(n)]) == (1, 0)
        assert check_lift(n, [(0, x, 1) for x in range(n)]) == (n, n - 1)
        for _ in range(100):
            words = set()
            for _ in range(rng.randrange(12)):
                words.add(tuple(rng.randrange(n) for _ in range(3)))
            exponent, _ = check_lift(n, sorted(words))
            if exponent % n:
                census["nontrivial collision"] += 1
            else:
                census["zero class"] += 1
    print(f"Presentation lifts: {sum(census.values())} seeded samples and 93 edge controls; {dict(sorted(census.items()))}.")


if __name__ == "__main__":
    check_small_orders()
    check_local_identities()
    check_binary_paths()
    check_lower_bound_samples()
