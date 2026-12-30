#!/usr/bin/env python3
"""Certify a Shastry-Sutherland lower bound from one pair of rotated STAR_9 patches.

The data are exact signed integer operators. Floating eigensolvers and
Cholesky factors propose certificates whose errors are enclosed in this file.
"""

import base64
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations, product
import json
import lzma
from math import comb, gcd, isqrt, lcm, prod
import os
import sys
import resource
import time

START = time.monotonic()

for name in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np



STAR = ((0, 1), (-1, 0), (-1, 2), (1, 0), (1, 2), (-2, 1), (0, -1), (0, 3), (2, 1))


CELL_DIMERS = ((0, 1), (1, 0))


SIDES = tuple(product(range(2), repeat=2))


SECTORS = tuple(product((1, -1), repeat=3))


def endpoints(anchor):
    x, y = anchor
    return ((x, y + 1), (x + 1, y)) if x % 2 else ((x, y), (x + 1, y + 1))


SITES = tuple(site for anchor in STAR for site in endpoints(anchor))


def rotate(site):
    x, y = site
    return 1 - y, x


def glide(site):
    x, y = site
    return y - 1, x + 1


def point_images(site):
    for start in (site, glide(site)):
        for _ in range(4):
            yield start
            start = rotate(start)


def transform_tables(data):
    return tuple(zip(*(point_images(site) for site in data)))


def normalize(word):
    """Pick a representative modulo even translations."""
    word = sorted(word)
    if not word:
        return ()
    dx, dy, _ = word[0]
    dx, dy = dx - (dx % 2), dy - (dy % 2)
    return tuple((x - dx, y - dy, tag) for x, y, tag in word)


def coordinate_word(sites, tag):
    return normalize((*site, tag) for site in sites)


def masks(value):
    while value:
        bit = value & -value
        yield bit
        value ^= bit


def nonzero(poly):
    return {key: coeff for key, coeff in poly.items() if coeff}


def patch_permutations():
    site_index = {site: i for i, site in enumerate(SITES)}
    permutations = set()
    for image in transform_tables(SITES):
        for x, y in SITES:
            dx, dy = x - image[0][0], y - image[0][1]
            if dx % 2 or dy % 2:
                continue
            shifted = tuple((u + dx, v + dy) for u, v in image)
            if set(shifted) == set(SITES):
                permutations.add(tuple(site_index[z] for z in shifted))
    return sorted(permutations)


def record(line):
    """Report elapsed seconds and the process peak RSS, in KiB under Linux."""
    elapsed = time.monotonic() - START
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "darwin":
        peak = (peak + 1023) // 1024
    print(f"{line} | seconds {elapsed:.3f} peak_KiB {peak}", flush=True)


def lower_units(value):
    """Give a certified lower bound in units of 10^-12."""
    return int(value * 10**12 // 1)


def upper_units(value):
    return -lower_units(-value)


def geometry_controls():
    cells = [endpoints(anchor) for anchor in CELL_DIMERS]
    dimer_classes = {coordinate_word(edge, 2) for edge in cells}
    square_classes = {coordinate_word((p, (p[0] + dx, p[1] + dy)), 2)
                      for p in SIDES for dx, dy in ((0, 1), (1, 0))}
    assert len(dimer_classes) == 2 and len(square_classes) == 8
    # The linear parts are signed permutations. Their images of both dimer
    # templates cover both templates modulo even translations.
    for image in transform_tables(cells[0] + cells[1]):
        assert {coordinate_word(image[:2], 2), coordinate_word(image[2:], 2)} == dimer_classes
    count = Counter()
    for anchor, (a, b) in zip(CELL_DIMERS, cells):
        x, y = anchor
        apices = ((x, y), (x + 1, y + 1)) if x % 2 else ((x + 1, y), (x, y + 1))
        count.update(coordinate_word((apex, endpoint), 2) for apex in apices for endpoint in (a, b))
    assert count == Counter({edge: 1 for edge in square_classes})
    coverage = Counter()
    for op_image in transform_tables(SITES):
        coverage.update(coordinate_word(op_image[2*i:2*i+2], 2) for i in range(9))
    assert coverage == Counter({edge: 36 for edge in dimer_classes})
    assert len(set(SITES)) == 18
    assert all(max(axis) - min(axis) <= 5 for axis in zip(*SITES))
    print("Geometry OK: eight square bonds covered once per cell; each dimer occurs in 36 images")


def wallpaper(poly):
    result = Counter()
    images = transform_tables(SITES)
    for flipped, phased in poly:
        word = [(bit.bit_length() - 1, bool(bit & flipped) + 2 * bool(bit & phased))
                for bit in masks(flipped | phased)]
        for image in images:
            key = normalize((*image[i], pauli) for i, pauli in word) if word else ()
            result[key] += poly[flipped, phased]
    return nonzero(result)


def physical(coupling):
    # Four times H(g) + (3N/8) I. The two dimers in each cell are triplet
    # projectors. Each square bond occurs once with the positive direction.
    result = Counter({(): 6})
    for tag, sign in ((1, 1), (2, 1), (3, -1)):
        for anchor in CELL_DIMERS:
            result[coordinate_word(endpoints(anchor), tag)] += sign
        for x, y in SIDES:
            for dx, dy in ((0, 1), (1, 0)):
                result[coordinate_word(((x, y), (x + dx, y + dy)), tag)] += sign * coupling
    return nonzero(result)


def perm_mask(mask, permutation):
    return sum(1 << permutation[bit.bit_length() - 1] for bit in masks(mask))


def check_symmetry(poly, permutations):
    comm_x, comm_z = Counter(), Counter()
    for (x, z), value in poly.items():
        if (x & z).bit_count() % 2 or z.bit_count() % 2:
            raise ValueError("Hermiticity or spin-flip symmetry fails")
        for bit in masks(z):
            comm_x[x ^ bit, z] -= 2 * value
        for bit in masks(x):
            comm_z[x, z ^ bit] += 2 * value
        for p in permutations:
            if poly.get((perm_mask(x, p), perm_mask(z, p))) != value:
                raise ValueError("Spatial symmetry fails")
    if nonzero(comm_x) or nonzero(comm_z):
        raise ValueError("Total-spin symmetry fails")


def bell_action(x, z):
    image = sorted((state ^ x, sign * (-1) ** ((state & z).bit_count() % 2))
                   for state, sign in ((1, 1), (2, -1)))
    (first, sign), (second, other) = image
    return (first, second, sign * other), sign


def check_singlet(poly):
    # Sixteen two-spin words map the singlet to signed members of a
    # four-element orthogonal Bell basis. Use its tensor products as labels.
    actions = {(x, z): bell_action(x, z) for x, z in product(range(4), repeat=2)}
    assert len({key for key, _ in actions.values()}) == 4
    result = Counter()
    for (x, z), coeff in poly.items():
        labels = []
        for bit in range(0, 18, 2):
            label, sign = actions[(x >> bit) & 3, (z >> bit) & 3]
            labels.append(label)
            coeff *= sign
        result[tuple(labels)] += coeff
    if nonzero(result):
        raise ValueError("Dimer singlet is not in the kernel")


def traces(permutation, flips):
    unseen = set(range(18))
    lengths = []
    while unseen:
        site = start = min(unseen)
        count = 0
        while site in unseen:
            unseen.remove(site)
            count += 1
            site = permutation[site]
        assert site == start
        lengths.append(count)
    counts = Counter({0: 1})
    for length in lengths:
        if flips and length % 2:
            return 0
        options = (length // 2,) * 2 if flips else (0, length)
        new = Counter()
        for used, coeff in counts.items():
            for weight in options:
                new[used + weight] += coeff
        counts = new
    return counts[9]


def symmetry_dimensions(permutations):
    identity, first, second, both = permutations
    assert identity == tuple(range(18))
    assert tuple(first[second[i]] for i in range(18)) == tuple(second[first[i]] for i in range(18)) == both
    assert all(p[p[i]] == i for p in permutations for i in range(18))
    assert all(p[2*d] // 2 == p[2*d+1] // 2 for p in permutations for d in range(9))
    characters = {}
    for a, b, f in SECTORS:
        total = sum(p * fl * traces(perm, flip) for perm, p in zip(permutations, (1, a, b, a*b))
                    for flip, fl in enumerate((1, f)))
        assert total > 0 and total % 8 == 0
        characters[a, b, f] = total // 8
    assert sum(characters.values()) == comb(18, 9)
    singlet = tuple((-1) ** sum(p[::2]) for p in (first, second)) + (-1,)
    return characters, singlet


N = 18


STRIP = 192


def states_and_images(permutations):
    states = np.array(sorted(sum(1 << i for i in spins) for spins in combinations(range(N), N // 2)),
                      dtype=np.int32)
    images = []
    for permutation in permutations:
        image = np.zeros_like(states)
        for initial, final in enumerate(permutation):
            image |= ((states >> initial) & 1) << final
        images.extend((image, image ^ ((1 << N) - 1)))
    return states, np.array(images)


def character_basis(states, images, key):
    # Keep an orbit if the character is trivial on its stabilizer. Projection
    # coefficients are signs on a distinct set of computational states.
    a, b, flip = key
    chars = np.array([1, flip, a, a*flip, b, b*flip, a*b, a*b*flip], dtype=np.int8)
    is_rep = states == np.min(images, axis=0)
    choices = images[:, is_rep]
    stabilizer = choices == choices[0, :]
    valid = np.all(~stabilizer | (chars[:, None] == 1), axis=0)
    kept = choices[:, valid]
    sorted_members = np.sort(kept, axis=0)
    sizes = 1 + np.count_nonzero(np.diff(sorted_members, axis=0), axis=0)
    row = np.full(1 << N, -1, dtype=np.int32)
    sign = np.zeros(1 << N, dtype=np.int8)
    indices = np.arange(len(sizes), dtype=np.int32)
    for members, char in zip(kept, chars):
        row[members], sign[members] = indices, char
    assert all((row[members] == indices).all() and (sign[members] == char).all()
               for members, char in zip(kept, chars))
    assert np.count_nonzero(sign) == sum(sizes)
    return kept[0, :], sizes, row, sign, kept


def phases():
    values = np.empty(1 << N, dtype=np.int8)
    values[0] = 1
    for k in range(N):
        values[1 << k:2 << k] = -values[:1 << k]
    return values


def by_flip(poly):
    grouped = defaultdict(list)
    for (x, z), n in poly.items():
        grouped[x].append((z, n))
    return grouped


def pauli_block(grouped, phase, representatives, sizes, rows, signs, kept):
    # The unnormalized character ket has one coefficient +/-1 per orbit
    # member. Commutation with the group lets us use one input member and
    # multiply its matrix elements by the number of members in that orbit.
    count = len(sizes)
    assert 8 * sum(abs(v) for group in grouped.values() for _, v in group) < (1 << 62)
    matrix = np.zeros((count, count), dtype=np.int64)
    columns = np.arange(count, dtype=np.int32)
    for flip, terms in grouped.items():
        target = representatives ^ flip
        target_rows = rows[target]
        use = target_rows >= 0
        rep = representatives[use]
        coeff = np.zeros(len(rep), dtype=np.int64)
        for z, n in terms:
            coeff += n * phase[rep & z].astype(np.int64)
        matrix[target_rows[use], columns[use]] += coeff * signs[target[use]] * sizes[use]
    for start in range(0, count, STRIP):
        end = min(start + STRIP, count)
        assert np.array_equal(matrix[start:end, :], matrix[:, start:end].T)
    # Compare a few entries against the defining double sum over orbit kets.
    samples = {0, count // 3, count // 2, count - 1}
    for i in samples:
        for j in samples:
            expected = 0
            for u in set(map(int, kept[:, i])):
                for v in set(map(int, kept[:, j])):
                    entry = sum(n * (-1) ** ((v & z).bit_count() % 2) for z, n in grouped.get(u ^ v, ()))
                    expected += int(signs[u]) * int(signs[v]) * entry
            assert int(matrix[i, j]) == expected
    return matrix


NO = 12                                     # overlap spins


def overlap_sites():
    first = [i for i in range(18) if rotate(SITES[i]) in SITES]
    rotated = [SITES.index(rotate(SITES[i])) for i in first]
    assert len(first) == NO and sorted(rotated) != first and len(set(rotated)) == NO
    for place in (first, rotated):          # whole dimers, in consecutive pairs
        assert all(place[2*j] // 2 == place[2*j+1] // 2 and place[2*j] != place[2*j+1] for j in range(6))
    return first, rotated


def codes(up):
    return np.array(sorted(sum(1 << i for i in c) for c in combinations(range(NO), up)), dtype=np.int64)


def overlap_block(tables, places, rows, signs, count):
    """U^T (O@places[0] - O@places[1]) U for unnormalized character kets U (entries 0, +1, -1)."""
    matrix = np.zeros((count, count), dtype=np.int64)
    for weight, bits in zip((1, -1), places):
        rest = [b for b in range(18) if b not in bits]
        for r in range(1 << 6):
            M = 3 - bin(r).count("1")
            state = spread(codes(6 + M), bits) | int(spread(np.array([r]), rest)[0])
            rr, ss = rows[state].astype(np.int64), signs[state].astype(np.int64)
            keep = np.flatnonzero(rr >= 0)
            block = tables[M][np.ix_(keep, keep)] * (weight * ss[keep][:, None] * ss[keep][None, :])
            np.add.at(matrix, (rr[keep][:, None], rr[keep][None, :]), block)
    return matrix


def entry_by_definition(tables, places, kept, signs, i, j):
    """One entry of the same block from the definition, with separate bit extraction."""
    total = 0
    for u in set(map(int, kept[:, i])):
        for v in set(map(int, kept[:, j])):
            for weight, bits in zip((1, -1), places):
                mask = sum(1 << b for b in bits)
                if (u & ~mask) != (v & ~mask):
                    continue
                cu = sum(((u >> b) & 1) << l for l, b in enumerate(bits))
                cv = sum(((v >> b) & 1) << l for l, b in enumerate(bits))
                M = bin(cu).count("1") - 6
                if bin(cv).count("1") - 6 != M:
                    continue
                cs = codes(6 + M)
                a, b2 = int(np.searchsorted(cs, cu)), int(np.searchsorted(cs, cv))
                total += weight * int(signs[u]) * int(signs[v]) * int(tables[M][a, b2])
    return total


def ordered_orbit_key(sites):
    x, y = min(sites)
    return tuple((a - 2 * (x // 2), b - 2 * (y // 2)) for a, b in sites)


def verify_pair_geometry(permutations, places):
    """Verify the ordered overlap cancellation and the pair triplet weights."""
    geometry_controls()
    sites = SITES
    images = [tuple(point_images(site)) for site in sites]
    balance = Counter()
    for p in permutations:
        for bits, sign in zip(places, (1, -1)):
            for action in range(8):
                balance[ordered_orbit_key([images[p[i]][action] for i in bits])] += sign
    require(not any(balance.values()), "ordered whole-overlap placements do not cancel")

    dimers = {tuple(sorted(images[i + j][action] for j in (0, 1)))
              for i in range(0, len(sites), 2) for action in (0, 1)}
    unique = {p for d in dimers for p in d}
    require(len(dimers) == 12 and len(unique) == 24 and
            all(max(axis) - min(axis) < 8 for axis in zip(*unique)),
            "pair is not a twelve-dimer union that embeds at period eight")
    classes = Counter(coordinate_word(image, 2) for d in dimers for image in zip(*map(point_images, d)))
    expected = {coordinate_word(endpoints(cell), 2): 48 for cell in CELL_DIMERS}
    require(classes == expected, "twelve-dimer triplet cover has incorrect orbit weights")


def check_wallpaper(poly, den, coupling, dimer_weight):
    actual = {word: Fraction(n, den) for word, n in wallpaper(poly).items()}
    expected = Counter(physical(coupling))
    for word, value in physical(0).items():
        expected[word] += (dimer_weight - 1) * value
    for word in sorted(actual.keys() | expected.keys()):
        require(actual.get(word, 0) == expected[word], f"incorrect wallpaper coefficient at {word}")


def freeze_modes(representatives, row, phase, sizes, vacuum, bits):
    """Quantize proposed amplitudes and remove the vacuum in exact integers."""
    overlap, coords = orbit_vacuum(row, phase, sizes, vacuum)
    vac_power = int(np.count_nonzero(vacuum)).bit_length() - 1
    require(vac_power <= bits <= 48, "invalid dyadic mode denominator")
    rounded = np.rint(np.ldexp(representatives, bits - vac_power))
    require(np.isfinite(rounded).all() and magnitude(rounded) < 2 ** 43,
            "proposed amplitude outside the dyadic range")
    integers = rounded.astype(np.int64)
    weighted = integers << vac_power
    if np.any(overlap):
        weighted -= coords[:, None] * (overlap @ integers)[None, :]
    return weighted


UNIT = Fraction(1, 1 << 53)


TINY = float(2.0 ** -400)


TILE = 384


def require(condition, text):
    if not condition:
        raise ValueError(text)


def gamma(operations):
    error = operations * UNIT
    require(0 <= error < 1, "arithmetic operation count outside the rounding bound")
    return error / (1 - error)


def f64(x):
    return Fraction.from_float(float(x))


def magnitude(a):
    """Largest absolute array entry, without allocating a second array."""
    low, high = a.min(initial=0), a.max(initial=0)
    if a.dtype.kind == 'f':
        return max(abs(float(low)), abs(float(high)))
    return max(abs(int(low)), abs(int(high)))


def sqrt_up(value, bits=80):
    """Round a nonnegative square root upward on a power-of-two grid."""
    value = Fraction(value)
    require(value >= 0, "negative square-root argument")
    scaled = value * Fraction(2) ** (2 * bits)
    root = isqrt(scaled.numerator // scaled.denominator)
    if root * root != scaled:
        root += 1
    return root * Fraction(2) ** (-bits)


def sqrt_float_up(value):
    """Return an exactly representable upper bound and one grid unit."""
    value = Fraction(value)
    require(value > 0, "nonpositive square-root argument")
    bits = 50 - (value.numerator.bit_length() - value.denominator.bit_length()) // 2
    bound = sqrt_up(value, bits)
    require(Fraction(2) ** -160 <= bound <= Fraction(2) ** 160,
            "square-root scale outside the binary64 proof range")
    require(f64(bound) == bound, "square-root upper bound lost its exact dyadic representation")
    return bound, Fraction(2) ** (-bits)


def upper_square_sum(observed, length):
    """Bound an exact sum of squares from a checked binary64 sum."""
    require(np.isfinite(observed) and observed >= 0, "invalid sum of squares")
    return f64(observed) / (1 - gamma(2 * length + 2))


def column_squares(a):
    """Measure column sums in tiles to limit memory use."""
    sums = np.zeros(a.shape[1], dtype=np.float64)
    for i in range(0, len(a), TILE):
        sums += np.sum(np.square(a[i:i + TILE]), axis=0)
    return sums


def frobenius_upper(a):
    return sqrt_up(upper_square_sum(np.sum(column_squares(a)), a.size))


def lower_tiles(n):
    """Visit every tile on or below the main diagonal."""
    for i in range(0, n, TILE):
        rows = slice(i, min(i + TILE, n))
        for j in range(0, i + 1, TILE):
            yield rows, slice(j, min(j + TILE, n))


def write_symmetric(a, rows, cols, tile):
    if rows.start == cols.start:
        tile = np.tril(tile) + np.tril(tile, -1).T
    a[rows, cols] = tile
    if rows.start != cols.start:
        a[cols, rows] = tile.T


def prove_positive(center, entry_error, cushion, factor=None):
    """Bound the least eigenvalue of the exact target plus the diagonal cushion.

    Each exact target entry lies within entry_error of center. The least
    diagonal cushion is cushion. A Cholesky routine only supplies a proposal.
    """
    n = len(center)
    require(center.dtype == np.float64 and center.shape == (n, n) and n > 0,
            "Cholesky target must be a nonempty square binary64 array")
    require(cushion > 0 and entry_error >= 0, "invalid matrix enclosure")
    if factor is None and n > 1600:
        factor = spin_factor(center)
    if factor is None:
        try:
            factor = np.linalg.cholesky(center)
        except np.linalg.LinAlgError:
            raise ValueError("no numerical Cholesky proposal for this target") from None
    require(factor.dtype == np.float64 and factor.shape == center.shape,
            "invalid Cholesky proposal shape")
    row_square = 0.0
    for i in range(0, n, TILE):
        slab = factor[i:i + TILE]
        require(np.isfinite(slab).all() and magnitude(slab) <= 2.0 ** 32,
                "factor has a nonfinite or oversize entry")
        slab[np.abs(slab) < TINY] = 0.0
        for j, row in enumerate(slab, i):
            require(not np.any(row[j + 1:]), "Cholesky proposal has an upper-triangle entry")
        row_square = max(row_square, float(np.max(np.sum(np.square(slab), axis=1))))
    # Entries of L are multiples of 2^-452 after the cutoff. A nonzero
    # product or partial sum is at least 2^-904 in magnitude.
    dot_rounding = gamma(2 * n + 2) * upper_square_sum(row_square, n)
    budget = cushion / n - dot_rounding - entry_error
    require(budget > 0, "matrix cushion is smaller than the arithmetic error bound")
    worst = Fraction(0)
    for rows, cols in lower_tiles(n):
        left = factor[rows, :cols.stop]
        right = factor[cols, :cols.stop]
        residual = left @ right.T
        residual -= center[rows, cols]
        observed = magnitude(residual)
        require(np.isfinite(observed), "nonfinite Cholesky residual")
        # Include the error from the subtraction. The extra term also covers
        # subtraction rounded in the subnormal range.
        round_residual = (f64(observed) + Fraction(1, 1 << 1075)) / (1 - UNIT)
        require(round_residual < budget,
                f"Cholesky residual exceeds its bound at tile {rows.start},{cols.start}")
        worst = max(worst, round_residual)
    return cushion - n * (worst + dot_rounding + entry_error)


@lru_cache(maxsize=None)
def kets(spins, up):
    return np.array(sorted(sum(1 << j for j in bits)
                           for bits in combinations(range(spins), up)), dtype=np.int64)


def dimer_signs(codes, spins):
    """Return integer amplitudes for the product of ordered singlets."""
    signs = np.ones(len(codes), dtype=np.int64)
    for j in range(0, spins, 2):
        pair = (codes >> j) & 3
        signs *= np.where(pair == 1, 1, np.where(pair == 2, -1, 0))
    return signs


@dataclass(frozen=True)
class LocalBlock:
    """Exact congruence matrix and proposed weighted orbit amplitudes.

    row and phase give the signed orbit coordinates of sorted M=0 kets.
    A row of -1 and phase 0 marks an absent ket. The mode amplitudes use
    the common dyadic denominator supplied to certify_pair.
    """

    key: object
    matrix: np.ndarray
    denominator: int
    row: np.ndarray
    phase: np.ndarray
    amplitudes: np.ndarray
    spins: np.ndarray


def verify_orthogonal(row, phase, old_row, old_phase, old_rank):
    """Check all pairwise orbit overlaps against one earlier block."""
    keep = (row >= 0) & (old_row >= 0)
    codes = row[keep].astype(np.int64) * old_rank + old_row[keep]
    _, index = np.unique(codes, return_inverse=True)
    overlap = np.zeros(int(index.max(initial=-1)) + 1, dtype=np.int64)
    np.add.at(overlap, index, phase[keep] * old_phase[keep])
    require(not np.any(overlap), "signed orbit bases of two blocks overlap")


def check_basis(row, phase, n, state_count):
    require(row.dtype.kind == "i" and phase.dtype.kind == "i" and
            row.shape == phase.shape == (state_count,), "invalid signed orbit map")
    require(int(row.min()) >= -1 and int(row.max()) < n,
            "orbit row index outside the block")
    keep = row >= 0
    require(np.all(np.abs(phase[keep].astype(np.int64)) == 1) and not np.any(phase[~keep]),
            "invalid orbit signs")
    size = np.bincount(row[keep], minlength=n)
    require(np.all(size > 0), "orbit basis contains an empty row")
    return keep, size


def orbit_vacuum(row, phase, size, raw_vacuum):
    overlap = np.zeros(len(size), dtype=np.int64)
    keep = row >= 0
    np.add.at(overlap, row[keep], phase[keep] * raw_vacuum[keep])
    coords, rem = np.divmod(overlap, size)
    require(not np.any(rem), "vacuum is incongruent with the signed orbits")
    return overlap, coords


def local_center(matrix, den, size, overlap, vac_den, z, shift):
    """Enclose K + |vac><vac| + Z Z^T minus the subtraction on the orbit basis."""
    order, rank = z.shape
    largest_row_sq = float(np.max(np.sum(np.square(z), axis=1), initial=0.0))
    z_dot_bound = upper_square_sum(largest_row_sq, rank)
    base_bound = Fraction(magnitude(matrix), den)
    vac_bound = Fraction(magnitude(overlap) ** 2, vac_den)
    shift_center = float(shift)
    max_size = int(size.max())
    shift_bound = shift * max_size
    error = UNIT * base_bound + gamma(2 * rank + 2) * z_dot_bound
    error += (abs(f64(shift_center) - shift) + UNIT * abs(f64(shift_center))) * max_size
    error += gamma(4) * (base_bound + z_dot_bound + vac_bound + shift_bound + error)
    center = np.empty((order, order), dtype=np.float64)
    for rows, cols in lower_tiles(order):
        tile = matrix[rows, cols].astype(np.float64) / den
        if rank:
            tile += z[rows] @ z[cols].T
        if vac_bound:
            tile += np.outer(overlap[rows], overlap[cols]) / vac_den
        if rows.start == cols.start:
            tile.flat[::len(tile) + 1] -= shift_center * size[rows]
        write_symmetric(center, rows, cols, tile)
    return center, error


def check_local(block, raw_vacuum, bits, h, cushion, earlier):
    """Prove K >= h(I-Q) - W W^T in the supplied magnetization-zero block."""
    matrix, row, phase = block.matrix, block.row, block.phase
    n, den = len(block.matrix), block.denominator
    require(n > 0 and matrix.dtype in (np.dtype("int32"), np.dtype("int64")) and
            matrix.shape == (n, n) and type(den) is int and 0 < den < 2 ** 53,
            "invalid integer block matrix or denominator")
    top = magnitude(matrix)
    require(top < 2 ** 53, "block entries are too large for exact binary64 conversion")
    keep, size = check_basis(row, phase, n, len(raw_vacuum))
    for old_row, old_phase, old_rank in earlier:
        verify_orthogonal(row, phase, old_row, old_phase, old_rank)
    earlier.append((row.copy(), phase.copy(), n))
    for rows, cols in lower_tiles(n):
        require(np.array_equal(matrix[rows, cols], matrix[cols, rows].T),
                f"integer block is asymmetric at tile {rows.start},{cols.start}")
    vac_den = int(np.count_nonzero(raw_vacuum))
    overlap, coords = orbit_vacuum(row, phase, size, raw_vacuum)
    require(top * int(np.sum(np.abs(coords))) < 2 ** 62, "vacuum kernel dot can overflow")
    if np.any(coords):
        require(not np.any(matrix @ coords), "exact vacuum kernel fails")

    q, spins = block.amplitudes, block.spins
    require(q.dtype == np.int64 and q.ndim == 2 and q.shape[0] == n and
            spins.dtype.kind == "i" and spins.shape == (q.shape[1],),
            "invalid mode amplitudes or total-spin labels")
    q_top = magnitude(q)
    require(q_top * int(size.max()) < 2 ** 53, "congruent mode amplitudes exceed exact cast range")
    require(q_top * int(np.sum(np.abs(overlap))) < 2 ** 62, "vacuum overlap dot can overflow")
    if np.any(overlap) and q.shape[1]:
        require(not np.any(overlap @ q), "a proposed mode overlaps the vacuum exactly")
    z = np.ldexp((q * size[:, None]).astype(np.float64), -bits)
    center, radius = local_center(matrix, den, size, overlap, vac_den, z, h + cushion)
    residual_reserve = prove_positive(center, radius, cushion * int(size.min()))
    full = np.zeros((len(row), q.shape[1]), dtype=np.int64)
    full[keep] = q[row[keep]] * phase[keep, None]
    return full, residual_reserve / int(size.max())


@lru_cache(maxsize=None)
def ladder_edges(spins, up):
    lo, hi = kets(spins, up), kets(spins, up + 1)
    edges = []
    for bit in range(spins):
        cols = np.flatnonzero((lo & (1 << bit)) == 0)
        rows = np.searchsorted(hi, lo[cols] | (1 << bit))
        edges.append((rows, cols))
    return len(hi), len(lo), edges


def ladder(a, spins, up, adjoint=False):
    """Apply the exact integer spin raising map, or its transpose."""
    hi, lo, edges = ladder_edges(spins, up)
    require(a.shape[0] == (hi if adjoint else lo), "spin ladder has the wrong input dimension")
    require(magnitude(a) * spins < 2 ** 62, "integer spin ladder can overflow")
    result = np.zeros((lo if adjoint else hi, a.shape[1]), dtype=np.int64)
    for rows, cols in edges:
        if adjoint:
            result[cols] += a[rows]
        else:
            result[rows] += a[cols]
    return result


def ladder_square(spin, magnetic):
    return prod((spin - k) * (spin + k + 1) for k in range(magnetic))


def projected_ladder_error_sq(spin, magnetic, max_spin):
    """Squared ratio of leakage to the measured Casimir residual."""
    blocks = [Fraction(ladder_square(other, magnetic),
                       ladder_square(spin, magnetic) *
                       (other * (other + 1) - spin * (spin + 1)) ** 2)
              for other in range(magnetic, max_spin + 1) if other != spin]
    return max(blocks, default=Fraction(0))


def int_dyadic(a, bits):
    require(magnitude(a) < 2 ** 53, "integer mode or ladder value exceeds exact cast range")
    return np.ldexp(a.astype(np.float64), -bits)


def spin_residual_squares(q, bits, spins, n_local):
    """Upper-bound each exact squared Casimir residual from an integer action."""
    center = n_local // 2
    exc = spins * (spins + 1)
    casimir = ladder(ladder(q, n_local, center), n_local, center, adjoint=True)
    require(magnitude(casimir) + magnitude(q) * center * (center + 1) < 2 ** 53,
            "Casimir residual exceeds exact cast range")
    casimir -= q * exc[None, :]
    squares = column_squares(int_dyadic(casimir, bits))
    return [upper_square_sum(x, len(q)) for x in squares]


def gram_dominators(q, bits, spins, characters):
    """Bound the projected weighted Gram by per-column diagonal entries."""
    bounds = [Fraction(0)] * q.shape[1]
    for label in sorted(set(zip(characters, spins))):
        ids = np.flatnonzero((characters == label[0]) & (spins == label[1]))
        w = int_dyadic(q[:, ids], bits)
        squares = column_squares(w)
        norms = [sqrt_up(upper_square_sum(x, len(w))) for x in squares]
        gram = w.T @ w
        product_rounding = gamma(2 * len(w) + 2)
        for i, mode in enumerate(ids):
            row_sum = sum(abs(f64(gram[i, j])) + product_rounding * norms[i] * norms[j]
                          for j in range(len(ids)))
            bounds[mode] = row_sum
    return bounds


def cap_spin_error(ids, spins, magnetic, n_local, residuals, scales):
    squared = sum(residuals[i] * scales[i] ** 2 *
                  projected_ladder_error_sq(int(spins[i]), magnetic, n_local // 2) for i in ids)
    return sqrt_up(squared)


@dataclass(frozen=True)
class PairGeometry:
    left: tuple
    right: tuple
    outer_l: tuple
    outer_r: tuple
    vacuum_sign: int

    @classmethod
    def rotate(cls, sites):
        a = np.asarray(sites)
        require(a.dtype.kind in "iu" and a.ndim == 2 and a.shape[1] == 2 and
                2 <= len(a) <= 18 and len(a) % 2 == 0, "invalid patch sites")
        local = [tuple(map(int, site)) for site in a]
        by_site = {site: i for i, site in enumerate(local)}
        require(len(by_site) == len(local), "patch repeats a site")
        rotated = [(1 - y, x) for x, y in local]
        right = tuple(i for i, site in enumerate(rotated) if site in by_site)
        left = tuple(by_site[rotated[i]] for i in right)
        outer_l = tuple(i for i in range(len(local)) if i not in left)
        outer_r = tuple(i for i in range(len(local)) if i not in right)
        parity = 0
        for part in (left, right, outer_l, outer_r):
            require(len(part) % 2 == 0 and all(i // 2 == j // 2 for i, j in zip(part[::2], part[1::2])),
                    "the rotation cuts a dimer between the overlap and an exterior")
            parity += sum(i > j for i, j in zip(part[::2], part[1::2]))
        return cls(left, right, outer_l, outer_r, (-1) ** parity)


def spread(codes, bits):
    packed = np.zeros(len(codes), dtype=np.int64)
    for index, bit in enumerate(bits):
        packed |= ((codes >> index) & 1) << bit
    return packed


def gather(a, n_local, m, overlap, outer, common_kets, exterior_kets):
    codes = kets(n_local, n_local // 2 + m)
    masks = spread(exterior_kets, outer)[:, None] | spread(common_kets, overlap)[None, :]
    indices = np.searchsorted(codes, masks)
    require(np.all(indices < len(codes)) and np.array_equal(codes[indices], masks),
            "overlap and exterior kets do not combine to the claimed magnetization")
    return np.ascontiguousarray(a[indices].transpose(2, 0, 1))


def spin_residual_tiles(q, bits, spins, n_local):
    """Measure Casimir residuals in mode slabs with bounded workspace."""
    squares = []
    for start in range(0, q.shape[1], 24):
        modes = slice(start, start + 24)
        squares.extend(spin_residual_squares(q[:, modes], bits, spins[modes], n_local))
    return squares


@lru_cache(maxsize=None)
def spin_root(square):
    """Round a signed squared coefficient to a dyadic on the 2^-52 grid."""
    require(abs(square) <= 1, "spin coefficient outside its unit bound")
    return float(sqrt_up(abs(square), 52)) * (-1 if square < 0 else 1)


def spin_tree_apply(a, plan):
    """Apply the planned real orthogonal rotations to the leading index."""
    for stage in plan:
        result = np.zeros(a.shape, dtype=np.float64)
        for rows, cols, weights in stage:
            scales = weights.reshape((-1,) + (1,) * (a.ndim - 1))
            result[rows] += scales * a[cols]
        a = result
    return a


def spin_ladder_norm(j, m):
    """Squared norm of the divided-power basis, with doubled spin labels."""
    return comb(j, (j - m) // 2)


@lru_cache(maxsize=None)
def spin_coupling(a, b, s, m):
    """Return rational coordinates and their norm in the divided-power basis."""
    require(abs(a - b) <= s <= a + b and (a + b - s) % 2 == 0 and
            abs(m) <= s and (s - m) % 2 == 0, "invalid spin coupling")
    highest = {}
    coefficient = Fraction(1)
    last = min(a, s + b)
    for x in range(max(-a, s - b), last + 1, 2):
        highest[x] = coefficient
        if x < last:
            coefficient *= -Fraction(a + x + 2, b + s - x)
    norm = sum(c * c * spin_ladder_norm(a, x) * spin_ladder_norm(b, s - x)
               for x, c in highest.items())
    source = highest
    for step, mag in enumerate(range(s, m, -2), 1):
        lowered = {}
        for x, c in source.items():
            y = mag - x
            if x > -a:
                lowered[x - 2] = lowered.get(x - 2, 0) + c * Fraction(a - x + 2, 2 * step)
            if y > -b:
                lowered[x] = lowered.get(x, 0) + c * Fraction(b - y + 2, 2 * step)
        source = {x: c for x, c in lowered.items() if c}
    return source, norm * spin_ladder_norm(s, m)


@lru_cache(maxsize=None)
def spin_recoupling(j, e, f, s, t, total):
    """Overlap of ((j,e)s,f) and ((j,f)t,e) at the highest weight."""
    j, e, f, s, t, total = (2 * v for v in (j, e, f, s, t, total))
    left, left_norm = spin_coupling(s, f, total, total)
    right, right_norm = spin_coupling(t, e, total, total)
    sum_up = Fraction(0)
    n_terms = 0
    for m, lm in left.items():
        z = total - m
        jl, nl = spin_coupling(j, e, s, m)
        for p, rp in right.items():
            y = total - p
            x = m - y
            jr, nr = spin_coupling(j, f, t, p)
            if x not in jl or x not in jr:
                continue
            c = lm * rp * jl[x] * jr[x]
            numerator = (spin_ladder_norm(j, x) * spin_ladder_norm(e, y) *
                         spin_ladder_norm(f, z))
            denominator = (left_norm * right_norm * nl * nr /
                           (spin_ladder_norm(s, m) * spin_ladder_norm(t, p)))
            square = c * c * numerator ** 2 / denominator
            sum_up += (1 if c > 0 else -1) * sqrt_up(square, 80)
            n_terms += 1
    dyadic = Fraction(round(sum_up * (1 << 52)), 1 << 52)
    radius = abs(sum_up - dyadic) + Fraction(n_terms, 1 << 80)
    require(abs(dyadic) <= 1 and radius < Fraction(1, 1 << 50), "spin recoupling failed its enclosure")
    return float(dyadic), radius


def spin_multiplicities(n):
    require(n % 2 == 0 and 0 <= n <= 18, "spin partition must contain complete dimers")
    center = n // 2
    return [comb(n, center + j) - comb(n, center + j + 1) for j in range(center + 1)]


def spin_positions(spins, n_outer):
    """Plan all exterior-multiplicity ranges in each coupled frame."""
    exterior = spin_multiplicities(n_outer)
    positions, widths = {}, {}
    for s in map(int, np.unique(spins)):
        count = int(np.count_nonzero(spins == s))
        for f, size in enumerate(exterior):
            for total in range(abs(s - f), s + f + 1):
                start = widths.get(total, 0)
                widths[total] = start + count * size
                positions.setdefault(total, {})[s, f] = slice(start, widths[total])
    return exterior, positions, widths


def spin_factor(center):
    """Propose a Cholesky factor with large GEMMs and small LAPACK temporaries."""
    n = len(center)
    if n <= 1600:
        return None
    factor = np.zeros_like(center)
    try:
        for start in range(0, n, 192):
            stop = min(start + 192, n)
            panel = factor[start:stop, :start]
            diagonal = np.linalg.cholesky(center[start:stop, start:stop] - panel @ panel.T)
            factor[start:stop, start:stop] = diagonal
            if stop < n:
                rhs = center[stop:, start:stop] - factor[stop:, :start] @ panel.T
                factor[stop:, start:stop] = rhs @ np.linalg.inv(diagonal.T)
    except np.linalg.LinAlgError:
        raise ValueError("no panel Cholesky proposal for this target") from None
    return factor


DIMER_COMPONENTS = (((1, -1, Fraction(1)),),
                    ((0, 0, Fraction(1, 2)), (1, 0, Fraction(1, 2))),
                    ((0, 0, Fraction(-1, 2)), (1, 0, Fraction(1, 2))),
                    ((1, 1, Fraction(1)),))


@lru_cache(maxsize=None)
def dimer_weight_square(j, e, s, m, x):
    """Return the signed squared coupling coefficient in unit bases."""
    coordinates, norm = spin_coupling(2 * j, 2 * e, 2 * s, 2 * m)
    c = coordinates.get(2 * x, 0)
    return c * abs(c) * spin_ladder_norm(2 * j, 2 * x) * spin_ladder_norm(2 * e, 2 * (m - x)) / norm


@lru_cache(maxsize=None)
def occupation_channels(pairs, masks=False):
    """Give the multiplicity of each spin and triplet count for a set of dimers."""
    if masks:
        result = {}
        for mask in range(1 << pairs):
            active = bin(mask).count('1')
            for (j, n), count in occupation_channels(active).items():
                if n == active:
                    result[j, mask] = count
        return result
    mult = {}
    pop = {0: 1}
    for occupation in range(pairs + 1):
        for j in range(occupation + 1):
            count = comb(pairs, occupation) * (pop.get(j, 0) - pop.get(j + 1, 0))
            if count:
                mult[j, occupation] = count
        pop = {m: sum(pop.get(m + d, 0) for d in (-1, 0, 1)) for m in range(-occupation - 1, occupation + 2)}
    return mult


@lru_cache(maxsize=None)
def dimer_step(pairs, up, masks=False):
    """Plan addition of a singlet or triplet dimer to each prefix path."""
    if not pairs:
        require(up == 0, "empty dimer tree has no magnetization")
        return [(0, 0, 0)], ()
    magnetic = up - pairs
    branches = []
    for code in range(4):
        prev_up = up - bin(code).count('1')
        branches.append(dimer_step(pairs - 1, prev_up, masks)[0] if 0 <= prev_up <= 2 * (pairs - 1) else [])
    paths = set()
    occupied_bit = 1 << (pairs - 1) if masks else 1
    for previous, components in zip(branches, DIMER_COMPONENTS):
        for j, occupation, path in previous:
            for e, _, _ in components:
                for spin in range(abs(j - e), j + e + 1):
                    if abs(magnetic) <= spin:
                        tag = (spin - j + 2) if e else 0
                        paths.add((spin, occupation + e * occupied_bit, 4 * path + tag))
    paths = sorted(paths)
    indices = {path: i for i, path in enumerate(paths)}
    routes = []
    for previous, components in zip(branches, DIMER_COMPONENTS):
        route = []
        for column, (j, occupation, path) in enumerate(previous):
            for e, m_e, square_e in components:
                for spin in range(abs(j - e), j + e + 1):
                    if abs(magnetic) <= spin:
                        tag = (spin - j + 2) if e else 0
                        row = indices[spin, occupation + e * occupied_bit, 4 * path + tag]
                        square = dimer_weight_square(j, e, spin, magnetic, magnetic - m_e)
                        square *= abs(square_e)
                        if square_e < 0:
                            square = -square
                        if square:
                            route.append((row, column, spin_root(square)))
        require(len({row for row, _, _ in route}) == len(route), "duplicate row in a dimer tree branch")
        routes.append((len(previous), route))
    require(len(paths) == comb(2 * pairs, up), "dimer tree does not cover its full magnetization sector")
    return paths, routes


@lru_cache(maxsize=None)
def dimer_plan(pairs, up, masks=False):
    """Combine the prefix rotations of each depth into four disjoint gathers."""
    stages = []
    for depth in range(1, pairs + 1):
        routes = [[], [], [], []]
        off_out = 0
        for tail in range(1 << (2 * (pairs - depth))):
            local_up = up - bin(tail).count('1')
            if 0 <= local_up <= 2 * depth:
                labels, branches = dimer_step(depth, local_up, masks)
                off_in = off_out
                for (size, branch), route in zip(branches, routes):
                    route.extend((off_out + row, off_in + col, value) for row, col, value in branch)
                    off_in += size
                require(off_in - off_out == len(labels), "dimer tree input dimension changed")
                off_out += len(labels)
        require(off_out == comb(2 * pairs, up), "dimer stage dropped an input ket")
        stages.append(tuple((np.array(r, dtype=np.intp), np.array(c, dtype=np.intp), np.array(w))
                            for route in routes if route for r, c, w in [zip(*route)]))
    ranges = {}
    labels, _ = dimer_step(pairs, up, masks)
    for key, size in occupation_channels(pairs, masks).items():
        j, _ = key
        rows = [i for i, (s, n, _) in enumerate(labels) if (s, n) == key]
        if j >= abs(up - pairs):
            require(len(rows) == size, "wrong joint spin and triplet multiplicity")
            ranges[key] = slice(rows[0], rows[-1] + 1)
        else:
            require(not rows, "unexpected dimer path at this magnetization")
    return stages, ranges


def occupation_partition(zero, spins, shared, wing, mode_tile=24, masks=False):
    """Transform local modes to shared and exterior spin and occupation coordinates."""
    nj, ne = len(shared) // 2, len(wing) // 2
    left, right = occupation_channels(nj, masks), occupation_channels(ne, masks)
    components = {}
    for s in map(int, np.unique(spins)):
        modes = np.flatnonzero(spins == s)
        channels = {(j, e, n, p): np.zeros((len(modes), b, a))
                    for (j, n), a in left.items() for (e, p), b in right.items() if abs(j - e) <= s <= j + e}
        for start in range(0, len(modes), mode_tile):
            where = slice(start, start + mode_tile)
            local = zero[:, modes[where]]
            for m in range(-min(ne, nj), min(ne, nj) + 1):
                jc, ec = nj + m, ne - m
                tree_j, rows_j = dimer_plan(nj, jc, masks)
                tree_e, rows_e = dimer_plan(ne, ec, masks)
                a = gather(local, 2 * (nj + ne), 0, shared, wing, kets(2 * nj, jc), kets(2 * ne, ec))
                a = spin_tree_apply(a.transpose(2, 1, 0), tree_j)
                a = spin_tree_apply(a.swapaxes(0, 1), tree_e).swapaxes(0, 1)
                for (j, e, n, p), dest in channels.items():
                    if (j, n) not in rows_j or (e, p) not in rows_e:
                        continue
                    square = dimer_weight_square(j, e, s, 0, m)
                    if square:
                        dest[where] += spin_root(square) * a[rows_j[j, n], rows_e[e, p]].transpose(2, 1, 0)
        for (j, e, n, p), a in channels.items():
            a[np.abs(a) < TINY] = 0.0
            require(np.isfinite(a).all(), "nonfinite triplet partition")
            mat = a.reshape(-1, a.shape[-1])
            components.setdefault((j, n), {})[s, e, p] = (a, frobenius_upper(mat))
    return components


def check_occupation_cover(sites):
    """Check the pair occupation sum's eightfold dimer coefficient."""
    classes = Counter()
    for placement in (sites, tuple(rotate(site) for site in sites)):
        for a, b in zip(placement[::2], placement[1::2]):
            for dimer in zip(point_images(a), point_images(b)):
                classes[coordinate_word(dimer, 2)] += 1
    expected = {coordinate_word(endpoints(cell), 2): 72 for cell in CELL_DIMERS}
    require(classes == expected, "pair occupations have incorrect exact orbit weights")


OCCUPATION_TINY = float(2.0 ** -280)


@dataclass(frozen=True)
class PricedFrame:
    zero: np.ndarray
    spins: np.ndarray
    shift: Fraction
    norm: Fraction
    error: Fraction


@dataclass(frozen=True)
class PricedResult:
    triplet_price: Fraction
    effective_shift: Fraction
    local_reserve: Fraction
    cross_norm_upper: Fraction
    frame_columns: int


def make_priced_frame(q, bits, spins, characters, n_local, vacuum, h):
    """Check the spin repair and construct the unnormalized deficit frame W."""
    require(np.all((0 <= spins) & (spins <= n_local // 2)), "invalid local spin labels")
    residuals = spin_residual_tiles(q, bits, spins, n_local)
    diagonal = gram_dominators(q, bits, spins, characters)
    projection = cap_spin_error(range(len(spins)), spins, 0, n_local, residuals, [Fraction(1)] * len(spins))
    bound = max(diagonal, default=Fraction(0))
    shift = h - projection * (2 * sqrt_up(bound) + projection)
    require(shift > 0, "spin projection uses the full occupation shift")
    support = int(np.count_nonzero(vacuum))
    value, radius = sqrt_float_up(shift / support)
    zero = np.empty((len(vacuum), q.shape[1] + 1))
    zero[:, 0] = vacuum * float(value)
    for i in range(0, q.shape[1], 24):
        zero[:, i+1:i+25] = int_dyadic(q[:, i:i+24], bits)
    return PricedFrame(zero, np.r_[0, spins], shift, sqrt_up(max(shift, bound)),
                       projection + radius * sqrt_up(support))


def occupation_inverse(nc, no, h, price, n_local):
    """Bound each exact inverse entry indexed by (shared, left, right) counts."""
    require(0 <= price < h < 1 and n_local == nc + no and n_local > 0, "invalid occupation price or shift")
    table = {}
    for n in range(nc + 1):
        for p in range(no + 1):
            for r in range(no + 1):
                b = 2 * h - price * Fraction(2 * n + p + r, n_local)
                require(Fraction(1, 1 << 30) <= b < 2, "occupation base outside the positive arithmetic range")
                table[n, p, r] = 1 / b
    largest = max(table.values())
    return table, largest


def symmetric_center(a):
    return np.tril(a) + np.tril(a, -1).T


def occupation_same(components, counts, occupations, inverse, largest, embed_error, *, rotate=False):
    """Enclose the diagonal deficits I - W_A^T B^-1 W_A in local mode blocks."""
    blocks = {(s, n): np.eye(size) for s, size in counts.items() for n in occupations}
    radii = {key: Fraction(0) for key in blocks}
    terms = {s: sum(1 for channels in components.values() for x, _, _ in channels if x == s) for s in counts}
    for (_, n), channels in components.items():
        for (s, _, p), (a, norm) in channels.items():
            u = a.reshape(counts[s], -1)
            dots = u @ u.T
            dot_error = gamma(2 * u.shape[1] + 2 * terms[s] + 12)
            for r in occupations:
                key = s, r
                weight = inverse[n, r, p] if rotate else inverse[n, p, r]
                center = float(weight)
                blocks[key] -= center * dots
                radii[key] += (dot_error * weight + 2 * abs(f64(center) - weight)) * norm ** 2
    for (s, n), a in blocks.items():
        if s == n == 0:
            a = a[1:, 1:]
        if len(a):
            error = 2 * (radii[s, n] + gamma(2 * terms[s] + 12) * sqrt_up(counts[s]))
            yield (s, n), symmetric_center(a), error + largest * embed_error


def occupation_whitening(center, error):
    """Verify Q^T D Q above the identity using a directed lower center."""
    n = len(center)
    cushion = Fraction(1, 1 << 22)
    require(error >= 0 and np.array_equal(center, center.T), "invalid occupation whitening target")
    safe = center.copy()
    safe[np.abs(safe) < OCCUPATION_TINY] = 0.0
    cutoff = error + n * f64(OCCUPATION_TINY)
    drop = float(cutoff)
    if f64(drop) < cutoff:
        drop = np.nextafter(drop, np.inf)
    diagonal = np.nextafter(np.diag(safe) - drop, -np.inf)
    require(np.min(diagonal) >= OCCUPATION_TINY, "occupation lower center has a nonpositive diagonal")
    safe.flat[::n + 1] = diagonal
    trial = safe.copy()
    trial.flat[::n + 1] -= float(4 * cushion)
    try:
        q = np.linalg.inv(np.linalg.cholesky(trial).T)
    except np.linalg.LinAlgError:
        raise ValueError("no positive whitening factor for this occupation block") from None
    del trial
    q[np.abs(q) < OCCUPATION_TINY] = 0.0
    require(np.isfinite(q).all() and magnitude(q) < 2 ** 20, "occupation whitening factor outside arithmetic range")
    fnorm = frobenius_upper(q)
    gram = q.T @ q
    row = np.max(np.sum(np.abs(gram), axis=1))
    normsq = f64(row) / (1 - gamma(n + 2)) + n * gamma(2 * n + 2) * fnorm ** 2
    dot = symmetric_center(q.T @ safe @ q)
    radius = 2 * gamma(4 * n + 6) * fnorm ** 2 * frobenius_upper(safe)
    shift = 1 + cushion + radius
    rounded = float(shift)
    entry = abs(f64(rounded) - shift) + UNIT * (abs(f64(rounded)) + f64(magnitude(dot))) + f64(TINY)
    dot.flat[::n + 1] -= rounded
    prove_positive(dot, entry, cushion)
    return q, fnorm, sqrt_up(normsq)


def occupation_positions(spins, exterior):
    """Index the external spin and occupation coordinates in each pair spin."""
    counts = {int(s): int(np.count_nonzero(spins == s)) for s in np.unique(spins)}
    widths, groups = {}, {}
    for s, count in counts.items():
        for f, n in sorted(exterior):
            for j in range(abs(s - f), s + f + 1):
                start = widths.get(j, 0)
                widths[j] = start + count * exterior[f, n]
                groups.setdefault(j, {})[s, f, n] = slice(start, widths[j])
    require(groups[0][0, 0, 0] == slice(0, counts[0]), "occupation vacuum is out of order")
    return counts, widths, groups


def occupation_cross_errors(raw, ql, qr, rl, rr, arithmetic):
    """Whiten one subblock and enclose its new arithmetic in Frobenius norm."""
    if not len(raw) or not raw.shape[1]:
        return
    a, fa, _ = ql
    b, fb, _ = qr
    nr = raw.shape[0] // len(a)
    nc = raw.shape[1] // len(b)
    sub = raw.reshape(len(a), nr, len(b), nc)
    from_left = (a.T @ sub.reshape(len(a), -1)).reshape(sub.shape)
    from_right = from_left.transpose(0, 1, 3, 2).reshape(-1, len(b)) @ b
    error = gamma(2 * len(a) + 2 * len(b) + 4) * fa * fb * frobenius_upper(raw)
    raw[:] = from_right.reshape(len(a), nr, nc, len(b)).transpose(0, 1, 3, 2).reshape(raw.shape)
    arithmetic[rl, rr] = error


def panel_schur(cross, error, cushion, cap):
    """Certify the squared norm margin. Consume the clipped cross matrix."""
    if cross.shape[0] < cross.shape[1]:
        cross = cross.T
    m, n = cross.shape
    require(n > 0 and cross.dtype == np.float64, "invalid Schur input")
    s, t = cross.strides
    require((s == 8 and t >= 8 * m) or (t == 8 and s >= 8 * n),
            "Schur input must have nonoverlapping rows or columns of unit stride")
    error, cushion, cap = map(Fraction, (error, cushion, cap))
    threshold = cap - error
    require(error >= 0 and threshold > 0 and 0 < cushion < threshold ** 2,
            "occupation cross error is outside the Schur cap")
    shift = threshold ** 2 - cushion
    diag = float(shift)
    col_sum = upper_square_sum(np.max(column_squares(cross)), m)
    radius = gamma(2 * m + 2) * col_sum
    radius += abs(f64(diag) - shift) + UNIT * (abs(f64(diag)) + col_sum + radius)

    factor = cross[:n]
    row_square = worst = rhs_max = 0.0
    for i in range(0, n, 384):
        j = min(n, i + 384)
        w = j - i
        # Only columns before i have changed. Form this center and its
        # prefix residual before writing over any current input column.
        center = cross[:, i:].T @ cross[:, i:j]
        center *= -1
        center[:w].flat[::w + 1] += diag
        center[:w] = np.tril(center[:w]) + np.tril(center[:w], -1).T

        rhs = center - factor[i:, :i] @ factor[i:j, :i].T
        del center
        require(np.isfinite(rhs).all(), "invalid Schur panel target")
        rhs_max = max(rhs_max, magnitude(rhs))
        factor[:i, i:j] = 0
        try:
            block = np.tril(np.linalg.cholesky(rhs[:w].copy()))
            factor[i:j, i:j] = block
            if j < n:
                factor[j:, i:j] = rhs[w:] @ np.linalg.inv(block.T)
        except np.linalg.LinAlgError:
            raise ValueError("no panel Schur proposal") from None
        panel = factor[i:, i:j]
        require(np.isfinite(panel).all() and magnitude(panel) <= 2.0 ** 32,
                "invalid Schur factor")
        panel[np.abs(panel) < TINY] = 0.0

        # These rows are complete. Future columns above the diagonal are zero.
        rows = factor[i:j, :j]
        measured = np.max(np.sum(np.square(rows), axis=1))
        require(np.isfinite(measured), "invalid Schur row sum")
        row_square = max(row_square, float(measured))
        # The prefix product was already subtracted from the center.
        # Verify the remaining clipped factor product against that stored rhs.
        residual = panel @ panel[:w].T
        residual -= rhs
        observed = magnitude(residual)
        require(np.isfinite(observed), "nonfinite Schur residual")
        worst = max(worst, observed)
        del residual, rhs

    # Clipped products lie on the 2^-904 grid. Cover subnormal subtraction.
    # gamma(2*i+2) + gamma(2*w+2) <= gamma(2*n+4).
    dot = gamma(2 * n + 4) * upper_square_sum(row_square, n)
    # Enclose both subtractions using their stored results.
    residual_error = (f64(worst) + UNIT*f64(rhs_max) + Fraction(1, 1 << 1074))/(1 - UNIT)
    reserve = cushion - n * (radius + dot + residual_error)
    require(reserve > 0, "Schur residual exceeds the cushion")
    return reserve, threshold


def transport(spins, groups, labels):
    """Propose square factors. Verify their exact action after spatial averaging."""
    orbit = Counter(ordered_orbit_key(x) for x in transform_tables(SITES))
    for side in (SITES, tuple(map(rotate, SITES))):
        for perm in patch_permutations():
            ordered = tuple(side[i] for i in perm)
            require(Counter(ordered_orbit_key(x) for x in transform_tables(ordered)) == orbit,
                    "wrong transport orbit")
    p = PATCH_PARAMETERS
    raw = read_numbers(MIX_DATA, p['count'], p['planes'], p['digest'])
    cursor = 0
    outputs = [{}, {}]
    scale = 1 << 26
    for s, counts in p['takes'].items():
        # Indices within a spin block, including the leading vacuum in spin 0.
        where = np.flatnonzero(spins == s)
        eligible = where[where != 0]
        chi = groups[eligible - 1]
        sel = np.concatenate([np.flatnonzero(chi == i)[:n] for i,n in enumerate(counts)])
        n = len(sel)
        require(0 < n == sum(counts) <= 160, "missing transfer coordinates")
        color = chi[sel]
        pick = sel + int(s == 0)
        mask = color[:,None] ^ color[None,:]
        require(not np.any(mask & 1), "mixed complement characters")
        i,j = np.triu_indices(n)
        same = mask == 0
        grams = []
        for side in range(2):
            use = ((mask[i,j] & 4) == 0) if side == 0 else (mask[i,j] == 4)
            end = cursor + int(use.sum())
            d = np.zeros((n,n))
            d[i[use],j[use]] = d[j[use],i[use]] = np.ldexp(raw[cursor:end].astype(float), -p['grid'])
            cursor = end
            if side:
                d[same] = -common
            else:
                common = d[same]
            d.flat[::n+1] += 1 + 2.0**-18
            trial = np.rint(np.linalg.cholesky(d) * scale)
            require(np.isfinite(trial).all() and magnitude(trial) < 2*scale, "bad transfer")
            c = trial.astype(np.int64)
            a = labels[side][where[pick]]
            require(not np.any(c[a[:,None] != a[None,:]]), "mixing breaks reflection")
            # n*(2*scale)^2 < 2^62. The two Grams also fit after subtracting 2I.
            g = c @ c.T
            grams.append(g)
            rows = max(sum(map(abs, row)) for row in g.tolist())
            tr = sum(map(int, np.diag(g)))
            outputs[side][s] = (pick, np.ldexp(c.astype(float), -26),
                                Fraction(rows,scale**2), Fraction(tr,scale**2))
        excess = grams[0] + grams[1] - (2*scale**2)*np.eye(n,dtype=np.int64)
        for j,row in enumerate(np.where(same,excess,0).tolist()):
            require(2*row[j] >= sum(map(abs,row)), "uncovered transfer deficit")
    require(cursor == len(raw), "unused transfer coefficients")
    return outputs


def transfer_components(parts, factors, norm, error):
    """Move selected multiplicities after the exact angular transformation."""
    op = sqrt_up(max([Fraction(1)] + [row for _,_,row,_ in factors.values()]))
    rounding = Fraction(0)
    for channels in parts.values():
        for key,(a,fa) in list(channels.items()):
            if key[0] in factors:
                pick, c, _, tr = factors[key[0]]
                u = a[pick].reshape(len(pick), -1)
                moved = c.T @ u
                moved[np.abs(moved) < TINY] = 0.
                require(np.isfinite(moved).all(), "nonfinite transfer")
                a[pick] = moved.reshape(len(pick), *a.shape[1:])
                rounding += gamma(2*len(pick)+2)**2 * tr * fa**2
                channels[key] = a, frobenius_upper(a.reshape(-1, a.shape[-1]))
    return norm*op, error*op + sqrt_up(rounding) + Fraction(1,1<<300)


def reflection_data(geometry, spins, characters):
    """Verify the common reflection and read its signs on all local columns."""
    patches = (SITES, tuple(map(rotate, SITES)))
    wings = ((14, 15, 16, 17, 8, 9), (10, 11, 15, 14, 4, 5))
    expected = ((2, 3, 0, 1, 5, 4), (2, 3, 0, 1, 4, 5))
    permutations = patch_permutations()
    action = {}
    labels = []
    for side, original in enumerate((geometry.outer_l, geometry.outer_r)):
        w = wings[side]
        p = permutations[side + 1]
        require(set(w) == set(original) and all(i//2 == j//2 for i,j in zip(w[::2],w[1::2])),
                "incorrect exterior reflection order")
        require(tuple(p[i] for i in w) == tuple(w[k] for k in expected[side]),
                "wrong dimer action on the wing")
        for i, site in enumerate(patches[side]):
            image = patches[side][p[i]]
            require(action.setdefault(site, image) == image, "reflections disagree on the overlap")
        v = (-1)**sum(p[::2])
        local = np.asarray([v] + [SECTORS[int(k)][side] for k in characters], dtype=np.int64)
        require(len(local) == len(spins) and v == (1,-1)[side], "invalid local reflection sign")
        labels.append(local)
    require(len(action) == 24 and all(action[action[x]] == x for x in action),
            "bad reflection on the union")
    return wings, labels


def wing_reflection(side):
    """Build a parity basis of the three exterior dimers.

    The first two exchange without endpoint reversal. A lone triplet gives
    a two-cycle. Two triplets give the exchange phase of the intermediate
    spin. Only the left wing reverses the last dimer.
    """
    paths = dimer_step(3, 3)[0]
    signs, pairs = {}, {}
    for (f, n), count in occupation_channels(3).items():
        codes = [path for s, r, path in paths if (s, r) == (f, n)]
        require(len(codes) == count, "wrong reflection channel size")
        a = []
        swap = []
        for i, code in enumerate(codes):
            prefix, last = divmod(code, 4)
            sign = -1 if side == 0 and last == 0 else 1
            if prefix in (3, 12):
                other = codes.index((15 - prefix)*4 + last)
                if i < other:
                    swap.append((i, other))
                else:
                    sign *= -1
            else:
                require(prefix in (0, 13, 14, 15), "unsupported coupled pair")
                if prefix == 14:
                    sign *= -1
            a.append(sign)
        signs[f,n] = np.asarray(a, dtype=np.int64)
        pairs[f,n] = swap
    return signs, pairs


def parity_partition(frame, shared, wing, cycles):
    """Use sum and difference combinations on the exchanged paths."""
    pieces = occupation_partition(frame.zero, frame.spins, shared, wing)
    half = spin_root(Fraction(1, 2))
    for channels in pieces.values():
        for key, (a, old) in list(channels.items()):
            _, e, p = key
            for i, k in cycles[e,p]:
                lo = a[:,i].copy()
                hi = a[:,k].copy()
                a[:,i] = (lo + hi)*half
                a[:,k] = (lo - hi)*half
            if cycles[e,p]:
                a[np.abs(a) < TINY] = 0.0
                require(np.isfinite(a).all(), "nonfinite reflected components")
                channels[key] = a, frobenius_upper(a.reshape(-1,a.shape[-1]))
    return pieces


def parity_groups(spins, signs, wing):
    """Decompose each local spin and spectator channel by total parity."""
    exterior = occupation_channels(3)
    counts, widths, groups = occupation_positions(spins, exterior)
    local = {(s,a): np.flatnonzero(signs[spins == s] == a) for s in counts for a in (1,-1)}
    extra = {(f,r,b): np.flatnonzero(wing[f,r] == b) for f,r in exterior for b in (1,-1)}
    dims, plans = {}, {}
    for j, mapping in groups.items():
        for parity in (1,-1):
            pos = 0
            group = {}
            for s, f, r in mapping:
                for a in (1,-1):
                    mode = local[s,a]
                    if s == f == r == 0:
                        mode = mode[mode != 0]
                    paths = extra[f,r,parity*a]
                    length = len(mode)*len(paths)
                    if length:
                        group[s,a,f,r] = (slice(pos, pos + length), mode, paths)
                        pos += length
            dims[j,parity] = pos
            plans[j,parity] = group
        require(dims[j,1] + dims[j,-1] == widths[j] - int(j == 0),
                "reflection split lost columns")
    return counts, local, dims, plans


def parity_side(frame, shared, wing, labels, side, inverse, largest, moves):
    _, cycles = wing_reflection(side)
    spectator, _ = wing_reflection(1-side)
    counts, local, dims, plans = parity_groups(frame.spins, labels, spectator)
    components = parity_partition(frame, shared, wing, cycles)
    fbound = frobenius_upper(frame.zero)
    require(0 < len(frame.spins) <= 1 << 15 and fbound < 2 ** 16, "reflection frame size")
    embed = frame.error + gamma(1536)*fbound + Fraction(1, 1 << 290)
    norm, embed = transfer_components(components, moves, frame.norm, embed)
    square = embed*(2*norm+embed)
    factors = {}
    for (s, n), center, error in occupation_same(components, counts, range(4), inverse, largest,
                                                  square, rotate=bool(side)):
        for a in (1,-1):
            ids = local[s,a]
            if s == n == 0:
                ids = ids[ids != 0] - 1
            if not len(ids):
                continue
            sub = center[np.ix_(ids,ids)]
            factors[s,a,n] = occupation_whitening(sub, error)
    return components, factors, dims, plans, embed, norm


def parity_matrix(total, parity, left, right, inverse, shape, lg, rg):
    """Contract the common spin paths with the spectator labels exchanged."""
    cross = np.zeros(shape)
    errors = {}
    for (j,n), aa in left.items():
        cache = {}
        for (s,e,p), (a,fa) in aa.items():
            for (t,f,r), (b,fb) in right.get((j,n),{}).items():
                if not (abs(s-f) <= total <= s+f and abs(t-e) <= total <= t+e):
                    continue
                coupled, _ = spin_recoupling(j,e,f,s,t,total)
                weight = float(inverse[n,p,r])*coupled
                for la in (1,-1):
                    lk = s,la,f,r
                    if lk not in lg:
                        continue
                    rows, im, iu = lg[lk]
                    for lb in (1,-1):
                        rk = t,lb,e,p
                        if rk not in rg:
                            continue
                        cols, jm, ju = rg[rk]
                        errors[lk,rk] = errors.get((lk,rk), 0.) + float(fa)*float(fb)
                        if not weight:
                            continue
                        ka = (0,s,e,p,la,lb,int(f==0 and r==0))
                        kb = (1,t,f,r,lb,la,int(e==0 and p==0))
                        if ka not in cache:
                            cache[ka] = a[im[:,None],ju[None,:]].reshape(len(im)*len(ju),-1)
                        if kb not in cache:
                            cache[kb] = b[jm[:,None],iu[None,:]].reshape(len(jm)*len(iu),-1)
                        xa, xb = cache[ka], cache[kb]
                        require(xa.shape[1] == xb.shape[1] == a.shape[-1] == b.shape[-1],
                                "inconsistent common path count")
                        product_block = xa @ xb.T
                        block = product_block.reshape(len(im),len(ju),len(jm),len(iu)).transpose(0,3,2,1)
                        cross[rows,cols] += weight*block.reshape(rows.stop-rows.start,cols.stop-cols.start)
    return cross, errors


def prepare_pair(frame, geometry, price, groups):
    wings, signs = reflection_data(geometry, frame.spins, groups)
    moves = transport(frame.spins, groups, signs)
    record("Exact transport, character coverage and reflection checks passed")
    inverse, largest = occupation_inverse(6,3,frame.shift,price,9)
    sides = []
    for side, shared in enumerate((geometry.left, geometry.right)):
        sides.append(parity_side(frame, shared, wings[side], signs[side], side,
                                 inverse, largest, moves[side]))
    return sides, inverse, largest


def parity_cross_parts(prepared, max_columns, progress):
    sides, inverse, largest = prepared
    (left, lq, lw, lg, aerr, anorm), (right, rq, rw, rg, berr, bnorm) = sides
    require(lw.keys() == rw.keys() and sum(lw.values()) == sum(rw.values()) <= max_columns,
            "wrong split frame dimensions")
    product_error = aerr*(bnorm+berr) + berr*anorm
    qnorm = max(q[2] for q in lq.values())*max(q[2] for q in rq.values())
    terms = len(left)
    maxdot = max(a.shape[-1] for channels in left.values() for a,_ in channels.values())
    product_round = largest*(gamma(2*maxdot + 4*(terms+1) + 14) + Fraction(1,1<<48))/(1-gamma(2*terms+4))
    if progress:
        progress(f"Reflection whitening passed, {sum(lw.values())} columns on each side. "
                 f"Maximum reciprocal {float(largest):.9g}. Approximate whitening norm product bound {float(qnorm):.9g}.")
    for key in sorted(lw, key=lambda k: -lw[k]*rw[k]):
        if not lw[key] or not rw[key]:
            if progress:
                progress(f"Single-side sector {key} dimensions {(lw[key],rw[key])} covered by whitening.")
            continue
        require(8*lw[key]*rw[key] <= 1152 << 20, "split block exceeds memory budget")
        if progress:
            progress(f"Generating reflected sector {key} shape {(lw[key],rw[key])}")
        cross, estimates = parity_matrix(*key,left,right,inverse,(lw[key],rw[key]),lg[key],rg[key])
        raw_error = product_round*sqrt_up(sum(f64(e)**2 for e in estimates.values()))
        arithmetic = {}
        for (s,a,f,r), (rows,_,_) in lg[key].items():
            for (t,b,e,p), (cols,_,_) in rg[key].items():
                raw = cross[rows,cols]
                raw[np.abs(raw) < OCCUPATION_TINY] = 0.
                occupation_cross_errors(raw,lq[s,a,r],rq[t,b,p],rows.start,cols.start,arithmetic)
                del raw
        for start in range(0,len(cross),384):
            slab = cross[start:start+384]
            slab[np.abs(slab) < TINY] = 0.
            require(np.isfinite(slab).all(), "nonfinite reflected matrix")
            del slab
        size_bound = sqrt_up(cross.size)
        error = qnorm*(largest*product_error+raw_error+size_bound*f64(OCCUPATION_TINY))
        error += sqrt_up(sum(e**2 for e in arithmetic.values())) + size_bound*f64(TINY)
        yield key,cross,error
        del cross


def certify_reflected_schur(prepared, shift, price, reserves, cushion, cap, max_columns, progress):
    """Check every spin and reflection subspace on the complement."""
    upper = Fraction()
    sizes = [0,0]
    for key, cross, radius in parity_cross_parts(prepared, max_columns, progress):
        size = cross.shape
        if progress:
            progress(f"Reflected Schur test at spin and parity {key}, {size} columns, error {float(radius):.9g}")
        try:
            reserve, threshold = panel_schur(cross, radius, cushion, cap)
        except ValueError as error:
            raise ValueError(f"reflected cross Gram at spin and parity {key}: {error}") from None
        del cross
        require(reserve > 0, "unresolved Schur reserve")
        sizes[0] += size[0]
        sizes[1] += size[1]
        bound = sqrt_up(threshold ** 2 - reserve) + radius
        upper = max(upper,bound)
        if progress:
            progress(f"J={key[0]} parity {key[1]} cross upper {upper_units(bound)}, "
                     f"error upper {upper_units(radius)}, squared reserve lower "
                     f"{lower_units(reserve)} in units of 1e-12")
    require(upper < cap and min(sizes)>0, "outward-rounded reflected cross norm exceeds its cap")
    return PricedResult(price,shift,min(reserves),upper,max(sizes))


def certify_pair(sites, blocks, h, delta, *, bits=44, local_cushion=Fraction(1, 1 << 21),
                 schur_cushion=Fraction(1, 1 << 21), cross_cap=Fraction(1), max_columns=6000,
                 progress=None):
    """Prove the redistributed pair inequality at delta / 18 per occurrence, with shared dimers counted twice.

    The block provider must check that K is spin invariant, block diagonal,
    and represented by the supplied exact congruences. The checker verifies
    the orbit basis, all eigenvalue bounds and all frame errors.
    """
    h, delta = Fraction(h), Fraction(delta)
    local_cushion, schur_cushion = Fraction(local_cushion), Fraction(schur_cushion)
    cross_cap = Fraction(cross_cap)
    require(type(bits) is int and 0 <= bits <= 48 and Fraction(1, 1 << 80) <= h < 1 and
            0 <= delta < 2 * h and 0 < local_cushion < 1 and 0 < schur_cushion < 1 and
            0 < cross_cap <= 1,
            "shift, reserve or mode denominator outside the proof range")
    require(type(max_columns) is int and max_columns > 0, "invalid normalized frame limit")
    shape = PairGeometry.rotate(sites)
    n_local = len(sites)
    vacuum = dimer_signs(kets(n_local, n_local // 2), n_local)
    earlier, data, labels, groups, reserves = [], [], [], [], []
    for block in blocks:
        index = len(reserves)
        require(isinstance(block, LocalBlock), "expected exact LocalBlock input")
        try:
            q, reserve = check_local(block, vacuum, bits, h, local_cushion, earlier)
        except ValueError as error:
            raise ValueError(f"local block {block.key}: {error}") from None
        data.append(q)
        labels.append(block.spins.astype(np.int64))
        groups.extend([index] * q.shape[1])
        reserves.append(reserve)
        if progress:
            progress(f"local block {block.key}, size {len(block.matrix)}, rank {q.shape[1]}, "
                     f"reserve {float(reserve):.3g}")
        del block
    require(sum(size for _, _, size in earlier) == len(vacuum),
            "signed orbit blocks do not cover the full local magnetization-zero sector")
    q = np.column_stack(data)
    del data, earlier
    frame = make_priced_frame(q, bits, np.concatenate(labels), np.asarray(groups, dtype=np.int64),
                              n_local, vacuum, h)
    del q
    if progress:
        progress(f"Triplet price {delta/2}, effective shift {float(frame.shift):.12g}, "
                 f"local projection radius {float(frame.error):.3g}")
    require(len(reserves) == 8, "missing character for reflection")
    prepared = prepare_pair(frame, shape, delta / 2, np.asarray(groups, dtype=np.int64))
    shift = frame.shift
    del frame
    return certify_reflected_schur(prepared, shift, delta / 2, reserves, schur_cushion,
                                   cross_cap, max_columns, progress)


def triangular_plan(factor):
    plan = []
    for start in range(0, len(factor), 128):
        stop = min(start + 128, len(factor))
        plan.append((start, stop, np.linalg.inv(factor[start:stop, start:stop])))
    return plan


def apply_inverse(factor, plan, rhs):
    result = rhs.copy()
    for i, j, inverse in plan:
        result[i:j] = inverse @ (result[i:j] - factor[i:j, :i] @ result[:i])
    for i, j, inverse in reversed(plan):
        result[i:j] = inverse.T @ (result[i:j] - factor[j:, i:j].T @ result[j:])
    return result


def remove_vacuum(probe, vacuum):
    if np.any(vacuum):
        probe -= vacuum[:, None] * (vacuum @ probe)[None, :]
    return probe


def inverse_space(matrix, denominator, sizes, vacuum, rank, inverse_shift, iterations, seed):
    norm = np.sqrt(sizes.astype(np.float64))
    center = matrix.astype(np.float64)
    center /= denominator
    center /= norm[:, None]
    center /= norm[None, :]
    use = np.flatnonzero(vacuum)
    center[np.ix_(use, use)] += np.outer(vacuum[use], vacuum[use])
    previous = 0.
    for attempt in range(6):
        shift = inverse_shift * 2 ** attempt
        center.flat[::len(center) + 1] += shift - previous
        previous = shift
        try:
            factor = spin_factor(center) if len(center) > 1600 else np.linalg.cholesky(center)
        except (np.linalg.LinAlgError, ValueError):
            continue
        break
    else:
        raise ValueError("could not propose an inverse factor for this patch")
    del center
    # These inverse iterations only propose columns. All actual test
    # operations use integer, rational or binary64 arithmetic below.
    plan = triangular_plan(factor)
    light = factor.astype(np.float32)
    small = [(i,j,v.astype(np.float32)) for i,j,v in plan]
    rng = np.random.default_rng(seed)
    trial = remove_vacuum(rng.standard_normal((len(matrix), rank)), vacuum)
    for step in range(iterations):
        if step < iterations - 3:
            trial = apply_inverse(light, small, trial.astype(np.float32)).astype(float)
        else:
            trial = apply_inverse(factor, plan, trial)
        trial = remove_vacuum(trial, vacuum)
        try:
            trial = trial @ np.linalg.inv(np.linalg.cholesky(trial.T @ trial).T)
        except np.linalg.LinAlgError:
            trial = np.linalg.qr(trial, mode="reduced")[0]
    return trial


def orbit_spin_modes(trial, n, row, phase, sizes, index):
    """Construct total spin squared on orbits and purify by complement character."""
    states = kets(n, n // 2)
    order = len(sizes)
    chosen = np.full(order, len(states), dtype=np.int64)
    active = np.flatnonzero(row >= 0)
    np.minimum.at(chosen, row[active], active)
    require(np.all(phase[chosen] == 1), "missing spin representative")
    orbit = np.full(1 << n, -1, np.int32)
    signs = np.zeros(1 << n, np.int8)
    orbit[states] = row
    signs[states] = phase
    reps = states[chosen]
    cas = np.zeros((order, order))
    cas.flat[::order + 1] = n // 2
    # S^- S^+ exchanges one occupied and one unoccupied site.
    for i, j in combinations(range(n), 2):
        use = np.flatnonzero(((reps >> i) ^ (reps >> j)) & 1)
        dest = reps[use] ^ ((1 << i) | (1 << j))
        cas[use, orbit[dest]] += signs[dest]
    scale = np.sqrt(sizes.astype(float))
    cas *= scale[:, None]
    cas /= scale[None, :]
    compressed = trial.T @ (cas @ trial)
    values, axes = np.linalg.eigh((compressed + compressed.T) * .5)
    allowed = np.arange(1 - index % 2, n // 2 + 1, 2, dtype=np.int64)
    levels = allowed * (allowed + 1)
    labels = allowed[np.argmin(abs(values[:, None] - levels[None, :]), axis=1)]
    basis = trial @ axes
    for s in allowed[::-1]:
        use = np.flatnonzero(labels != s)
        if len(use):
            v = basis[:, use]
            level = s * (s + 1)
            den = labels[use] * (labels[use] + 1) - level
            basis[:, use] = (cas @ v - level * v) / den
    return basis, labels


def projected_modes(matrix, den, basis, labels, sizes, row, phase, vacuum, cap):
    scale = np.sqrt(sizes.astype(np.float64))
    columns, values, spins = [], [], []
    for spin in np.unique(labels):
        q = basis[:, labels == spin]
        q = remove_vacuum(q, vacuum)
        u, singular, _ = np.linalg.svd(q, full_matrices=False)
        keep_u = singular > 1e-8
        reps = u[:, keep_u] / scale[:, None]
        if not reps.shape[1]:
            continue
        # Apply the exact integer congruence as a floating proposal, one slab
        # at a time. This avoids a second dense floating copy of the block.
        applied = np.empty_like(reps)
        for i in range(0, len(matrix), 384):
            slab = matrix[i:i + 384].astype(np.float64) / den
            applied[i:i + 384] = slab @ reps
        m = reps.T @ applied
        eigen, vectors = np.linalg.eigh((m + m.T) * .5)
        chosen = eigen < cap
        columns.append((reps @ vectors[:, chosen]) * np.sqrt(cap - eigen[chosen])[None, :])
        values.extend(eigen[chosen])
        spins.extend([spin] * int(np.count_nonzero(chosen)))
    return (np.column_stack(columns) if columns else np.empty((len(matrix), 0)),
            np.asarray(values), np.asarray(spins, dtype=np.int64))


class RuntimeModes:
    def __init__(self, ranks, h, padding, *, inverse_shift=None, iterations=10, oversample=12, n_spins=18):
        self.ranks = ranks
        self.cap = float(h + padding)
        self.inverse_shift = float(inverse_shift) if inverse_shift is not None else max(.00025, float(h) / 10)
        self.iterations = iterations
        self.oversample = oversample
        self.n_spins = n_spins
        require(self.inverse_shift > 0 and iterations > 0 and oversample >= 0,
                "invalid inverse iteration parameters")

    def __call__(self, index, matrix, den, sizes, row, phase, overlap):
        rank = self.ranks[index]
        if not rank:
            return np.empty((len(matrix), 0)), np.empty(0, dtype=np.int64)
        scale = np.sqrt(sizes.astype(np.float64))
        vacuum = overlap / (np.sqrt(1 << (self.n_spins // 2)) * scale)
        width = min(len(matrix) - bool(np.any(vacuum)), rank + self.oversample)
        trial = inverse_space(matrix, den, sizes, vacuum, width, self.inverse_shift,
                              self.iterations, 20261212 + index)
        basis, labels = orbit_spin_modes(trial, self.n_spins, row, phase, sizes, index)
        reps, eigen, spins = projected_modes(matrix, den, basis, labels, sizes, row, phase, vacuum, self.cap)
        ids = np.argsort(eigen, kind="stable")[:rank]
        return reps[:, ids], spins[ids]


def exact_congruence(basis, matrix):
    """Compute A M A^T with explicit signed-integer partial-sum checks."""
    require(basis.dtype == matrix.dtype == np.int64 and
            magnitude(basis) * basis.shape[1] < 2**62, "invalid integer congruence inputs")
    peak = int(np.abs(basis).sum(axis=1).max())
    require(0 < peak and peak**2 * magnitude(matrix) < 2**62,
            "integer congruence can overflow")
    return ((basis @ matrix) @ basis.T).astype(object)


def build_tables(matrices, denominator):
    """Extend the integer overlap tables from highest weight to every magnetization."""
    common = lcm(*(comb(2 * s, k) for s in matrices for k in range(2 * s + 1)))
    require(common == 840, "overlap ladder normalization changed")
    tables = {m: np.zeros((comb(12, 6 + m),) * 2, dtype=object) for m in range(-6, 7)}
    for s, matrix in matrices.items():
        basis = spin_basis(s)
        require(matrix.shape == (basis.shape[1],) * 2, "invalid overlap congruence shape")
        for k in range(2 * s + 1):
            if k:
                basis, rem = np.divmod(ladder(basis, 12, 6 + s - k, adjoint=True), k)
                require(not np.any(rem), "inexact integer lowering of the overlap basis")
            tables[s - k] += exact_congruence(basis, matrix) * (common // comb(2 * s, k))
    bound = max(magnitude(table) for table in tables.values())
    # A signed-orbit entry sums at most 8*8 products from each placement.
    require(2 * 8 ** 2 * bound < 2 ** 62, "whole overlap assembly can overflow")
    return {m: table.astype(np.int64) for m, table in tables.items()}, common * denominator


def check_operator(tables):
    """Check exact commutation with total spin raising on all 13 overlap sectors."""
    for table in tables.values():
        require(np.array_equal(table, table.T), "whole-overlap integer table is asymmetric")
    for m in range(-6, 6):
        lhs = ladder(tables[m], 12, 6 + m)
        rhs = ladder(tables[m + 1].T, 12, 6 + m, adjoint=True).T
        require(np.array_equal(lhs, rhs), f"whole overlap does not commute with total spin at M={m}")


def descendants(v, spin):
    """Return F^k v / k! in a full bit basis, with F the lowering operator."""
    levels = [v]
    for k in range(1, 2 * spin + 1):
        src = levels[-1]
        require(len(src) <= 4096 and magnitude(src) < 2**26, "large input to integer lowering")
        dst = np.zeros_like(src)
        step = 1
        while step < len(src):
            dst.reshape(-1, 2, step)[:, 0] += src.reshape(-1, 2, step)[:, 1]
            step *= 2
        val, rem = np.divmod(dst, k)
        require(not np.any(rem), "nonintegral divided power")
        levels.append(val)
    return levels


def couple_paths(left, right):
    """Couple spins a,b to a+b-t by cancelling the raising map."""
    out = []
    for a, p, x in left:
        u = descendants(x, a)
        for b, q, y in right:
            v = descendants(y, b)
            require(a + b <= 6 and b <= 2 and max(map(magnitude, u)) < 2**20
                    and max(map(magnitude, v)) < 2**10, "large path factor")
            for t in range(2 * min(a, b) + 1):
                coeff = [Fraction(1)]
                for k in range(t):
                    coeff.append(-coeff[-1] * (2*b - t + k + 1) / (2*a - k))
                den = lcm(*(c.denominator for c in coeff))
                weights = [int(c * den) for c in coeff]
                require(max(map(abs, weights)) < 2**16, "large integer coupling")
                z = sum(c * np.kron(v[t-k], u[k]) for k, c in enumerate(weights))
                z //= np.gcd.reduce(z)
                out.append((a + b - t, p * q, z))
    return out


@lru_cache(None)
def reflection_paths():
    """Pair exchanged dimers first. Reverse the last dimer to align its endpoints."""
    singlet = np.array([0, 1, -1, 0], dtype=np.int64)
    triplet = np.array([0, 0, 0, 1], dtype=np.int64)
    mixed = np.kron(singlet, triplet)
    exchange = [(0, 1, np.kron(singlet, singlet))]
    exchange.extend((1, p, mixed + p * np.kron(triplet, singlet)) for p in (1, -1))
    both = [(1, 1, triplet)]
    exchange.extend((s, (-1)**s, v) for s, _, v in couple_paths(both, both))
    fixed = [(0, 1, singlet), (1, 1, triplet)]
    flipped = [(0, -1, singlet), (1, 1, triplet)]
    paths = couple_paths(couple_paths(couple_paths(exchange, exchange), fixed), flipped)
    order = (2, 3, 6, 7, 8, 9, 11, 10, 4, 5, 0, 1)
    require(len(paths) == 924, "incomplete paths")
    # The first path is the product of six singlets.
    out = {}
    for s, count in enumerate((131, 297, 275, 154, 54)):
        states = codes(6 + s)
        idx = sum(((states >> bit) & 1) << j for j, bit in enumerate(order))
        pairs = [(p, v[idx]) for j, p, v in paths[1:] if j == s]
        parity = np.array([p for p, v in pairs])
        a = np.column_stack([v for p, v in pairs])
        require(a.shape == (len(states), count) and magnitude(a) < 2**16, "invalid path basis")
        norms = np.sum(a*a, axis=0)
        require(np.all(norms > 0) and not np.any(ladder(a, 12, 6 + s)), "bad highest vector")
        mirror = (1, 0, 6, 7, 4, 5, 2, 3, 11, 10, 9, 8)
        reflected = sum(((states >> j) & 1) << k for j, k in enumerate(mirror))
        require(np.array_equal(a[np.searchsorted(states, reflected)], a * parity),
                "wrong reflection character")
        require(np.array_equal(a.T @ a, np.diag(norms)), "paths are not orthogonal")
        out[s] = a, parity, norms
    return out


def spin_basis(spin):
    return reflection_paths()[spin][0]


def integer_weight(code, factor, norm):
    """Round code * factor / sqrt(norm) to the nearest integer, with ties away from zero."""
    z = (2 * int(code) * factor)**2
    n = (isqrt(z // norm) + 1) // 2
    return -n if code < 0 else n


def read_numbers(data, count, width, digest):
    """Decode a fixed number of zigzag integers from compressed bit planes."""
    require(0 < count < 1 << 18 and 0 < width < 56, "invalid coefficient dimensions")
    reader = lzma.LZMADecompressor(memlimit=128 << 20)
    size = (width * count + 7) // 8
    raw = reader.decompress(base64.b85decode(data.replace('\n', '')), max_length=size + 1)
    require(len(raw) == size and reader.eof and not reader.unused_data and sha256(raw).hexdigest() == digest,
            "damaged integer coefficients")
    bits = np.unpackbits(np.frombuffer(raw, dtype=np.uint8))
    require(not np.any(bits[width * count:]), "nonzero padding")
    planes = bits[:width * count].reshape(width, count)
    out = np.zeros(count, dtype=np.int64)
    for plane in planes[::-1]:
        out <<= 1
        out += plane
    return (out >> 1) ^ -(out & 1)


def pauli_orbit(x, z, value, perms):
    """Generate Cartesian axis permutations and spatial images in the real X,Z,XZ basis."""
    tags = (x & ~z, z & ~x, x & z)
    require(all(t.bit_count() % 2 == 0 for t in tags), "odd Cartesian count")
    for p in perms:
        for a, b, c in permutations(tags):
            sign = (-1) ** ((tags[2].bit_count() + c.bit_count()) // 2)
            yield (perm_mask(a | c, p), perm_mask(b | c, p)), sign * value


def unpack_patch():
    p = PATCH_PARAMETERS
    perms = patch_permutations()
    poly = {}
    seeds = read_numbers(PAULI_DATA, 3 * p['seeds'], p['seed_width'], p['seed_sha']).reshape(3, -1)
    for x, z, n in seeds.T:
        require(0 <= x < 1 << 18 and 0 <= z < 1 << 18 and n != 0, "invalid Pauli seed")
        for key, value in pauli_orbit(int(x), int(z), int(n), perms):
            require(poly.setdefault(key, value) == value, "conflicting Pauli images")
    require(len(poly) == 11296, "wrong number of Pauli words")
    data = read_numbers(OVERLAP_DATA, 52383, p['width'], p['overlap_sha'])
    matrices = {}
    cursor = 0
    for s, (a, parity, norms) in reflection_paths().items():
        i, j = np.triu_indices(len(parity))
        same = parity[i] == parity[j]
        i, j = i[same], j[same]
        end = cursor + len(i)
        scale, rem = divmod(p['overlap_denominator'], 1 << p['precision'])
        require(rem == 0 and scale > 0, "invalid overlap grid")
        values = [integer_weight(x, scale, int(norms[l]) * int(norms[r]))
                  for x, l, r in zip(data[cursor:end], i, j)]
        require(len(values) == len(i) and max(map(abs, values)) < 2**40, "invalid overlap values")
        block = np.zeros((len(parity), len(parity)), dtype=np.int64)
        block[i, j] = block[j, i] = values
        matrices[s] = block
        cursor = end
    require(cursor == len(data), "unused overlap coefficients")
    return poly, matrices


def packet_blocks(poly, scale, perms, dims, singlet, places, tables, oden, runtime, bits):
    """Yield one exact signed-orbit congruence at a time."""
    states, images = states_and_images(perms)
    grouped, phase_full = by_flip(poly), phases()
    den = lcm(scale, oden)
    require(0 < den < 2 ** 53, "integer congruence denominator exceeds exact cast range")
    vacuum = dimer_signs(states, 18)
    for index, key in enumerate(SECTORS):
        reps, sizes, rows, signs, kept = character_basis(states, images, key)
        require(len(reps) == dims[key], f"incorrect dimension for character {key}")
        matrix = pauli_block(grouped, phase_full, reps, sizes, rows, signs, kept)
        extra = overlap_block(tables, places, rows, signs, len(reps))
        n = len(reps)
        for i, j in ((0, 0), (n // 3, n // 2), (n - 1, n // 3), (7, n - 5)):
            require(int(extra[i, j]) == entry_by_definition(tables, places, kept, signs, i, j),
                    f"integer overlap entry disagrees with its definition at {i},{j}")
        require(magnitude(matrix) * (den // scale) + magnitude(extra) * (den // oden) < 2 ** 62,
                f"integer block assembly can overflow for {key}")
        matrix *= den // scale
        extra *= den // oden
        matrix += extra
        del extra
        row, phase = rows[states], signs[states]
        overlap, _ = orbit_vacuum(row, phase, sizes, vacuum)
        require(bool(overlap.any()) == (key == singlet), f"incorrect vacuum character at {key}")
        record(f"Assembled block {index} order {n} denominator {den} peak integer {magnitude(matrix)}")
        proposals, spins = runtime(index, matrix, den, sizes, row, phase, overlap)
        record(f"Proposed block {index} multiplicities {np.bincount(spins).tolist()}")
        dyadic = freeze_modes(proposals, row, phase, sizes, vacuum, bits)
        # Orient the proposed modes. The proof below still tests all actual entries.
        pivots = np.argmax(np.abs(dyadic), axis=0)
        dyadic *= np.where(dyadic[pivots, np.arange(len(spins))] < 0, -1, 1)
        yield LocalBlock(key, matrix, den, row, phase, dyadic, spins)
        del matrix, proposals, dyadic


def certified_lower_bound(audit_only=False):
    """Return an exact lower endpoint after every geometry and positivity check."""
    require(__debug__, "the exact assembly requires Python assertions")
    require(np.finfo(np.float64).nmant == 52 and np.finfo(np.float64).minexp == -1022 and
            sys.float_info.rounds == 1, "requires nearest binary64")
    p = PATCH_PARAMETERS
    g, a, h, delta = map(Fraction, (p['square'], p['dimer'], p['h'], p['gap']))
    require(0 < g <= 1 and 0 <= delta / 2 < a and 0 < a <= 1, "invalid lattice coefficients")
    poly, matrices = unpack_patch()
    scale = p['pauli_denominator']
    require(type(scale) is int and scale > 0 and type(p['overlap_denominator']) is int and
            p['overlap_denominator'] > 0, "invalid operator denominator")
    perms = patch_permutations()
    dimensions, singlet = symmetry_dimensions(perms)
    places = overlap_sites()
    verify_pair_geometry(perms, places)
    check_occupation_cover(SITES)
    check_symmetry(poly, perms)
    check_singlet(poly)
    check_wallpaper(poly, scale, g, a)
    tables, oden = build_tables(matrices, p['overlap_denominator'])
    check_operator(tables)
    overlap_vacuum = dimer_signs(kets(12, 6), 12)
    require(magnitude(tables[0]) * np.count_nonzero(overlap_vacuum) < 2 ** 62,
            "whole overlap vacuum dot can overflow")
    require(not np.any(tables[0] @ overlap_vacuum), "whole overlap does not kill the six-dimer vacuum")
    record(f"Exact geometry, spin and overlap checks passed. Square {g}, dimer {a}, h {h}, triplet price {delta/2}")
    if audit_only:
        return None
    params = RuntimeModes(p['ranks'], h, Fraction(p['padding']), iterations=p['iterations'],
                          oversample=p['oversample'], inverse_shift=p['inverse_shift'])
    blocks = packet_blocks(poly, scale, perms, dimensions, singlet, places, tables, oden, params, p['bits'])
    result = certify_pair(SITES, blocks, h, delta, bits=p['bits'], max_columns=p['max_columns'],
                          local_cushion=Fraction(p['local_cushion']), schur_cushion=Fraction(p['schur_cushion']),
                          cross_cap=Fraction(p['cap']), progress=record)
    endpoint = g / (a - delta / 2)
    require(endpoint == Fraction(32753, 50000), "wrong lower endpoint")
    require(0 < endpoint <= 1, "pair normalization yields an invalid enclosure")
    record(f"Cross norm < {p['cap']}. Directed bounds in units of 1e-12: "
           f"local reserve >= {lower_units(result.local_reserve)}, "
           f"shift >= {lower_units(result.effective_shift)}, "
           f"cross norm <= {upper_units(result.cross_norm_upper)}")
    print(f"Normalized cross norm < 1. Approximate upper estimate {float(result.cross_norm_upper):.15g}. "
          f"Certified lower endpoint {endpoint} ({float(endpoint):.12f}).", flush=True)
    return endpoint


def packet_main():
    audit_only = sys.argv[1:] == ['--audit-only']
    require(audit_only or not sys.argv[1:], "unexpected arguments")
    # Accelerate can leave spurious FP status flags after a matrix kernel.
    # Certificate operations have explicit bounds and finite-result checks.
    with np.errstate(divide='ignore', invalid='ignore', over='ignore', under='ignore'):
        lower = certified_lower_bound(audit_only)
    if lower is not None:
        print(json.dumps({'interval': [str(lower), '1']}), flush=True)


MIX_DATA = """
{Wp48S^xk9=GL@E0stWa761SMbT8$j;C%gD?_B^;r__L#D=s^0bYvpnAyBe<W&;b?!m#1flS^jzmH&Y@e=hCBn@H)YJ6z@a@;6O<drQ>A@_`(rvCa-S&%Aj|
`)CmY<?NBvV~x%IMN{?=ueyh?7bB%He5K%VCqS#b_S9djd>cyGaR|Ni`kYqVQ`y)L$4o9whGlHBLn2d1>GQ^-r49e`>+zKFf5hj$Wf1Q4^H8?K;a`o=*m-YG
Z~L%iP}xCU6PoWJf+wtve!(id#Z+A!`;6q0bdBQx=(Ib*0Y_geHyDnNi<H}OZ;kQ!eZ)ubGF~eHpE0qp^8D2B*puPSa*#P$Y?m*u`jN(L(&f%4G?Wbgz#o4h
S-drg*seV>nE5L3_@+pl3hJ$s6R@*QxbSJ#4Xhrn9gd>P)(I{rqR-#EFsC&q(BK^duT?KnhiD=?e9cLy&liQDm)F6gq{Ym}U89?;+lIQDnjzudt$#mIM4h|N
axL$FaaC~TXuGka4d4u1c0?$S{(U0jXz0<`_|Mt%bZVjOp#sQOK}vcbfLG1ap}lZ?jZ1QAc-jFb9Kg%Ej*>BNTi55TDwf^B+SV^RCU-LPZ7D8Ra<z3sP?nNJ
nS+sl+(~2i7VBWD3qKtd*wq2AXi<VnwnP__Ctb=y4O?uHz;5EDE6=}$BKY(k9_xr$tV{<oElS@5ryc=1^CNY?95iD#U;7%}=p%wYfe;+6!!e<Lah?~f=~=k;
LMKZmOjsn0Dq-8WF!&=ebGweV#{`e8H0l%2&mxm>;OmR}kfFd5yJ;pXykq!qK~=`knMxRvJ+!|`;_s7NwWJR&DGActbLNT`G+OVqN_Mj=Zp?Y4F%a_?V9rpr
Bfg;l`zvU7(>aXav_zn)D;rE9>C*_8O=b%IKU-Ksy*Z1)oxRgY{-3!N7UkfjkPM8EtLk}r?}6biHuk|YXE6RoV*{OGS>T#?olO>L4bJ|HZH<|QEp_!eYO^zG
S74iHr-W?VStqhj&?XUdfrDSUPe(^PoNf~QBDf@(AWY6q63|P+f>RJ6jZ->!irMv&ql$H4JwO(v;Z+;^VnJqXONj$!_hcbjLf@t!e>w%~_;Nco&$|WpCrvn#
+rcHZ<Z>l8#s&~oSqUVW@_O*n0X;J!4z9gwDjt#s<O{l(H(M0oI!Pi@gXOrMw0}LMu3fL@M2)ObjGoh>jSItPjXp_Q!O24-eSmOjHEUT=*Y7>GsnBiy8&;3P
4wg{H^TX~lh8ZDv<ceg%XUQg3bP<VU>+vLRP8+ud5mTgmsq|&AvpBItjJewJ*l)`!80eFXJ?J*TL4m1U`%bb2Cw+z^mF)*5^d}6Pp|*EMTnUM+%ltw#v!uCM
p6mf+l2ljTB9k2T*<C;!eav=%hO=WPtpsyq1y3DPBp;*bH?O(R);6-n11_+n1g)eg-)FTwKB}xXH)$|DP$?}cofkCqR7!BDE(3^w{L^%GvF%cGY5}03Q1#GY
8_HS;0Yh8#g}W<qQ!S?u?%s7{ey56m|C&%!(f#FZt9Lj2H`>wo9YC#egI+(`h4m|XTo-LG5he5e*burn*vYi+@YcdmdAJf71rbNsI%wGNGFp+kP_w9pLjt^h
?Ml5AOUhW9S*-$Lk>%EI8GsI7z0FF|qD~2b1|q|MM?TQm?jA;_sWd&;csAo-*?3fp``R;8v^PkWPNh0z{S)T;04iB4h>{QaKyNVLgnv?JbKV&xIGG=C{g-n9
AfqhUdu<haQy!MX7nSx-+n)>teDD{}aL>4b@LFXzc-A6ZIfdDA7_W?F`f39!R5>mp4%VR<xO=Ks()eK(?_?65pkxVeD+GWojus%k4>uE`InYp4<wvoY(eLGI
)QKh96KSPkbV<keEwJgh#~8$>tU+u0Sk+<whM-ITN(D$jzVSI*qJ&r6Pmxjd`*)np5WJVK{;w($zEgxCTPJ|Omv6s(nj_xi00lI3@h4ULo7zCkbiXp1dBx<u
U-UE<WQIb6p_TSphCuQ(W72Vs4P3VlhTTajmWcCt$^s^dH^2gm=%;unVIFp?oz3SCJzV3rCCJaPeSIw6v^hHk9f%MyLpYF<hwEb~PBg;`LahP>5gQO*nQ(%s
Z&A;--yjEC?^h9U6O_It1BKx}VIvJUcyUQ1X)x9(;kQ}14*O2gS)YpzWMwWB#eL8!2RQ>Az0yTC@KPKcfNByfuuv^g?*{Umkf_>f*M85x9n<H2av$FBrwp@0
#gk;j$I4Nl!puMMY~gIDEv9Vz)G>`O4AYjE4wHE<VRt2d(2mRyzI6vzf|(jG)^7~OAW3|mlc~jyq`cSeB1Im-h{O3vneb7c+J=^6w=ag;R5&MXd(`@yYLOH0
vAAc_al~JF=jkrO=2$;nj<e@%M_?ldNRFd;Wb7<i^NL0FHs>;5_<Uh9S*T3#R?QJ+c;6>_t91aT^eR)!A%I4zc1wtb5YuVndbf!e(k5dy185vz=1>1PpR;d5
tI<S&L+i}%R>9wXolo0`2q%^FE?Hz7!w4Af-5~m<&N1#ex_#0)k4bRm&f~_<7{o@WV6+hF*Z|H`Wq0YBx1+m##~E3^0?R}B^L)?Z(^APZ$dZp*xScSK-@rlR
LCw&5jT15|Rjw5&`@@5;y+jA~$+n+Oe}>fKo?#Uvlv;BF{R4sNnCzNe1n&+-Gkk@=tec_3&e%$w?E^1>5TABOLQI_(Om`P`12jlylNUFUfua<qDjZ#rnXlML
G4@o#CS+whIfh^tP)+^Tl>Mmu^Z<IKQPCK~$(B`wXPK}m-;a<X@3FKN-dk->AuSJxOAWIaxs;7r$B$znGSKH%2CiaqRyiG^!!LT_1-jNcmhLugCRMQAMa74S
`o>*C7Z)(e%!@)Ku@9A&uBqnh(STR418I*f%VCt#KqOHMmM5Mn$lV}lb?utqs)1f_`N(M|s;ObI@ZQ7ty|}Pp8Vnh>@~IXqb0cPHxrkhHAlX6!Cqh5>mc^lX
3=mZBMW{{RLIxb9yFmV{?>3^UXsRjgxWTbXFUWo42AmqO-nCpJWr<V?DH?rzrqMfM6_Yqfo3WNDUR0O~6dC2@KtQHUew6!1Z!|=K-@}gmIGd(Jubc`ZBBZb{
P+xAA&@(2u88lwYMM8CmuT5XGIk|P9a*GVY6Q8}4Tf@;gFFKHp5kJ51;%nh1h>Sw00HVm_!bp6Dx0iLI4~CCy^3D>zobFp@7SL)NnbwIN@VXiv7*;!#`!ryN
jrmg^l(7}N9$~RE$-nOww-4r9v2|7Ei2i2G{o7G*xbv+nMpVV*aSP{6-uyOgxPP<gz!LiFq7^}Q3pa8oPKq=d`BAe=Gl+k{uO$kI{hiz+Y^vXc5l}GC5#>!H
)%YEE<tBUKM66))ztSr(TpUZ)Yc4qku!I`E$nRkg9V85MaEhsg04u&WwA>eOZhxFpzsbi5CC#Ks%Pr8jSZcZ|`&O8WLo*c~{2h4VOKNwh*9HpRJ=~8V1@BWy
k9nD#a#?sY<;i1g33&W2Y7BU2QUe6R!~;Ff9;tkLUi^gqnPg_v$9iauLG>5DN3NfOc_!*#?%(0)<){Vkv8ZX}ibY<FcWF4~+lrF=NIgU((T>29_wU8CX|$P5
4UG6wK+$w0;ob)ST<))7gb;Jzj^mEd3#0+<MW(Xz?jd@J)M<=Rt2BQs=pmq@^5NTwB!yViQ5d+YTIJs5QQtl7@^uUtLHb3+V3wBb1ntJE53L)86^FRS3wTX-
Eo<{c^75H2z<};0u{8Z5<23;Ps)uHX%a`$t-5ZUZ^gyZwz(dLb%LnH-v|KEN(_X?iUQ$WeI(#7OK7K(?7T)FZDU!ksuUVA471(sA2)_ZK^{xfucD=8W`hKTb
HasA_{4&p&Dx#0FxvuE%(*4Kra^E_nJ>=4=n%OoUVT8Z(WaA>Q7d90cK^_j80G8CsW*n4@C$AruDCn5X%120)w6TWo9;F!<@bz>6gDzSeBj--W$`4n5<8OKU
@f3Sfknh13hKZe7RBm!N{Wn0pc=}=c`2zxQKj&#3gQIDS3*M0I#k?1p-jLx$3-ogJxyUHW<pkuPIkU?>Py#qIqO6k1T-*s9g_xEX|HSz_3O!`a8*5@DPmd&$
80zPs#uA)i9xKq=QO<T27`v6%10dJp35Y-@W`q|zkDR#2?hvb|bd#xh>98f5-Q@ECgYAvm(u#kJ)~iF$<XY@p)qY(7)>aks3zwAyB;SW&V6(U2{kY_q=1<uD
92pYILp;9lY+ao``fs6vxeFS`A=v9BMqojT-xNC~)b-%{1S7=?v<gDLYZ5Msb-w9!Dp`34SkW%R^GpC-9R8s*XvwQU-~-jj$IsTRCuM}aP=g{|E)NWQ9tP4b
LF9|l46RJ9jJ-b63`#g?xu%P0n+IyD2vT$`>QX?!a$-K!<reD<i)(W^`N~y+mFxkyE^D)k28KKT$E)@MwqXG2AAcmzj$vd}x0ZpfqfWFtx)w{9@dbdjKLMWK
rzJ*A)=x}nKe=%pUSc<|PCKqk=|Yai0%a=~WgfEbT8{4re5&dgn)~4A%m{<4<DG+_6zIW~bc0Ql{f0z~>!iRPm5YbiWekW&hyixl5I=XbHB02Qf*L~h+F4!6
LDxLBXV(2(aw9(k(UD}h`OgbL<#yuU7bn<ShAIAnEqtD-`<o3S+I{8j4%kM*)TJVK|EKM=lH<+SU+B+*@??XBP4%!>_G7F;tWwR71Jj~VN%bSOmgVO!I<YGC
&@b2+>gxG}hO7dEvl?2y;s1Wjq53$mxv%YOk+qQO(sNj`;cL$QTW-s!_(-5<;&Um=b0&P`gS5FwWB*q;R*%xy_ah(-ifoCI0@`6(a)G>mz4V0xI!VfL)<NJu
it!bu>lh)q&C-|Wp%rB>X@B5;9gPjXB&YXYC#26m#UZY_>EJdts3Xb<<hJZ`&5oOWYzAU=H#5!4u<qFzXaG~9Zf(6S`8k=-t+k9>pl6}-6}hsNinSNpZM`$M
<@dhDHN^60!f_b{uQB(N9WAc_cG6wf%8p!d6$VlID)ge!5x!MN;t31slMzF1Tm}@wIpUt1{L27%K92QfpuBsZ_CeUQh`{)Sxtdh%s{qBHF_KDkY^5QT;}obY
1_|Z$fBa3-r-aizy0jEM$EPOL5>}B^2}(ff*~mL#i?`2r*(e`eQ)e=Qh{2z4ElRVy!d0nikdDA$iRX*s2eI~dTTO(W_tU-Ta$R4~X-*nFd;m-`m3J>E)L?`~
{eW61I=k%{(XdD76SuLTCbT3ry2-jiP6!pZ@9T+l4mZQJ{8?3MBv1#m;r1L9)dA@KV0&OID#Fn~H~S3&^FYk)m@(4mQvK{vKU&qM$kg6E8j*$}T|06&*Zia;
8-6FM3G4^eiF#g!j&lWgZXw2riLIEyXr9$&J-2b*T&!T~om-xPVdw1^MH$DTGdrcTf%(kN)Zw#Z1Z!t4a`Dqgn~QePRL1`3>D$Tq%XmO#kH4}r7Rd>KoC5Dr
9o9{XQob3=Q1=0V0o6>Mu<7}Y<L9H+OyrmcNAijzum}ho?~&!wyBp#)JBwH$8E=JXqx-K1w7j-~C)FD}zWE@`-(qKb+kfTdBQE?WCs?dQC_W_dERdzuQJT^X
zN}z_-;$ZYHNE~@rV|Jj(QApcirQAfM-M`|tM3>9cbK67s&6UH_}cf1Zs~Ft$e4R7)s9?t`LbVP*r8!Vv}`v+p`B?)`h_)zvZN_VxWmkVBoU2d(?1ABV%bg1
w*7aiGV%=Zq?rMt&D*u=Oq7SOA#i-=&&U$JYIEii0Td5N(0!&6?qhEs2_58l3@h-Kd3}9(&wR+&>4N5$xhBE;x%{e+ax6lZA!59)SXaKW?`@axq_(#H!refu
L+}C6{wfX77e2tN)H#L|+^#G=QX?Ct^5yPRzyoF3(KakeSBQsDE}PxVGewF<e1qY;MHnIs7q<03DnL(~SrVN0iBc=?!%7-mc4UB_3fiSmeBMs($6a*T9Kct4
9OuuXr3AmUQb16TA}e)Rb$AFQ;=ubvnq4HBJM86&p!!ePg+;A((4f=;*~1-U)SH{;=O)KtXkPeTQsx$oHwTb(h`t)JdiKe`%+eC2V%nAF$IZh#_|Qi+K^h_|
0u+jF(QM@0<^V4oY9r`~xt_^kvj+{K=I_0|tyT}%W{!lvw>SFRp>)X;0*IO9c*@7QuRuMc4giM%Y}U!=f~=i5*ts*b1TgSRhCrtJeI4MN9hruRpEX6tu)~_J
cn1t*m1P9V1QK8G^xleihU)M)^p8wHEu=Z_I`WTqyRqc@p64wk8}z%SsPZ&t(eg4vrNDpuFD__oBcPJj7snQ}>a^Kf!plW_O`>kh3vie`&%DYSpMPf}8m*Ge
hiKS49^4wf!Gq$w4O*gxM5O_(Hw*y4`3@E64WTpMLazT?_MSV%szvyck>Ix!JlmG7$A)M!c`W7Yu!qSPljF2I9(K}duFYYFY!>pHjUU}$xF4!tqo3Jn%=X)`
aW=5<AQ<lxedDn<L1S1BN;0_do+{Px(ao)kupXY^`k=lD&Fqai`T0n4xw8pXn({`fm|!Mdozr_jU922aDN1!2mgCA`LjlY}F6b~yzS@~TA(TZ(R5Z8M=}65U
n&xNwE|$7!6Vw8dFKh5roWkK}>*lCIoQ4n)HYTIh7o2`j%Pr${<HRTflON-!0&qT{?!7CpfD!S)UbZwjp|ifeg;|7)k+SQ9H}~{WBV<-S(9CIwH+d;Z@v_0S
d|;I3DM8Ck0G@B?jpE>slqk|ePV@xfH2<sG>GmdzCosjf29ib1Bt%C#aN&R~5gWEbdYcZTdt>XL#41f$Tm<<9CK>(`n7M^NXu2r~`!i%f&<JwEqFHY#;XdOx
Z39%4-i8mQ3nT-#w>u~lzYME-YnUlp(I9+SLV&QgKGmN7{Krl3Z=xTmL(BL~$)5y0zM<eGA8AFya0Y$JjUoaR+Fa@d{C_~zetN(>QaXh{UGFC(V9ED)P^sXN
CiBl+%=;p&H%4j`p#FVUk_gb^H1!p(iCeODcXd3OoU{n_8lC;K%p|4bh|or-jamuD1sto2?hvBPUl_!3umI!{QivJv4X-thd~jo^<KYp#7~$33vBiV=;EC!O
s7ges!B?%`Yi9PA92wWfD*cyKG6nJg9sDI%=FDILk|!DyJn=UnK5?fzpxLvMHiuvhB(gT5C&*41vpvwmlyV#>vd<qJ2<SsNgDa<LSM|YQ6cb|7EuD1{yMYD-
)NOL2i;}wU)lPCL(n$IMVUn+kqHgmc;{*mJq0z!eGrHy9FVB22XOz+%iq&VY(CDDJ0`llzC^}BoT>1#HSl4yu0!Iaj%AK+R^P~BXcWr?~1`~5bHYOv2np5!0
t6D-hzm~OKpAnTCr~$i2g>1E*)k2&biTQ1fcUm8Dmcr3rQUt3ou*nUI?GR>uFVcp_VjD%U?62j(Bd%i~G-Rj1q8yhQG!}w6DbAc}YljP98Rs6~?b{fO(;n?|
3fx?w2jdlNS?fMMg|!>d!vYB*K|D-k#Z~^co2CXVmYSbt44m_u9%v*M20J{hP2lhXEu%smZn;}<Gja&9(BRWpZb(FGcc3!BKY@X-Ot<5Y#YX%OvsnT0a0s3c
>S_a@MswO<K)lm^d_`q(n>}7kv>3dq28Br&5@%WQGtM&M_Jhctu7{vojnViUI3^i4!Mu?V!BEuug!rXdq&MxU+Yc1c6%^G|q2c+rS%PWb@oAI1!a>Y*nZSVB
7JSIT%3bB}k*(PzNF$@ZP+@B*2Ssc$3HdA?b-5V)R|~#K>4#oc%N3&c*lpygyUKW0zyoIFJcC*@5*;iYWb1s}Nnz6ZivAyNx}BwBH)otikESCUtT1Aykxt-<
^v5(Ct>24M|LeOVJd_(-s4Z+i@kf|x=tQFl!o;WFhj_HeP^jyZnN~dIok(eUQHn2^8_7AEXHa-qT;qnF=@}8qPZEmHV|TAQSu&cDxMZ<9rF3K%CNl5-x<!ZP
eN|RFGxlXj-Tw8fTO^KVeiIic4WHM^ZS6=M>yltt8Ah!?W9zJC6idn>%NJ@buK)&*iLVDVIU3~s^CF?eN9&2NXvPM*>j!0BTclwb1hBDVE6JsBKqyh;$3aVL
v=Xy=ZRkfIEZEu*=C7_9{s8A25QT_2x3?YbTR_aI?hctw!BF9g0MoVvHY<>}UYwQIcuDkmW@=WACi7}?o*}xxJsi8V<9}FMkreZUuyz}r+^Z!yyb4Pbgh%R=
(U(DjA5(5IOYF<o@qKimSD3zd2aYVxG3?y9mR%_7Ixt6I!(1t2(yOWA0M`th5JkdMnDM<3_Nc*dp}+eqjV*~0fcoX6TtVyI2Rda6zlCh%SQA%+gwHJV(l0o%
=hNR2IAU_8y!Fg+oO6E&T&(MzWOxP%zIar+|8EM`-}|<!EH9kGL#|-i3Qx{v0Y@y;gx&d1`%?9!=HdFseW*iNm?Db?i;G`PK<*0G6IM?Gc-gYO{sY_0{}>BS
&<MgTJ75|sEvZz->zEf!v0kR0n6sq5MS!sHK4NeN8=v<Eh{_U=dox;->yk0CqetO|m|ogS-mCwG)CNLj0igcp-~<HPRaTcD#)S%`<F<_el?lh=D_y>}YyPa~
Id)|hx<U^5^l-*FDi)ADn=L2D(%ZJoLI_={#V@-CT40*x)-Ukd10VdGVRjRJ5Y*>Gt>$?1+9L-Sj?=FqfTgQ4MBT~sd{@6VHWCm4*d4mn<|1wE7$I5bAb{pp
^|U}0E5@;0u872`IQki$<aV=TmkO4He>rdWZPKI3)ZpunBskjZi^V|wP-WJHsE`<x6`Y(hD-70+3%10~{n;UKRe(T%uCKF<y=dsPHEx0joUcfRMIfj^aawbE
Inbh=E}UCKAWRsfMrX(D8t=`wBy7~Cj|ftK7Cl$!yny|~d697Ncm3GvJ6?lbd7nTPce-W&|L<2ru(!e<8B#8Wz3HYGmm)Qh*~>8YXLB>tA__0I9L6%rutwOG
mqc)JC0U`KF3N9o-J|xO?kW{R#z;O0j!eNWmwbL#Id*^Q+%CIR56+eIyGE)~JI!Ywxl*C=4Q3X)UZ<;M#UJ3tS}Wj;y763g7SX4!wVdXx{S(2_Tav0`C&^=&
r`&UFlHYRv^@Og0<>$Z6(ts5l_zHzKB{FX=1@TQ@T7_N>L~LW8`@NBW$XqaVvp{JyT7LePz`(l2MaNNQi#@)gM4?JLc(uuk<oeWd9AHN3G@A9qoO}A9<%7P_
SBf)LY$m6*SR<%o87}$DmjBceNj`a3b2i!GJ1bw+IO4VH9TJAp3U%kKgg=Ps)oQQbjdLoy7{9zsaL@7ba;&9S@}8>`&F!V?3({R=j}g>B-XCC4b|ZY)rLq<O
v*?joei@lY{&v+n^}{KLs0Ljn+P`UZeA<XKv!R7gvGoZnZYno^5H0gJ0?ytdnwKsmo6T!hO5weflT)g|#jNa#ZfY-f5wSOC>vS#Nh5*IjmNxzbS^MX=IULt1
QJA^ZQqnN^2>+~&UH9i?y`zc-6z)BqXtRa2stl3O*Mfd)@Q#53C-ZRnn}K9wnOgl8;W}S4v3-lvTw+pS0FzB7QOs5_)mN?n0I((IZ92+J3AKWU=yO^Eg&+Q|
fjGA&g}!_&qFc4XTaFDxxY^gY$9_gbFPB2DWP+x*nMi)S57l{;q@00_1I3Z17o876w^0V3Qx@c})qVr2V(|GYO~2uF#VgT0Cn>5$vNl?YDy{89MHt^l1IY{r
<xX=C7}|u%Hb)XkT$iy(6I0{`GPm7U;NC9B%*%GvSU~pINay`~|5Y7%#w4OO<EUXlFY^J#0Ed1nIQL~hv8h8aFz5<eKr9mw#5(AaOfpU0`TIYd4ZtKjIxs(w
pG>Hr(5j(hpC|jhB1df45}|TsqXhmrww+RAk!i6PPZ8wW(4?&Un?RLKjNCkG>KaRCP~VO-0~Kkd#!8x;LHhrM_k1a>*1Xm_tb`2Y4#^$Jof+55duix2&veh~
%l^~R+XZR3Zl=F0?>kwN)VDYbhz%unNc;|j`k>_Mor^)G`l*L!nXMq*2X!*<Le?b`Q1oUBtpSgD83nMcR;xOQ_z|S8jIieSfQ-mW=6Ej6{xi#SWRDCpaZT)A
EXx|*(-&X%Q=$;NI#FT@Xm`p3gt*|Z5jPRjnV|mWze>GPlyZm7B_lu9GRAPtnP$Kw`72-Akxjs4Yi&}}_Jy<Q;>G5orHHc>S>}ckt35?&J2SZgHiAHgUS7Ov
J)FH+$Gfeg@bF&34P?Z~i}=AQjPBmg=3l@U$s0nwMY+bovbeMa*GVZOqwB(2c`^;FZhvHT(q%unB?4=r{W+CQIGTBwbh8_gc^dI04KuwZ-?R_%I)otc-eV7-
j>A}Vl$`{;zsfsF#uMsh==Rb^4%&L2hyNzO)eb@W6TNxI=e59q2BgeQhricr@$rE7st!JyD2UuJ0{o!@^hr5{nJmDBy$(2hQ>42}s6cKg1S0uYsA`@lA2Vt1
zP7_5NJrj+MJ?fd^w#&V4GOl1f}x}{fGwp=xk^{Y&*YvAC1%~Jq5YDZBff+RPqs7@b_)N8|7i%=y3e2GMG%^n5#3_=T@r4d&JfZ;`=`%F*k{m?D%o7C_2a6P
In^c#j;Kb$VnKvPHU%vu^^oKRA3*7r3X<vrqKv}9W#375a{WkOA9Bl$yN_8{o1`LCG071KU>aZxXI$KS?|*lmNEBSyagDFVRZ(68c-%k?R-y{&-g4_0?-=V{
k%PQ~9-oQ-yQA)3twNH;8EKXTzeIW5A5ULrZK5V{|0pPt9lDtpx-(Y~gg!x!C}E2<b@P(@5}jIqKcfi_jorWFZei`ukcin^DAM;90R(2c-_fi#?tnAqljrNz
v5S0X2_7%Nz`C$`o;&*;;vww4^1Qm9<dIi#%K7L<A9jRjD+;((=^O`>)R0SZ?#wJRu`@bxmyVgu*IyYIqnM{$Rwb1UuG9tcVaS&yHL}cKbOU3ydYNR5edL;d
AW>k-pULKHu5KltF1PFtU}I$ww_VsU2ukcYh3h|(sS9t6aOo>dDz!%2QH6JQ!~K${3H&p8W@X|^r0x;}uA>%vF?a1=vX`X&;6bwApUo9(9e<iI@!BY59A1RH
IXkLxWmSx7WY^EVERXnp4ph#7eLx)${5AS*rOMlwtGnSy8?58=Ts5zpx<5p>rFKxn2Puc<@~N(E0OY~=m?ti#+kU}7NT>L@@{<@cMb!svKRC)s26fdNuEdpm
t*>ex_rK=m4dt|Bn6Tx3ZLkc2Tw*=14*!>5;6_ZTIKzvy!RiYhC+Ml~-si%roC**PXabRDgdE&_mHJ#K+SMKd_QJ593l=^dqT+)icQWNyf@-yFaGvn88cVT0
8MeU+sLvGO2mACG_oba@al#H;U@oP+kc|`XrK`}Oq`8;`y6zQ-A~R*kIK==3i7)$gF;rR9UFu93{&jvKrgMBP?zbxJf)CJ9^FK9*Rl#>Z|FE<;PF~5X=xPy^
Mm{fa=C?XFXHu+pqAF?@{>6z=&eRDD#uV-V-b0wBpbk&J;PrfWVt5z%tFl$EjF)aO+S3*2=&Sq;XnTHo^|`1Ct4@l?%kGBVGJu1wNmt5<pO2#LXWXVmSHuuj
uVcc`Proz=->ie>{_<4_=LGc)!*m-qLPH<O(LnP>1dV2_Pj6AuQ6iE8_3t6U)31ou>V)>Gk?cGNV)rK!)7|&p@wm7zd`z?&M;jd&a8>A15IaREwK|UXIGIv}
r)p@t)3azI@S+ZTCkh#e5j{Cfo}@*JHpjKa|69!fy|DseSCV&JvOGw<Bz|RljyMPdjh<Q9+gR$9unO#?a}7pJO*;qiYIzk|7!i&iZk;Gv62r<hoJy6WS^4Nf
ktaeWsatjWhR<0FsW?OS^w|sR;Nd)`c~>3S{|GRJ|BBT3b{!MuEPH{p?$nlsF_0^Hyu!3Q6c}XEblabq(_~IM=k!oGlsaZq!2Qni`ZDL6PK3iz20K_olk^9{
5EJ<ySCQIZHAFK7V{vRgNgwIo71^v*OEL`bQt}P(wvUv*bV6u+gR%XVO#UZLS@RL`g5H=0qsV~Km;ppfN~o#cTivFuCqSvdf1^hQV6sA|<z6QmxdS&M$4$G?
zk6oJPS+ZfKEE)OKLCxOjrV2b*yE8H8sla(IbRV{(}9Y(cME6^#N0N-#0lD@Q(hzh>Pa-hj_EsFU{3cHNI!Jzfam;ml)bDQ4wi+YZ}H;J5p9|7a`f!AZw#)@
$|^Derotv4ILD(TYtUeXi9A~kBM*NL%Ex}Rj6s!pT^pRM3YtL`r8OP906OK)x&!g_;&nuo4kRXD@4&Xy!-TCrX@Xw1u{qIzP90xBaF_~3X+x>ZT8sPUm6%ql
Kfq3b!`$=+@E-6<PgA5`)kx>_$CSHf{@V5go?l{v$TCD%;lES8HU2W3i`*ssY!F~ObrhCrcL+tnRn`DDFv5=yovvjmE`TSILmkSMp2bNOnoTksI<3xo+{yjw
9il;+orOBXmQ*Zm8NqD9A;pNRlLD0tn%_bhZmeh{kJD>P^^P<j7KMh=wo;ii1}JIwDBYkO6?T_}gdG<mVyk(b*A|k`!phhnb8If_p!F=ytk?Cn11BbkN0}jK
nc7s*ai6khO_0#@Sd?B3i%FTyl}8UD(FI9oRJSk$?2#<1fq$k<(|WUsF8IxS6DbE`<qg`H#eDwBGKKZ|e;Q>$RN}?okovbsjBj*C4(q5Hd0(bR5cnT5VJ<U7
w=(xr2jzc3>!_lKw@pr~cBaO_@mIpi2sm-^9)wFZmQsMNqZwHtO^et~d<l2CKiOE>&XdTC8lN5vU0Ry`pu1?u<)mOt!RL_;4SOa`ba_Cd!nUc@sS_u5?5dq*
HG|RRrc9}h<Q_#jjv}eSvxzpC0joMq_AAHdWIY<Wcw<u6ZJLkZy@Z?2k`Y;5Q26lKw3{j5?Y*pq!{DX(?hOn2zy8IW+vQsB!?Qluf6YvHN1wsysRpF{txinY
HdT&D?!cyRa>b{vp8?kt-8A)Se$TyX6Dv?JtlLGSSzyv!qW{OSN*5S;sAUhN%r;B&#J_e^Z&AVCQ1{x4MZ``ckk}X-F>wc2iefclkvjT3*Q{)h#;>F5vg)t8
hKDhP<Ncb!ue>%#ao+6S<sHR=0|!yusM+^9YX+9Y4m8b@bB}KjdOHvO>dB9d<Pkq^j#@$uVB(=;eMr}O_jxc@jgP<nqv5u^hjrP0zeomc<sJrX8@}M2k+%##
ZR)@r!B*`$cx@=Z%Wf?6JLHZVSzP~WpFdnw!bSQf)k6}B1;1L=dZu(ABNPE#>|iVZ=81@nwwoVW7a^dAa}<eoU-)WXZ6}p~XNwuP#Y>2m&(lIpBQxCf8?yKB
v3x*=(?%t0<_q>Wey;mG8(k;>&~=e-=CL)aY^5{J#ww_cj!LCVTq=-$N0U&7t`T^mJ|IiK`us7b^yh;aQ@<(TlZuos_<16nrYB4lWI}s!3$FKOxM>eX77*T(
#}t=7g2|uvAR7R>ohE~NtK$%YLFM-+DgeMv1b&|WL8*-)%oswAnoc;nS#g5n&PuL9{K27&zs8?T9~p-|nB}m_N~rZS{$vN@fN0@Gj>AjdUDk>)uR0=~0R8rn
-IbLD>JfOEPsb85g5A4aj=2x~&kdww1p;C2%M`vZ)Nc&sR58#ks{ZurPMqzJ#8|L0hJW6h8GWC|`26LYEAf!xDwr>?+U_d7r4KNYK70b&`4?R>5-pRnoRY{`
{I44%-TGGZszNgZnHcqPS1Tvi=K|K5rHN13ZZ!ffCzHUw*Now~NC`yl(RG>U(+`_>;Hs=u;ol3dM;8aOjO%5kdQ$sZ-~6jixi@UG<eL{3>Rp7tj-SOZl4Es%
rtqamun<ViD0Z%V+x%g9UxuBR7aeJ8SsCMS1#8rCeLRs>?FOK=&}-M@@{nPcogA_Kf*qE&_v!-85*8uvuN#_ntl@$dW7sc6o)MK!MgV|)8S#CtCEh#`^Rl?V
q8XB2r9#t`>h>pDr6i#Y=2cCuTZ|31{eYn!vZ)v3D+w4JHVAA50YRS&1WS_N*C&1xOZTfyEaEGsu$D#jZHydE>t1}czxqy;$daV3SVFZuw&EcJi(Iwzp~5)v
2p?N&RD16Vdb@>dp0)-`f@XWsv>P)J)d=xvda%ktX;R6r($xA@K<}qKBQgNBXsBRp?~-5)jSmb=6H|WO46F2on|5=^0dw;pS5?5(+vD5-i3UA4iQeuZ_rXAS
F`}ed#vs~~BIft@LZi;+q06!bCJ`?Z$4C)R&A!XOUY;+dn&pryue3kDFz!l{=7tUn)P8=2#9MhG?^`%<V-s|F_4aDs0M`beZ$A1WRCz!O<JW20AUJzw@840X
jliJ9hE&`7<7)z~JoF^bpbi@l%FnT&7KPnUw%^$#j8K~KEgN3h%6_F|y3UlHmP7Z0fgabC4Rk-0VDNS+dqJ-a5B<B)jm|md@RcNjLiz(#mSed^GjW>)9Ow0}
h{yPrriH>E#`b{nc82*z`PSm@8y05xyOkZ_r!~?+lqTc3)FOF((>{;n-5Jtz5ZTeK<v{`{Yvs2lYk1{!W4;%;;5@4$&22}5Z6nsKBWx2{_7h>g=w}+(`63&q
fD|l(qfRk-^Gq_&5OF+e^!JWKVxsE+9pSrj|6S*F%|vB$H>aPST5{b#+Fm?iVh)ajn&^$}9Ovlg=d@20o8U1|Zxnb?w6savnu}(AvEu6S(Bn7&jriU$6J>Mw
ungC5hKAQUo&>7>2|e@GO~i}P@S!>4d)?lYZT3zLQN$?f-+%L0!Dt`ho|Xef_!$M#r@K)iK#cQ<_uis-OuMqtPPB%SKE^{lA~yI>)w*Q;r={V3t<AK|B?GJm
3w*k}zzjBDPNGrJ)m#7sEe;J>Z_<IgIW3u>a4k*{D8+z__<NLOp6y{3za+N}d%Bxd4ynE{jK?Z~aMK!6`-&}SX+~CmrR|gH@bmOOO#RtstbtqR8{@o|RPL85
Ou~~eW<e@heX<+L{07&`$tR7yPuz@kGFdk2Qe-v0SjFWhcSlf`l=0dwARCNOt5}7|M8rVHc{n}nppL|%FWKqw_c7Mh<3#$<v!iw-g+4z@Nk2EiWXgrhK+<}l
<;+7W@bf)fc%XlWGR;2qB5g_g*V2RaCr*bjU<n+!m>4cr7~@fq-E#P>ZMFS7i!F`_ut_syuZLOkfA5lHrux5e1M>IIEwedIdbT*w`=qi?Tv5v6AcQ&v^2ISP
i%~-!6t&*@dX9kvT|OS&bV7OYKvHRx7qd|{FQU;KE|$5pTtk_9166e<)>F-$ghJ?eO-o+uQAk>}b+9`brkmw6(3=+yC{C<*^vu5$#F0Ey>#Q;2DokpbkBwM6
FnU-VWlWyBqfl^kG%j|pmMB*C3E&6n?2-to6VMkN$E@?bu!q}9C*orDFI6f8#jvx{<Z(7&M$hMOHD;b9Jn)djQn_{l4YUZ9F?6^q|K2eeWI%{KKnR?HCJKJ`
Ez(y?6}YM^CEBBKbWd4mn?Y$;c(V~QkSvE<3Lm}6U!YRyuDdo;_)2S9ABb_fB8egiFtM>di5Onshk;h_uTX)}9R(hO#7+~~8(PP5P`Gs)IijG{ETb_(I_}Qm
`yW`yiV=GUgD3qn6VE5OS-@$|zs&9;+`Qgrc8_`sXxfT}De1Fz7I*mjqBt7oERQOPriWruyxD;iIj-dQ^EUb4ca7!JH2h*t3D-%*Lfv$sN7Xbkjw==={%0Tk
DEh0>4kJik@dbaiqN2t!+IK`_R!73A=Z^7XEhD!zn}Iv_yCK1in;^#!ZnPil8yPKN?#L!rdd1)urvOvQ=ZCQk?AruSiLIE0a^Li@W(yRfwjSxx$?j9ap0><*
WfFAZkMH3N`Mh|iz>QVrgIbKx&02O_WGH0~mFMD~AmJ;#C_jsq27_2Vjwz_(nh|1!q9}A6Z!K?Fo5~L^Ch{j(&{hDM6_qO8<Si05JwaF+o4$)7)G`TEDc&s7
H|5uesx_%7h&D@6lR*Ht*RZUU^eHuFk>GR13c0g#<%8%59$b~bALL@Wg5wcg?Nh-j;9+uW)E^2@L}S=kXY^6HO#9<GOHy5|vj)-;P6f$#=Pcp3c{^1?QHRy(
z~P1CgYMY#cGUeeOF`8M&tmrBq5~K*%yK!lRvvZ~qZ`uC+i5uV(X`Ep1`rnBQ{@~i37W&<A^)qQc)?=*tQFzGtG)FU$X7HsmiomWj=JsXrHYbyExZ0?z>#e>
DG^h!a-%$sUY-+<!fH*t&Pq$jv|$c1sjL9{e-tK5Cn-$xVO0vPr(_>L?NSx<H+Fk8I7qdPu#1F$rA{(-`~N`da=ZxbYW47sMNMLk-cGN7GENl{+fXV781KNC
F_+!OQ@}re%Pt)qgh~7kER8rS;cn|cMx7x3iDS)W(!eDm#ogwRMQbzPAh*u!KA5a@W`8YhBUKD0NCIdgWLmx2826xEqbMqeI_G~-Jt)|R9WbbM&;5A5fX*~O
if}PRKH9K5y$Rxi-bH%w?$n-S!T`xDG{Y#tZwc6Fe^f0(f$x!GtE(ENbw6@E6#%jp5{xXqaR&Am_O2(3x|p^*^9ZEJ)+T7iByhSl<7qZxo%j+gCPz2@BO(B_
>^Dds?8u3_(4p@T5UZ)%f=<yQ!n$fSN3Ruf@Q741w)z#EoOl0;K!#TJqm(y-=O;P#!|vN{cMGVm22=M6p=c~tSn)7$nOmT2t*r9x5Bol0&-_>TVtbFv&CAQ5
Te6`R8`S&yfL^xLfHpN=05!=m!w|eo53P5dsZMhH39vj7OC4H06Tm}PUzOMZW3jH`2kM<&Ag+{@{I&RMQx;<+x;{)8Fyz!#c@8G(iEYWy|GaqQ%Jw~Ajp8N-
I{hoVV&!YxS-mk(zwgXfV?f$eE%$05lk2}FYyyuiO!e4B@}8*Ga(q=Vr|=dXrQ8l^RQkh64;<$4ja{o1d@ZC(1#KwSL)wA)(!2_i2<Tz|Fui^j)dvltq(GN=
oLzKAVe)`45K4YL(L)Z`mOHbYP|}5E1R@IV0yo+3tg`ikaJto?zVsXp7&;H&%l3QWRvF^3N`vXF{Ev6wMr22;is6ft4FEC|UeTaiRmCrKTZ4Xf75bx7RtXdR
*N0-WvE@dO)E^+tSboMq0smftEC^=Vj@@2F=|(r*XdLyRh=!MvSZZaPyp;Sxzv}(+NX{SLCPn1Xz3keBxVSko3x@rFi@}<-a<NM@k~IjM(@G0Wis;YjV~1|P
GAYLF%$7pII`iHzGw~0qE|t=Nc#3t`AmhQ%^v5hvNUAzCq<`Qm8M02kDKQ!P47Vvi_PsIpZgHdQw8=3nR%slNv(+9R$NICVs+6_8cSa>+M?bko?6T%$Xa2@X
=n5Gk4!M!)#1w+bZ1`+=012TqF9#gWxzo?_HJP#iv^B~=%>1ZA+P4R|+*>xZ{w7ap)8IRJs<%Eo*sC0tPv4JBaP0@B0GI;Zg;TgXB(!@P9y6}U=in9uvZ9r=
fs4H>jFyf5AB(X)mhh8LwA$nmgcd8LAxDMuX6LZLjA;?9G;oz#?=ts%&*|ogcuaW2nHKSq6Vki-4^@XnZ1#!fhwqY43S?SLa24jONIAA-9W^n`;z5ioYXgi0
alB_xg%$T?{$G`u@LgQ)eb(Xn)$8B^>hXZ;L)LuQ5PWhz9X{U7DtX+=Oti(gmOCgW^B^(s{XHJA$>^tLgrv7Zlt#s7PRM2^9k%e@ONnjHZ4bg3rUy26wUi7A
+_~*-U+(J;WL3Zwa7}K=!zz%r#xl{6!?$<3(NsxH>XFi^2FjZ%)v}CRjQY?xXXmhD;^0&S^ieH~wxti{w~DyUE9lW)b|*vELlca+Y}71g<?xxnyV80wCT2Eg
PR8=iL|P*0kv49z;k|2l-D)JpW`#%N36uH%!%=E$k?EZG^=bdy{c9)ql6ynxKW^5%ze4;f);!to?b8rS0hf!NO4Jc@*!|4>iTiQv8vz$?LVB|L<sqmJ(glHJ
`OTLhcAA7~DrgZ$B{BW5*90GV*)tm|IHhNg<isIKU)VMA$e<zRV}IV$XjZ`O7DbG(XFkkLJa0<a7*xET|9$&`Ez>*B3pji;6Dhzzh?Mgl&p6Z?H<``(eS-V9
cMwb$fmL1&4&RDZW+`b+xRQJ)d#@T@wgZqOn#HIR$i>DXOrZM6-wH6VFh=F4Ko%*~|HpwEE-REqiyWGEq2E)9acei1GnSwy^u|r+(u81V7L0I#Hh$1iz?-mf
>p9%*Xm@SyG%OHsxT4>wr+gd70r?kL*sctiTDv$qoX!<`y(b%X0G?%J?SAqF)4PoborsdUyqHpcw|jWufKis|{6;Hw;y*K3ey;&TiO`-6good>_S#nA3TPAC
JORSqGj4*9xj3kE5fcww@}CIF$gHFV8!Y5;In}H*4pR)wo-GPRr~tk(9y4rZ<>;3Io!E>Y69>+|$Zc+Of86T9{&0y8f%@1V#N$*)5_vGTRsXB`mhgTyKJOJ~
{fH;AN-l3|VaNY8qNU&#so?V@0(JnFfe+gJq0+xgg74We>2O1?SfPs|3nnjV0gcF@?OL{VT;S+FsX`rCN`p}aCf3fEJzYaqaC&DGjbRinl}Y}ZBBMZ8k!*QC
&}ymJ8EFqkd6FqutBptH{GCa9HY-}cI*r^7CJIa+L`Z>rY{&c-17wHjrM~?gTF?nod{_W_z~G3z$l#p5`a0~asKlp)hmikgP#i4XaT`b^URl9wtVpHtZ0p_V
#;v-)z@J>65_!^Yds6dyPiRQ)9~!U&(sRUg?yGZ}K-`!Ai(?(!z={a-OExLWX%!*r0Udff5zO`U1Nzwcl%DZZAiF2z=Kt`2L5YvSHiz0Q^J7rssX_PEF7WYp
zvA{j5di8c>kvtH)ALPLLBrDNif}akiqlp;OjknN+c>t~u7a}*;JgNOqIJUYo4d7L3@e>jSDrx=s}Vr%YW|=F!?!~H{bop;--Yo7+~WyNkm+9&Xcs4H1TbrF
_6*KKe+iS?Llmv4yvb}@I%J7f7@m2uC@Pb*P;muAf_ZA~uG*of>tCX%Bpbl$&m>=r6L)aO$R}PUS5o64qmKR1E6EQX6exlA5@P?YC@aL7<Xdn=cr~vhFrJPF
dJM9#e{C%8r<^e(>LLf{;Djba$mUMO#Yc?Y(Jxjt8iZ*MfJLXG`QVQ(Bo+UKg<vO-jwrd4!z%Lyt?dpas3q8=h?$l4(jr(jt`tn|(LGvJ*R5OO98L`J)>VV(
5)P_riRXM1tYt$kD9B%%qhbrK;2oiPf&V;k8TgxhuUmQ{nkOYIEgC_8JD(+{x;IMAzY?|6<qBcl8L4CK39zS;$c()evZ3cBvcw|9{Vsit7(<r7sb;5|_PQV=
3|fZ>voO#+;td5Wx=C}=hQj#<Vl>dTS-gUbl@EXdk%NJ_NMw6Ct{WjxybR<M9IC~+TCR&vQoBDGJ!8KT`vm#CpdD+)5U-fb5ZhphQ46*~!Rl81n_H=Ay6n4T
jl4#8T|{!{>_B~JD;VN~H8P}y$F3gpF!wjxD|@tvK+}ueaWzsJLk^n3qru4~W5p%L`Bop3!&5LB`-vp#Uc1T&7d|U^i`eC|FJSl8@Uu@!uc6%Ez};^bns6$j
1(CFl;*i-}&$_S8j(JgtXPN{YzH)lq8}H3N?>^&T?ESJh{IiAg8Kf)!P~?ed7gh@cFowSl^ys3Ne923au}&uun3#W;0^sJLk2^T<752P166<o1=rX|Na>t|#
67(`P@ilHJ;%kO}T8<|8VYcw;xV-|6%#7sm0`}X*ElR%K?Qw6$dTuG*7qw)|<rP9(@d7YKh_ZDCa1%5XOcd$P0O+-4Jz{#jL4G1~zT2f6VXZJOly54`XF|FY
@OBTQvK26TksD?YD(u{&wYKSxAUIEmj6$-xMb^(!gHl-vK$<wZOdQX(M-FjlkO@p2_|s7FpZi_zQm}z0C^dF;x4QrCp$Gz_$!!=ln#3}&?O}cc+Tc;w%=2`S
PyX+?pd4A+%$^96-d%}R-!{0ojB;q+07A?@Mub>C&b@={B(AVe^zL+<D`jz`#gcH|K+@D)ethboI`h^bAkKav4-Y_2V6E|Vc!gZ``rz)<!#x~PlV9&S*R4ur
rbr5B@G~JDn3&4vpX@`f+=UscBGNf!vAECV1`+gGOqz~eagL=@i={<<-~ZBK)Drf>2ny)QOXapJ<~{Pdc!b+o_uH3yG|CWHsa%l(ga@i1e9poY%No@Jg`n+(
SJ=u6-pD>LMS8j%&`86vZd)P|t&p~;k>8ha%r_)TO0(Dk+~wY;IZ~Lc7%aoA;?D=>pT6hFs|+}wJm2X=F715rnEnS53fTliRCN<7tXhzq3V(Cu>IU8KBJTd;
9uen?XCs$*6+X4L_i9p{SRj8xlhW-jZ7dbYvw})$-p+Ip0Jzvp6!R^qd`Ap1eS4e)N;GCzN8*gKH4num;zT6ix$h(X?SmR2d|H_IlD!#nQgtp@3wqCH-+IWc
9$oh4fo~Q+VWrWUNIB-Jnr>27=8sXR^SY`Eg-i8QyR|*nv<MbGuV0Hlcwbl8`dLcc3D`42FWvFYm#)@;A--*dI0J;f!4ANeh!xDlY1u{wU`DqgW292vy0kR*
Yjt<PU^!f73WZYWnk<bV+hrBSba=_7t94J9J{w#B9g!IX+vc>A`ZsbOnUo*fh*?rMYOTe8r?8>{b(QXjF0(Fz<~^_?WLlQ2({Ca%RG;L%E8F8S+s54cMtj(d
p6`Vtpn{_6X1FP9nX#Q<0s0(m&EcuV6iVx$YzkAU46+!`11yxwld`19mSDp9OB;7gy-u*DFfrlDbGce_xOZBhe#K|rkD7`Km>Nvf)8da(b%3N~|HjZazQG6u
be5cizK}@3bj6D7q^!EO<Q@l6zzm2DfZ<n4C_BM3W|lng(oF)s1n$Oub%LzysUY04Y+^>NFL#^)3)#Xd)<~Ya901Hhh=X}aF^x1Z3o?$17rx2n;AUcb<_U~h
90;6KwgFfzh-SSkoljQ_izECYcQ2W}LT4Sxsun*9F=33`!oScv7oy=4yZWViGW?5l8UR(z248@o0;PRg4I8{<<UC$hOD6&5l|iV*!F2{kxTJY^kleS0?yqlt
w?~c@`&I`d;LW_q7tkX;Nk+U&vD7zt{fmY67Wq25u0ZC&Z#pcF{j|<Zc@*rd@hTutr+V?81Jc>oECc4FC|t_wUY5A>L^P*uXsTy3(^HvpYp-d~svUDX-`i>3
X19$vegu1gHf$bVv_FCZ)h7-09W;B2e}s_YAdss#U_4*PIIJlNy{UdE<Eyy|x*+hck4BU(rRu|kCT^%+{%;iJbIm~fHhsw1yy;B7()IOQ#n6)B%{E4w)_6Yw
Yj?VZi6>Qg;_=&c(O)^g+F`JrRIxG62UKH3sZO?Cj&oE*s*sne+Q=pnNEoc{4c?BRrtgni9?*4}9}r^t_PG<4pFTRvG_elE$?t%$n{@OzyIy*|^x(b4vYsX}
==oyUa-46E2)caw17&8LVTG_XW3!)B0V<TbPi3Tur7*z|{fMsMdbuElF#CC%K$kun>m_*wf-g4-)2VsQrAk)z?UWil4k(mk;=f69SaMZzS5&wt;Ug>^qh;3E
eXf|RA9go4NXfYJXImX7dbj1!+RTWQJxArl%T3XDNi6|kYoK@Evu^=8fDQ($>f?f|WAAUAGPatm64H5Sf3+qgw%kQ7&ZC?BE{rDB)lv=NoRuZu42AZPxIlzJ
0XVdm!B;vFM#+C;RXWO_?|v$E{TbM_KF}N18=WIUX0Gt2$`76mdqwNq#x2!;D5m}LQy)LX`qRAhB$2%&(aryzL?UKMfZF;hqlsnBH#4miU>VSQH21Qn(e2(Q
Gvwrnxxk-j?gR@ej0R5R9gjuHgYMCt{bNRr5r=fbvEzpU%O2tS-QpQC>J6dX2+A#xQ_u4Knzg@SW(JE!bnE$aeydd8m8Z9qgyUvP8PM9Lc8-t&#VO3suq$z?
=#H!O20<ZhPkk}NKLpudVLU2ReLeIdI%My1=yq-mYTfE%xkj^cjo8deFU}epCt@|2`t;}QxNf9ynf*d3w-5@k()0M!6WmsFQ1}g(P9yTH+kU>_&V+1*i8gp{
<xI(Wd=SaBz|7&V0vUaCxyyX(Z%8#dpSsqv{0g+PBv5~?HeZx5ovUd%PzqBn>AGj=qe|bE1s?RaJ*bPVH{Vz_)Dr6ArCMZ;x~O=91u0i?%N+~Q+5#p>&5NiR
-BaTcD9^!!;{0T6EBmXHoiUVG7jyJb6-*tGM6eB8hgRDi>UfkbMLEcOPzmmpuBj1gKS91w>4)Uh2UrPSm=uj;0s4wISMsJ9t3Oit>O&O2pGn_%;*W;7j`}T+
->(O&#U_29XkRrC{5N<BM&nxhkehw6bygW;11idL(7ZG1WL;VNDf^&xNweK3Bw_qXiTw#469h7`>)?-k@0^{OpODyV{@!si6(Saq4eh_MiKTR4O-H9JFlwnS
gYqzuYeKg;?9hXHY(n`rmc@!8A|RQx2rYi{_`<m!V;zP1;zv5s=jr?-6d1JSlPCKvMzIo4PBI6n@k!wI9!v%fMx<+FXwdCI-_mjzDlh5Oex(w%l#6g*0F!t6
bgg9ZPAq6<L`)<=xKZTD6r_?F-9r);eGLVf({T`v13t##Aq8JCA^VRVET-c#^<!3%wOd?aM4;}qo2U7uQUo0e0uDEj_5}8B6|Whm(=GsV5JTgCx{xOoR{$6!
n(i#hi8a!4)2#6c*qvLJm>Eh~?Wsl$*q&dmTOJf8)gP#|6UAlXp8~t`!x2aMzZ+ufjH*5XX>2Hu-GskOd8Tiq7zgKPVz!#P**>=G0wi5)4r;isuuMmoAgm2h
ubw$hav>Ug+hL<zLXw8=8Amlls(g-~Jug%}q<MSfgf3Ze``SOC)fOL$NvzG$SfO&c@s{!uZa$%_+c7GNZuszc<mEHw4sv|XpGi*@t@~wlw&On?R3O3p&<1w%
U*tB-R}C#Q=5jb?O=&+>dhX|F5CJ<@b1Got^W3iJi}qodG%<2#J(rFj2Y-9YlRP}WKz7oL34w^u?}o=XySv)5K6T7@_CuAjFws*5?$^U`%-e2hRDIKJHlQ`y
;GSe<vIs#EnAo-<%id5e8xN|NL!#s|oV6AKZs)-~25QsKb~zk_mNiHyPSZmb%UD-@(`hUd1gVVkoKQp}2XV__OjzB3uKH4d!H{t)^;$(ZYNr`t{jWA$Rd^C>
yP6|d6C_Tp5~}LgI(MxvId`QF>&y4iCrrZ0R&0N40}<KcACiV%aGv4e0j6YQ4khX>B`!&mE&0z8R|?>rv*Bo_viLe^pG=5fddT}BG4lu2k>b7F>}lfOeC-~0
LKn|tES}%SBn3klEf}#ZqY9QVQ4w)H96WG0Dwm$*)Mg2V>^MJOx^ZQ+K{N2PP|~xn-+%h6ocRVupd5%{)QITu^AV2tr1Q}_WHnmN+eL@=#Wt!x*98RAldAD8
jpA)b?^2*Q_VtdszUt2jNvu=#&h=?1qogOUKwn@DZ34XPVoUc=hvmCQl4t4XE<@`3R1@O@ge172MVGP2(+|h174Q+w<$lHRRI&}W@Q%D?kqZzCGumO>6vy8~
cN%@6xBaftiGuVC`yBpjBB%cK`iC2HosnmCp_^)M!R(Kxe9U=*NjFt=aqVn+nw$Wc6{DvV!g@qX!x9nEV&b_y@MDk#h<#IN!h|pl=|pUsuP-EeMSIi874#dd
&D{mB9@J2JSgg~9Pj028SccGR(Z@}jP8&OSqPsV3en)ST1B_({cwuVx=;o0L_;~ZVN-3{Rggs)p+Se9c38HID`g?wIq6ftcSa12=fzhx%bvj3~5h*ppu2^~C
Eyk8Tt;M}8NCF#D?d;uCDfU57ru@*};Z~?l=l~ca^FE$X_*EafrRRx$t>Gbu7yIPuC!K?XX7?2R@NE=eoh3<HlV1z~o1cx_?#c+h2O86CPPiI+0JT~XM~w-Q
U<1W0v0miR%6HFPe%L84y8!?Vb2~b%XLVF+FT@534lI1<>l?W;`1|#wV^>ltPKb3kosiqBNkK0@ZOe3ka4VJvA08jw>UpUsw`p(Tj~lw_pae%_gLhami~A1m
9{xesT{zFSbgcxr#9%`jkScnj?(M()WV|+q5bwzyYmyH#dY*{E4*Lz;*r>kJ-0UUjb{fZkisIJ!I1J;ee~Fal5!^@y8YLp46&(pXl^aJq_x7aqEcA5>JW)O;
-aJccZk6{y%jrfhm+BQ@p-95!$G^WoP@0D1-j*fn(J95R<b(>IpIQ7(FoAYdjrmB6mAyudVUBU_GW2KyWm4Kv7AHNW%uR@88JoE|jO*?HO1!f#Q*zWGLWW*)
L@}DI-C-Ikii%Z6kZ~rF7+WeToJ$s75+b>lm2C%BUV8i{0g8ZvAAJ_o8o%<qy#?A=+kGH7vSBy0cZ^jbUzcQC<e7`)vKV&&vUUcu8$jp1Ok~~qV&N=*iCJxH
w-!<lx4&$M<5d+o^D@F$2%L{8$uCpN;dAX#y_bm8r^NkVfQIhyuKjudUjCvR&FT0eW-WpG=BPpgK|f`#&yxM(mkZ~m(+G|#V;S%|8Jjul;0Sx&MX&zCuQdV|
w5O^c$g46Dfr*D)aE&&Mp|UAsK@Z^b995$-JSY0%%WMo91T@_s8Hp22S#9qr>rrQwBrLE5dD!$WC9VCJL{`JLLeitOvb=JV!HHdH1zM}%X@kIN6+$W04!~o&
qh$=2ZeJJe%T9f4!>mzAhbhb{4AuX>(|WdLh7s>E+N*_oh;v*qQL3!nnXUN1uL$-{Z;^;Y5Z5d`$M`L7LK;dPjdeAD){12U%4S|A!X7wTA;=a!M>~|W?F1ms
sI@!JNPMN3YAT-%*W=VBTd~`dW@Kq)R}0`1EfesQI3~n;<Yr?hTDK-m9)EMKHYAOLN>IjXfqIt-Gz9a{ORNgA(sDT~8SSzk9mKJdU1q8dU2bli4lL3=#j?ge
bj`L2nk|@5pu3>(EEJu>(4>Xha?_9DVATx_>&x|T+h9cC7UM3M1w3Tvl5tN-?6N-x`CCV)>sDqcKhbPi-D$joEB{PgZ3Md6Jkan>jpv~-bUz?#MEr%$YsJVI
Q-pt&hnHMZ_$rhmzCYF|Nx_f4Fyy&~xL<t~^R_$uC=K(Z=fvG)NOsV!*<3d<3>RjPNEdl8b567OzCj!=HEm|gjBhsdmNAx4RnwsUCX5BG6pr=i96@OK4a>5d
;U+i|y4w8e3qV&zfexH-Fu03g5+@8V$1Yf7fM_B>2my3k3xa`GX}CO;X8O|full00A%ASjT%+da8zJrFauU(Ya8Dg|^59n9?pM+B0H}!q^w`^6FLcBv=K8P%
CyXqm&7{CUWte_lwY5?YqRwc(mofw860h5m4PYkXTS?Us`kw%HQXTQj-O&A9t4MKY1xpyKqJ%^XmQcF>6uP0~Dp1l^sdWf9qw8m>H~<PN9FB&BGr<@c3)Zr~
hq-RERMD+8Fyfp*@H?yl9;UD}Huc+6iLEnw^|`U4{Bf7^ENI2|;m9lhhm!ZMRnggVCpTddxvThc;AGO~_RuXD-Sj~O$@t4QqxC~hHSJ{Oa(NifE?3{Tt06ut
S-m?odTOz#jFkv{Slhzf!)8$4y3${d+%fA_97Z?LS`UtVXZCf~o^n7}j0($=lOqCzke_QzxYR?^0J|P9bMk3zUlTsY5hYCZ_-GQhs{x=Phukm%{F*IQ0BQ9J
v{uu>MIasND^01y2FGM1`&%Dq;x!YhOTO}{*Xg0mYXon>a_I0$9W0~r$pkt)K7yqVH@aB%7^890A6R<>aj%9vYt;3i9&=G8&rtTpQZ%f?kh`X;e)NNV9Mkwz
eKeNiSbJ5`-FaQ2Jh&{JR?^uD%PXC71GYP3aYiJl$J`fkJ1LiD1o#<UZxJ?m0jdzSnjm$VS7J-*1aey{naaC7`r1DakrT(bo@IK->!08*&D`5v9ZtJA6>w7Q
41j%H?fUo-#b7lSW$W#>dI6K^L2s{zL++0!J3^b;oa0z)BSEsDjJtk-j1|;wuR(3;5aJc~dxQ(~L$fx}5f9Knrvy+E;G=$cLtmL(rizy!v<GfSu4fye{un)$
d9U4%Sx75KLhvQ>QkjKuJNXW`j*dwzDJ&n3s~w?B*sJs?=Z(j(RdrawccFV@@_whEj@9)MDbLzv#<d`L{bmrlnhWte5dQPAmz!Vs{FjtCK%dhw=4Dr1)yVdk
Jjj8QV^v$6_Ni|gUILlzbp;5nq6;i-Ud@~N3(45ZwC-BgvuJ+?b=S%-pqcY8-F}40af-{T4)Lr9aAEkcgej-^S@Cr|xl=AmX)?&A1{*#BOoS&$7eEU>Rc#{<
$zJ|tfTs?C@14tS3m8E&9>u4#*%(I0`^kr%rlZ}Pw}u&W=Wh|`4P5CzZp2cI(|@3h?m7f(vQflOR?%ae>qc!kAN8z8<6MG?iYk0*nAavzIFsN(%+zb2mv#}J
9z@DpvuuMMH@3C@{pX)6ECos~2+=hbU{^mH`^jOI|KyCWw|2=G>sQo3+WO$f<Fw$DC%l?T`IyJCdT@ak0T{k=vpr*y_@9UMzbe#boP0HsSbt<?G?<YVZdm-9
tE`w8XM=WY#-%dd)%A5UpRsr$+e%ze0z-v%v2`LL_|+6VqQqh){(){C<deI6(b*FBru}kSvTy+zy57e&0a7R5S^ivW3#eUgb1?1g%pF!(VjV#pQxx?t17VgB
d~*%or?>EWqJ=c22IqEJTakajE~t%7Wq82>w9`^T)z{2Aysjtbb)HEB&x~@<p6}R*Y~hs@y2A$)0`oNwgs<734F}`UL)R4^eEP($uc1>_SV4zf9{alE60kO`
-4n0G@S06cgS66qTu%+&)L2LMcsaGi=K0U+l6qG40tDABg~DeYua2WRBYz?$)1s@iq2Vu@Vb9Q1(}4p2zkaH?DeJgwol#)`(&dY6O&-ypIh#|_#F>Y^6T7GF
jV6Wf3HE4YM;tk`d9wNDrc}T&+#jiDNy|W;k$%Rr@<9$cvSXZyyI<8P${`!YKc^M#30wQ#eiwFY8s{RsaFcrWIt$~I;IHOZ-40I)F^&>kK+I|>Ypta^V%}IO
&i(^VgQc_XPm#fBT+7&>XjQFp4xUd>@*x=<tTF+?p;|XoF5UMKNz(*7-HUHG8I<b$i)y(nb89NA>|?lnTW~X~u&FC{i4jNJlYivDT7mX2SUtag`!0rYPv}t6
#JC`PPf;EI{>s}EKM%o@B4G|wnGhQqNRJqJ*X*_B;rG9Bv2aj+^O!@r8h!o2(p&7$E*80r@-9Ztn^2ETS14F9l-Cf~Rq*3}-06{L5ZVAl@+O)1AD0mSrjcV*
S`AEn@N<`cfd8>*%M9RXtQ8c46Aq^yy5=l0Z6D4d!c*4z3}@vG7B)aOTa+ZecMuy?^D+kG-_Gz_iPaPXnUyU;9D+Xdc)E#-!P<rX%QEJy{!amShP@&PpH48c
9#!soV(fS?RoP?%jrx7)Hfh^zk`o;rMAP5r3**(@Ml1x6n3lMS)DT9};@YFdG-=+!yiy;sa38?$EV$>q^qwm+7e+PuqgIznbYB^LYbJfmQG+t<K|p8HWpNmo
NL9+1mHSuy6js)u{YT(OLAUHY8w}AvFM$m47F0Q=;I3<XQAbeZxeid`Q^}qX#W=Gu?fZm9pKJqmf;%xWZUGcXf}dRo_SK$I>>1<RwpJ=pH(kMd8JkBunjs3i
pUX~A;%d`98Gz(?pIL}l@8llNb5V}X9kzj<=k{d{5F$}bV~7VI%q5(JnB%KzY0^gyzAh{<!yy8GNghi0IDv&bYtk4;-Ci@s(Bd49zkHmRrBZ4T_SM(>JqqWR
m_g=~hSdv$Rjss^90;_T6)77G_o{jsi`n3x31d*rtlOv@+>8NQ#Q+BG=)#nb&OTjv$A<Zo+Ixl38(}^Sk-RF)RE}Z!-7UdYceUrZL5RtqQA)pEq+6MlfmRtF
YIE9y-8EMt3Wk5*QwoiqlSPz}#)=SKHlrW!Z?d?+UGVZ|QS6N{cVDfx7GQc3LmJQhs~<PlAr9{~g3j)n94LGz-b-!g2tyq-J4LIV{<qepi>>LEbXzqjkHoeq
MGwK&-El~4bxGsY*V!ztO+4hc=2}#&kZM78X9<RD){AVy)$4i>L0fWk06L&PUS!3_#MU1@UZOXWdgNTidU9=`&E&>3Qo->=q@%C!hbx;r6<Yf=U57a|KzDGA
h3v&-+<(u>n~(Q))b%YDvaNA7T(dyV2c9|s*F-c<DAi*i9R=sMCfOL^1=yycWm^S(%gV`UWfi-!jfs<rkr#^|c?(1SArvDJUh5+<3D5j;tfro?Y3&rP3<Hwb
=^s#`3w<<k)V`v;3E)FIHQS>fOt7tV<vh~FbHHVt-l+3Cj#pC=!RW~p(V=;EY4Ucqr)87dNc1|Qh^{=MglCR$<xwJ8Jn|*Lk7>MM;|SKuK3q{ru7FR*ogG!;
xUPK&t9_=8nXUN%$~BE+4%oVrsl9Nzw<TQ5E0nK8nxE3-KJg{IBfDWLG%2ZByuq|+Ru{@yNf}V-7Q9Hwd|V6z1D`ZIB%eircVL}DRlKMM$0mt@Kke;+=BmyF
vB00~Hlv?=KOnXoB}vxP+ziUG-)NvFWpBkKMXrakYoSN(E<28YJ)d(rN#{Y}u2Ch{yvB6MljP467I+{MCRRqf7ptnXpM-g-95WN9M22KpJ4E9jawgQ8I45vE
eh~DwJz93)qXVb>?3=M4l2(w#O!f&WwBdRQUp;iNk2PVZ(mK!^_&XA1ng0G*MbGU2+L}(BM5J>}!;n3QS1j?41~H<!W)u-*;o@!nTK5-d?eQRNl|mQP9?M{f
o$$ON)0qk3Eu*p@aSzhTHlN4Zp0q_CXIGqtHk<CNADv^b)hkfoe=l@@#ZQXu$^tw9By{nG;WL0bPJebNqSJwmYbpB^RbZansWR?4hMmE8MFMeA9N|X!zrR#4
D#JLe(<y1lmgXF}=YVdW8`X|+I#JN<4z_|$Q=6;CWWsFS*VteKIw{P~1DnHFfvv$F(4TeV>f+HLo=h>)y<r`*BMzC_BZ#G{O({q=LqywY2agGw*42sZvI(<^
9(V8ik7ld$WL1n0Eh{R0Pr*jM_M#^gjmP_uKo5$s<dz`Vlg~I+RNYQ>dL1Z@#&S?Zr&8SSsOuND)Q(r=4#F^|3I$r0?50b;Ik=iZ&>fY`pyg2faZl8v5LI|M
te?ywuGaw+IVc_CmtT-H;jwp@rjc~0_i2VDO=N*(w3BKBxU8UApxi$>maiG`Hm4>M-CSyS_^l|KJ|^^nxE)rn`cN-aYzI58VjhXdf{(l?fF<6QjS*5Fqxcag
P=3gc(2B@F%NmT+E){TkWN=g@4Yp)-ye3#j=lUdI<iC|G1#WbD!fq_Sl?u5FC#8K@a^)Jntl=HN8KpYw^(5(kHj68T@<!nV#+sv7<PY5X?LIljMYc|LTJ3jQ
B=aubcJDVg_cyZJySP6XebBnF1D1UY+1i_VWP0KvLC{~?$x}+TR$$`JVWQbB%~>pn+4?uJZ_|=<w}sUttrmaH=ZXxx+yiY>6d6#A=JLQ8BigjjOzw<R3^4b_
Tfwf5>x=XWzjd0-UMsFWqLP()99u<6QDsc0Bp^19wczp&OckrejWj_k-xM>zs0Bin!HNirq%suhB`oDZ)saB|wdC-$w2JTpg}3tXNFZ-j6TqnFm#@p56e#l{
FKMjK<~K)>2!`;w?$qQlPu0n0>#kj^D8b!!KM3w2b2C}$o2_Jm$+n4-eNtx1sfln<Xy^cd)|x7-d;bnEi=06Xx8jlfryiPmW9*VeyJpK39Ywcvqxo~2jM61v
mrx}_+NJ5cTv6%T5~w_GZ-xQILtU0p*EubX6XVFR0M+QdkNS44U<LR#SsTgs(0L1j6ov?6);svGrl1sGU`B5fyg8f<pAnVtN3+7T?KgMVRBYT@6sWiu4nK62
-gzh{wmrW+N&&s4C~eekWi$Y9axa=gO|lHJ(Huxot@J73=4f+~F?L8S`PIhXq0S*Wa9C!-d1&hW$@UFxBQB=0FhG?>YFV4#Ju|=xv$IQmm=PPAyo0kWt+lzN
Ht1qDiOp%1coSpebP-ZnHz7*6a@Cv!UO~5{ti5ZNV0l_<>prW08YO2{39XV~Wr8$#=VF%Mcv0TM!(O~p2Plr92ww^|(hJp<I!M7l!5ebIfc$QWE~%O*k%9zB
1i1n~jqq|d5Z$y}|B-dPenXFiGXs@SNt|{rY9u>TvtLlmJtUhZd~sjvRtl8VZ3+FzkKe6(9%>RbB<B|g;4fG<-RQ5<;5v9j3^*Q6&Z?XXYl@oPLEWM`)>7li
0)$TZ@#CH~=qoM3zan`E$--6=F4h4w*zL^I!|I6LKDG^q9HZmmE0x{1`EfKIPR=aXvih%9*8Lc7tbHDv0h)W%<!?|`cZp{MDBs_$hVUkn&(HQZN}}l&zP(dJ
!!-S{QmLN<#rq2Kt_32a8LCiN$7U9>GDSqSPq-8EnP&>Xk40XG(GKW0W}6tr#r;7)B~A$}bqXX`3hG<2pHLVb0HYXL3!A+RQUU+xka1+40CY<1jP|zk@rqTN
r#bz#l>9hmkKF74wvXNU<7Pb1cf=r&^9j*+26GbpRZ~V7;W3W0t!1_!iTK}TiHO@(2U#@K4>P`|1?XQt%hq+`=Ea{Eg5FUOBPT}J+L$vEbz1fhIM}#toeT&e
h6DXsHUa;ikhl=VEy+-1I}>^8upT9%k0bkcDb+>myqOlmU`e8SlneJ4D%ma0(3-UcB8Ufl4{haV5mx{Lmixu`BddsDt*cv#fDk8M-P#cJ`)k3+d~-}U_S5n;
C60cs;?4Az<d0Y@S|yVKNU!qQ%uZL{-(KAl2XD=!9dMX{+if0aljr6g{&x|45eX8R5=N?OfJXO0)~`4^o$q1cec@RT(|=3@bcWUBwqK4xc!0e+3b|1t*GQnX
Xu2r9odxF^k$ca?00000Y}Q&Q>wrI#00E1-0si>`u5-#*vBYQl0ssI200dcD
"""

PATCH_PARAMETERS = {'square': '6523/10000',
 'dimer': '1',
 'h': '1/20',
 'gap': '276/32753',
 'pauli_denominator': 15728640000,
 'overlap_denominator': 62914560000,
 'overlap_sha': 'baf3198d96b16c7b1ee65651e27ac2bf7efbdf4e33c87c0337123d137d9dbfc1',
 'ranks': (236, 236, 236, 236, 236, 236, 236, 236),
 'padding': '1/131072',
 'bits': 44,
 'iterations': 13,
 'oversample': 125,
 'inverse_shift': 0.0009,
 'max_columns': 150000,
 'local_cushion': '1/2097152',
 'schur_cushion': '1/1048576',
 'precision': 15,
 'width': 12,
 'seeds': 627,
 'seed_width': 35,
 'seed_sha': '5ba0a47bab8a3091be50a648d5fc64cc94b1c0304cde6453e47adfe1766e20d5',
 'cap': '1',
 'grid': 15,
 'planes': 12,
 'count': 21332,
 'digest': '1a750240aa6d309f48d3559ddabc0072c16b231c8b31f6d514d337800666b8e2',
 'takes': {0: (0, 25, 0, 33, 0, 33, 0, 24),
           1: (30, 0, 25, 0, 28, 0, 32, 0),
           2: (0, 27, 0, 32, 0, 29, 0, 27),
           3: (31, 0, 25, 0, 29, 0, 30, 0),
           4: (0, 14, 0, 15, 0, 15, 0, 14),
           5: (2, 0, 1, 0, 2, 0, 2, 0),
           6: (0, 1, 0, 0, 0, 0, 0, 0)}}

PAULI_DATA = """
{Wp48S^xk9=GL@E0stWa761SMbT8$j;2<RoA6)<dZxUL_>mTw;$h-e@vb1FYNo|hwMlG`96Gr5%mdXv7U953=CvAZ{syCjrCteT@PLxycbyA+zh;}XGFlP8i
&Q|yiMpTWu`+W>qdlRuW1F*2U*n7S0QnlxPxNSZ~(Tlbdx3CK202K)R6M38uAH(}R#kb*Aq>t=BJzWMj-I(j(kVAXYz%I0jk%i%a(H{8}AVDxeQgQ0Kic3Sh
ZBTk6QbTRVf>C?~B&r7-8BWyhJ7TuCU`Q^2zW>q?a=lP;<|D&RAe)aXQE>X+@(grkIllF42b!`dTL0BCk)C1CL?iziA{uXfa*L(jiS4GF@UZ5=M9DALBo<EY
m$593EUzHU>Hx}2SrxPpQ*RqMS^@wmcTr`hxL?jQSq&E&sTy0_+iZb4oUrC{b}N;T=;@rW`6cFO2t;=S_<x!;?=_h<{(Q^kI5i|6PpglUomA$&d&dbYU~1%!
%|)Q+cU7u>g!PRJ_WcC&C%Lw~5KbAA;CY&B_)?!EPyF~Jp`^tAr@i+%RUa{v^C_V;Q*%A5M%En+NhP}+Lc>M_zs#uAEIU<XSK33%8ito}-I!I6+Kut9u(Ta5
*4gh<eM&l~a&CxkVcuj%bYg)Z(8XqN1|gYdWS%)K;`~_#?FVeXP+jTc+%A;m5XkN3bv4oC@!k*cS2+3<V(XJ+;h=$Ezv6Y@xw^Is{Q2pZ2dc#P=3D7t<#YS5
B%p^qD~@R@Sw!f-u5)qEgs2W(@$j-5x*lrdm>icADqo^p_#?#ElVM_xuyTNqDP5!?!CdVH3Gnmxujo_8;!oMcqtF}bHLwNlAQ11TLS~Y{eVDh2q5|N8g@yf>
;W=buU4plgviO=Y8A!-u;Mo}=(9>0ey|M(aTo<v%1N4Ep`jDWa4Q`SD|A5fWwB3sD&)+#5Ww8wuckbE|4}o>D^iYDPFA$zgc>k~sz@nYq8N>S-m=oo;?;AK8
p*PL3@OX`7iYA_;i093?sGcDDv2Ht7ka5|;pT0*fIfo@sb`y=gl^IVG{&JEioZ*~kU{l1Jd!UH~9TKS5(BDPUoTBk5u}?76a8#B^dO#cD8|&#3o7T4G?DV!1
c^{^W6!umAGfhc$DiCo^y<47SICdOJH<o9@&^<L0^?JCVr1f^nF5MC5)M0T6xBQRM-dluz4Qp+iH;#QubbeS_1=O&tIgXxk!bb+?&X2RgBT+t;wew__ARSaP
0&ewd0er#mT%k*w*48>Ecj$+fH37)oU;}s%)XYCi51F?bJZ6qeb}$_D03DG|`U8x-7a>Xk>>an1(bW-OKEu1$N0)(!^{DjTv{SXYtiZ9U#Oebw@6~0gI|3_8
1Q<YYC4(fBm3d~n@ZCKg7o!nn%B-B_OfI@_zj4W#5z%eulg71OfcIybQQ$cDi(Uxqmi3(KI#vgwkQ%&&Jv3l;?t1Qo-lnT3<RL+zTB>b+7tuHij2CTEhQD^a
Xi89a>y9GkXkHYq?$$;ox@g~`o>7l`-q1T%nWg%E0XEUnemgfuH6lQx$e&rejc#{cmQe>-wIYS?;B=3K)BgsjuNvTJ1?ql^EBe$u0?>a@_43LrE7S)wt&Ibg
JI8Y^-062qPpA;*0Nbv<zt?r?YSVlpBC<PFeIWJCqDkMGCV7@Z*jgiD6;%UX;#3(w^NqjQj`xJCl?WizwWc@7?-_Udr;XUA(3UfkMbLe<i*~<GX{8vZzO=p5
au=Ha>|<vrc0fOYkYbgr;By%1j3vmKy^z?Z%z%ap-rVs2R6)CaoMo$TDcR6@!~q}E(o+p-9sTi%L-m*>$YS51xN6QV1}_0iC?C<a*iQbWJ(3YW)h)WnMQYAZ
J|jZ)k#Ju@bMH}?XgwhGDR`1L2(yCnMD0&4U%=?bM=rL1=$9O|E^G|-NX+{0yVd~(J{=LH(qp9B;K3kTv%7zFxFA{g;h?8q-t>_zBZU1|=&H*w9d^ykHLf^Y
@Fy0^dNPB4Kq*|-Gv<n>BBP-=i_3%SRVT_g$xt_(6)8bx*6^|vd=Vsp@b3*q?zPVA!3}xF$ZrYtNxx~fcZeO(bPuqA{M=}T@JUw|<s@)WdzI=_&+N5bjPvXl
z`*KNr;#hBHjp30P_X>!)(le<8@G8e4WlVsy+6sQMn-=Ae>ac?m!$|Ncj7J4$`2^=l#UPfv2{os+*p`!n23`J(-U3tt-7WJM?q(V-<SkrTd&gGFf$o4J0b1j
4An)wmkw7H^nO*XP_7k$9O06R)r3^7VMO%2*uB4~TxOe`?M{IRO2NZ@c;h;QvL3}s$8AOtIittq7`TnY&WSj3R%Xm4=VdpAt1TtwlNU;~fZ0qP;F3}98w&lS
$5yqd`H2xB6Vji=-YFcf5nIVhAKc7+_P4vSnX+?EBFBF?M~Bb>DMmI(SoT(TZQIyV8}fo$Rw%eF@HHE9t16+!VaGh%re8Sm9J|_5Pp0}fj~Ri>jeH{+Y%g=x
9D06VGN3)9g!up+znW5ilP`mNfs~A)^NE+UyN<14ainhcl6iMurhCBaI5|2pGWAM-)Tt1WHChvim=ES_>%c932VRSrYjPA~Bpcyj;5H*N4s~^%#~YBBLB%Dw
7r@3qGexk)U!7P*K`|71lka08U;vI|KwWhPnQEn64AtOu>iX%!=RC~*S97WnmmUcx_{WMqP5XgXs`4;~%T5wsTkdjJ3E?^@$$(LyvAtkZHe@MUFDtQw`k{_c
3X_QOr@ZH)lN44%|F+(!r5`D=_3aS^5GEXKooHc+_Yo!vd(3Dh82%}Ie2$JJJib9?qy&uRYt6)J^)Np+EWZYsH_5`h@s<gcq#6w-vKgF-H;Y(`SVk!zuQSd1
J#dqlt3%dl*;I#y^a}wRXW#A@Ady8R0TXGWNb-l1hJUJ(!p&c0B;b{JALUyY`f!S-(1k#mIVA+S+YdE-+DqunaBarR<J3t}2x2RXg>t&Q&i_zg*5?@AI>8&<
$v)XDN2~-WVNuGUXO%a@vvE=j(VzJa*mmmRwIC!@o~6&ryC^%~tjht`Ask#G+okt<7Tb|_GvQ!HS8Hs%S($qyV$VPDNy}+ZFx2PGe&~bJKqS>#XA=KT^!Lcg
aGyS|bTGsbqX5kmdf~@1(mJ|_;FWdTKnB`_W~sT+3#P7Q^!OZR!||T8QA&%4NDA9?1w2kulNDG9J474}Nih?Qe2<cYxU=9vN|ak+cJ@5eSUiav*)>^gB-VwR
8Y^TwxC&%CUE-qH#Q5^7s+Cv}9})O!<ib^y1e(yczB}fC4+!#L*+{f_(iOs5{vLnjtnm3?rKw|Rq<o(b6nKPUGz5X0!LyOcK@x&7tD;g1J!?ZHCXNyG2gv{#
zOwI8MSI%|B3W=<a!I3}2pj)|;+?9*(y=G@1I<0+&)rys(Q6R_Z%UDv|49utrB}{%kvUTKT8pGb*WP?qXI+AH{0JW|7VDQ6S<ti&R;FkMLlM9jldULRPcq<Z
nEO1{oYvCO5m4fr3)x7{zCB9&Zbko||4b;t5{}F$v4LtC38s`bxzfLGcbeMn$g=51>L2RuNSM3zRm18S_eSV_D~yJog32BS7#>f&%Z@Z#_3=oRE7EKi{~K`5
c0-qbYNBbv36>+nEec(d*k7l`IIhC9i>RFH`@H@RtkL24jZ%B=V^J%M75uO~^npKM1GYv9-RgyJHwq2$(^NV^2;U<Y%hx_z59!E3_|KVUL%Haeq~(<Dg5?I?
9|cCCgSxF4*z1oNAYI>_elSzYCTFwRAsjRz`~rV{1p7BJDUJe;2%o9YqK;R(m4ebRGVQSx^0L%J>SYhWWX@OjFejlL%CB$vR=x?0noagL*lvJbFDb2sl+0f&
l&lk--YtpY@~nOIwdUM0k7?sl;matkL7GU~<gq)aqqAzl#l{bDC2S~0Mt0)_1{!4xmy#568^pHUTYoZ3xiXO-L~iVeOUL!5yr#Sh3lXv~pFqIg6onW@s#Os*
9nl~Hl0Pg{R>2r+2LW+qie9p>c))CZ!ztr)M(Jk!VmV!(6BExsf1tjosVt6rt{*Y@Sw72Up$^hmKsW#Z@C+tvnuh%A00Fxgra%AyF(6X=vBYQl0ssI200dcD
"""

OVERLAP_DATA = """
{Wp48S^xk9=GL@E0stWa761SMbT8$j;WF;fP+b5v1efciTBfJM4(8D?xdjzKP<kWUXoqwc&AKMiUTcc(=~D~dZftU^-s338t>yhrzJEG^y_eEsc0mXHN|h>4
-8h`|KQK_fRztlh1;?;XofM<hpmp4uk9(B?OnG7<+!sk4S4Khb!Fl*li*7#yk89c0p`DS;_NUN~XO#TBp0H?fg7ehkz@(3>mR{t?;_FEq@~Q;~n9tsGS+EK@
F>y^=0LOm}OKCnI<Yv*bh3y+%Z^XYHd0r<My|DWfs7+y(w`~`zUgoSX0ib!z>Ckwo_b0kj6Bs)#y$!+pc{gxsFTK$Xa(+TNv2WA|T3>*%-(Z1x{z@%4%n7<@
KGrBvQ*sbZ+OK+J?B3OXr3@<*j77{kpFMiI1%h|=dZxZ80QFpOoR7(6dEJ?ahrKAhcgAokb1_;n^`kxv2zZ?eZPNgD#?NelMa&6ts94)+?%^b~E??lF6Fe9(
&A6uew)TsC2u~vliY{x2hW-#(4S)Us%l%K?RP>)z%>{=tcCwWrGBs5Owv#36VrB<2mMa^tz3G0g2Z``_*qvP)ly!=GAyB_<gwg!sRGzes0j&V3G0YMxX%7OF
4$^Z?ZA@|=okaaB7u^c!;l+QY6<-v)uk}I^$ZhpjjD5Yv;qYwP!PfNuwj|ZcEuVgTkkr22{H|l3+M0>+S0PH)Jfk##jP!HvGj#PaWhd=3A0`|xoZ&(M{Q7v%
>W@gfHb&9nSLH>*J-ifVfwWFS@LT3&+o)G-KvM5Niw~TxKBzVlTXi*)Ebw8)NhenU?>0lzZb`3zmTYMs(ET9Wh!$PeCx*D$r6`yO>5uRV|54RpNO>=s+ONNC
K2+Z-E*HVX<z|3Or;+LKy)${Y90bmw)2Z@pi5nHTKm(D#Kc%|+enA|W0IoXm-BJFzB@CAv+6m5UXc~EMyDzR9#Q)J5b`aQuJuib`1QeZeV4c+CgRinrW8h_Z
TfeXmPQ$s=*K<>KzBg$;xyLbIL$5-IcbU4ak>3O}G&Vt(60-R$n;SPM93}y~a`tmz((X>B6j8E7L&ouCo6Eq3J_(MqHyxXGXytte<!iLm5qo`oeOFPoBGg@=
qE48KP8R|-Q|j5#L+J*X&(u7ZRH1^}kR3n$fYK_{de|#Pk;ojVoF^jMpama_CDEx__BVE3TVjbx%F?g)(EASK5;}WH4&O-&T!bI&-Z*xu_hpFAv^;@=D4O8(
$T25*s3__K*lg+q#jTADuKCDLb^~@nS`Djid)<?8^d<n&HzX_xpy}Q>=MgR5)?e?mR++XQCOWg{mt_%Qhq!FzEZZ~a!<mVK?V9JV=TQ5vF8tbD9`>sf&dQ+M
3zd_vjR1=x?eX_M1{QWZu~1mSc1j~G1)As65&rVzbF$U5Ty}*Sx53>8<5){428^dbrGiXEsDs7CzR!St&J@XgC>&Uq6YYKjL;}X;f$-Z{qT8>Wvy2ltz;ynk
L=f}_R(9J`%>y1VPfge%I`gO^quJfbE3=-U=CzlHgOO#=7~PH_9QBOOVAl^-7{#LbE5}MwjzePBk27M^&Fk~}%*{VhNsLPhN$CPX+7x_`zNZw@HP*ST+IKHg
<(4n{ze7<N)ei|KTOL^YCg74yHh{S<nZTB^df505A@XfE?jt+tj8Y!Zs`BA|(acz#vWv=jf$KBnoS4Ee5P!C`+*jap?UspKy}>+?7caj1tLE)U2{|&GQCAGS
IHL(~psLQ&@InvkZw84nvzA=;Cv!Bd)lm>h-M8`H14dxtv`5wZtlDVw;8&U(Q(H%mU5Fv4tA$^uj7k7cI4$^Js08J5h-qk|7MVMht8Cg4ZZfOk0QpFfe2~D1
zu{q=!%lDX+2yyDiZc<o#-XdHPzMGPuC>X4w~u99_1UV%Ugn~wZ&`>9`m7bAsq5ig+PvkOcKME}YuL{7z^-d<A5a5z7JKDjacoUnS1<NwO9^W`K3#vB7ab7h
bu`*|D}ZyzUL@NUP~cRNsLi`t0eAD!87&I~>Jq-~7;-^csh-Fi035MxDj|!0!Z#<&3l(}hk`n)P;|7oo;VLaJN*G9dCI@!mYCkh=kx`tJ2LTvKd-~g~6LCt?
@T73Rk=nm=Ce8g<({2H|s`0mnO38vFT$vV<aSS><!smketL#9an4ezmGP!I%Ey<7UQC8#R|C-OgDPVPoy4V?pc9B;{_`?a|A>@ImT{a?T+Mp0qaJgACZ6-(v
E~CW%54eZ26*l3<))F+kY~sC0h+bt9oa12P_u6%Phwrxq<QvncY<8*E9<Fs70~Kq2DaKleUq6&lM*GE)Nl{4)B*0SdmzIqGzt|tPs;Cv;)24X-wWr84n2%%`
8;NL<kAXL&+Sz<2W{O4Z6$<Lvj^GwBH94+1qikHLkNMhqFek}}vito9Bw@UMRK)m?rhGnh{LnzCKR`q){hp9u<)6zc-3&Vpi0aSWUKxHk%BvaVWo+dW=7ei}
KaeN^xh*R2v;11gEi*3BCsWstQ!G~E@<@Z#jH%>iyhL{kg!gJRm#EtK^af_N-bch&-L(6TXHr*pb3x8ISOl%|$j=D-tZ`UeE1V3J8M4@i3QCPaPHfQPXZ=q3
3=n7jCQ?o%`rxBkCj}}jpR%F8L0`}@pQm7yJu*Z2>*JQ`mNpIWX8$i6l+9`)Fm2ON3D*X7g8zt-Z#YaccK|qb@EM}NL#0?sLsD*nfZL1ebYgVzYaE^27voo;
W&uw@)?miq-xC$~@-8_9hKU|%p*-<~THA8f^#&o2Imhu*i~NUSmB|t}zZVW0a7?D|hMxkq27D!RUTR{w8(HbJ+Y|f1RXNq~0lyBfj?<+m461t*n>ou4&C)A>
#)>;^9;T6H?Dw2@)FB1J><+<>M@d1h(-BCVR5BNJHxn^bm}v6#Az*ccA`h=xc7HCAf}7HejW5kG{y@2Or!6nI(m5m$Lo<0);(d7C*(Y&ueU|(2lYFeg2eYo6
dxXB5K{2mozhA($653DUe=a~16$9oe_M6mn_2#&5L<l2II^QNxguyw>*9@^p7Y_b+`;Cqpzxb-IJb1Adnb#7Nq0T`mfP;3x+`1E!0l%S^v=oL%hi~|jwI{IU
%w;)HE1Rd`wzN<1e`tR+F>JM<w?zu#pZfh$f{0TSMw29xYN*SP4BGz!h8(=|7H4kOEeJorFh`PO6vo|W3>>KfIW4Q4qt=ZRJ_ApbFMSoyADk{;yBhZbOkxo0
IuJbhicKZu;@N8XGgH?{tCBqh-{PhTQR#ORq4|@W(8@^?H`o^W__i#(+K8B!2*Qfs)ySfGVK)i1ULRl@u5A=B?ol*Q{#|**+7zkKnP^vYOQ+~KJQ4;Vf@cy&
3PKJX-mF?5vR9tK#@njC_%Q@wY@DKqJrcsZ`=&I3^tg4NjX}j7d!a8qbS+`zNZ?mBZ(xwo4J&S!fVAxRqTG_NkSlVI_Au;{xm)w)%&c^etRtrcc73miWoEJ6
(=cS9Np)oW4SG)jYTo9I>6{u=oq)?<agPu(T~jpmkhj9oFpSm!b-s~EFb2#;+$aZOf4;9H%F^h?lN4zOx0Qx_sX7z^q#473U_0DGB{2ET&L(Bh-nvO#2}%2K
+1;<PkgGI=f!+rfE~;S?k+EW+GY`dM>gTq7K3SMt$?Ev#SmLkeh7EydL8*hkr~ltcJADWHyRi~D_4sL@bFM?^*KKJCoSBJzcy{2yG+CKJGi&2$e&mH<S8Q=$
b=RYU1C}8RU9))X`nI$VafUWs$Y~V(UiAs-eEc>M6l(rfDN-j(CIwh-S=(*HmC#V+t4zzIJ>BG2I~*5B{5P1FDaP~lg0)&xL>$FGlzGt1UDoGCyAe52I@bFR
I}=&h`e_hTo?9A91^2nDauIPNx0sjF0tCI&SBhVhLPx48^q$~Anp7y}ahj7s7?gJGre}Z?-Zt;zB5DaP>OUT9HrsDdDp8zT0Y$;JT@p~hMX|Yj)AF4q)Q{{h
PZyH4#)W(INy=pZ>pU6(f~DlZ6+OHd;Sx(#h<8GJrw$SiYBvtS@IF!MmLaWKRQ26^?r1M+zf#(z{ZLk)47($aE3~krx&wfO|CD2BL?Xq6d)wI6pz`7G*5LW}
=l}~LB*z2xABZ7}l#p)FPhp(w;mK|vxZl?{fasK=@j7?KkTKsSt5Vgf-59#yvutbo?Zj_ttp7#@rJEk}g}iX)TjTRL{x<>_^?i$u&hKCe21o2MojbGejH7~5
XSM|LG#aca<2xk;vP@KSP@3W?h^z{67;ayn3&$Z7>M3+0;RY<{hEdD02MU_W;@@$<gw&XQUQhytFNy?y>UbKF;Q5A(2fPeaQnrT0Un$f*tOGjr0)w3|!g^KK
!<I=TM^)&1Jcwc=H4;}J#oQFjnY&uMvHNO;PnJuzy$syzl1V6p-!*y(?XfsQt&)0M#XuqneAZK;jrnstAygz*CqC6rd8JR`Z4y^<mz#6Q&vgPr2vkdoeVQa&
{}*eF@(yS$>6le`FIu{`BSvV;h_SmGDLU;?z4_v6U{zP@_pb`s&C`)$se_T>So%f~_9;M~;@Uc~Y6m6e87w6>T~)Jk2cMNhq;;R|UH4CJm`p=V?(a@wY{c5Z
m7UvPaV<|SGW>MYW#_hLHWYTckc%FK5EeJd2!PpQtSOfiUel(6h%^t{t(+kuAQtM1SZpx02a1ObFM2c^SyQj3wSBzVpP+=^*jm1M(&E3S8BQLyf_3xNgjYlD
0_TDZ9P<M&;^1P{CjDJeAC~9Uq=Q|q{86oVuQdt*+x~RE-(($q;5f(w@B$Je<+NwkjW75gcY+_^Xu*pw+_HvoKE|!;MJ~25KsnvkU<{Dly)yWD#V)mi-fC=g
Zu^)3PCd1#aPgsb=^rB=Cl$*Nr#g&M$${{b_b!(b>CJi`i>2p%@eYfj+LY8fx1mxyF9Z|9b*Q9Vlrh|}!pb`@4KgLQIl+s`HuxBiyy^F5i*=2tcCBIAcup}M
9>%F3&QSO=30yMdw@y;t0ovnF`1%5LgfvAVla_dkqAhGNDA_`TDaT6%7#F2qIn2&+-Hy2Jab6J-JaLPeMu>k)l-9!o<9nVZho@bYO$@NF529yN*!{y|32Ht}
B;NPuj4xNkN(Zk3dgpdJaw8vfS4+cdZGCyvK#d$%?)0Q&UU&)6k0&}@pyqY}UmMLRpUH@spVG*zJ+}Dxqvv1u?DM2ll3<jOG*YBN#MzBab>JjsntqZlQb%Y^
v|E{iF+uIbcNG3@N<AGhjx@R<$#~&(8-i}M=mg@+H}UPf48Jt$`)bErf?5K{-|oH``F$&p7?7M0+St+CeY0gqi4H{0XIh0!&+IWG&R8~tI7(gci=BQgi4>X4
6%wkEtr8lnH-GL^*bKSHRTWz80KYTwnmtbXkT(RiOsJ$F-wHc%G^_^zS)meoUR<>f<zEhkDGN>91V%v&Yh0d;SE99lX60yd_7h-sBL%YNakRD-Ojdw;uDxCQ
VV@G-y8ToFqi7rfH1Qr=q1pnVUz6J@sIPOIRgn1UD8brV76WHs#HU5|vCr6i9$eq6>1v>qB=%jbv$Txv=auvo=^?@yHu3ZaGIiMG@;v!I^!G`V98=Axor7Cp
OlyV{QF1EM&kT}k^2=6)%pC#W)lspx4Z%X3Ez9T6GF3lR^1Jf}rgisrc!=iN33_;gnH<5?2^3&;3H;Kp^`+(;1=r`UKmi8%6W96_IO%-l={i;cf{A^PM6$lH
ki?hziq2I+IfSy14qflPV?QsZ=xy)J{3Ad7Yl31Vi$<`qyDeC)=?oHc{xZTU-LCmK>#i%|kt*TZR7XX_3>oCWOOW?U<d8;ZEceYM8h`-NJQ(bl$HOiN;K7}x
qY2qp%e$dP@PZ*TG+2muVcf0g*)h9<FLhbr%bH9zm$6pbzKU`wMpa=_SlTaw6zY7{TsvjptZ!d^!B}C2I0r(WuV=&=T|5}gy96pFTB<bG%lhaEQ6r?fa$EC(
sNZz+3|8<a)VNe#wN_qm34<!LTni;wYO!kaNZWU|$kl2qK1ld<;D}8D@&=v<Es;yZnJN}fJF;FI`Oze-3%k%HGb}@l%_#a}H7HSk;X6XUlRbU|;i1e~aNE%w
vPYJz)K_JhbqHJSDRSB+h>WOee&00zdQ}n(S+{J%j6I<iU(#<Gz->p|DIsed`*O&9%FZ@!io>$i_e*9U^OzBwv;vk_m-qySfzU3lt*@v%I_%RandPg?G3C8v
T2?&Fnox$%3p*%t&GH2J$XVEN)GVPZAo1b#0xbZ$@Jo)%6C{XpHKmUV@cBHpa+OcV?+h<?<sYjW5*!>@@Z%-LpD#`VxGlJPD`7thpbl~S@aP=5PYRY3mGx)K
GEOuT-Cro`Ib+qc#62#4Lq!{gs0|2J5cEiI;08(7TWf?|lUCLl4qC!PxtwB8@4;-t4y|5{i)UKE{pI{yKAk))7A??>Q8D)%`fVU5NgHY)jSglcfUlY?_@dv8
6?m}w-ydhSztMk1qd3z?b+Bnq#C^Y_hPnhv9rZD8OM%BlDJ3J*^uvZ3<1SUK$}-{YC=0Y80B~W1sUZM^DihW&E)tRQLja5KzGyZn8*=zntIu_ZLMNn29z1%P
!Z+d`nQZG@YWe<Xe<1eHZe`Sh_JOrPq&+FZC$!KBb>G`6Hjb4$wC{GDPyswMtO6r%apJh|1idaVDAAj>U3<tsKP|64f#k+iT(P)hH&>Fw8Dy>jS%a{^_+Rn{
aH`_U=i$mun(pNhfOrP3bA}6cexM-9XLHJVPW<53d|mPg(~5|9!c!V(mWg4=giG{%vPISBv+9BClJ?Vx#Vt+*%?6Ri9Hp!XbI2kVSg9=Gh;J)LL%8j?m~m1d
gV^<OO4yE`*9_$D6df=JJY}!DvGPuT$^B@PG$Ck=JintXfp?cMDD<h|=)Xn+ft%%D%NQ-lun?;gywTJe+=dunn$10bQcGZvUXKPcuqEJn{V_XFW)#9YbYRl&
%DRY>s0~IN1Fw%F`S|Wyok9-<20m#4`==wi>=es3BM%1@vRCdibE%!AF|i6{<;7yO$mWb~lmUX;@KNBwRQ~jFPs(M!0Q>>sCewlm&4@d$ff5Li5gV(MOQNLP
+GZi`LE5cYYE8MO=ZL{%KV@Z7DGy>Kwgb|TFKYDY5F*gzn6ic>fIB_kfA$tB9HKV+2k`lA`!m!?q_gIN^=L1Y)t1{WyOyW4#Jw~r{f4%QwB#pw4`XqXZCyV4
yl^vKdyE1k;*nH;Sx{Ms&sU$}lT?YI1#1=@Akreb@_Mn=wMLV0JMWX=YhGKzhUBf<x!Qe)y~@q_FZATF&)n%g<%><wMM90dyYqyIny2V~$g~yJ6nOfQVa3F-
!Fwx?+*&W7HV;zZuxNjMWGNO_uNFk%R7WqN{<7wg^nS+$^Zu9q5UF1iEJO8u-~Lku4`TjQJQl>k`wpHz8X=)wVID5Ump-;k8@LFJIhGIm%Qcmezwd9Q9MeS8
ctrTKSzt4Mzs(M{gaHAPD$byEch9c-N-wiiib>_ET64zfT;nwWTCcswIS$u?e3ybx>B&+JM9yx!Hs#0`)C9&ZCb{zfrYqGF6>|NQxLZjT2z#;*V68d3uLY|y
5!N<eanRlVnV8sQ7@RAAAwN~5QRFL3eIuoPT4}+UY2EX20r8ymd^q}2nVLzsRrxcdk{)_Q!;iLIB*&&8)b0LQ*O9!z-5%NF;t1LLlymo8R&V%8V*<k>(XODM
{VsdEqHH!|W)&5&fB%g*2Ip$@&lFDH{n|}z33O$zU-_8{Wid1Z;-rJI%8*GS*(&z%r$O{jAWBr^ouxNh{Wg3akURp;2gfrkX>4DUbV-~NUD=J$bIVVed;yzP
VXiP1c9OaaBNX2ux9?aLU|u~_QqpD<rttjLjJ_vMw4W6`K0)$)frkuJ^sIW$artNu+nbNwW0P+^yItH|Y0z<_VHD==HXn}J%Gj03%o7mO)&-Q@ajuvP$5cVD
Hy7PK!R<A}HKcCCyRz_X+DS4eH;GGN$^4OGf0~Ohqj2=nDO;#vPDqOf1sCOW*_`5v3L%iu89v$uvejwWNleE`E*#2@mZ1NOT4MlLm&E(_UoSoF3)67Su>%48
0mi6@4$!nYV7Jt2z3Q|5C=uxmp3DY_H9aV@goc{stAE$mkepRrdA!;A+bv{Ox*(R4v_LIZVEyfMWhgocx3NJHwy>r+;CSzldh!h}9?;!hd}vGgcAugO?dPf@
MYnc&%vaHfsF2CdTGu)@&|9yowS&;%@N882G>Y)LQ!X>1N?!tGb3X?%oZ5pTf1uK;vj{6_wzja|aJOA-cSRAdjoc7P*bq&wxz8-G{O{00FCnacwP6P%PFI5B
w591s%tyJ}#-;NRIgVtA6)3xStkEEprvODgm9>mmFXclkgzFpWq<nri`BUAfd+ec@YsvjZNyp<H@jyBQs!P2rp1InGZ-2kzXDF#K0k>^3s-^D@UR=%^jN_TW
+sI60v-in8YDf{$AV`MWYpfO4qy>x?%|SEhrH)wtSjQar^>LztxzY)+i}S3Faq*u_kQ>1tzBqlE(@JxQ@NY$=DG-Cjy|_Jghv>x}ij^kw1jMX*_}R+5@PX>W
J0=;X5J&=Ap-)22!5oW7G4_w3+vaxyc-$Csw~a=U5!d*aDT_aD+^W~m2~+lT>Rx+s-9`LqfDVfD;J&JPM5mF(LWWDYAC-^Q?h?!c*oX9?65r@~_n5T5iASs?
i)kGOc5O|UMXeqG&_#2v1EaTGWr5|O4HU-~bh7xeRvyFK8*B^%>x`&9QQ@$0l+9b56ILiza50nK%s*Zq_uikoYo$VSlUfZ#RM%x)_+{f3InAOuBZhOF^7xU$
b@HzI`1f)TKche-5tO&TUhE!8?19g{fX|+~pGf)54gtB_^Y@#&O-O^c+B-e)O2vyM+FW;gtf)1S#Wf5!=uw#n)w!do<1V^3%fs{R_$)o^J&9=5`(yOlqja$5
Z&IiLVE9G-6fP$(HX-VQaxz!h|53vtM`h8>LiPr84NaUEca?^Tm?UM{=dS2cx*--tebi!8{~#nIEewa^-G4?W19n=udF@Y97Ix6Hg9iWu6ZFB)s6aD@R-9VX
H90m5owv$&fh&!?px_C67az^M^V6bE@vMyc6cqb;j4Vy8Jf8+>6I@D(`zJ&DC7L?>kvU&7T(0Jn1eHkZos|B+-WWdfn%OK!nNosVWt3dX7$Wv0?JC2jz2$P_
G^64M^Ps=ql{vGu&k)7NDMFQhJEGJ)OE=CE?Muj^Hc3ro%BSp|zr|I(s($3a;i6~s2j!Q>s;T?m2buP&Z*bD1N262~)Eyy0d+{6|85>*etbI38?emyQS{k)N
?fXndL_q$wCdzBUC;IdfIdH2q<#YRbB1{`SGt<owZyBDkx&j5v7i%-HsFD!v-u7nTIP^(uvmK^lQywRp4bT3OCnz@3aj*iE09nrp+1Z<}s6vC$Y6Rsfjv&X0
Cq2pp_e4kIxVNmO!k~<L3=$9dC?qFkRPHkcSI)BqRaHuB5r-=8B4pAzTdMJ`6sbizTdOTeO(%%y^Y_RQFOl7QgN)qv{x7s3uQVsH8WP~h#67UhDE|ziVcDyS
OM^J5i;;kTR1oCy^Erm5GU=ejL#Mq0DY5-}yoUn!)@m>PF;<XBVdQgQ(KvGX110PYpkCjFk#5e{M4$Ijk`czIB`sHd%xGQ_h*!LODR81zTJr4&TF;z44szDb
O5XSZ-bzD|!^x(BJ%gd-Nw@o2|InPL%vYZh8$y#`NQ)&jB)k<HeJf47Y<g&9<@NG!vTWIPkE_mL&n#fR=0isBby5s{!suNsn%IthcIfp6o6x{hbT&u>WLxcU
Bl73zOuur)a1h86LE;8OLZ58<P&boB9xsH&o2_wbTXER)lQ^&+z}#T^DYasu4)roF>J&R5;Mbg2`+5u_7|x`r1K`XcL0knj;?14aVVBGmiGZ+AT&#FC^7VKj
k(H6GE_Nk>(AX%e6tk-+U#u*lCiN13yR|#hE>mAdzwjR2+l;oml9OoRwKJA`Ekc}K*DUv;S7rd+<kclXr!`ai^@@7*Co+*kI`JK|#F>YkFlafhF61^ZAP1Qb
``fPr`79+y*&K^hCZtT9R5kMfp<ktWk{xE&ueARC$nUM#WHnz$e|P8Kgf2i`Ro-k%67}Ns-Pk25&f&6M8s_-t=jk<T>H+MMy1W#dWbc*YL>VnYJMj_{+n%3l
3gjtmPVNx_WT%<0&8DW*RKNo?Z@UH|;XwNSM`ZV3^rcb;g#~fA3jCT=Jni61-a-Q&hAvh)7K}IDDqIN6iQ_=;x@4f0O#<Jk0Go%Z;g?6W`r=HzH5Pq&>aHPS
zQ*<AO*|D=ewR+Tpkuq4^24^2mS5IN;u0uw%ifMIVdihX<{CtXv`>DpVX*D76s7N#qZ+dz$8KXeEe|(S+u&PepWD32m0QJs5|73F^Z%mVmS|0<@pE<655_MV
bw3xH855dBk=pCiGOm=9)b@7Zg;F_OUKmVIiX#J6C(Nbu#rqbYDsmsCi(W@AOZSP~U(>zamLeT|rF|4jyUVa6!oHR;PvL4EgVq#q(fZwi$JFCb>YuIuUbO*^
I?>%G-tSy1B-0mwOQ)Y$a`1_x>Q=@WiS=%=q@K!sWm#U_b<Nr{qq^oo4MhDQp?|yr_#Vzp8Ft1B(V1zrX4x}jVNX#6skJ4V><fj~%j~bk)kS(mg>ZB}(mm=|
@Hkwa^F>7YXv6RKSoLA}e?{OYReF>M7pkk4@X8=}q+B)u66v1xiTD{S7Ug|C26mo)a76TQ^5@ToJ!W?0g|pb+I|QO5t>4H#jw8eRjBWEY(f)yg<%*yuy;cnu
FRRb~ys_}sttM^&FOM?4VWyg2&jq$l%tDY!4^$<<x_4(xTN+uzr~>OxS|Bl(->cOhKE^C!`lQ1NM3MWtWF8GI6@09AMb^3vZoBAygTh~Mu>$&fmXsSdXU<(@
inh7tz&xXPnIVQ&u}BZQ?Tp9?NN@C`Ltv(bqP2i(v&|?~<%})`l)1h7BYrV29rS;EY8LXS@T3dtEX1PAB=n(bk6ExvQWSa%DlkzXbzE(tTW5xs<&r}xC<wHR
!MV%`Bm+BD!9IyTJ&-lEVqML6VDGZbO!k*RH~(ubmSulpsnJ%gERTdH#yEy~X2><p`3EdrD5p+1u%=U^>>%1lCi6y#vUQL98US-C)Vl+4zME5?BA_Kjn}ORK
61G`p0hQZ!S%?j~m@dicKL2YqE&YH_-=yDiIjja`uxCmf0kdI-L=ERYYO;IJJfpOr^&A^TFACKCG_VI^w-M4KjbK`ckGokzJR^UXWPjS|FvcpR-ODqP=|?U^
Esh;>KARAp*sHgGS>xvxOw9Kz@%#xuyOkP&tCebqwiRWh71Ug0#?y<}(d5{TiUF)auqu+;Dg;}h;;)&S0wL!S9aA4`<xcI5a{|4+l=3hj8`pH15DinLA}Dn|
;nkvzvd3i?e(rN+0I?XC3&%5|*fT)?cb`lS*Dh|vj5_+>AUDZBa#CI;B2zS^a7NY8dUX7Eg?wj)BO3pu0vy!v)>S+#gT$B6eEW?rMUb~IfZz;+(N@RQaOOf7
cH%bAC>jl{a|`kA=CTc2GSAC0g~qB6@8yQDJ_iqSX%yAYi&!HsB_r*^!qTwaCmjdJy2E@mWJlMvf3Je_DwSKxm8O8ytv8vpy3W!sH+xf@70q}UrSfzI>3W$_
EsZtb9mS(n;%!rzrrzYdO)xbOGkl%2);o06x<+NT5dFHhs!D{-p%xL4vQ4kJo;tqJTn<&Iw-1^*n2=LEZKMa!udbG`a1VxTC|+#VccAu`0#e{$*|*i;kxas&
+TFJCY+$mLN;uyMmC@y@+1p-TR&DbyFD8^TJ}V_84Z63lUI8-;>J7Gj{466EB(oJNVKHnXQse)$U==|g+Pw-5Y?RvI2*m6TuC-{N&n6bIhk%QQjKh~>SuvhZ
*&&U^Aji(mBsl!d4~Ih#*kvjIc~M-wErXq<{VGXNN|-+ea8uwt1U*e@Ni85Jvn+hZ`C)7e<m1KA>l`Eq>~>0W80BHT;Xf1*D;@uP7sXKFT<JEFa1U%irI}e$
Mra1;W1t3$FNS6O=Ri0!$$5a<Z2ip7Kv^JW<$)yL&l{DmO^+%mTVY0JubK-pFINb+3!{tg2IO1oWD_#6L5iXL-l27bv%aD8(uYY*+752%y$S^&@FIfNn+5Ad
s~Mw)`5#9Nen)k*D1_lolD3uuD}H&@a2{TV4xT^Rdsa9FQ=;f^&eYHOM+q)APW9$8U}^)z1t=x63TaHd`p(+`#_}4+E4*kYR6lowems^}Sv@2TKQC14hbW#8
I9Mh1d(tsEC@AAcje01JTcAL1Z8fy{Qx6~YM{0aH#&SbZYB*y3QrToiBv}&CkRUzJhAm=)08ad$2*G~QtU%D-mhblqz}S%J(jzvkvNMH8*zrzvU6Vnd289Vs
l0!tUxRah>%&YYlm-bsvI?Y!S2U>s9+D6<MK&|JmJX2$|x`Q<kK=Qobj}8F}`9p9mQKXG%yR*c6`f;=)oCs339`k=3er;<P?{;?Ev%!6Exr*Q#x!|RL1vba`
b-VHdoUqNN(UZoK8{8oi!SuTz`(h>O{_14R(n0AIsv*+aTm`VBR|GSHiEde;VKIJbMIm<6H;xcv9kHFHh@@8$eHDg72WKl;;wSrlG_S2&DU0Quxlfh_haQq|
jd-|FE#=4Wuhe`YrY~(PM`C+TiLBw?`$ll^T)88s6!?6_kEss?*mG8Sy0B1mWt7lP5ngT(zXhCo>k(x5m0KWR7`7o@K>?OT_au;HI#sN5zk{#t56=La_093x
af^4`>*TK1RH~j}1hq<sC=D3<!$`pgcCh*H@%*g0sb68rIHzlOWwqlDOY$mm^{Y6qePRNcNTYUt{m(wQoW3wOA;=W?<M;C&HxDCI3>>+>0q|^cou=@H@>*H|
*U9+-A9O{b944kCO5kO99~tuiPCu1Q=c~)Ev*er*z_JF~Rwc&n1CyHz%RE!YpL4To#Dbn;C^@9T3b|;{#~)G#&7rjfaIZQzHOhaz0|#X9x=zaf*GW-SWLtL{
viSc;WF}8yv)`SevDTNmR3CGK9j^$c<a;Gg9in{-hHMMZhi{w7;iwoFAybvaWIi%(97eL-6I12IwmS0moO|gINj(z<iP8Q}?wE6tqoVQwNb`#kry*?JLdPp(
Ggi5s+KV9BUe?!{Eu`P`di@q6h=(xK$$Ir_PKri}e0&EpB%NV)ve%$4&ZuN!cun-axU#$tO!aPzYrCb|W6`g)z(F!@ArZ=b>WESBDbf-t0QJ$tEcwH4P#Z^{
^XlsV@vgTLr)j(2`$1gak84?gCr5#=a^61pSaYtYu@=;jgk2h(7$i1K1};sTv}@@vzsth)a#Y`_)+*L|L<z91hegziekDE;ykVlqNQIS`;@Sl>sT}~}B)mWb
i06)y{~8yO_4qOR21E!uw;e>+mR|YuuqXiE+bmXz*SsPM3h%`2z~tr`2|4L0DUDs8T{5WdwUsg8FnqPe#w6e7^rH#IXW@8ufw+aOuoG&~aYU*dHAv#2D~T(Y
uiJ{A;BV^~5Wplgq`R!|#kg-<V-q+XDrNzdfU5l95q|mQ4PAd+D$X->OnF;Q_cuk!Fw%o7QGy%1EWdo5nC|z%=uQ-Zh1_Jk<Dv^?mUYM<V`Zg8R{#ZZg;BUH
$C8?e8mCEOFKtD|v$Ltuw`ZS~obb&L=`i2x$IVSWG14l}#`-Vcx5<O%qE|ZeXmqww*9DL0Ru$P9!Mb}!;@91Juh5FLM?)3UX)cwkMvq3B)y3g(2)#Y4j+vaw
vCK#oFCmeuoWe6(u1JmaF>YbnoH1^3O^`1!T~SD^c3z>5b5&vK9{`XTZXcv_8Qf4kTmXxb5GYYq%1)-ecOo9hso{m*xiuutBvh+J6f}jD1ds`aRZy*4A>B>+
Jv3|6MA&zQ8S23<3-qF3fVL4xOnb1llr1w)%;F|tPSs79OpkD@n#LgHM<L3EQzuI0<i%foFqY9WfTI>tT*R&P659M4+gCR0O_02h-|SpjZpzd<#^iAVa`Wu4
(v{L812($)z-8F3U{_cbBB08T)y&rULo;n~G>4oJRrym-8+Z}OEz*NIDisA>@7EymZ&&&vi^iGA?KOn0^Z#Fj1syTqr+c<S9gD^$$YA9aR`acmd>b}ijW)!;
c}b`#c+Dq))Mq)|_KaEj(TCHox{^wt6znWddW&gi?d_0!tT>&h@Sw>~DWTge1Dl*JDG43By^+YR1A0g9n3&Zy=~FS6r<@(97o1|+lwfJ)o6cr(9nHS%Y4S;6
@M2iNQVWT7p89Ibn5wX3XMuWuJQpyxVu}gRiB&#&HoFdQP=fkS=(BCh_eIiSerwe;O}k1_@2(bTZF?i<bqzVeQ9|JtOr2ynMM5i+@wLb>DU|K3CZ`}i$##6<
xwBO9gYw^;y)xAld;v5&rdICouSt+S0p01dw{g3`!oMuTE@@TU2kchQA|x8STuoV`h~lKcEL+taqkrt=7ZS+m0!rJ_kD<O7F6o=%J`M!93{sZziXZq$!5~bT
m8&Kh>0k$7cRj`cK4=2W-$U+idjSRYI~0jTrZlsQ#^DH#x#;YuCd0tdna{1Rl@3nni;2y_<Ffco`1b>yL+^r7I{KYaR`WnlXZ>?HBLIqEyN-V|8A>sU=!%bv
2hwvEYuYABtBy|R_9_i_6u8-CA8c-@eyuUL_Q-$k2#iu69l9&2K%ZYaot*?==7IDb!tN)g(oBBeb*c(9JDuLic70(7!9wwAkF=L7D;lWm^~H(*!33pd9i52C
2$eqi8PxX~#TCW8yUn0_!3&O$W&%fUU6TWzzl3v`DC}~U5?UwcIy2=Eci(c-vWVL{4B}}P#u~p+4u=Nr$>gVhQHJzeObEVw$cWHC!3_pE)2M*#hDO^a>h$2J
vc*@$$2@U6!hNe(lfJwOKm3#RHan4ltKx%$ZmYYW>mO#?Fvt1lhym1>fxez1Ugv$C*D(ZbjDmo<%_JUJzWWFLg1Oy0y-sARt?#^^Xq4g0Ndd%`Iy*&P?X~Jf
mS&Ns$wHlXUZ4$BM0Tw(E9r&*mICP-{4gfj5i_>B=u()d>ly{q$Q1G~yQ~0Zn&6AOrgPvGGZCy9!qv1z5bfgK7snx=*DAur%&6yGK-bOD)9xW#MJb@O0G%N_
4p@B-)VEQvn8%3!s++hNvUsW;pNSoae~}UZ@l%xRMcIg1QD&}EK7X+Px5O|DIZ&7L$nr1pCCqZt`JxCBdE39zECG(<d79oI^9Jtf^?0p)KAY!Re;3_pcN#q3
4!RddL<Hg!Zc|l;ru`Gm-R+!>hzR%kKJ5N~grp39!3Z$#=!-;FKurN#xelLBd=Hulp~n4IW;oZorak6{!7@XCO!UItb+7MKa9#rv$g;*3LoDMeJxmlKzA;!$
6^_Y>4hjnFj4@%AXYr55c5~!~m0!4%=_*KLYP`W}sc$JR=oT+f*sPQcCXW~`*o-JWbB!JOy+~x=mr%?$wz}N?bLpVQPgx=4WgkvhI%s~E5i{O%HX_awv2Owe
+MKC!BlI_8Nh-m{n@@g`zyq-;mZF#r?9x<Jtg#|>5?U69kwAai|GB1meLH)&wLOP9GeJpGLTJx8S|~)j8O8cA-YPeW!6=T5J%8z>9W7Y?Lctn4w3Z-0nGhSn
pa-0yB@O&ex%C())congA&60Ty96X9H2NWfC~3e>63W8T_qFm}F5}4^$x;gCG`(%5;sp;z-{F=MZ9hq>Y!qI5g9%?8Xh9LXM9$5NKnB1kxfi4K3_T?;KFH)C
Wdk-VZkLwwET=%l?(yK<+~BS|_5BUYT*+elj?1yaInIFfw#-VTQA?L!%bc@lPoq4>nmCYL+cIu-X)@LEN}X|o#ECa>)exhyLTW}$yV~1C74K62rPuepLRRhU
qK%w4?7vRtXeH?K4T~1EGxS2~F(ui62Vb7+OF&U`vuXh;$7YW=uHXj*zu0Te${+S1d=g$=e6yQJ4(SY0st-Qp1#nDJV!nAa^fk_pxe-ythe-G$)~BshHBMvU
Qa;zxcutgv5(pVDPkG+ruZwKKM@VB^U82~6@GI3M&e~5|7ow~KO6?)(Hm=}R3weZfuh28BGIp8$u>~SM=_WBNqu#Nxo2XFTgG3s4m=bdtWsJiq*n36RsvT>|
;5z2YELP%G%lDN$B*F(j_|^ao)Ee|juwSEML;V?)Jx+<(753^(YsB?<d>XY1lRM2GJ(kWBaUhJ0FFbRmN{&oWzWlNj8Oa^c_;-_iH<{`%+vIx#ZMS}8@uWnG
GUp47Fd^`}$Y^`W2uVk2B}!NW<l#AJc3ca$Xa=c++t;N0F`63mdXnrn2hhjnZ~9_g&f7|1Mf-Vd9zV)w$2$``8@m;C`SIshQBIE!{vx8cd%KL97Hq<|B@X@L
0LR5DMr8BvFBHeBrVGfa1#G89o-0k>TNip%Uqs!;g(Z}c@bB-=bFLR;Wz)ul>|oMh?Zp*dSI|i1+mAVpe}OB#7U|Y>>mZXJ`t22)1hZ^72foBbqJMkhX|_Qp
o1tmOgl(7TFFUt9x2o8ZhIMqzmRL_^7aHwPW|8O|TY0)DWG_6-H-=ShFHBnvZFFI<&%e9ZE$yrpH)_p1xzCpc`V*e!Q*exN$b<#j)-6I)5J1djmrwLnl}G3Z
5)#jLABK#_;T_pWvSBy6&|RnvWc3<eDipePKO7FR_EF}<!W^3ca!W6>2(dg<JJdQk_2~q2Y!`}#3ACZ$H^yVb%0@1+LXAfDN1#Ul3%?YBNw7X~J_SbrPe`>^
chr#1BBD>3f3_G*jD+rWeIDYi9MHck{w`4yJRjk%Az2_LKnP)lib;1e8s+hm4x*Aln%r28n<M~N-Itx}#?Pt^AZo7`y7d7JnB4i4!}$_S+K4O0cfDSelw+uR
w1F-WINJQzdo&lv<NbKrl${Q<!k>$~AKN}1ze1#8LXx8?n!R$AO4Xy-D*hIr>_VwBy-CBqwr;nCNj<O+fA9{TRvt5h)h)$9J+_jp+OxFv)N=4YQmNciIACpw
cOET|^#?(ei}|G)O1%71%^U*_axatagVpskl4a<5b7D8x^$G>fuW_5AGx{_{iq0e8IC3yV0FAm*CePTo4J9}Ooz&7se`o7^o?H8&sI)ILK#)G&yRUSmCi!lE
iSuJhTx>GMmbKp1#C>65V5Qxt%~#J>F~&L7kIPU&7uS6B?R;N96P}|iK^z|X!hJX`2T_e}^$lt;%y#Qd@)5$QX)>>`LBIRkzNp_3sVB*~pQe!VwAhDFybuXz
v0>G|kBWbDzoN4qWbL&Pv`VZ8Q2mda%?w_Mo5ht#=oU-kKGGV?Kpnbx*a0jxHf2VT;ZAe78%W3;<hmTFPQy>Np%&b^FI3y2lEG_vYCE7maQ3laiL=5Z7<J>A
M#Srp2~d*A^}5`&ff{j6L^WP*JgHoiQnu%%b#YS`kOag~OLCBaAX2}AGHx&M_M4x&Ow}e#l4r;(ootBm>$ERF_#c+Qwu$mvkJ7Pj0K3e=RdcIGs-!UuKYpBG
o&zwgmoam=MLAW<EPEfZRLp!Aj5-NYe@B{VHKFk-<$cTHp58$=#2A+TFunsx5}Ywqh4__BgjK8Wm-K`!>AKLM%{7_lwpg40!9%pblaO4m0qC1%dnw;Z4eBEV
mWftu=&)$n4F^0jDO0@=kdlw$7~Lv7*Auq8k%CPZpj#zwP3!HvJWN?(6Rm#sbv*1~Qr68Kjeevl?0Kc#(jHL#iGwmk;toD#5>_po`*MZ~Nau1^es27tl*#Wc
XAk!55V7IN*j~n?euUw1s&xkVY;$f1WEnK4mFl!!a>;YvCOaR)iGl#HaZqZ^efikY%2vLHsr!JN{SEG~ZMC(IvevqOQ-WiU!xJ_lmj*1qAKBfBlDyLs2A|3M
$-KV$rPQ3WONmo)?Q&rHoOCU-2m{=Ov2^65<_wsGpG*7>3|Z=R?_Pi{T`egehM-Y<B}C>v&4W(@FskR}>Yj;_{Jjj0CAwxD(`FTy&?n;V=;=x-Jo81LRWC-k
2D(mk(YJ7JQB!AEP++-p*Y2Nw;qPvr?wMKsqbWb=!->CxH7*X(*tB*EP3fXJ*5ViuAY7Q782Bb@0LnyKhCBh5yI|XkA5|CE)6;y>Dm+zQahEw9Y$avS`=b8-
_bEDt1$p6$^rxd+NTFwWu_ztapaSC5puT5lHCLL&=e*=AQ^Ek7G90A`o{bs&_C#?B4=`Zfg|{QPCCDk=p#x3;?&TB6S<WWx71~gw1+4EUtyY>OR1UrO69XVt
K+<F}y^1a#0B8g$Jzv<Y8$iFW<SRR_F`HGSkbF}xltr`ip!p}I#rO5xh}eLskTl$Bk~BRZ;`V-!@$m*j8M9PCq-v^HT|-se3pI-;ja*A)nadBE{Q8B9b8;w%
B52rC00X~A8$gxNK(hk>?@+TvCl7#acyufD<|#-1<4rV-Q_Wc@s`(@li98fQ*!#;K$medVvM_6nAcovrkXq6#9HTqYcZtq97dlHNBN6Di@X#Z9NvucdN4T4$
n(tjce4*Oq{{2lOnxwua*gx*If=JR{uqp#h%z4-!`329J&{@cSL;ZYgy^+rEkN~QFjrA3I&!!E*w0)v}x~RDjaEh4{(6;IBBjUHP|4g2N%}~WoJ3&V2rP{le
N^Hv>k8zrL%;%ZoknfPf)jt%7y0s5jimC>-KGSkmey^siOj_j27`OCs!wPDuE=aAW*c#1IkB|f+L?B29k{DW(j|XPM&L08M&4SV$b<VSjodwNw8yE1J&(?5h
T0jR@tYfs1)mJY;aAt^?C%Li<gqYG%BLY+3G(cP;DsoZpi8+zQc|)xQjs(u>I{~zbt-uPRknV3Ulv=#L(wTZElEuWl(`7aSm*HCkD@B0oVPPbkIk^Evvm4l8
O(s@#Y{}R+4|VIm1>?t@craK+$^#`!N!DfI?E_o)Xll}F^GJipHQLpb&d%h7PG_|f@7eQvKW$h2wB9MYcsGiL%<>wJ2iG+1!bd*dg&Kaa)Jzfl5Y8XmUlr1o
M>;f`j`G3rSR4vKaDP{(%kHPGgssS%A4ag+oV?9Aa&=HPl~AyPqP+py5ASMwSsHy@gP*s_iPC=VP(0zz|Ex$wP{<G%3a`^8Xqpr)PQSn2*1lY$WUKd*eHmLO
a!R;s`Y(Q|;?8SaBkP*4oBs*3PHVh&x#~qvKgCt2kQ(EEoNYe3=nq6h5!=+mkrpa<{d+I!-+SvHMf!)#Y566(S>ytFxb;Q#E4TNbb!nW&M>-1xhRaMnV|a;T
b$8KSIFX!%H`yvIdblU1Uk-Ztz5f<nKY=A_l7@OaMi!n_V+0=O#Sw24*9jK3m@|*!SRpDm(1hhv3<4HW-nmPQ8<)Zlz^G^|v`72+p=IKqSzwAf)H8|OJRMDR
Hw#@Mstw_nOKILDw`f0S7<=<RH3fjRpitQK?8#F$53Kj*IXH5=k$tpW4CvL!q>}ilCU5t3CSr^7aulP^+GgreCztX28RTlm3<~ovv7pXn^XNr0qbq7lxbU1L
+fT2#qD%X=Yd?ZzI?VcW)iJH>db~b>?<(gDc1(g=Ln)rM`Zzy>-J&U8vNS_2<%z&!Ze3zd=MyY~WD^qqFlZ>8#QbtdnO@R?d-Hf<rrN{!CJZ_80$0O|v^0>d
-ny|c!Pfj)-RV`Yg<X1@)r6xVIqPDr3F9Pwq|*&gleB{!d!?lZFUF1fM<zB@U1{>jcCRg3SzT4KQrUm()DbY9vb`{!y!$QH!9EO}zzJ{Wy9(U!NgMkcWBkU5
?u%)(PYB0K99`$Eq-vL!u#C{VAx8&^`DJ3~9lqB%*1N&^rX#wb5z95$&4IVqFpkc9St9M2B@aN8u$UB%%Qks_Lv(mS8+jllYXRS8CcS?2Y$%lhnb5nN%7dIz
9?STVHL%JqF0VXwhT@rDrKl}}b$16^5j#rS0(6@ya_)RoAqYGyNbzf-3Bgl{{-P~fDx|tXuKm$FiYPXkf^>KL)EUX-hp(0C-f+eWV$oZ=1G=Ib6z;86l$js7
($<m##U4jf9b>w4C%!&&8`nC0;g^PzR&-<M^K-~v=aY5b5xajJ8iJ(u?lCSH@`?vVW-aag>B3zIJk&)2A$4lmEH4`JXp=~yxqD)M^3h?!903x^{!oIcH+W5m
gEq#}H}W3^1&6kZ4anAW;tkfsD7}eJ@*VaEt|v;S8vyLFd+|%MpG}^=lsX2J?`5g4|L9B2now3w1yKbxP?p9zcEn9<gHz<=2}FBYM+8rEy%wou^|Kx^=NS(0
=qUchaNX|iY|F<=S3%veu3i=vKEe|B_7j%Y6@fcLPJ6rx#valc0McjWVOhX9>jPM56mg)C@8<1by-2P<IJDe>p#tM(F6a=wRV=!pl@QAlM^)rMY1FNMF)owv
hWdcB6{c4?(mQ+&Jc9`v%BpZ`I<Wq)P<OhZdu`|GL1ehE=vU?+oF_w3J9NKV^M6KT4JoLHVjM`-Uouu~lun*i$Jbs@2XS#8U67s$K?Htb&{B)qg9Ze;ap%PU
FM&^B<GrR0UCagZ_3Gzw=M42J$!Mfygh$X)0K8!auVRFSJP{>F!q&tvyzOR(abqmP=;}JcR>go7v`|vb(#5ZT6LX78&h)e{$H$z7-*0(6%zXj~t4cb0086*0
U-e935z_=!uk8fd)V>mCWVp%W85-nDoW|5w3M$+(C0KK$loEVvtmzMwxz7Kt;`gAQi#2b92$IuIlrhuesbXBan9=2D4k`VgyLa7)KeGLql~}Ju88Z=;S{kPv
0^<h9TCy)EThrdnmhEYL=P-yPIQ=Z8jw6Mjwg}Thj!%Or4TMBWg2ahn_L5vL*_}o-qrfo8z2bV{caectuf2U%?>PoX3{kcIA`+U)a$2JEyE4M7n@+x#-uMLo
PX0E8mlQ_${OvFVJks#_tn*VtNC*$`GODqb5WJQA=Ap@za~Ri8++oa)*GKZ!lpTaJN099lnT!)&qrYiLV_LkkRN~Wps?$D_#YlMc)5{w-YwYruB`O8kxMrkh
$=)Y`HFxO6Lr8^HYRo=i4S}Degz;!wSs=+@xZRMH8Ef7xkR@it6;(<}{2(20fkOV!FM3gghzjTaIB%+Us`r|sQ7Mq}0F2*QWF-b6T3!(yj_pYMBdl!NmoQh7
I<?26xhl0ldIq-Q(+v?t7|4`Um+e#Gl&3&F5ld^MB<<RdrrUUA%~c}g`{}NMPsZd_Yre}{G`<Vt4`GO9oB!rWFmRt+J<39k{N(~tF%wR0;(q^PJ_eEdg+$;u
f)@Sl3SR58>TA|xkL+|<()TS^SHX#Px(9$e{PK%_?<P+6o}I56U`$sO66dJf=8O_7jVYUvt;?Art#SmAzuv=!Ve7_39>8epag)J(!Z;Hj?Z5GAy%e<!?UzAt
F)7o=@&yCBThDryu`On`_YIJCumYILp$H<UKMuiF_L_Xh`BP{D=xv&g)s7}vABqC?vB!D`0|C@{D*UchFnj!;uVgNS{?@@sQA8AYcrVO;D0^mhkqklkxiYV$
kDa2Svae%F&r5rll`(e&{>dEdZo|$d;_KV5MgIbz4R8-MS^eG*%gUDWkw~2*@U2~d4>r|IvgHulW*+_prd)Yd#0YstW-<2XN%|+8-9I8+Jj^Z%JiC5b4RHcq
x0}{kL@JQ}TDdpHy>g)@Zk!Q&#0kyqY>$)3W|{u^e)o(mH=x##h$2xb`<c_6d4j-o6#|U?etojae|h3yF;`mNZ}ZOSUGa+w0f4q|A}<EK%!`UoXjpN>i)95(
lpnB>rnUxbyk(Q~A2r*QdImtzq$hVaqowD$5Q6B|8pe>0K_^XlL7eaaqALD6IJ&#GI3b;v^}=PY3zo<cUMW<(6OPy8HZnp=%nQF=TEx{lWW@zGDH1A)6E@l9
w{Q;+KEP!MdiXNOdu$1^AK<31iv(PA@dVTt!6}?Mt-C6-Euz`A3OFB*RwmNy*ar(U<8XY?Z#F9RyAv6A3Wg_xQU1mcr&vx=2KJC4x)6()r8=Py)wCK7zgimg
9GdeaXUgkUwP%F9hR0!ela%(r{vFF^NydTsL+UnqH`@Mz-%feYc$y<<$Z{;&*(C4#-L$R;X%pj_+)os_yjhMhRh~xZLV<5&t70dmi^aAa))@Mhe!iaxXNOtL
o4o<_`KE!mbNJUgV_ZT!3nT=IEDI{o-wZ&;fbZgmigI?2ON>8J&a?Nv5f^aM5-0}#02Gf?GmUfp&SCWvj9~UF9Mi=F+;}M-Hx>`-ui0}CC0Z$Q2pTPO@jvS;
B%C(M-{vlBf$ULY;#n9f)k^v8Je+~q<UhK_Oat(++ATOWSbvj5Rfpqk`t@w^aoy7r(Dn3xdjqQIKf778YV!e7f}4nE3K=Z_X8{v2*aHt~33A=fYDb9?wBm4C
@ZZ;lDC7ew7G)Ol7H|`hL~3w#&$_MiJUF~^@?}9N+*-S)I?2n>zaKT0#g^$=WhQO2Hyz+K&qqLHJ~sGoZ^f&c{@@ccz+iWkTk?<w0i@vA?EEEV$8c_y1)jFo
;}uk3%}xp=?-7F{jEQT<PC@?1S_0)@)F-akLXs|3<UE<U`^uCHzT}2@(a9Te(j{~NRXfR7BP}7SC)HkEkv}WUnng|I(Vi3tfn@rtjUh=QX3vzM&7YVkr75&v
=$Qx+gg#Q{B@*XGw;P8E)E@o_l0%F&m*jE>X|YAO%<<dZ%Jp5wWcq*dNF4+rvIr$M%`73i?x3BXb?ZrOOp73{_)gzj65oORxMA$?rrf;d3FU^Cg%rdK;UJJJ
dM|F}xUL<LCajkftS!#}W_Iq&d=LbSqfMG`GRWDf+hAKPoJf&-G$51h(W`5v(3ahylvjTe7sCeQlb-LNMn}*ZXE!Sa)qTx%WkAf`GDk-CWJ=BELk;Ryaf)OH
9F19VqeQJxxK;~!qQv+Gk@qU9GLa3Ei2V_1CB$1A3$5pypn=kDmYD-V*k$h5wb~#jYrQcfa*kLO-e^7L&1~5?2!^k#EMWhwJVOnn``l_QP>!v(KOQ<Ex#2_7
HLzPEjKdu7V!tlWH%C9)66_OLdZvrxz+MBg0?njzdqz2K5o_AxSQ$pqp6vbHWV`1NdbEKk=d4cC7nGHKLJUqJ6EW!ot|={EX0M<cb$ds=lm|tXL}EnawW4~I
uV@QO*;BKYECl@Am%^F`alE{ILBc$us`6Q2wu<3c=(%cQ%`f6_OV*#oSR#8MwSw+l;H|7;8tO2jx9N5Cs!bz%V-}>#69$UaARFTiE2#QszM+J);{8@ZJHXvX
;-e%I_6CJlg~miG1Y-`J6Yr3}e~qSWMVrRS)PF<}!s{F9t_w$+wRu3nj?_T07)AxVV$;JNw1Q~=lN`1TAS?1NQc)+^n)Se~kDlj9*AbqpkaP?E<;d&tZMd4w
1y*#q=ougd3SdUyeI*Z9lk{{?VY967!*MetrBQ4Xv?)P+bqX^QURUkjOoPq841REV&qO2Hs8)RCrL6~8&99PCe0#>SCfDnzT^ta4{0i(L1UVlSNxzR4AbGvQ
JLTYC`TqDo=P#}0Xd5SDW@<k(!3qi*S;KaVFlf4Az3c=7-S}nG@Kf;u;D&1ZcUCi^S9s6*E;FqXe@~H~xZLHkl}apgs2sn_!*(J6;6U*Us;}s}r7y1hTOY=9
K%BFyJqY5st|y7jo9BlMDbw3fN=cK)Yuc3cdGn!b3Y$ipQnS!~P0VThA=48E1k9xkDt_}`C4zs`Hlm_<n#B8#GgI;KZsS;X(}bw22?2%|*@oF$6r4(JSSwc)
mL-%5Y9FlX=J~mlsw^KxtN)j_Wxkc4TgI)PHa(3e<sZu`S51V10o+JOGU;hQqpern{H6gVi>LE;hsFKRjxTBo&S@f2ZV}Py3~kmXN4fC@OS<~Oa!k3kwBDUP
zDQireW>*NHD)~0OSDW3?MX1R1nFO<Ff~PscPiIrOLt{Vr3`bj`sR-EyBq5(^#QRHaB*8zj;$z}&3^Zf)r9tGtZ^eiZ$qY?=pn6RuiPweBfXu%LFsX^vjbTV
&R#DMlK!Ja`2Kat<Tw?zN^uLQresAzn7Pe+U=?T!6N)k^(b}kll45cjJ$gm#=@IOySvbG|dc3-t2fYeFCzI@4*SAUS;J2Lgp3K5!|KVKChf|3_Qx)NNTArBG
1BO{P6lKZGdo=y3K3XBd83QjFGx$@Xjx<dHRw;E`FjgVY9K!Z?ezsD%DQ8?gTlg|<)sx8orJy_ke23wrT#&L&wlBfM<wHXhth{#coy^(HOhhF4zl3uB9VBHi
gDwZ3`$$4Xn?$NYDkEH<X8=ZDLsf!BH&p{!)`!f~Y~_O`Wzk6>*Oh5>qduof6%9vCh0f{sgC)$Zkhx1SqS-PkyGW99+X11;_>)g7OoL-v$N9l>PRM=bXblfV
4Tzcr3$l?d6b0}X<Eh8`A(L4Z5=%k~Ay#80yI;Otul=LPBZO_7eP84Y9{-iF^bQXAlJC-lk6+33_#eP_aY$PSwWBi`dfc<c?wq;%-S?rgVfz?NIUi#ODyD(F
Ky_eovZ5$G!p%<cJ)vQ*z0r++Xp3)uUf3=_mHsWms`sq;KOp|6KPJBm6}HU7`qqk_1U~h)Q7w8I^MKa#B15k0vHq?X5rkCu0)Fv+TL{<%6;wdP_~P0IY^3Ug
8+hePfr^f+0j5_8)lQ{(3rrkmOR9~;QSJm%Lvus8;9d%G>r1vQ=MijJQPr^cfG+RfV4BptMAM^LHl-E~{76nK<-8<Ab7dxkccPqF@HNPOr5|mr1b(G3W>pUG
gqb&#D(!=E&Rox@2_puW;QtuEa#OI#rt_l~h>X4BOet^2IR(5=XYN1NTPC^>-)F}nV$U}?Ri{bOgd?aeKS6?%Y7F0G`v?jkHL(|-mi6lCYr5eTTnK~qebemJ
MqK5LUR<!^%hi4zYSm92uNZ3qQ@kKDd9ukPHbK82pcD1rkM$)0HB2=C+~B@LxKylNpv$6t$fm42a6=~s<&zZf9*Vg~x^ePJ$<8>XBxTd;aG4Vx+O>jL4TnRL
+f#HnFm@<)Bv{PQoO>FWobunFgQ^4C*G6^lm{6aH2fm=e7x8RCVZJO+Ssm6|P(LiWF2%i22IUWR;EAwC{}<@4JEi+sj&n!k(0$stdk0J4P#Q+u`R=AQ5hH>k
8L!{$y<UXXZnGaFB=LVE<R?p$&u2j!C!HAT_6vBEx>Wq?urX}`^4`}s4xK6g;jWYb0?b}K6RZt&7f9!QD2;LgZ~i78$6JbKwjc*<9wpW{@iQl+rdi#3C2?G<
3WZe=5VLl+V}{O_!Su&4>%^}#FtxwggpTg5)qviuexljHFE5H104ONYygRiGHsZqfFo@uEcZ;JDT64oC<J#P<57awh0H3B>tepA7d6mnys22N%0{^p<1$&j8
s!42+B$W$T%NEC6Qzl_?He;C)_OdH%))v;l5AdHTRxfrrM$bzwEm8-PMf)(0$2M=snJJTZ{!j0MXK#~?xeNfhH0c4_qB2_#YnzAYPQl5?m@f9kv5i>qS}FDj
?{s(~v7*re{lLG^2ySGnDtKmkf!%2olYrysJk}q;$sGO6#R-|~AttZq>!+NlNKoo4HX5hruhb!Wp+2s?_~Kt}SR8yK0o=OkV;;l_{<%m*?vMN53Der2QN*iQ
*xGR5d`}JGHe(G+4A^oYDGXMfcWy(g-BpVZQ#Gj8oJXH7zuOUfVH|F&86W-*E4F#&5FX6S0z%@%;O!U{6H60_ytLd#166VqK+9mxi+FxCm=i?7^M|U^xW$^7
5bbIMB&z%#XFw<nhixM5o&Z!6PB&O^Wf;No61tt+IrD+}%#|&}ya(?be|G3PzlCzkG6tiSWMAdNy<aHY>*g;MC1&uB3>ZxmVS)2^r&?n_s85fB%W}2?io;vQ
sjvXdLqVWq>p>9&EB)J_7QmA1Y-Q8*GG}#8VuB@2WhbS~IKf4N4=DC(t?Mj2vu9dRyrvKQb~|!e3~x~NO7nhSO#KxwsAWT#<-NIrb2?&}ba?b00T+0GbM4(|
DKymO5L)Qxn2Q=qp{1DlO>O8rmRg~LeeSp_siL(3=FkjD26uD8rOoY#cS4!~P7B-8fS$@4KJ)53<0yp!S(f*6+tbNq>FkErc#WLTnBdfPJHG4a!BE4Y@&l=+
785o0P7D~eDsR5>Q;BF>RL6QdSs?A!bGb<Sy?|dZ%&9<=nez>DUeZGS(*rsXw)Am|jA?%FF0&y`I+22-*Gw>Qf@ZxTA}7P+v6o#V8rrBzdup#!+Rdpi`L>b4
Ml?o+fD6%7*+18S{0xF6*pRt1<rVwmGv9#j3q^|aA8v!q9y_*@lIMcG!!^Z>5KycH@=3d`)|iCjTPbdw@DoWFjT!8~Ac$O0(>3^+ESxr|qSek<GN38sF_XDo
6*E2~()UXY2zvsxWx@)vm#LZtgUodLmCKF1JHtS+MzapQcx5YHDqA^hjbo1y#PUXV$4-I6T7!e_ik{U@$O3*1Rw<K2gh%C`4KC)hfe}8X)A-~F6DI0q)X+25
BePNaBR>^KlIk#N1}N42ZvfI6X28X-OJUE~cMKNJ8J}sjI)wrA22fAu-A!x^9BfbVba^gQR0RhsM%;|>*CO^pl!Wc(#LGGqLxHnV>5`29OZsly!LLYK#zLQX
UsrEt0b1t-)$(ESb;O0Y+aGH)zrL>NugiM%{mS$E00F7DGL(u;6!i@2@|R~E_0EFGTiRF^b5P$FUIc3mN?^Zb8WbQqo(2HIeG3I%t<X@u)35wCN#ET`2gy3Z
U&A~4AD%Ec_cMYu|2`=qnrodfES4=hmDi>-CXPa_R=QxDl&eoMgeR|B|2@(5>!3$4PnAXLTax*P)5T4nV8r;E2L7fJCh7UHF-cx{(-=mf$9k`JFG--WK4t48
kq)X+#tTDR+T&#$n$mk6Gp7j0s_F*JNDHaw6R}0^^Fesmh5j^0lxKLX%$R|RuTY-)Ty`Gr+t(;Iy}z>(pk2v+^8IX-&w*VfskWX;A}j@Oy8&x6Yc91&=7(+3
SNco*+|gbGKCzAI;d3GUX@Be-)w4*dG}MmjBtP(U=n;FF+DgpvdYJYepVeekFbsPq*}yzNIh!f}`ebJ0{A17NVK%wA&^3#Aitkj{RD^CZ^$Q<?%qK{2eZoMa
X1jA=c_u3pZ8h0sZtWn`wNJjt8Z5z3p3JU3WraFv*gBT?&vS^?#@VgRA1k)%)f^c>>UR#l%oetuwNl9-u@oSDnYe8q=^6?*nM-OkKQp*6{23jt7noke7a>ae
U=HQX@<PJn^{|u%<ktWN`l?4NuZh0V^)Ev<#`QAAhc^rK^^ha7a=6!}SR>)D2`lvtgy(H9eJX=uDo;X*q*0LP+cDc%MncjyRJ#WqNpZ8U*Y;b$$p$)rgDYKR
G^l0dC83srHyNwQ`x<^Ys<gKztcLyX+qmu&al0*FrtnDZ!NZ#hC2T)njd>;@v7IA$BbCN)1Bk6}WWy7E;dbIg2~%P3Xtg}2rSYK4h`#vTFk#2aZZSK>h~+Rl
Jd|a?Rl@&ZJ5xU3T0xAG8|hP}?@oez4e3-;mKsTd6x>Il%r%%D&7ZM^A|_k7!MYAkp3_y@BYCuMd~Kx3E*@kDeFKeJjYb8qQ3rIpW51Gg_GG%CrI)ejla-;{
CF0tK`xi^^Aae~|1JgCVx(n3GwUnx!wm2u#ger`9U{*T(9u7VOW3#zuCd_fMVAKNvBUi^22$E#TRi(d*aT38%hcKaRW`Kg>XT^`Kl{T~hyKloGh99C=^n&Wk
y4JXL+;kQqCr(`g+ppWf;)?$*{^J0rB!9;v7M9ddb+Esl4oRG|9&OX4BqJ|yuRWs`F`_xKvGDGmR&%r4wN&G2S{k|BU<lYx<xgAKIiRU<a6P>o=VbAakqU_5
j4t55;Aw>%E|rYu?Pf-^?W;6`>z?f3Ki%rprZfY(08nS#BWq-$%-ZpxJcg8<pot4&OPGtCZl-typWG$1dH%(4qpNuWVeTX-(o1+$?3bUIpXKR8Wpc{4XzENA
5jRymxtZAEHF_w1kokUD;+!YrX5x$Wma6McA{xT6s&`I~2>;WMOE@E~+ih9RYt-7}hFZI^w=3HE&3|v=_8Q9v;b^vTZ7sAwKil!hJF>oVuf7;7>c;oXqe<b#
@W;hdVG46il*<AtiM=HPKSP#Hl722?QR+f5F8;KxEf?%It7&?y3R;>teQi-g@dnQ}E=b@TPK*o8lO!DSQQ*)%ipLEpOc(V>ZkQrdl<Qo5dfCqbBe7Ll_B0+}
QNsBBJ$W5P<x%so^?4xk=GtLqrL?_}(pp*+8Q32SFv52TP7=o%@=)U)MME%RH=p*)=;PMpPEsy>oJVG_TGK^gA;whyRHIsCA|E)qpwru9ZLmP8x?s?XF5u=#
DZt3=jI4p7=V!VHiEvMO{nF3<T~14&-s!U(YzU4{l>b|l{kl9v^G%Yg9d+xM6?E2K7+;`~n((@((*iO4+=&Sim1K_9Eo{!i6Q~X1!5yvYIBqpo;p~i<$P_Rc
Y~*H$$9KjDsO72sgdsfqhaC%<oa5D+f2ewVQmm~+6BcSE=&M}kS#8lpt@rd4QdD-*tG*x4^90z8MDn9^NYzu&fS*Yj2!*te0<^zL+aS4~K2-ufN422V5Ae!Y
^mUm7d!iVta>r3~=BT@f2VOb-TGP`iMR;?r2d7CP@He^&yPvtbFGcs5k;i5n$_Heli=mKIf7Cum-2gZny+p=r?WNoCpbIc6swL1my$Nj)W;$+7!YVA+(jMQ=
-InA9K3jn%J91eDiyZN9I1!jTm>z{Jisv4bI?|)Y?I6YebL2<&1RIWtKXsaLGCkr|bg?9l>oQ3eYDI4ibzCz;n}P&+=kD?#9B*tQr{OZy2Jw$qLB+2|sQ0nT
dDtMPHwCEYXjA=HCoC_ml4VuVv3d6s$}9@cot?(T{s>-DVO>V<2U**{>d2(3SJAjF<GMKe;sGqey(-$bTJ__`S$*O3Y@zPvGNQKtiYCk<Uf}_2psuKT3`Z{t
ho6f~Y1<_b9gD0qw?|PaMi+InD2^3%^2$7j4wK&Tq8%S&jZoJAYbJnM4&^kCY2#rj4=@_!RX+$k8tF5#`bD$0zBY~sYGB4$K;;fCm{zmZ4)T%fwuzi6mkiBf
akQZWW>PNxj9CB;Ft3T*0}ijUaK#MtZGh_v#A@3oHJSSSe(bitOPU5Ab8}Fc^)QHmE4NA)hB?nP(NT$WPmqo=uaQ42E0tYQqj=gQr)lUU7dR;`U8rqEMe1w|
R?75ktU25pUEo{;kYqhX^Q+Sldxy|GQ>m^093HVjeN*ZLVcmSuRB<1-C6dY>biifpqXl{=j*$36<Y|KEo3zy9Pwax8Xucn!k7j_}-#hO-aht)%ojiYq9(<ki
zoNy4i6wAirElcG{(w!4!>;OAbO+^G!_(TvAl}^uy-gqvCPVjv?5FL-3&K544OM@G?pekS5JvvhcTo|);{HvQmOfs`5Z}KADrS>hhAg6Im%$!08s5Dva4X@R
vpTM~&aT;eN<ip^q++%5JwkhUj7)DWd&kH>Ml+%-7|ZQu>Ezqy88LZQT>mAjx(Hnd`3?o0UsirHbBWOw9b8&ht*sb4m2Wm8WH10z6}=dHk(3o~rip9$94096
mXgW8-HVx)QdN*+E%OmP95@&eBl$xBKaQI%KQF=<*S&bArSCw<1@1Fk_7O2STa0!ZPehv``g7pR=ySvuqo^zjgUF@6{Bx3wTar3<^rLJz^6+rtir-Jx;C%ZP
NzES=jhPcNY)m?ziWi4*A=rt?N|?qYt0OC%-bTNC_$`CXc)Tw#Iy@Nl%1y$J+6_4%ui-gC*grkz(8Q6?ac{m!MU{!EPQ97TY#kW|dwNS-^JmgXC1cDv=9GJ&
&RCp!^EK#ElXwYKUwX?I<C4KlnZV@TvjN&Kxiz%^6C-Lhj<HBGkxgauwG9S82o_jAm<4i?pr=u*>op*7d4;tCCxbOFD*S;-300f)-&_`V2}Zd?igpg@p6TW}
u6Q6?5R*S494jVk4!F2;Kd5>LW(!3+0*NpnP_`}4)5inndPT;&s!hMIYd_<BW>ImB(iOUa`9ql~R50lhUW?LA;?tccmPHO*iqWZ~yss7La_KePx8Qh{@Fb6l
ahbXPna=tfNPd7M_0mu<yYC#gxg$9QrC%t-Fp}_m(<HP<h+49#fYc?+LL??eh|w!vds(9m5#P~>-?MS10gqL1hdN+{Rb&2C&dYr+8C{M+#gU2kv9wzA6nzYp
kce$SE!0@HZ=OlUVIPftcX#|+DJ4u2MS8a6boY5(2Sim>wUD{t=UA?4bTK|9W(KKROCh%{=ld0nE*Q^Ihw|bM=OI&S<li1b;e+`~GbbSL<t;;wc~TSf5@xok
xUF?(a2bjz?q82Z__xTQ2#-T3BwFq;8vtpNBf`K_?5M-JbdokQN7BH0xp`edMs@-q(SgD2=rQ2c3<1IQ_np{rha%9>t_O0kgR^A>;jT+g9Pmsq;vP0(UPJv^
)&)1dNE}sF^?BeQ2LNz6GYlKyhD1z&#trR2eerz05JhoqQt9;-Mp;sImw>Q1+BR?OW1t>fE)P9tIX7qKSm7oSKr?jpD+&I52hv@6^^C@Qbo?h(+`yM_r}@%L
bhI0QFeZ^bwj6G<7UnGbEzRx@u;4EG9a+z{TZdcCbP^t1Y{v_NRs;XTIlmAATR0hNd66Whsa`<NOk0!(q~n$j!eokHz$hbpkXdzP#1AO3c5m{a`idDpPl^0t
Aq`|n2_NvboI)~iXN=EDcM(EyVmG^wcdXJZ1IlMKxgel>rZ}<&DWt&N@uK<1j!3-ZJDx~MLhUBRyT`V#u%O+JjlTiD=uLpF3{&ZYyyz2fJaN*VJ|}w5YKP`5
d~r+|e2RTBzm<X`EkUwwq)%OcJx9tU75DXW1D7`OSV-D*tWtuE?xiu!mmqn2+SR{_{h&<p@PbI6hY$>9`P7XaE2Pn-Jf{1_V}+9*+66L^E=s|xHp^6cN|fkf
qhz>)9Y{u;EWOD1-pkvD0pN|*$bu8*8oU+g&;429ZQ+aSA8+Kdwq3MIVdawlph(33+Cib261x&1<C%0C^%kCCXwM6tpYHpv6@a`R3TrkhN>rHGzviJT>5dw6
c}VbrexL)q$H7|HwL)p7A%?rJgsq{+Jyyn6HQB->>#q+_gM?G{!Wjz3X!|>8CpPSiocAI#Op`;p31EMqW>93(9>glD#G3lUgHLGV$!-0ylDf9k2E$lobSu^c
#b7wIo_qkeoIJe!wme$l`wUAQJ?6?>MwXQJ?}+MH9jL%}B}GG8Yv9*HTzy>yc^}NelauQjP>y2L#YVSz)K5i;C#rjXtO?Lgv57($jGaQ6TG2V$9AN`;b`4%M
vki-ZvhpdJ<{v+Q9%M)h?d@|**x2$&E-gf`p%QmP|JC5*E0y#xwt;T{YDXS~sF2B=<X3bFQ6LTASru2q4WK}6v4)OWd5uQi7o@?)Eziweowa$SZX7Vq6k2as
wDKQkNr%Ntyyx)?TJ2a$(QGq~a0W4olC&Iv9jyNWyiO>>nXM~md%RW4CJh*u4(v<Nui<f&Ql}N>#qA;AQ<ps$L`j*G1g{g<nT23fzf72k!Qv6yOk|j+Peago
&D-7^cWk1>EN(8w;emZN0SN%4wP;uMBuoq2AZxp{^sQQ7Ba}CeJEno=zIn5IIMZi12u<4Xe5x+F49Ek_4)zw^RpX3HPH=P=PaFskyq=j7Eh*P|h4}Iz<ttE;
h`kuW7jtz$8+LXm=(|0=!Nft7)={kxH+y>%=`*S4mxP+%@w7X6nY4k~AR;DXf6PKtlER3XDtW$yazMnWZSfV4>rc?7Tdy6)^^e1o<9GZfM*&gXYS8t)e99|`
)%V7u_wlxYb>dBRk*%9Z_Qa2ZC;esz6?TV|N{efgh>$C2Cd+o0*v%Xc@0$bu1Z)Mt5fRO8xtZ%b&6`Bns>Hp57=fSr^>ccnwYKrGK?nOgp4<VtE4-xFlk`<m
r--00qGL5^<-Z2IL&HyEcmH7GG3XF4RLldAru3`{mFTl{s0{Uxx6a-;rLTE0sHzR?TWC~gaj*@A%fNB_CZ*G;w#99KG(DM~q!P6<H)5DWB!Af1O(7rHDcOZQ
WF7O|JzDj)Acg(5bXd7v=ZBwMa1iev7X@IuVwxA{X;X!5<&L;w(PZTuSW>#hjsd-ddme~1)X2**&lDX`r0WWKupg@t4q7Jz&*$b)@D_#3?tqPKRd;`&I5U)p
sqm7*Y~$gnE5y%V2y?1Iuthn0fay%=OIov6;oP;JPhhVbo=%3G$)i0l^N^1OK-FQOz`2NEzEK~`42P^h%VWi28HS9>N**N1WJ#t_y+`ka1wr`bGd07X^CX2I
5zt}nGs{ta==IA@QU?zXI>=&d1^_5G>H1Fbjgpu%L<(IO7WRxGpnr0c#MYeO6J#$mx!8p?tbCN(M9{pj<gM}SJd*`uBGKgZMP`ovPTS^6@=Ac8oG5r9>MC>z
!na$_whN4Tw&;We7j{M-z>|mV=$)5b-4VPeDSKPB@%}R)uR!68vXLnh@E#hsI?lp?Hpc#y#jk3bihnl?Y*G#hq{jbxIA7!Q`x#IlI0*=H@Mt8Tgo+W>9Tvn>
`%2PW&Vc{nUmA^}9MsjG>v-kFw&vJME~Bg)z@eYuGabjdfh-^8+GgoalLO;Rw`EmgdHy8DMX#Eyon3&%k@RSpUi5jg8(jmx9toNS(MKGngonm;6(tr9loUQU
SN~H38Fi6hxBE}xbUs~Lz%NCc*Z$LEds0%d<vClkeIQx+@oY!)y^uOnnMpCt)4sVA+`FLInTxW_|HlPOJp<LrWRtiYhf>ezcbc@7p#EZ#`{PH_jbTh_Q(+cJ
O^xLA6Q-l3Pq9v8%N4*VQy2GLHJ*V~wQdxJHrASGz|?Gt8+nB#i<TBl%9F{(_ZR=b0#^P?LUkZ2PHPx#8?YDGG<z4Q2X-3(dV-r5Fd)N}S38H|GOnpL2<Mp8
j%dd%Jcla@xnP4G#r5-?*>S>Bbd=`|ZfZ6UI~;AY*8ICx8Gf`U#{!u$NKPdf;xD35x%FH8WIifm?ij7Kv#Xe2taj7&oCorNv$(j~d(<F=iACs1B7jsNj{+&P
5C`PK;23arGH8%Y;~P<x^_{A<ffyyE*H<=*<Q*o0bAYlUqqq~rX~?_KRa2B`MT)>1`-aC&UuE_R+1hmR2$33QW$km2t2XPf*H-TGG(tU=U1QCzI3i&(n|NfP
hy_z@3MCO$NGS6!(LnY-df8{yx*`at{FBEFFkS1Qa}{ozV|XIZ(zL*HD3nr~o!j}1vloXuEv;n^Gb#ISlBQt}U7$Jsqw1NrF(Sgo<#A%)<?b};m#~LwzEUf!
0xTeAFk@4kPLagOyiD?v{;!_T8-m$=JrR!`8_YDN)aA$XU^|(XiMq7e13rt14ZHIIj(#{)sR75XR;7Nn^f{c4H=LHEXgxeB`N5d2ivwSs-B51b0QQJwV|Tl~
=>&2yk-bDkK0npk*%$+-vYN!rhR$HyFi%kV{gb;wao?jyYn-Gv7<TAeb)fspAJ<m;aetFcSpQ>+8fH4=rJ4f3=6p3DF*(*Wci2R9?kCV#aX$f1d4c!PW^HQL
%<p!odlz5Rhg(CraCVDgcSh%He%Rwh3qMkcJy9GT6~$Z_iV*wKDKRSawQUu2C2FNU23VmQ#a0BdYxw;7>pqI}lF(6#&y&EQ9c1mDOnIM#bl;}@ez?};?}Bol
2M#Puj~tXW0Lp3&z-~`$Ij9e*i=Uju-(yd;C{M|2)0OAHhv!<k_H0qi4SC{LX1md(dTsgZ$sE$B>QmtonSyLEjE1=r(WabZYF}?>VO>X$KbM&2`t-)}+q0G_
H)%K;F4z6WCU(33?zYZ%S<QU-_2Dgh(iArpfdtPcb6rEDO|0H7Ap=1vjYjHaMY%3^fHVglVO#2%v+rOTXYbjauaA4MrQa=3Hq!q5#-@c`WU+K%P{%2d0Bvai
V8gYV`V4w899l{W>&{hi*pTGjjmX<*-~X_~HP~FuL>Uul^GHOG;xw@7XmKQf$618PD7rCf<#&LmUA>YUrgn~W3{1Yg3yvNY{U$ok^G+mT7SxE7VZ#lAOL86<
g(W5G#`G@w!!z-fbkNlsg6+u-MaZ2ans~+=J18e3VbtNfpu1_x>{ZUAeO?&mOrPlud3p61x&sO??b63{eB?@)i>$$8-B5%N+boq7y$2S2U2~X@%LS{#A$K=4
(5R1V@9|YqG~gP`a`t@2;jk<Q&}XGKD+6MN1gZ{otr)IFD99{n;OF^`CKa$QyTZ#^Jw%Lm!>^JGzfcG2mX4Lf6~#8`Ox^mP@=6BrV|NlZJ!Ej8spjSkr0fE5
nfVRt){2S1{^k7Mkz}#$Aha&ZjU&PVGdA7zx<C3zjB<QHzPo-pd>>Y0!7IRqv-Y4IlY$=H$9549Gs3CKamzeD?&U70g*k=GYwQ9RqkpxIFEe@%M6M5Bcwm4b
IyBYKQKYzv=8d;-4^0*ruS<uvHr?Y0nYF>f%1S{f7ZqL{sAu@p4KQYjin98<cp8VhOvA~oU)@|AnS|&j7<2#Z--M-vf{Wh9b8F$UePCsXL?P-w)fj_)o~kSV
^WacB-SemR`l&0{U2t$jwxt^OEOx07|L$U#9z3D^ed)n5AS@%?t1nX3`?47i)S#r~{A{Pz!t~;#Tbyq}&dvDKLov5I>!<mPff}j4opML*!4QlY_AOIor;H!o
KZ-3uz>2oirW*7&6m;3z^K}cj@sK1H*0u?fhpUmuVsJZYxNH_xmkOJzyXu0^1S`uuR>0mCX~7TI&juoNDzck%At`fK&2wN(0*(hI$x|L0%K!$Aw(!C#Y{4@#
9YnIw*w`AU*JUJ?5IdWnVpiPPflCR+1`~og9j_Yu%T1&%S?iLEGXFuK-8W4O%dt9w*ST_<CF#5|nZV1jVj$bp5VdymoBO1&A&L4P9+QLg=NL{a94EiVQ>Q4m
%>IoOWcZO=VC9odXK1?IGnSLOB68GQV6&224w56~NL!904HpsA5zK!vTmJt)YJhnW59O4iZyhMdJb<oNe99+bTRZ*yWp4!G`pA10$(Xow?V-BOCsuP^m9iNa
U69Fei1;<2l)6^hnn`@{?naAzt$8xB$h3>>BU^z{X!P3v%pEor%ODW4F<hGqfR?dfd>-N6o9FtE*)5_KckW5_D{<I^4Y|Li_(F6u=6_%^yS<}T2QW3AV8Yo*
1GmPvV1|Z^`o?Owu;Nrs<#58L56Q!{iYSd&`n9v<8_=U=Fq_gDd7sD!hU{^%%d#(c6lzj%>CQy){Cib;BzdS1%^tZ-sHU)iV-PY}?LsRELVd%QKrmaf3r_Rx
fIdS&9kwGz*I=*hnYqxgZmdO*?MM$fBw|mN6dexB+(ygkehb(@&=19N5es(=QRNEN_7Q*|&;L6ars@3h%mP)GBVOdD=A%jt6-P&~9IQ;BQ~LnUtEqU!un6Np
P1Zox9gRo#X_+f-W2)7LxBH@E#Iv|V)%_9Rc>l#UNJ0c&_mSs%ZFisv9}+|(C}{qA1?Kw`4Ab+AQ~-=y&=#)B-H#u|X#uJ2`dDIC@0fR~?43cE1~f~Qnsd5a
eTLxHVwA0f#b_;)Ups*O<`X`r!Myb*HECF>z71=j(V9H(^AUS$RK%`=E`gO?G1()H*%udNBG<A#*IXOjtJzGfujL}|IJDK<8BDMNP3AtzYQZSX@Vv?4N709)
B0dx2&1cwC+T7!5xKaHZEpttoue`l~Tbl|bB)ZfE1Co{K%hNon0*)-Kom9yzfCZrXXSI`Pv&d%MdxSn;(e;z>0c4D*mb^Iw*>(@rQ6ZKL!@I63)!evjrq<AL
$9b~%nJnYe&VnpP%gQ#+rgBegw^?6Kd@h5L=$fn(%gF~L)p;w!N&aq7?GOHcGqz|3%-IsB!l!h>wJ~5UB6u}fcmM`}P;q{WS9g2l9yJx%i`p3-ihZDSvg#pd
HNgn6ddH~iJQ(Np+{B@I+TSoEDC=8Klh^M_S5(+S3Q&<RSXoN7j$w_T;Wmew0?O%g6R8`W<&6PkHjj$b8G-?U%>y&WeI0*{>8>RnBQ-D$`&`S*+#$#cW~WO|
Z6&_Z6!#oM#3qxvD^W_N>_xBs^3TEbY62#gYs5l67Uo`1si}#M;NJCHXPfO}!62WS3bS%EV-|x!B20gO$5q$YwW(CbH_MrjJRixPVNUtjL(XU<x?3Y;%T^sP
jAaJ@Y|k73sp<|{NefAoI}nlM@%iB|1#r$M;UKYN#;`W&5V%F>ynzc*f%p+J(s>&&R7U=&2{p3{hBpsw!*SXT?S8$?^W{E~8jAAn1loCpsP?B#NcR8T(xf~n
$>ACnPBNoNl4L70-*zrjlgwnn%-P=KMwOT9I(-Dp12vd)9kn|ki2nJ;E|AZGF9n&*{bcRvwl(-=#$qq73?VS1RlnWpMi~LJtIo4uBOd;7GCK5NIoU<eYMJd@
Xa_;F_Kn056Zl+#KavBYv#74?Db5(RbkIO+Ld^Lr0kx$;GPAY3UenFz<XKiiw{JCgi{FhI8$igKX<-Sn{S5B&z!0sYS|Ugj@^m&tsJs<dvCDuqh{Qjcd`{;5
UkXqaILH~_p!5KqG>+E}fcHOzS*k<Mj}o6As@|imrDDpjzXvv`s3>Q+sQwogb&aoBN_l`(*QHSDmrQT6>xkV{Ba<MB@7;MH$tr$VN$Kg*8~jdR)7)mMaG}v+
U4OaV!{8d&O&YT}b+f<!3?K%Pmr}t-wgDf%Z7FnD{8*w38OTK;@^B<F#J}3bTa*Y&zR&2I-#+-c#9NIg{ci!D%F6UQH3^K}Sp_V|RKTBI^NNI59lUvuc3n}4
zHlX8)G-IBxMBOr(9Bz~nfJi`1-bW`TdO<OpM}%LH!ss|1Q&ThpUjpiw+8`f=nThJQy9k;L(TK~2~|zqP#5<k=+k!CjQT^fL(oxKTCIo_5`my<i)|XBZLRuH
$~YNberOd4<1G8<k|MNqnya?J^C)?KN9#5Tbr3Db9mjd@9EAVBI*NA{S_YjgWbI3mUT)IdXt*dBTaGpU#4^(r9Hwefj~-sY^PE>}(Fi#dc&(==00EcnkRY8|
1u4MQqrUXX(%s8=txe;Sj9rOcNzjEObMc=>iy_4NFQF%Eu$E`A!d)&dYVow*(cHI4S&?bl1f3W!9F*EKjJzH6LydhdVHVuhb_u~+&%w-&2BF2;QYk>6NGZd>
)6DARNR*I~!Jdh67eLZ}9n{Kf)O(umrX`16;3yr2Y(%2YM!fmYlcdr$xfyW@rB_CGV60K_I$`hwE)7)XuOY%`6BHv+@Qkh^?WKQO$msTyWJtE>j<-z(2i|(L
a;Aiq4p@Q>D6wYY>~r|-X(+Bq*96YJC5B>_`h==<1Pedcy_b924$R$XUX#XftaY)P?yS4hXjfZO$q5vA*Tw&L*zT~di`KA0Im^VNflwyb;+FvNq`?};I#WCO
WzG3;3R|?V%KO-rmO_XX|4p%V5-piXdM=`ICDS+NOv1=0+cSKEb+k<R$1|<>Snc(1LVlsR<-)|<ei`*yVjLE~l7*Oi1McL<CVuZF0(t<$rdSNKV5hA$Ki5GI
c*}d|i=F%qM4K025E0=Au*1}GvjNsZB*3FRKHc{Cj>p5mKDw5IlG13^l_?S(gvb2Zhxv?N!OK(pT)1ntPkyzEnVX!4-e>Pwg)x-7b!h*ney_4nkl7PJrRv#$
>t^<u#lU2i^tU7cOUBd?2ZES3tFvP@fR=TORH}<a<F^h>*2$vG2(>2exa#@hv}Q?PrX+4y&VCN5CId@4B~s%KQ%E8L2)l!8;8#QnXmKNX693(_a-uQ!k`0_h
5S-w^cQc2w1A{D+xC2)Pqi+4?g^JlkS-Sg+8pv2cm*giq8^UeivrY;?P`A=BI?`;0Bm+x}sxuv2w%(BiQW?B_oHnkcpq7Gjcn6;Vyk6R8LJ;b7=_P;BNLQ__
G>8LMZD;2>DqJ7e3EY8+ashM*?YlI3Ks0E1eLB72Dw<W7p78Qf*vp*+%%{ZlgP7<JsP==G=quqCKI?sw-JL4<<eFZ+LMi?w7G?_S<Q#zE)if5LmRtTZFW10b
p*q#iL#Cw#)kdax7Fgd@B^eK*%gh5C>jjmSrQP|Cb1d)zjv<B16Nfb@-mUXg0!*#-^=tz79EWtxz|pNl^VZ1?VUP4jh2%(mqZ#L3$U_yNG)R=gaU$(xi`Nb+
9=bRuAaJ*lMWAHGzVGVfD{d>VZ&L)J!@nLm(<Nu$N|xx%(iYIAve%d@E`hdUR{7p*GPcbrv_5%4Y|2T^)p^7%uy|cjnk!kCJFkzKGYr<tpG(9_5TUQ79YDTB
?~^fVfs}&u;)EDzJCU;Y)|1UV!TvI&KnsPzwjS@Io~C}nbTVa)wowaZ_1}(}C28XKQ)q03RTa&t$a`yb+2*bRN~}%GKgH)<NHP|OgaVz%+uQZs@meiBwT>jO
ZQ|*VZV4`cSp8gfF@Q3|p0F%TjA&e4CT~I}g87WVodMpet{XI+FeFk6?KY}V8SZcGsZh5^kBShA4dWaX_gZmXB%R^5XIM7?Zz%MXc6cJsy9L@(#U26e*zX0p
BI*WZ#`fz^5Mbu0Sau|D`o~YJ{RP>je%oDh5oF!6IC@x4RiRskQz7Z$^F$~q)NL96{#`-nN#uyK_pBt^gtUK`FOxEcS}EgA(#-n~bVdQGc^0<oL^SwZYZ;o~
Hcy0PAv4wOKPB<Tcgxg``CJM9TgegXfN|^$^o^8WYTu_lE1g=wb??DYz#}bZ1ZwZhfL+&&nZ3XS?Yya^Xzk9uS5Kp6pL8MjDZ<j25-}`iaFg^pMj3KDaX8*2
C#2#mYf;<}#bNzK!^CGE_+mneb!a9RqHwJtv3kI?0ERW)r0Q<750qy5aLn~5`F_4=0~P0{51t7wB|~wdgH0%=bEpuGTS-viQ;i`plDjf~emtNc<u+dNIJbBa
gSHH(Y<-3sdC!;ET*-lS4<2jIvr#qKZ1atE@I)s~SwR`AHm9!n5hJB$s)t`){BnCo*EJyID$<s(8CNo2=C6HmNp~rR)D*5e!XbD4-37vqTM4E0of!o<2mY>-
0;<u+pS`!);YLi&Rqi)r-RfV^&}7Y@ZBp4FzOnV^J0C(Bl^}j=IQkjMWIic+TByLwZ3+?Ie7H`0M}~P=R~5N)-(-EYE1|Bax2_Gv*3kOa^$>3ww`iG<;!*kV
bN5HDtxtIHGx7<?O*W8W^j=OVd^Tv`1RIeK)f+Jc<tu>y;nHCz4h<uud{$dnH1%zmRFe%8x}BU1;<Z-7Q1TYp?S0=p=aS>^vqB}A6WeJLdWc?ZYI$uH)`iTi
i?AC?haG}#{ShEZ6h9bf`j>1g5XCy8s^6ZNz8TISr#|j05TPGR*7$Cx`4Il|IGNVS2}ZIOQ6;t~IrI@{T^yL|4Vrt76kbZNQos2Xrw3<bf(Mma;)1VUV15^N
1T9g$XnD4mJzLVI>}GL*!zhO?CnOg6jZoDjYTmGfC)vqe8sPlONEWQK`aE<BPXpSjdQXs#Qxn|HSL5ey`W1$whl=;XG_Zeaxo%~(%yJ42ffLQrDQKL#h!I1K
tTr1PF8upa@eiBW$UxjK(FdNPQ575J1XpN3M5^%5ST!!FW0Y#eDT^W8(+bG#!$l1#(X4EQe%|jgdvwJSwd@;Y*C#+@Nu8-{Ke7x}RHq?{ZJA+95|$F!I8d#h
aU7HYfN>~DOBG(XDwBSUrtu{wy-#UVD|XxU^H}2HXyGp)Y75N~4<VLxVX>`pSNeafrArE~I9tg|t-;x51*$aG_nCLJ#vrD00z7&c`7sr|R*3zpqWNe_l*PEn
7LZ$;VOP`%Ok!U<x=v*+GF~T}Y{YDL<vs%9>Xn^zi_;#qcW3!MEmv|q1G_0;X?dsE9f7+G!qcV))}p4Ww$f<-Fnm2niguYy;G2W7Ay;1fH<J6E%dLm|z^QE`
UQo&0^MQcbV-jX&w($F<ngMkmLCEH3zNj+r4Tu%v=vTJ)?H*m~ea?UDjcp<%z}er)1Onwhf|%jaEzW0*J;Rh$&WXLtO|dR^#JudM)B3NFFk-JRiI14dkR^rM
T4a}C+u$}8hB!Ws9xkt>cCoUowoiR~7QYZa)5AAV6$b_V)gB(jGI1xPob3XQxxhm9gi@0~`+x~}8R%LTi>~Msw6F&yxe1ESDK!UCl7(wWJi(ZnD3e=Bm`84&
i$QfMN@LK_b|mG6NC%}K?c3K2LbE3Db2G%G>zy7E)7xg<tfYD-6T)cFP!;buvv<tt{@-bJ0gKtaPt$G4VlNyjB)w<NIKzS^vUwiZi2UJaUC(AoQqEX~n5c(i
Keh&wYhKO@=YR3Kin|2(hfuq89d?e+I&>z8Y5;B=yo?$TR}Z!0{WRfl2`Hq_jm8&O(=l^G_@%~=g^oM!@Y584ZMX>ZTfgqH$zg{x3xJUOFf<n0sX;k}f;Vm8
_Wfbx2)R8$+8nIIR!q7H!J7d#9s7y8)ECnEUFwD2RA%CTb<U{Lv8w*L)+>j3;<L|BL++wR#*c7S6bV!1a>hn9q`Tc#rd`R-f2{B62;Z*te@zcex||dh>&Bze
@A4etyX_L8cw-#Pnb5Xbv=doLQHR@YlTH|=I8_5_B!e7v#(l-+D7Ytx*0fw>MQ-V4@b_$e_%JPO##4Q$w-DlZ78Wck6@U4ie6$z1pr?vii;ETSQVT3?4dIVl
j|OVQrf;}1A%k~vL@QS^GWXe#j76hp@0A}i@Mo|Y3jc0_4=a$^CrVV0SuG4_AL$w&F$S55Df9@X?us6Q%mt0S>|dCsdM?kTc~n>z1N~}Bee!%4)@#z-Wzr5y
(9^^H42iAq9d;LoSZHtB8scXA&vQBg7}1vWkDO^RNmCdjU{OFO9iwkG*VGJv#E6J{dUnq0WAB6=NyIxZkRzgoe;S_HV~mTrm_c<+br-(jD|wsu&)s-2p(Q1`
Bl{nwLlg>)hOd%49Ft`2(u1D0ygm_xUvqa>TQsp*=NmKoCBnf<0DWFYVOPF70yn8l_tShFcS+zMRhQB75<h($7KvE!R9Evzs^ZDEqa-Cwh7IQ$puAxVwWvjs
A~abTsSya@^d*Ukw<C(rnLf|wBWGJSfUA?R1{}Eep=7!y7<8}2t!hs&@NOqfACQCjfxWqH&ZW_H-9+He;{S=)Dm_7)NAp27%5baks&tecNq3P%>A7vqu|JFU
SwcEU=~B@(S@}xglxt4BO1(vnC&ek?r-IM@UGk>b8&DtRm}#EZ>xvMJ8Mb*Sv!dOMu&)sawE!x3EL?kxE#cEomgxY9kd%YJS9*Iyz#m|LhM-N(Zl`|wvta!E
l1)%NfTDG6xrNajA`c!--gU)G0sJYXfl~ej+&wW%iJ0-gz&ZMC4&HL_wOY+?v%WO7o_iorw7%~iYRus$o~Lxx>X=ECSeh?=Cu9`ZBNxw^5YuYiRneF?k!e%{
F3oXil~;9INwH@t31si`#z-ZW1FPz)QmyHW?bm3WJ(8|ba0p#UmVPy5A&X+?VtFJZDs`Pxl@bJnErgGh{B#6{3J}<mN{My3#lJa47}2i)BAbWj@By-7+NHPA
|NGFkK9lazy9oub!{fOb4Zk=9BKu_X=q0&VJ>NeqHQ^-E!+D=abSSDMiDGzp%T}c-e9~eO2ww?Rpn^%LvaU!Kej!sV?$k*L+9zB%w^LV@VkYrVW1@c1=rnPh
5HAjF*7Yu(HQ>?OFPmHQXL(FTsx4OX($%Y@E6OdAac<~Vd;2ov(x^@+t*S$5rEF8_U75W^6j6VOK2D>M5T!>^-C%4xU)ECsV3>+_H`J=(d6!^*xQNH+Ym_#I
=_jng00zUVDJ47-0n|UV!;f`+oavRh4rr$uyFOEXF8`$ybJsw=DVk$K#}T>H_dJK`M7#n_Ft_?u{=3(btUgVel_b)}#i(yAAsnLt1Kb*#Edf6hDL$u#f}FeQ
30uk@`}q>6$!PzPREO#JPt@*B*0gqrV)e>uAC2k{mt<dwa`(osd)g+;mZ#Nl15NPnN{YHHF}9ah*20f8F-ewpz%~7D*|uJ%Q^k3h(4^-+`H@mUSes^$4*sst
Vs3f@eEwB-LJ(8T_oB7n4$_Mg53D@Y&Sn<Wzbg-?E?J=YirRr!Zvs0ruaoZ;rF$S?<l^yakKLov%59U!LxLK+6#Qf6Fbr-+-NP(%U=nAKk|9e|`5#T%k;`4b
O%sIiQKvZ@PJQ0VcoIoK1cU^6#(b;kzyhB0ZQ7f^-x0PcSr+%8GKvsHfJ!__W!xG&7+Vy<cvN>a%o$2L-Z(KRN5m+`A}(S%@crfTg8v>D-g=YH4^C-GB3J|Y
g_bvhIFb8&5Og-2eR8(0P=(Il8YYo_3ay}Gk@d^v%L-~!E%_k1)vtwFGeqx+vC;p&ls*IC2#M`^6Rfc<Wa9$;r-t8~TD3V%9QC$PJZ|vWDY%K_ysCloqweJc
7s1dsAPw(2dg$M`nmoF<(^X%hilVfO_7X`LLpaD!Cu^DaNz{OXnb7z!r=xDo5$A!hWCcrggO>%|09QNc1b2`N+sDB3(^i1#9#7Nx@)DSMz8QR2`)VP!l=?=}
uvvEoSbw<J5jN{fqcImnWSMm`g^iNH5?h}n3%vC7Qs6Mk)uUDyIrGh{t_y}0Xii$j;F^@%hJ`jbZL%m0%?N_<A9)L7f(|^p)gA`<K2J`F7w@|WjDeeaT3n*O
8^YoR4WEwtbbLA!W21z~2a*iB^S1qN!}U(f^PQeIvCU$!Z3>}n!Tup>DIA@&_`8V=U?qS3GP$!-Vi5AhjiBM9jLw|Yi@{AE*bG<Ni9U^3H%ALsThv}7&*n7U
zlE{5J=}6mCU{AJjx{|QruliEqT<iUbtE(nQTYrnbYwZ(SQltj_`onQ#|H(5t7K-56J9B1F|x6&rZ>2FQY4egl&+CxtQ*wLUdL>|O&SJfIX9?eMv-9$`W_=X
Ch^Mr;F#>{U`(=JLbSav#H|6lD`EMPD$1ufTTybv)5I^1*E2V<xEYxt_b;uUM$wLph{zqX*7BL0Pv1P2hz2Y}$(6V9aOskk1JtW(`SY1hgVz=Sdb+MmQTb)|
79h_4jm(6BzjmBww`B~?FPRH)C?cHUS|_|!M6a|bng0%ZU(x99M~NEWoS^_}Ds=#^1zGKG2a7f*Sbzlj_W3xMJJ3soK2PS>4fiDwl#{4g=+$cUR|abf(e@>b
0tNZf4P|{G{^?hng7%lOI}u6<>y-Sz6ed&um4^-QDqaUK-qM~rLDQstc|;QJcg61nOQaBp8~a`(ms%e}ioA`Tqb61XDzV})_U0AI*-}05kU5aWX-KcqI{O0i
`1R=Mjt0uU%nt|q9mlk-kOSm0*wbmK2nk_60!kf3W&2dKUbXO|8>sw!Aw(c~5M^@9AVVB%*lQytxYQ?=f;KX);N!h$vWC~A30seDfRkQ1Hig$7-xNP4e($3V
+hjud<#jaskxT(;fnOO%h0K2(3@?Ucl!#w2<6#2_78lt9ZI!muj%y)>QltrJ9vT{V9<Z*sFQA><M;_KDG2zNkzm_mvW(4X0Vpgu`h-<ja0awKcrwu&W9j{pb
{JTBwxO$ssORNP6)KkT8Ngn|H_DN=<E}J5h9D5vqQgZ6Y+>HuCVk}25y*(pdjb=yPd%pH2r^uSU3(<XMg{MZyAeo>@tz66upo-t&07@o&i4L>k@nz#sFhH<i
oFp7(H9w;R@DLx=jy!<3O{0RJQgiS_u5auls1m{$KiOqxchc?_8b1wons*5qh2E)7p;W^@OH_c}o@kh;8wdfd4>(DpO8VU6c+evt{^QVt<=ATQBsybx@2xKx
2WgdcS-Lhcwl5W*qJ+54$?iCYAe5=ek$-6f22^WRl_Q;HNZ$Szz9#*6gn>ozp`?lT4%n|lLqzzkre%NV^EW5n@(VoUpuvgKIG<iix-aAx6`6=+{yVX?+jUV`
#}(3#C{2Z#9AUJeyrOrwIqa?zvslhWL;%laD$4_`U&eu9X?;rOL3g+mJE~>BY1ktC1>a>P`N-yyle4$MQczV4R~jnTI$w`u+KcU5b1J8#0a>>`yFbGSo=}?Q
zuGiP$m>ShrUf{};P4*J<`RO?tKVIk(nS~bIWvc)7fI?vAh)LuJOfJ*(b0YtRxS&ASqwr1a*koutU7PlSf=B)@%1+*ptd2UJgdQdgE>n<<UBu`I)>7}ZF=~e
a%L+|&tC41OyZ`h%qftuM_10>TJSCt*HQmjh=*7Y&;2m@v5c%OJdnltz@2>5b7hD&X}HD24iA|@C~l&?B;R8^Ub#{lf;C&@h7L76L6zkvwmZu$B%MBz<^oe6
_i(vsi_eTVPP2;vHB&@LlHdosK9a9=_)Tp^1-yB<<~Fw$HgI#_&fB6Ojt`pK22gmf^ZJ5Qu4P2GNW-KZf|{gNPpozGs(Dbb0iHl4gd26<CK`W+;tsYRoXq;o
6A)G<VPx44)c*L>VV}ECmV7tyV@XPCI1ZD57R5`|^$Nfo-K_SX3tKnkq6UDvc+ZelZ^2fdxZ;J<kn%ik4DVcffPi&uy3(#_8CdZ;JR}ZKebx>G_jF5i+>ph~
7{TkzedR`9MC7xD+}U3mVlLSD+#vj{SGB4-P*-+sQJTBR*U#M?kRf71oTC>J?VF~u+Vt9H>{f|n3;Xh9vv|E*YAbQ+I+-ggcft1CFndxq%KQMkFNf!GtW@x@
P96A5>1F-?f!>uB6pSRvWJ}AjD!=*lu0Ct2)9dQLaNqa)VAooQD&UR@0>{%?md<0tiVS-UY`!6xbKemtoB@$j4)L`gBF|CEs3~rvt3{!sx~_gZY#o3=f~xp<
S$sY~nZJ3Wf5Q{3-KdjtybiHhzDRDUT2e2C5;^V(L~Pmo@v#-s*6bm)Q>7wJZXr@jXYi#RogG5i6dWU$0LDuwTmlh+AY+=4gtWSzP7OVy>8|pG{{();E>X~c
D6;q7>orzChzcX+jBR{+G*(^sHDFF<hmk<N6eONYVti8b{JiQ(=zb{{bCq@n^4;t3aM(nOG07X%0sijF@?axDWod(RvV*%>3O-0H+r{-EbPXQ_{{mli`8_gw
<q*aDXXR<{_;;62o7iG=TF%Q8qpP}tr}Yb)`leNX#T6pN3dl~}mb@CQ>$aDsSWS@$k^$6n=bTL^Dm+T7C5rXa#vAyg8bCy|X%wm0TMsyMgEF-gQyyg~=o6P9
VyA|;*$a6D$*NAYq-jwyHMP&XEMoWvme4f^Ikfse^B=Q7o*)s9m$l39C71CFBxqxJz63W;8?@sujBK}Nckvw(O`t#OO8SU=a~#0e?U)I6F^%pQd%6fBjpXHN
#Q!_BNc-y;5WO>Iel$W2`XPZEkwuC6mrbM6iN!UJCO1qfz2;IrDb8gaNxGKJOd(ri#O-Wt*-{i8$zPuefoN)NcRrtIWQdDr1(ca5hz=#~h+2|7!K}8$p^w=-
%pu{gmTRwU!JRizfZ3R2I3{c1<<Zq;!IP37Z7S(Ahen~}5Uh$J^ni`JGht!Be^AHKHZaPbo*sU9cO%e}6daaPb|BB-(pFY?d3`&oKL-J0@b+UwdTCi>kheB|
6)SLS$nD-W)rhO<E`cbgG>L>J(>bp0fk;Ht01oxgu2%n4Ui<9iOLjGm6P~ehPWX`EE^9Wmnh8xhk6Rq+`5iSKDb#b=NReFDn~JtaFhrF$K41oJ1dBL41fhNn
OB7#6+F$nH-2iowqnVT(q^w0_20P4|@v&G_aSe6Z#<0p;?|6G$A|nkaA~IM!6$DIj$fD?7N1ZMcF8y(U{@~B%%<(3(L9ZwjrkJhUY9=9;KbW*d@h`(KM@6wd
Q)mG^wJAW;N*>4b{}A*V&M@DQP7G0h@%B*j>yw{g0}zThnqsA1?XWfVfosITE(YM<`0R47OTb)Qj)>IyYGpgvhe&3H%CcTNvnA$F-w@(MUH9`$4hyL|$*q2J
FsXT=U{K`*q&wDt|6vO|yh{Bpahi6ymgSv;__)Ou9W@O(KG)Ueo%^oeRhJ`3xe*T-+~q=ZW{$dyf)@#8E&XNlN?QyoK_Co5GcLoeObjTbNkzTZk$TqjCbrya
L?qSiL2AF2xRMB*Ht$$2$S1t4u=F*w1oTPHxvbyZf(oR%fChRD)14qiVex#p-+WE_2AB%cI@+&a%?3#8{>k>Sf|Z=3d$9=UZAK8iUjerA#SfUnvGd{+(~OV1
>Iyh}%SAG41@|1z9XF{&<Aq~Zxy#Cx0*)0~Vd`Lh9h0lt1ev`D)S~YLhX%@U4Ob0~2tM@-Y>$wr96?wN<V^&0-<Gb#yk$pEKrlMpy_f|I!}&|DW+KbUNYqSh
VBycaA^hA}N@mi<C7rb+OiRah-gCmx(p*aJ4bU?gBNvNsV_B#R=aN5+hN-2dO^F;_zTof>bbP%Twem}85MuEdI1s(BY$njsbcb^YA08Bu=HOR}-F$AifP2xB
sQ}nU<-l#B`mC|#K$v%O)$|xVr^`P`_2r#eH4Pvmri#aX^`41~=kt$cb#b<xwBF$$8YER!<JUnhlKi~Rut@#(T!zj+MU07^Op)(jH4o6ESXvaDM5emCCMonE
+PH?9q<nl3k4`0T4n|?wsyE!l7nacRGRiVo5(*k@LqJv6!jc?i0?|r5@*&-5UdN{ZnMulx*;%rGP!o6Kx~>KQp41u`0-K1JRQ!$6K_<w(rCGWtKx~i53jO+0
)Ej~!5*1LB>xTBF>Gz?)<J@gVLDaj=3cUe%-_Izj)Tb<*b*6%x`)u8)e{J4}@@tl!by=;QEh@AoH9Du=RMt+o%TD--r_GHr<QG@81i+e2+Fu{AqodPXOw0L=
_K=sX#J=3GEGR~FI)ZktY6C^T5Spe1*i|sli`maWb!j$UfdbV$egA<viD&i@&`_1jYHUN!s6*6=8YluWrbr3h=XlGU-7Ch#&gW>}?G^NpA~HW^r?_+#XsK~$
I%wW|MHHhO#r8wG-v~R(M=A96272i8P?kWg^>BgHV(b{>vP`O#d*n}_AKPT56|jX{N&bE&PvI;NL0K?|N_GAH>1OnEHV(&Cw8bhOYYMMbJP~6M=jnQRCPK@L
_Bw<79gfL-GT^eG)iHphl)DWHE%izBv*JqGgpFzRNYg!cG4bw;F6S_5QU`4op4N;jk7+|EAh3#g+?V^W{H7a(FVimx=9JN~bC{6NZtyEfch0|W9J?R7u5m4h
c~shk&OrzeT@>nS=NJt<8RLr1^ZYpeqx&`Jo`PZU6Y}HqUux6A#G)V!R-1hQQsR_tqdjkE?nG#$iXG7eYCqZm)mtZ9@&=sm8FmLrPLjrjpL#P<-ubw^cuV$!
BMW&6kTdA2UP_)uhz^dwN$f>c_^#aPHD$L?!y?lWiR-Qh6jnjI#Ff!tlY0`=kOgw(^~gw#dBc1u8ppH5^}PM^GD6U@TfpY`IMJF~0VebL^Q;6U!h9oVjf6t(
)9+Oj*HOxd!DFNh%0T}e-gWD4p4mCRkI)5&T=&YoADpy6c}S<c^OhtG@6c>UgSX4i8xK;VdFV`L@&Q$u?#pKe0|qtayiXGt#YV`84cv!&>{oUTtbVvLF*5No
s$LTW%=S@52x>cIHmaBME7@<aW~b~$@coNRqQD-^B`g3Inyqa`cLZdyK#oqXx{=<xgn^o=Hd4cq*L*ov4VlfHz1#yKw&67>5d+REnh51-Vn~=RkT<1sd=EoZ
7Ls{1;FevTzUL_elDyO=9?eIyovf3p*6e)ld-p_;VH701zIaSIeHH}DC>>J5!X%8Ji6#c*EH+(bS(;t}wrepEiyhIEbb|CV0PJ5c63>+n@7&~JO<Wb_i|Wgk
+lU^!>V-I(SJ@10(UoY*F&{S-$U*TkOy{E?nirpQHFHjEQuW6hg-xJrHc69^8k;}?-OTo+uCrVYR5yAvd#Hg#QTMkPAO|Y;5sBWGK+c|SVk9<PRA5vk@HzGE
{(=}^U)5uAMd_C}#CqbGem>B2KDIoDDUfN(uIWe9{#}Av;X3%dEhXk8Z7f&lO$o-pljG+Agy2xVX6Q0BS^nJc6~fvdZhFunvDsjMzbCQNORW8cY9!D8aDfcH
XFys$d$b7F_7PsP<|BC{1%-gu(kK{GBp?~7`rp6N(F5L(^C$oP-yIIjg)GuQhD=!cSudWTW6dfh+5Mr7ji6b!2fu7*z%j)v%U6g3Qr(_D9%h$#*|N$?_t*#)
1g$}w1#^&IunE}Pmc|>M-Xl;YpO8e@(x}YCaxz_sD^OiQc?4}fXqnQOEQp6H+^f<r?+rDO!`J?e3W?)tEzy2ybQ%x)2WE0Z;u)N$34L)DILpgeAq!!ts3xyk
?}c|{20IVlDe$(d(%6M~uI)y()tm<>gKZ76{-f4|E!@3ODjB+hoW%2mlGf-e71S^gH?w~y0DUrOy4LFJ+~@v6=C&`ao_^*s#3vRm6o!t!t|hO?IJ_@mG-3Q>
4Jh4N4|)c~bh=M~CfV>-okp?8qjg$ON4bD-Zm$P-ZxqzI8{#AkHHxG{P$Dv%iV<%sRl8rECSepPT>HWd(PdBb&+VuC1+6a{U)2-L->cMxOQjL>HeD#WE^uCw
dK$^t$hTn+!U^xn<gkms@bnkc-i42>k?&+Ykky5HM;B+wNBTysiUq&{81o8)3RxIjCcZA|NougJ1<|b*GAfXfPi~|3w?Ex#nR58(`*p)P`a{}JspO-aqtvWZ
J~H6@rAqM7dV6#YwTa<7p88*}NTQINasXA}km<?+76F2hVf4&8tq7xMtV}WX6M!+rB7(=J{ji^QIiS-N{1xJzv-R~BZ>joYU48V5Zkz2AF3NUs$7=~L#G}89
H*7HgFl?HUM|72j_Trr+tm!SKbrrUAYWEtET~D0yC5;Ty43R>`8ap&?>pfo2KG_?gUw$iT*!|yi;@<m-Yibj@$b=DGdKV2R{!5;LtmHbrZJ7?2xdO`dFmp{t
V)AS=3lr>rdp~1k3gGZy%Tu@s-8f51AP)y#aY35?A=(G;nM(&XXA0>a<s`a`<42>tD47)JS|8=Xw`JN9r=laziAHYU@aj+zn`BmR>mb4-{%vRa`uY&=U-AM^
&`OkCt7)ZSljB2bAFosT<;^H@z_*=da$KOslk2h`VbPQGr(n#5Zwj}o?YJa-vFxdi3pU7DGKb3D1kPKZVDQ;j%FF9=M5G-Y31In(`TE#l4`qkY#}Ku<2HhT>
#pR^v>Yalkt93YS8@9W?ghWCx<pLUQp-9#X2U;;~(@i`x9g%o+{kKE2TEoJMO86Rie>CRGtbKP}^XX|<A;O^!#t<ACA={GO<}boWJgr+#N2U6@%sagE?@#%v
@CBsqFr(y$fnbWNd^%1qW7Zp&_61le5@6ZtqElDb&Z&^(m@u5L$XYW(gx-{d*`8z0##%wA!%=3Q(y`cB=p0`l4_j2Tr@!uM`nxQ4&x6YECr5T68w=9QP%IIZ
3^apge`fExMq)&rn1J3+yToOy6hw(mP6Un;v%dM<Sqy5VIr@|QVRi?!U6*5`edGDn*ML(}rams!5X>C^N7`ugl0TUZX@?xdsw>!h-Yw<g@a8N=54crr3<ts(
407?FpdrsKbl6W1xREvosU>PqM<ztQn0G!7z22N5S$k!U-+%(T{!vz~A+S7T4=-vBgJ<0xW_2@+5!US@nK>W^?=`a?=u;^a0#)pNE;R<9mr5}?MKwQ-_f)Qn
H}E!ynLxID=&=Khz^Y^eV=U^j;NJ$-(E|ik!{z4va(ugw6ET?fE<attGrp__?<0iQRi6j}_HiO-GPN}tDUPd}ca1|AY&DHKG4c1n${D%o{w)9?z)9O%x$(T0
7F|^d`2_oHvV49s!K7mL>XZ1nNu?OiF%Q^mNxdnrPbs|z!jhyJmvs6t$e8gixa+BlMkoT|T9W5h1hB<DOFPR_|5C$*RCaVF8JR9MLZ>Vowii@2)tFW>W%B9|
Pt>(JNPSfjgybF@l@vU;Wow2zzlY)bmCN+X2XOU_6?KsY9rI!F^xEgBArbht^d<??@bNb$bVDRet4IWpWMKRozgo}vku{3y;p1KXD=6W{O%!Y@l*4%-DuEE;
{D7vnb3<s>8n)ny>y-B>gX$gY7nfIq0Oa24?pE&I-P4K4qtBm9(=qfJ=S`5|3QlbPnyP7kEy2z)yl1sA3=c!hC(GAHGjc3-YxlYu3CBxbV2=+gNwSjbV=gv0
R;N0jEzR9WuUh}#R7($(kAXQ4*^bCKJ6~+8L+!fVMpZ#9MRsTKZGv}sjTPX;r$Go_72=ysXK+0tcT*8I2627Ho#9`)k=68>@f7iKzVM%MUmIEJ@%+kNu^MRD
F5u(s9=FW5QP~_Z{K8A9DvLpemYFR7xPkQU$<4p4S{fx3QP7rFXy`FG`W;e0uud&=y$a5VIynCJu$v7mHz4pk2C#ZlPB)*L=W}6L^-F>OzJ0-FKe+dkF#o+V
5_4euh*m^@qXBkUM=w)e$}j-6NyZf6RjFj!hD;1!au5Y8^12xvjlz&Ef4>pI666(J#Xqr+5XV4V5I!YMjtO9J3!67R_?^54obqJdQuZhQSa+rdF>;l$iGJrX
jk)*n>+Geb6d+j@RLMW8cz!N|NP;nW39%4~MiH*ri<T8_<?#tPmy7<$1}XV<a4c#b_3bT*6C{j${tIU<7d7Wj;@0$C*-#5^<_ZlhOuhVOMk!c%(1b}abLo+<
==4kgfuxX=Mrd{!6#F3bvK?{bACTp*;-}HSdl@dSJ&G*}4H^n{g8!lb9>RvSJ3*(vDhV%(5sD%RGZldOAp77_!AOKKCYaPRm>{Z?hPRiQH*~!l!gw&Hx`?|0
?an#n$5cV-k`V%@QbkGrrz)QRgLbvqP7jxx_^u*(;#+2lu(sTxYZ4&Y&KVc}9N{JgGwBj6-E`PQbQdw+49D5yWy4v%5MBr<dpGOf)(e2U-C8*?)TNL&WL6c4
Ce^(7*Ql+t_5fZI8D~CPOBh!lumJ37BdC~wgj<NqB0gnDdd>17(u#F~AIO1ckf`p2m{i?vK#&(mK8B=?<h9nCgz-{3+@3!ysMhOnDty<G@3%+%&wB)(Q|~^R
Tn#tO19oom(Y6RHEOxkAV2JRrHsV?f`9dZ`#%afezsrJ;?-kFjf3Nr#@X8lUfcp~J%q%1L%E=ofchoaz%>5hHj9D_>TVmTW!#d!klb4rE5fa-X6<W2&G0&pp
4X+YLCCDr&XcDr~ECvK3ViA*x+YbFWkfi}vot4>ilTVZZ!kkY$fsY8V+e|nv^2AS!3M|FkQdy2LLk&L--;B0l^GLZG$wg&L)@AqYQVf0cyv2dz?6-5;XE&m#
ClDyMHRQNs6(ze2+>t6wAB@UwId8V+Mq8&ETf(bW>t^LJbj+#L#=7_x|7-?}DKi+@yQVHMz+MZ)+fsQqG+s|c<S%ajMi#R<9Pue_{)}@i42JwU*Gg1Vgdq60
nWH#jpCnxE%>lF;5r*VGG0s8TDH0$!X1j+Vzk;pL!pmq)GnwNE1+-7%THyqo%G*(WqbI8kVYo7G$6^+T_6p@pGY~|C!+0JB>>j$OtK6uvA?jVCH^$*5$>Cp3
bgE4&b7Cptg66zcuF)0-kDz@AFmXtbK-r$5Jll-|AYGH(JZsGl9TZo1%6ck1G}<Xd;0iTDgMm&8EHFosHSeEP!JI!8l~T_xNoFjOK2q!O&)KRHuBMoj9&w{~
4mXgwkN#2zU~^O=fhlr-jPezk9z9J54P1f3hqx#b3A#!s-h0LmUtpE=84Aw9gj2cX=0k1p?7oz00}>kY7wf?O$~FbS7C3k%_eDk6!@Hp%lj6%SB9tKubk5&l
GDh6kyEDu1T@3^2MSnU<|A{tYck)`^RikIL|6tvR0h*E?)<(B21!MHHP0wYaa593O3H-s*W8tp3uH{+=KubP~X^MXLADmy)guox814eY!xCVc9w1wG5b)~Dm
sy;0|J-yTbCog}{#*M`=qEj<`bRx{hHeWwa;*1hww)RPUqYKPXyu&^E+>uAY6*p)ZDP`u&CjYuy=mHNFW3cn!U(Z_>9&;pD4bfGoJF*2>IE@J$4r;p|u(<r#
wzSvnyCM3nCQ!Eqmh5SA=n8UnOa-ZYyM;LxPJPpkQ;}8m12%sFKW&U+w``uC5pT~C3vv}0sU{{<iwShP`X`3YCp*_T@A8${3(NQTr2cnhMkv#OX~e+?!!pw3
jO=5f@lm!yc!|moI(1MDxdP(+E!%oUbH}2}NI8PdlQx-9(hdZ<1EK&@l*wZEPar(Ki5S65+G9)ga%_qXlsBOR9nWO$?ctpCJEdakZws(`6Of1gCf-e(gQmj4
B?Fv}!F8@H{u&y2gq<R0oBx&}Z^BQw-&Z-M(*rvtBu(nW(M-p9Nf~=#+jRSLsACh`TgW0^`4=8q!Twv8%o`R2r&c2BqBc0YfKQ^yy>GlL4rSfGsO7`r^oA5$
<@Dd9EPQCjk&|`uGu*=c!olVd6}nUDmtE?RAAK|Lk|{;MP&^TRgqQ4T+~UrBeP~tRU!yh+hFdxW92P4np`4l4M}-p~u;}U2J%Y9Ogt%`+Ac91>D%XcsSxFWL
XM_^KgHV<+R|W{YxB4mxzh5DP_hoZkWa)Y0Df)Z$xHLWDL?hD<zQ>uz(;P0ff%aaDG#`LMhYQ~#b80TY;BkU<CSn?Tk(~dLdHCVd2c}uP^>qp{t@=#~X6Tji
{+$M!NNcPrHL!L<QcS-@Zm_-vTg+6q!r(}*w%7JRu@cy+?7CR@Wb>0*ZI)k-n>M}B-8v<s^nhiLmkonQjxNj>#{^*GhBLcm`X7A^PM4Fmq}M2jPyT#`)kD9F
0?p{7gOluE2|Po|Ct=)Ng)ud{iv{hN3YZcx>1~&CQvEFNE?zFQw2gy}*?O&+;WZrfJE+oMV=CLXKYes!4Vh-ZY6bPm0b?A;!W~&E3j`5kDm<ch;4Oa}R4~B)
3fqw5il7OFY;tQY@kOHf8axD?*G3GR;k_pyn*Qa4oLV`u3UT!$R_MebakQDkS#j{97V2)|cgMlH#OT!ao_rX;pdeZKL6FdS=(8Fa!aQ6|e*v$=Lnq|$dI(a)
U)vfxna-sVFu<a7Yrj-3CGv#lF{}<NvpiUIrh0Uhr=CoQm#Z<TsO;A@x}}`F=|HT4gLj+Jo2-<JF*);xV{`n2q$p6dP3UX+jsHHJp}wWU5Ax~Q75iBE(SK|3
DoT%AAaE0uL40Aftk*eZ$28_y`8xU_((=k*lOgj*sb<bNUMAXj%5;h#NivD0GaX`a_=8QPQrUrlJ}=0V@x8iRqsZsQJ+D*6iJ~YyB3N$Al(V@ByfrE5lK(N#
VD=vV^RUvP@rD%Q$gv>V^YHMnrpa+d^l<Ew_##LF#$C%N8vgyM2luFjBq|P*0V}+&I)$rOT!mFDZ)BiigN{62WM>Y@sOI8RZez!cXh22xN1PwyU`R4tQ@{*a
?rhd`Gx)Q4aP@zY64ux3FbrIvnXC<Q)=IkmU{u^K2~Tf-W!iH(gc#q4X7B+WFzJnM;vA-d5J<#xip;}H<fPYRH%HFQG!&t^Vw54+V6fTM?K{Y!Wa(&xErfh-
PO_rrV6vcL$?JKy=sYP>5~XMsb;iW)ju22?o_~Y8nCT|eO}sAf*Cy;c#UUv#YK)LjJh=BEVqE8yfYJw$Z&?na1xp(HF`MZEui^>0`tkocfx&e+g7#0Kg2hSl
=w9WOM#x)`b9)qZAinhBM}TOWPTreC@2$Q<O=#M9=|E1kJZ&0_G7QWetS#dYr4}5BUr;So9i9su%U+SRE2piPHkGVKtRP1=7?p~LzYf!Vy3Zg_xXOBbvLKTS
CkQR^bh75uzntuDewA`HF35hrV(RG{u)8!0BlLQ{k%*<Eeg|KDE+n+O6)3xVcc3*=djRj?(J_{AOVU!=kK5>Y7tP`-WI8$g-0&R|Ejmy%jdWmw8c}-}P6nXE
r}t`&k22w0`sWNyoha|s!4xA2mLE<*#33Uzl%^pcIldkeRt%ALG8^JkAw|IqHGz`xXZEm?8s*XL{7xPjqC?^M%GE_t?gap#M9M2ZDEWxChMfYwA^TeO6}&Jr
^HhV3{OWUMosUUG<lSIvHW2BqGe!m87HPMZxB#yy?<M5$@iWK70n#*kK5<Aa?0W!W=jKmr=^xeIC2V#;I>XbEw$aqRkrJ-HuV?4-wU<giReM3EDz1*+2M#!`
b>O+<1q+O(Q^Hmx@m`tPGulTfY*i#lRmD*&4);dpEn}b7$f7ZwJk_At;2nekcsi}CGB)>YzLY2MM&^HLxvjlD*o4^6JyV{YUMMWGJa`h)&c=Oh@uT0DLAr0t
vm6=xt*w5H#Cnl!D!?VRIt>sf`)s>Xyr!HBkj>&c0-2d|8;!UjV%0FLG~o22&-Ge{-@FCv67%jS58UetQ`lJVT6C7*`xmyLO61n3yyybd+>=62kW3^?_%mv-
1dLo)Xcj;DXahpb?rsX*MQ)yN>ic0V>LXdb`HAVE)zRVriYUn3GlNfhNL}K9r#E-nkUiHyvP>Xdcxgh8$GMy8Pqh==|ID~ZK+@stGKW`xUXF>;a{NM9Lh*n1
ciM|=Qi9PKSDkB({ms=_M`SP6DOf+4yCm#oBM)I<{h>yviCdrwZPx6vi-X?Ax0HZqlb|dMT|pZXUk3Rrp7+z!*J>h^VK(>&zd`A^$dUaSlX3SxVw*RcTk4gq
<I~$9o~Beusq?F!m)@Vn3nfBEWWGnP&>s4Ki83R@{Q$3;@OpXt-p61OL0TKf#I?x_qdv0cn^BU#fJ?=3CxBg^CsEFx&F!`Uwin#i)J+i`q7R1OT=?9e-?gO9
pkj6~FOre`nvun+HkEzj69y<jK4wXpUyozV!aO1EO_J?vX<-1QeP_1r(wo;2-aMf47(pLs^Vc7}qY9(&tNyXyRgiMkx{Zbu`SZgZgR~B(dQ?^`Zw>mV&ly!^
iZ=c__43Jjd@jlm_ct*T^l09uvP<diLa)vRW^5>cncz;J?d9@wE6V*A=YFcUiy$pInHcm?uaXA|3=E5g@L@%l??4kOo3<0XzLYG@VZd8LMu)>33k<@8fFFx%
x-@2EG@*gohqtSYKijvZaV7;*o@S&50O~=`JU0uYy!`0?Jx6>xd^*gQ>LztO=#)pjfiiFaJOAU-5SIxqJPKYg+ApW^-Iw$EZeg$7^2atog&&3i{Jmu(EsT)>
`;<RR51dFE16SBY&soA8v_u3}xw2)pj%zFZ0m?Pjj@r*m&p%xXwLnfshu7gi7?Vk28mj`RH)~uD2u0`Xa|q+a2>f-3yx<5BD5miDdH70x+8YugdT=lbs2m-J
$t4o2p%dAe>6w$z;$l(viLZm+gFq-@Q8uEnx{fU8?}r#6l-NYa3ocI7pR@tGqxMy-mzWRMwL~ZSyO9u~jqD!L|JDR^>i?WboS9A&e`;Q9IcNS}_BCiw30L+&
YFF0U9<!$1Wgu&jne`UzDU~uvw@!Ei!5ZyC){}T<8l5{i_I2A58xxt=BGe#=uTeoCJea@ZwnA;fYR*iE;wwUW@%k)G_#~WVNg}CZ%pO~B*b1a!dO^|+3+<x>
2)&uM@jJ?Ur|gX@>O*#W+#HlLx%G=92?;c=O4wn1H|H8lxJZP@iC>|8>!zR{LNfyr>VRnP!15-ZhX<)u2GKHggHG}bP$3hd+DrX;tyR@x@3G!WT}zZV(aTad
9((-#225nUKs8HdTvoN4fvkDu%+alxzi#%41$IrV?fvK7Kruebt$GUWdyYO{va>&}Uwi|`989=vUa9x6T6eS@d9*Q^gnR$Mb}CVM#CAcf@DcL*h5^%GjHn1l
Z;3^#+Z=Kle|i-9k2$ib7YM9nDg^533dxxKAm7@?&)$9@0G~qVxQ_pz;Sw(m2KeDN*dwR<R#CfA{Dk|Y*4X7R*xXw688xjz(WEA8=C6De5KMZyo6iF!bN@cU
u})Awk7dd%uvSbRNXVc=!ti2;M|pf!`a}6BtKu{-SU;5N*@WEKPtSmJ3J@}y`|zRfWs0V2e?A=RukIQU<{U)_#h*(({0IZ5{qY@iC7_iUjAN04C7cM25%3&e
?XfF6{uS#vH+zB+{|#t8QML3xp|o!M>?ed$hcKFiVSHaC%{iYKJei57g5~>o_AKO;8K>zGSV8<LUEQ)vLd)XA|LlV8yO4j%h#wTnLvH4=QAu2kFg#EEw`gqF
mkW!!%+5{^>*5@<r&UknpCaK{25P1Bo`{&&P636tE3>>TXQ5HPxZGPAF;4+i`psK9tIM{k8$v$_q}P$shCuk3GV^+*5i;4ken_**Qe$?&ehS|@$f<gsC5O4E
(E!j~L;77esQr;=s0mpE4wzk?xanSZ5a@B<?>cnJ#5`<vh1lYm{L>Cs_@0D19%z(2>9h{pZFpbVGl*svc>BuOuI<h9ctN`bka6j0{zAoL+um?Hdw^_&JfH7M
uSUCvI_+>FXt^7gFa_M8!OV`M?TICQHvzA_Z>9?i_+qOu%lHn5mkh)X{uM;?8{hOvjhNjnz6$D52A#XX;I|oT4lelVGuR#nRJ@ck_T35)0us>>KPkGREO7}$
2exaF>-XwdxV^2Wl!1UFAgY`H1;Zf-NsThe!N~326oA!xvx)c9fZy4^nTRmsPM48MfF$4#q3+c^Mf6!lLCkyLW#~-S>Qiy!4ofMKPf=!cL3);eGipGlrTUF%
KNq0_)2{wujTRfNnj?~Dqz6<u4r5Pn7kn;~=jQi?vrKj`EO{uiaS8<(E<UlfqwulfPLiU?+nF>(8UzKj&E5tCH*z04v$>kdL?P1)dAYrQam~{Btmem;<bXcD
RkpFOh&jLN>dFq7-+?YiL(Jw;c>&AU4RcxzFO$b5DQR6d;w30vG#yh+kHT#2%^t5M{vWipB0-YSN}<slo(qtPn!0!dIU?>$epG|8-f*g(v7gD=bhPArG+4ws
c?I_o)z|b>^dFzYbmEjeek_}x{QeHE@d6^?LiD#a*6p<v`gr|dTnO$|Q#q`%`N7fZ3#D_(m%O1wwLZrsZOXOOhof&>@uK(1hKone^e+Nx>rDQ?<g!c+8^$m&
r(&uG8*N->)*0Dtj4MpLxAux8C3_+ccC+e)*v`kW>PaKb^8OW5h^C6Vh$tGi%j#m+DZoq$FyX0ZAe5@R`PQY-y+Fdu4zB@@D!Z18Fmcu&8{olGPl*}~!GoTg
iOiEczcT{%j2SY_%LZgFP>lr#TWCajp|c=A3K;+%`i+n)b(Y2_>=ol(cb-U`oBg6ANmihz{MmqvpNKAA3i)*~Uf#{jTgQ6%p>jvN#eN<Uo;D4mgxZrN&9sXY
VlDFI#pbvB2v0=Blyer4zK(&Qj5}=^+I?B>=EjoL%xzB-@FhU*R)-dpH13e9i>0eWJpB{BiqhuR3KpK({N;9cYu~mnfp#)ej<N<x-r9K@{oyzgr+A1=QtcbI
7sOr2b%qYUyb^0;VU+Nr`(cN~*mKcGk%*t-h3D*{N=25Gk!I8x+i%eV<J#<j+}EwH$zF3g$Pu$xXY1pboJ|gq9dOa<!1IZvRX_Y?d8xb{9Tk82O_6uEm?@PB
4Vxf2@U^_72}75Epy!P3q12lJ%d=&G?gr)v_*(UE;08X(mr4~?razDp3+78@E$LA-fCF*ie87nTs2^Gxx2f8*yEjoOV|YeZ%S*DBJb((LFcf4;6gZ`0O?fU7
tK~iphYrd_&xL|p_tr2q{p#jV?TH?|_S38<bswFVK!a^7XSbWnWn?&d)pDS^#N`<OX%2fdj_?-5`pC5D(1E!OUkX`Kg~tDymc5MP2znT4g2|p2!ipq<V#Ab7
^-ZZc*=?<7D4NVjJOXj#EwJr__%K|`36&rb)#EH)gYEoH8E+_-uSC0u88#>wRUB^0#ZhF1kaAR+wU*raj06XU7Sh#>yTA{CArA_>fV068Rj;JeO@4fRx*Ieo
$9;r5b6rM4qBcb@FH%Yuxy9Tw=KPc~BlfNDn&BG#wiJvRBbLLog2%`4b~AySoP#K{>T*_5#B2=JsET9}T4@Tq1_Y%9?@Rvs*$5EDJNl4%Vi_dN+MP|K0^NjE
D9QPb|ELu;Wi#BU%tC83!Yw6KM(GO&)Y`3Ao8ZQLB17mh<4-!uq_Jg5;2THf%hj0W3E{Aj)iNP#)e!sY3~}g>?hbW}$H@_-*&C~eYB?kCZkohbdC+_mBJZw7
?g)%C0kCSV*`2(Y-Il8mdM>beebv8{6~H|RTFB?QZsW2r+8b23)F~~iS&>qzuODYsncw`Mx0gfh=chv&i)gQCz8HE|wxk^@c$4CBlqxa`8c$-`K|H|FkU=Ex
FP`uX&Ay&nO}nLpGJe~+RZj5epsBQ~0GpgO7KnA@BBXdH9}@0hP6BppzJ4_N)M42p<~Ccsawx)RQ0v56FvwcDw7a$|E6o9sl--JIO$Lt7XgoNv49ZoYH7{p#
RLD(wLsbpVTz<K!C?PaoaZMa^bvz<31*!|GgP|Vcx?F{)X+^SN?i!cajJoSvz7*vWgoem+Nb1p;`wRD^No;*boDZK=aIX=gbuBvXZ?z=ys93m|iyEhd^KB0y
gW8dHw(@vtqrqaRvt---p~T<5pY`c+N(Uzbio<VHISQVQo((-u%N|nIFRGfQdtW*LNa0E814=L4HN2|3weasv#7HjH=|YQFRVhY8my6ue%-l-C2{v#^^)n(4
j<!yoarc<<GHUx>z205`ch*KjnUr3q%SKYJoN&$Jtc8u)0-#4dUB6AV=WT3llvag>7FVk^e?i;F5}N8G@Y?gT;u{gEcTt-#mR8-|95b5xicU-YDetSfu-(um
gB*=kHwokSB@W8a;#doo@eNP7#R{frUs*pkn&hR5F>PHBuN(|~dYn4Yz$DH8E&yHKw^dB_cyv4(Gt{)a93ocm7h?_KW_*R#dyy{FDJv&Q76(>OhxwW+fE|+e
R@8K&tmn7`70^v4L0b=kql=edelGEZ4ZKx&<p?);Fz=z4K$hu4v^32WckiU=Wsm<}g+G~K$dGGHh|pZ#)2^4;n#lI~oASR=jMA>E<MemAp>W;R9mjhBpI@@B
(0EZI6H-WEH1`L~>bL?YXWS+)(6MdJ!&N9DTikApqYi%M4=d}9in#1{lE+&-YE+q9y=tf3LRVgt5iV)co6gt4s#$#Fc(|EYkDJ9h-mc?7NvYyVN+bDvQELJ~
_31?#J4qS66|BCbJ1Q9Zqj%;(Heb_$%)E_e2T*M-?{}A)Zt?Du^&EwjRLt$I9Sb+X43~3>s9<F8(@rgiYvWaP`Jw^uVT2R`JzK$888y22?5z{WUKI&y_<zW>
ETqdd63z+1fSZbmWY@&C*=2>^%1FIF7XOUjiqYj$i?0x=mn?vvHt1RWM~L}l)}qlM$799id>cuV*O!;(A6E?sqN!(?AAx?ZZ~j$#W#+cvRFW0`m9MfjiVsyB
Srnr3dHs^fvr<^UY)69vMKbA8xtS(u9CbNq<dFZy(RH2}U}2a}(F`N2dE_2-wNln!DoLYd%{L=gu#b3w+;hKW;HuV^Xqk2)xx%IPubyVejS659u#S%M24`@g
vMi!7HtFU}{uO($zFU!C!q5kcRCf6E+~Anw7<b6y4CX|C>2*}Q*glS&|3{0ZAgJPM*8!z&wOr7WzP#N>s$q&K&hfPo(O$TIe8=W${Zv`@KmjZMg~s6;HW=pD
y@0k9>4wxI@gwa#oD8VqP(_sO55Pt^<xxJgo;!sqExGddH936?NJA3u@4+F~m~olz$Mdnxc;%dILBSghyW|F1@4mZ)cu%v&iydlp{Jb57C#mDErbPF-sE0?)
Lwc$=d$wjHkQYS7t=3aAs;@XJXH~Y~2JUlAh-#~JoRa~k8y>IC5&CJ;M1|TKZIz01euKpZstT@wh#C&#A1G|nyqbbr<F<nm@67UmN&U|@v{K_y2JKbra{)&9
?%@u#Xm-hRu<x3a?KdeEY)?-xV9eM<=|KA%9V#z7iamamMf8*=4hC}_gEE@dG^b1!(*ZrXx--aaI^j-COQDTqf<!cnp=IP@Ha<`6DWsJQQJbkR-Vt_0(dcK)
uoH5&i2pO+yB+mdB#n^_Mb`{HXL&9NecH-8GbTK~N3n=0`bTtT_4T)@%x%cs5&bv@>b9oOI2Zq(!`>vu<VdbPluuiUK&!PeaY!QQ`(aU3{Xtk8ju{BYqjuj7
LG1~)E_6M}fqMJv{|l|CKC_S{8NV`??7JS?i(vrEC>rGgtW7{Y9Hi9%B}3zPp1}Z?K-2oHNwQd2peHVs)Bt9nEozj43*^9=^>|VvN2~cgl(jsQ5a6UX7BOA`
ZG44fl<Xm<nV9khW!U>bTK~wO)}~yrCg#PYAAVu4e=<2qghJ9uLugV^{{JgYUgO$*Ld98R1h5hn9lGx_)Ef1NS*#f-0OGX>e84YT5~UMi=aoIJ5P@D*{yoJ2
r!9`Ka~>Is?iN)vrlu^i4L3en^0!h-1~Y#bE=&2;xF%cE<PR;EavClR8*MWP+!Rb4kxe$kEWTbbuAZ-#U)FqBpZy(`P(<z7T$3C~i`lLrkduuM?_4A>U&et<
!6N#~uSPxicu}^8k-$L!M%UGIV6ipW4CuqIJ?H!yvVT+gJn6&%ayUJhk`|vO88>xFAa0YKn<i5J*CbSmwgQgSh~7SDV{OfXIeY)Sp)^WYdb)nh0`7sYO%pmk
uTzm8)a+s1N%*un=CXZ594SdT-YtnA&I)MsJ86_rA3t#vZeSF7HZ}+e5Hst`;0YcTr&k1!0y0tSOViQAm2SgF8q$%uWR|f%6OBE9Dtkdn!7n}!2_U$87VCdR
$7{<oYi-u_8$A_tXvbS&@_<^dB*#jkV=ikGRiEIQk7+v$T)>1;iWv$*^L-YyXZ)1NXMCY73+dYP*`=D&4~%Qi8|ODF?)&ij{g98o<c6t$cX_U`f;cx8;*UH_
u7=zGP%La@c<P{m?JAJrhBRSki=Zf2<$axZyL|%ZdkzS97(wy*eILE>fZkM>&~;)3J-yvQ99`80U$juyA+EGDeItNX3tZU8kcfuCH|o{W7B-i;b9|}@Cwsb;
_y`FhDOZ*=Zht#7c}32rXRb?OqAD+eZ3`!29dWH`vzh0AX4al%ShTqL>%B!g3WJ~q5p(h}9u%!n$)D3=gUf4Y+2*S=aQ?K*QGJ%e@iW%ibfPxv5bsUSa9Jtn
g4U43$3u>;ZLt+!8a%j$fkF*?+$W3TS{wqaIvV8Uzsj0-5lW4>%C2S#5&JgUcg2?FS!w=2^{~T<961#G#|+qKjgs9KIfI&cs$+!qA+>+gA;<q-Dn>atlUZmD
KQ++XJdHJ6ZV-{n_x?&dy#?m+s|pM$8Q-{k65t5;li0HavwAX6_yU*jDRjFQg|BqM#7QruXI`srCmrwb&x`efTMnNj%M!uc8(&{6RR%kVpPVqK%GsKE{S}mR
JSm2YnX|#T&?CLx<Ud1WHJG(W)KVFPZJ&enj8gqd5{<{BGR8GWi!J(t`vm+Z5Q)QWFn>;g#ICu+KcUrEz@3ZJ8#cACB(2S1;5I161R^5L2A=kMB;fM+FoRb)
o5vR7H-?VWT}LhHN=Q}Z<JSkwDdz<X7%)nt2S``+g{?jHk=?--?&VBmmO6E-QRtntEd46l8!$wN&X2r!9+f?wUsV$4j@gm#F4TNYh^jBjB%^|72_n&9?HZ8*
C`a3q1@@AGoFDCrEVunSv*?B*QiY|zrq3a=ZwFzqr1&XtFf9Jcl<UwikY=tK!o#8{juJTC@CC6{)&_xs>?R-iRvw7xJV723fa;18L7XU|2m?D~<)-)Ge0A78
>-gAji?QdH(z*rW+o_&(TB}4Kh5YNz-rD^N9yuvi#S3mxGWQMn5dF13cv}VLS<TD}PO4(Y$8uE*;hj5r9rHmxu#|vlVq$im(`BkDG_!{A*D_00YPWQDT$g`Q
$?M^IC&^z=g0mGYMiMPl5SDz6!)AJR6y0&&39Ha8@Hlx<G>}R3)HKE5`l1KM*+K2aL_XBQHD%9{X3}&N@&v?2DkHTd@bp~5Qa}lIkMM06m*sd0NT37z&9_8t
VXKq7n%{$?y!E}O#!qw#WW%JG(C|Z+NRB&t)X9t*I(C)T%cgPUeT@GU96I@N->tB!bxO5>Ydq%>ei5d%0bh1zBupWx-#i84Epj?U-f#A0r{?BFN(!#!!TgTe
u(=cV4cF{yJX)pTr~&}s;mnz4$vYE!VM>s)yWbhOe{oe01b4za-a$QjSUT_UUlO(1tKoVD_Sq-?gRg&lVX}TGday?5C3aO~{VQQVRXwsF`KZkq(Cl{<oAQW`
UeVLfS$$x$^zU4af9qZ;d4lM899A-)rp14|Nn^N}z8X&MICg9HHAve%A2>R$%0ueTaHID(!rJr~o*$!Ay68LIKdk+_I3O7(;y$d7!Gsw%=+GM<N$~Gy{`NQi
o%o{=<#c!F7@Em9mH?mhu()A|K=L?TeS%4L3j80Qb6Nzf2~Y*1`#p(+=*!h!ik%As(90m}ZDDBxGJk0!eGSZQ9D+&Dx&W?dw}Zu^2upQtADbyw_)I3B)twj#
OG$rwu~NI9F8WJ1^JxS;_~<XXnGqqxM{wMLGuw|Lp{X^D2^b3B=Z$+6ZIMbm1&AVoa0Pta{<G)=*DR{`<l}Q<`~v)nJ53_QsxG`^GK`^`u)|D78D5M!*Js-a
4}*`Iv=Mo{ojqWYXxyU*o0WFbJ1xP5L)eN^W@?u1q|m~ERuXyw67#co{C_k@em|~X9hpW!MmO<+#06(QiGPLu$S8anL#b(*VN<Lu+kN6R<U*Zd2qo!HU{#kP
+Gy#^&_)y%Cx`v~k44!3{}r-A=V0%gF&~3_W&!6Lx%{!rj8cdq7>xWCz$(#7SMEo5ya~%6LnmgP#&9A8fnY1HCh^#^?DMk)=MB$m1+mr%SAmjqqEXGUullHo
o(uHs1mRhr5w5~-HR371uti8Es~qa`GLsX@DLJhm#~PVlVWd(y*jn}WQY_)+6opA}6*^hfwuQ+~3=scst;5zMg%nt#u#+L$v@!4ziFfWoy+-&=oG=L1b{vw}
a%*W@wABK<1O!Q?=@z)tTh%E#gi~VO$8dQl2;E83Gx(C|>~d0@mY<t(hw!>JGDU}hn{{!_hG*A)H~tG$w<33Z^qCjRi92bOCRc+69K^P}=AXM!k(Chjp_)2F
S3Lf$P-^AF?M|*(FfdsmkCdFBKYNg=KPtQu{Bm~|W7Zizeo}~OK_@lq@GOHRmkbU}2}k~rG)f5^z<VR5gA^L8T&=mLw*rvNyjamJK!%uR8f!?o4)qe+DllRc
b7urS$zh7qWtbNz$%2J8DrPfJ%cwh*XDmCI{6hcoGs$pE51m+%-kzQrmBgqq-YPXLYp62w=}UGZJYvsz_<;^P93}TIk^Bm6udV8dNdyi!Qt;V9|Lde1W4vNI
O4&G`rL>SK`Ztho_c$!+un}5LA+qRiif~Su@VHlHaLnR1Br+C;&ng_DG9T#Aa~#8Q(oC5yxqpCwbL2_3+iDQi%8rx}*>#U8=%OuWwDhU+Cj_32vx#4LUxZik
@7CS9B8j~2eVbdAa0m00UE^yVilMmoff}${y<hv+e=MOPt-V>JV92ItM(2eSYCgUk)DMXHTZ=I|=VHlb+n0vI^h7k~CF<^17j%vA!##B+E@xLdw`%}4o!~@5
$$(;Vo2ao=3*ff?M$snGqsFYj!$ZVeUzW${$&$^5RXezV+sz2Xe6TVVr=mB@6%_^vl%+&l(^NrMcKm1u>L|ArJ(ZS~^I-TxuOgY;+JF8_{8bdlAA$&U%;<gh
gZ_yL=<?M9a-?*?#28^<@zf`>=O$qAI0mrybmj!B(TozK0qjqOoeKAu8{Hj!K~KwM@W`B@weZQFH0Gtqn1PX%#joNr%)NJG$1pe?$u5ALM<WWeQ&=`oXW}O2
MImZx_kt*`UiD{0RRr%;?})m&^9m_>NbWH8mOo^ZukmMGE0{hG({t^w@=WlY*V}ZY(6^SBY8TA6$^Qh=Vh*uL&nW!Ea-sQ~4EL?%gszr%KLNgOIW+O#63;oW
9~uqu%2gxN|8sF%6CTHA{k>Y)yNBL))hcF|_neh@`Sozhs+j5~gP!C|tsROFK6-ws8fC7Be|nVhj#doPX-?MMTKI3JBtCk>ZE_P@jwsY@IAWT=f&A{%p-Ewf
*SuVNg;9*Mn4G`6A~jz9U#d@WDl^nzMoejcO*%I%Hhj~3EZs=vyqN8R!FTyT#2TNyfNxxRieK+g5i+Pc7)v!NY|ZeIllBice}M7L-7bUn+I?Urf4frwckduS
G;6|7yS2ON4C3<bmL|dA0&VumVtL|}=X2?!udol~Ra!d5@5Q~%N+pdWWA+nC_{!ED_X)V#N4LeAMbM?h#Oa^ZHl(s6^afTt5LBSQd)(6P-REvIpCAiOpG@SD
A`|5?TtiHZ*~{3yWe)uEH(9DD7+K6Q!QbQ<6L~o{<1oD{o7AL(xHB~!z+eIjldf#wO)LPkxu6O-6<GGfqd=za<74Ol&_e?#?3r9x`7)Y>JKf0NuzD&bDIc>0
WCs~@{h#gxYE9jZi%0V$!!c^<4G;z_lpty)sDKqAMG}K}KDv);UwO;jIW5L7VTTD5e28Ufr;dnaqZ0QKjal&X1s*E6iT6eg$jWz9dHDMV>eh-LP+@)X{m^l6
bN{U90M}TT6F&*9z5f;%VmyZ=gPVwcPlBez{*eT@g5)6mOLMX0$+niXspd2TZwsX_&KIE^;cD!tOb<n(0JQ9#YTwlS@tak&QI7$oL{`N*Uic(+Oep?ykOM)z
{QGet^90`4Od%4|Yh#9t_pwjG%4N`0!|2@AFc6V*e-?CNd|@`SAT$mt=h}lJ&O}qUi+;NKrR8IE0oR~T<ewpXxpPPXTGy`I1*quK4DZ}sKB@v@NJpaEY_f<$
w`i%a!|w2Oqn<Y;`pg&U<uI?U`&dY&h4OURAOB5f8=#-VX7{axWRS$n9B0V{M$_qHL+Hv{OgG<jjV~C!izoRcCe}y7L6hd4P+vr&*5J`0POZ_Uiq+)#w(O!y
x>+d;uVDlDT~>N&{P$rYZcCrya^8JHxoCE=5yvzRwF*fsM)~F4ED@AT=z!naAj#cYQF-ZdBESYNDLF0z3Uzk`sWF^Zk0ZS*SZ74XkhF;v>%>9F;F^>wamiG1
ZlDeez(U{)?#IHazxToEMWvs`E}=9qYy4Y|y(_gbBs6ALo}@a7;D})+bn10(!>k2fA<_%WcM~Mw%I;fbeO5Rn>rk^$2n<z8^_C^Tr7=N_7w`g`_e2rl>}HTM
#tiLWYv+KM?IvMDs9Z^1=3SFlhp&vZU$;ZCn3jf|r_30pv8>(h{Txx0pN-HrD|w$bpRdW-4l11!NV<KJu1J&b!5ZQxO8AZ7<;VBUXJPqh$x?7|1D%Vb@Der$
kizF@VxtVM9v|gF5tfs3z$>nxk$6wnDWfNh6I%#?m4?jE12SR-Dp#O$v^IAqhV=!GW)vb9I!y`^oIn<va4uL58MJbkhRie+gdib734tN21Q?9+oIYrm3GobC
06mzvn?BB|mXW7!)4`;T&p0x(5E0y(*wt4?E<!w8fGdyRqMQgKCTC5M`?C-0FBpEpp1^O$G|y;bJ-e7;hd6NzG9R8rK@LsoaVouVwnD`mM7#RQqEE4)`m73a
KIeayfWf4LXVv2vyYf5phz`b*_7`VEJg+u_*V7CfNAr(H#&TDqfLk#Sf0Nt^R7Km<!OT`FR|27RXNhewGRwdtW}r+t*&4-(tq49%3Zb^yv-g<X3p43_c1hM+
hWDay72gNu)?<Ac#QS2JszFhOMxq9V2pl3&KaJd#JQ!M@d~|9bgX9$AF^fu?g;J{Jw|+*a=eB<90_^QW1FDAA0^~OS^B=iF@eVXWR_m)l-RN55XwY|P9^`be
f1EjYUjQ=y#*1je-%#d)us6(IVCxBWf69;Un0V_M26mUxD{gEG;xQafke>D{W_^NZ>_8}KbAULTC&Fd{`cqn<&j6p{k+tN*Nzpd!55vy1Q`+&k!CHFK{=*`0
oQelMsXE1+()@wbe`cOhm%lh~D(v_+nf6<f$Hz91pO32s->E!j@G+e~+zG`G=lAge(|=2SV6&FMj+!6LpwhnO!&__#fx;4lo2F2=3;(9X{L19gm^Uw8jHS6c
)43$OdrqsxE)rTJ-@`GyrvuwVi%}4uq=bG&F~E9E*hTv*1PU$O^$QU&=UyMTyPzE~>npIJ24@MnP4w$kaa`D~&#-X!<JXTi(WkAGpv%u07fkF8IARn3+aq-m
59^BSzR!9Qn9{<;E<iP2MGL>N;e9?%1M;}N0lR}*%zshPE6^J09lc*FHZ{iP$BY36Rf8%aJ3&*X3AILak{8h_FEb<x9&)90mE+Tp0HVe{AzELQYJGfMotiuA
3sg7QMJE%eQ{a8jDVoY>iaHJ$;DcSvBS;qI9L?R2QFIs|e6umF9NRfuvgKF8MCgckdxOr+0+~XlTpNgHd`Dyg478K4w;cEPd?B1j$_WY8z&=vZDKK@hThlB3
ehA$Fidu^?swTT2%jvRh6OrAtGXR7SV<^XTR~RD^as#LyDcxVwqbKZRFUv9K63Y}i>pM+f$_UInl1b<-cA+io6}*s2n;D}aVYRj)0XVL5U*r?__)3f`SdKrR
IhM!{)ygs+uls3pjCqMRkWKFSg3#I-Fy;x-VMs{0l}WS_n`+*w$YMsf^C>PR<F3ObUVkM%(%gW5TZ?yRjiViD{C{=_2LQ6G{unqd7Je(gOu6>j=ge%dI0+bX
K8}=veAT0QI(<-`z-Q!OY+6W@>Muh2EiIOU^X;CU*Ju&=*lWH!ApP<NbSHC`EI6nWc-n;aWpgyPcCjHDr+djgi5Em-%?y)(ZPQ`{Jh9n@9N%V)*PF4Ikk73M
H$|V?ga(B{_={k(14i*cbb@Dac{=N+-wzCwAn9+*NI|iqUNI1@HBI_qcZ)16lA%YCFZn}*U9pz>V*IYZxdzshf4L4lY3GAhwf*B5zct(5FCCl5zFz^S8`9uj
{BoXWuFkszy!<WR^0l8$%U&v7Bpt?3{F7RNB`#1+J021fn4qCK&x*e%z_?|Uij}Jv`A*$ktTyH_<pKNOo3lMyvZgGb;S+HaKO2FsC*#lC6TbHB9U((HyQYi0
ExO3Ye4wHyLq`MOyhbK|7K7$hn1bFGI|V}FcoXAh*s$-UFn#$_6vo;_lwI@_c$tQP20`hAIq!2rzhZsl7y`*Kmcmng29?Fis{efF{t)C#0Ob4~7FzoX-nCS*
wY?k0cOGbh_0GbrUm*a2&ICcuLL33U+o%<%5<>b11M25eJ9(Y%(kh$wP%XbEZEq0&{s>2y__mbrMf%R+hf!fKeycK*-r#j}{#a{ooFswICgpubx++Gw%%)gT
?S?X;y^!?Csm|4m8$?(tjT?wRVK(NtPrax80a;>@|NAs&Jg}??7_G*&C#*T?g>*5&v_7u=o>klxwgu7@d$+n4M{<6|V??A5zXZ=9{_^M?wFs1Vl1=%_z|K`=
==y>RO$~4}=MqjP7Z8lFH^iJ~E~x3)!H5?z7XTPU{1)2S+rPM#o3^V$%vD*&1k{}GWM0vR>$7aPXRZ$k#1kww%f|Hh$<}On$J!?>?g<#nc<EH4a)&@<{&8Vx
@YE3C75Jni9<1#>8O9v3A*56fq3HyEE5Du;crH4UsWaC8j}(3u0UWxDYyMlUB{474=*V^~IC`uUgVYB!9v_W~$br*yT%5D4l-FM_tdUvDr-IPFBNWpt-6isT
g2w&2%4FkTDufXhm-F4hPpVcPDx@=u&d?(veGDfEaX=~fk&69VDvo^JyD2MdwJ~bKsawWgwB>d#l}{*71R)fy5_TbToj^Wcy&cmEA&x3llOq8aJ6Ju%=I3G+
c!avMYIg(2(Y?cny(ivq3I|x~*8MtyI!eG&hD={<$6J}mr7_r!rP|)pQ4D8GON2nqJi`u=`$n7kD(}u^!+OW%=$D$Al-nUsQu;=u*HYrXYtfNJKn-$Jc5Atk
k9oQj^GD>Tb(2QxBX_;_x4gFWZ=xz_cqiqdn^XqujLP`AB5YKX(<8BnkCZqQCw}m>zqwN(F%+(IR{2A#TJglzFxkkd(Qz@bk3z7y)s$#YV}=@SZePY7b|)P?
%7D4BJ68Ce(16m!AA(U%=-eyTmAoT~9LGsrcFcXL)o1X#+~ca4@a{Y+NU$-#*#Gi0O0tuk&BQeUOEZFRJ&~$e#{PFyTGw<43Rg)Gwku4#f~InVvG!*}O>QR{
5jc!h)FzrQS#^ZN6asY47?N$Bd$Sio%_XlZB=Z!q1HXl<cR4Vs9bdPH3$m?TN#Mb6^^PPIfxE?H|L~5_Uophkt}=&1Gr)*C77V%ZVZvxf6|LQCL>B<0x*&ND
QI!d+rs+x@vE9LLw(%!3wUV3+xjD^hne*z}=-R#VaYdYe^1~dItE;K`$LQL#HV|W&*kN7V-C<NH?lajX)?3PieS!1c;g8d-)+8ctXWX3V3<H9+bhePA$jiGT
118_Nvc!(smJxSy)NjEKll&6yb2<fy6{h&o|8B{Ai^xg<I;Uawpl!?IIW7*c>kotw6qjIM9A#fHBnO2vb>c_@;(`WPkSkP8ttteh@e|z*edv|TF}H8sP2<FV
y_g0CLLz;NT&e!~9Y}gwjXpJZ!W@j2JIntJ9n<H8P!glP`0`PAWErGPfsEWnenOb@D+&ek-rFv5{A%GBZW$9N%BbT8YM-sN<DxfpHsZyNb5wL*@r&H>BAgbp
zlKeh=$^=JgERkso>BIk{<!tk9uxx#2(iK7IrJlT^ERCa5keNk;wIxMrT2>qh<;1~8S0xg{y0Q=%Et5<_0ZWXB#OknmR&SuFT;X{TDfb_PUNNs)TcU(NCyP1
W*t#Re$JrS(%==MCwQmshN-{{7qp5<K}1EH5+f;Rm`_!(k42pOY)*U3+aHh24;!BG+gFk@!5dLb@;~dr-{8T8MRsE8uv47RQ{b@2m>ox+%S~ow(8BGq!|v@`
MUdo-2l~TOv*H|&xL1s~Y0NR6@b^J_eI2CQfXFM07wcswF{L;jzhcUL{v)rrNihs6ZZq>BZX6VKc3Uu&Z+e%pAMYU7Iqe87VGAFFj;V#b9YSYzP-)r?OsB9n
2SupIm|riJJ)mr=akV5c({@&|LdgUDFK5ggrx_Q$fwp}21+wEbRe@AAV*2Aj(b$X_3tm0VuhV9f1B!@M3>Q|o^sGyA^>N+V+#&z~lfDXUpj?bE00Hcv1MlSo
aci4KvBYQl0ssI200dcD
"""


if __name__ == "__main__":
    packet_main()
