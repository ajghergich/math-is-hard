"""Independent count of admitted corner masks in any half-open interval."""
import argparse
from functools import lru_cache


def count_before(n, h, w, stop):
    if stop == 0:
        return 0
    last = stop - 1

    @lru_cache(None)
    def count(i, remaining, black, bottom, right, tight):
        if remaining < 0 or remaining > i + 1:
            return 0
        if i < 0:
            colors_ok = n % 2 == 0 or abs(2 * black - n) == 1
            return int(remaining == 0 and bottom and right and colors_ok)
        y, x = divmod(i, w)
        last_bit = (last >> i) & 1
        limit = last_bit if tight else 1
        result = 0
        for take in range(int(i == 0), limit + 1):
            result += count(i-1, remaining-take, black + take * ((x+y) % 2 == 0),
                            bottom or (take and y == h-1), right or (take and x == w-1),
                            tight and take == last_bit)
        return result

    return count(h*w-1, n, 0, False, False, True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("h", type=int)
    parser.add_argument("w", type=int)
    parser.add_argument("first", nargs="?", default=0, type=int)
    parser.add_argument("end", nargs="?", type=int)
    args = parser.parse_args()
    if not (1 <= args.h <= args.n <= 13 and 1 <= args.w <= args.n):
        parser.error("expected 1 <= h,w <= n <= 13")
    end = 2**(args.h*args.w) if args.end is None else args.end
    if not (0 <= args.first <= end <= 2**(args.h*args.w)):
        parser.error("invalid half-open bounds")
    result = count_before(args.n, args.h, args.w, end) - count_before(
        args.n, args.h, args.w, args.first)
    print(f"n={args.n} h={args.h} w={args.w} first_mask={args.first} end_mask={end} roots={result}")


if __name__ == "__main__":
    main()
