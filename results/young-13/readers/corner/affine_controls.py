"""Compare each symbolic orbit to literal re-anchoring of the four box corners."""
from itertools import product

import manifest


def place(code, slot, rows, cols, size, point):
    r, c = point
    if code >= 4:
        rows, cols, r, c = cols, rows, c, r
    if code in (2, 3, 6, 7):
        r = rows - 1 - r
    if code in (1, 3, 5, 7):
        c = cols - 1 - c
    return ((size - rows if slot >= 2 else 0) + r,
            (size - cols if slot % 2 else 0) + c)


def check(size, h, w):
    corners = list(product((0, size - 1), repeat=2))
    marks = list(product((0, h - 1), (0, w - 1)))
    poses = {(slot, code): tuple(place(code, slot, h, w, size, q) for q in marks)
             for slot in range(4) for code in range(8)}
    # Cache the four output coordinates for each board map and old corner pose.
    moved = {(s, slot, code): tuple(place(s, 0, size, size, size, p) for p in ps)
             for (slot, code), ps in poses.items() for s in range(8)}
    corners_to_slot = {c: i for i, c in enumerate(corners)}
    board_slots = [[corners_to_slot[place(s, 0, size, size, size, p)] for p in corners]
                   for s in range(8)]
    choices = 0
    for triple in product(range(8), repeat=3):
        motion = (0,) + triple
        images = set()
        for s, slots in enumerate(board_slots):
            anchor = slots.index(0)
            new_marks = moved[s, anchor, motion[anchor]]
            if set(new_marks) != set(marks):
                continue
            # Each point of the old anchor box has the same preimage in all
            # four old poses. Transport the correspondences between corners.
            new_order = [new_marks.index(q) for q in marks]
            dest = [None] * 4
            for i, new_slot in enumerate(slots):
                image = moved[s, i, motion[i]]
                target = tuple(image[k] for k in new_order)
                matches = [code for code in range(8) if poses[new_slot, code] == target]
                if len(matches) != 1:
                    raise RuntimeError("not exactly one new literal pose")
                dest[new_slot] = matches[0]
            if dest[0] != 0:
                raise RuntimeError("anchor not identity")
            images.add(tuple(dest[1:]))
            choices += 1
        if images != manifest.reroot(triple, h == w):
            raise RuntimeError(f"symbolic and literal orbit differ at {triple}")
    reps, counts = manifest.representatives(h == w)
    print(f"PASS n={size} box={h}x{w} tuples=512 literal_reanchorings={choices} "
          f"representatives={len(reps)} size_histogram={counts}")


if __name__ == "__main__":
    check(13, 9, 11)
    check(13, 8, 8)
