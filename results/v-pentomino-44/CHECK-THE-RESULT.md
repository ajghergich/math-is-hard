# Check the 44 × 44 V-pentomino result

The board uses 383 pieces. To check the shapes, count the covered squares, and find any overlaps, unzip the reader kit and run `python3 check_board.py` from its `v-pentomino-44` directory. The expected counts are 383 pieces, 1,915 covered squares, and 21 holes. [Illustrated paper](https://github.com/ajghergich/math-is-hard/releases/tag/v-pentomino-44-paper-v1)

## Check why 384 pieces cannot fit

A packing with 384 pieces would leave 16 holes. The [geometric argument](upper-bound/README.md) accounts for every way those holes can be distributed across the board. It also explains why each resulting case gives a Boolean formula. A proof checker reads the formula and the proof that the formula has no solution. There are 102 such proofs.

To check how those formulas were built, save the [input ZIP](https://github.com/ajghergich/math-is-hard/releases/download/v-pentomino-44-certificates-v1/v-pentomino-44-cnf-inputs-v1.zip) in the `upper-bound` directory. Run the following command from `v-pentomino-44`. It reconstructs the board geometry and the cases, then compares every generated formula with its archived input, down to the order of the clauses. [Geometry checker](upper-bound/physical-coverage/README.md)

```sh
python3 -B upper-bound/physical-coverage/check-physical.py upper-bound/v-pentomino-44-cnf-inputs-v1.zip
```

Use Python 3.9 or later and a 64-bit C compiler. Run these commands from the `v-pentomino-44` directory. The first lists the cases. The second checks one short proof from the separate certificate release. It downloads the input ZIP, the selected proof, and the pinned C source for the checker.

```sh
base=https://github.com/ajghergich/math-is-hard/releases/download/v-pentomino-44-certificates-v1
python3 upper-bound/replay.py list
python3 upper-bound/replay.py verify '3535/elbow-5x5-negation' --fetch --base-url "$base"
```

Expect `1 verified, 0 unavailable, 0 failed` after the short check. To check all 102 proofs, run the following command. It reads the proofs one at a time. Allow several hours and enough temporary space for a decoded proof of up to 4,196,739,830 bytes, the input data, and the checker. For an offline replay or a different temporary directory, see the [runner instructions](upper-bound/REPLAY.md).

```sh
python3 upper-bound/replay.py verify --all --fetch --base-url "$base"
```

The [Lean files](lean/README.md) verify the 383-piece layout. Lean also verifies the deduction of the upper bound from ten geometric premises. The case argument and the certificate checks establish those premises. [Full certificate release](https://github.com/ajghergich/math-is-hard/releases/tag/v-pentomino-44-certificates-v1)
