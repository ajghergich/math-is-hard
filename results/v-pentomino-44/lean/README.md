# Lean proof of the 383-piece packing

The theorem `VPentomino44.attains383` states that the 44 × 44 board admits
a legal list of 383 V-pentominoes. Each tile fits on the board, and the
list of its occupied cells together with those of the other tiles has
no repetitions.

Install Python 3 and Elan, the Lean toolchain manager. Run these commands
in the directory that contains `board383.json`.

```sh
python3 check_board.py
sh lean/replay.sh
```

The replay matches all 383 Lean footprints to the JSON in order. Elan
uses Lean 4.33.1 as specified in [lean-toolchain](lean-toolchain).
Lean compiles the three modules in a temporary directory using only
its standard library. The final module prints the theorem and reports
the axioms `propext` and `Quot.sound`.

- [VPentomino44.lean](VPentomino44.lean) defines tiles and legal packings.
- [Witness383Statement.lean](Witness383Statement.lean) gives the list of tiles and the existence statement.
- [Witness383.lean](Witness383.lean) checks the list and proves the existence theorem.
