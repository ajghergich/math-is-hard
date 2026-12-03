# A tile that spans an odd square must be a bar

Suppose an odd `n × n` board is tiled by `n` copies of the same `n`-cell shape. Each copy can turn, flip and shift. The cells of the shape may be disconnected. If the shape reaches both the left and right edges, or both the top and bottom edges, it fills one whole row or column. The hypothesis only asks that some cell touch each edge of the chosen pair.

Andrew Young conjectured that the bar is the only tile at every odd prime. This proof handles shapes that span the board and works at every odd side length, including composite numbers and 1. The conjecture for every odd prime remains open. [OEIS A363381](https://oeis.org/A363381) · [Left to Solve catalog](https://lefttosolve.com/p/oeis-a363381)

## How the proof works

Color alternate rows, then alternate columns, then use a checkerboard. On an odd board each count has an imbalance. Counting the same colored cells by tile forces all copies to take the spanning direction to the same board axis. Turn the board so that axis is horizontal. [Alignment proof](SpanAlignment.lean)

Compare two columns the same distance from the middle. Every tile presents those two columns in their original order or in reverse. There are an odd number of tiles, so the two orders cannot occur equally often. Both board columns hold the same number of cells. It follows that the shape has exactly one cell in each column. The row numbers in each board column also have the same sum and the same sum of squares. Comparing the two columns with the middle one forces the shape's cells to lie in a single row. [Column counts](SpanColumns.lean) · [Row sums and squares](SpanMoments.lean)

## What this covers at side 13

Draw the smallest rectangle around the 13 cells and write its shorter side first. Its sides satisfy `1 ≤ w ≤ h ≤ 13` and `wh ≥ 13`. There are 72 such pairs. Remove the `1 × 13` bar to leave 71 possible nonbar sizes. The theorem rules out the **12** sizes `2 × 13` through `13 × 13`. The complete 13-by-13 proof includes the data and programs that check the remaining **59** sizes. [Check the full proof.](../young-13/)

## Check the proof

Use Python 3, Git and Elan, the Lean toolchain manager. From this folder, run the following command. It fetches the pinned catalog file, Lean dependencies and compiled mathlib modules used here. [Elan](https://github.com/leanprover/elan)

```sh
sh check.sh --fetch-cache
```

With the dependencies in place, `sh check.sh` checks every local proof again. The toolchain is Lean 4.27.0. The dependency lock pins mathlib to `a3a10db0e9d66acbebf76c5e6a135066525ac900`. The final line for the theorem is

```text
'OMA.S_oeis_a363381.oddFullSpan' depends on axioms: [propext, Classical.choice, Quot.sound]
```

Lean also checks bars at sides 1 and 11, a pair of diagonals that tiles the even side 2, and nine small squares that tile side 9 without spanning it. [Theorem statement](YoungSpanStatement.lean) · [Proof](OddFullSpan.lean) · [Test cases](SpanControls.lean)

## Source of the tiling rules

The catalog credits `@trnorga` with its Lean definitions of a cell, motion, copy, congruence, board and tiling. The checker reads those definitions from lines 32–69 of the upstream file, then rebuilds the exact reviewed `YoungStatement.lean`. The upstream conjecture is separate from the proof. [Pinned source](https://github.com/lefttosolve2/open-math-agents/blob/5133ef903f662bbe0f5b54061abb1dd6665d20f1/statements/oeis-a363381.lean#L32-L69) · [Original pull request](https://github.com/lefttosolve2/open-math-agents/pull/48758)

The source file has Git blob ID `5cbb46fe85fcb0a088fd2add5553eb72433e8fbd`. The checker verifies its SHA-256 hash, `6881736f5c43e59998974b748566ce6249d564c0cf6a5c5e63d725d59fe55d65`, and the rebuilt module's hash, `c115a5ea26c6e1df732b2f4be1afd14ed82742b97e2207bbba611028f13c8728`. If the raw download is unavailable, the checker retrieves the same file through Git. To use an existing copy of the upstream file, place it in `.lake/catalog-statement.lean` before running the checker.

```sh
mkdir -p .lake
cp /path/to/statements/oeis-a363381.lean .lake/catalog-statement.lean
```
