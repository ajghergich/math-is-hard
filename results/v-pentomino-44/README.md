# Exactly 383 V-pentominoes fit on a 44 × 44 square

**The maximum is 383.** The board below packs 383 nonoverlapping V-shaped pieces into 1,915 of the 1,936 cells. Each piece has five cells. The 21 dark squares are empty. An independent computer-assisted proof excludes 384 pieces on the unrestricted board. Removing pieces from any larger packing would leave a packing of 384, so 383 is optimal. [Read the illustrated paper (PDF)](paper/v44-illustrated-paper.pdf) · [Coordinates](board383.json) · [Upper-bound evidence](upper-bound/README.md)

![A 44 by 44 square packed with 383 outlined V-shaped pentominoes. The 21 dark squares are empty.](board383.svg)

## Check the board

Run the following command in this directory with Python 3. It reads the five cell numbers of each piece, checks the V shape and the board boundary, detects overlap, and checks the exact list of empty cells. The top-left cell is 0. Divide a cell number by 44 to get its zero-based row and take the remainder for its column.

```sh
python3 check_board.py
```

The same coordinates have a formal proof in Lean 4.33.1. The first release also includes the upper-bound case summary, recorded certificate hashes and a complete small refutation with replay instructions. The [certificate release](https://github.com/ajghergich/math-is-hard/releases/tag/v-pentomino-44-certificates-v1) supplies all 102 inputs and proof streams. [Check one case or replay them all.](CHECK-THE-RESULT.md) [Lean witness](lean/README.md) · [What the upper-bound checks cover](upper-bound/README.md)

## What happened at 44

A 384-piece packing would leave exactly 16 empty cells. The exclusion covers every distribution of those cells among the four 22 × 22 quarters and permits pieces to cross either or both middle lines. Separate proof checkers verified the case exclusions. Lean checked that the resulting physical premises imply the upper bound.

For the construction, the search joined four 16 × 16 corners to four completely filled side strips, then filled the 12 × 12 center. The successful board has five empty cells in its northwest corner, four in each other corner and four in the center. The run recorded the complete coordinates on **December 10, 2026, at 08:13:50 UTC** (2:13:50 a.m. Central). A separate program checked the saved copy at 08:15:27 UTC. The GitHub release records the later time this evidence became public.

## The sequence and prior work

A. Cibulis posed the square-packing problem. Rahid Zaman proposed that the maximum for every side length `n ≥ 17` equals `floor((n² − 12)/5)`. At 44 that formula gives 384. The exact value 383 is a counterexample and determines the side-44 term of OEIS A214294. Other sizes outside the proven cases remain open. [OEIS A214294](https://oeis.org/A214294) · [Catalogue statement formalized by Timochouk](https://github.com/lefttosolve2/open-math-agents/blob/4fcdc2acb109f3d80520150555e26d901c0eaaa7/statements/oeis-a214294.lean)

Hrishikesh Huilgolkar had already published a counterexample on a **46 × 46** square. He reported an exact maximum of 419 where the formula predicts 420. His method of fitting corners, filled side strips and a center guided our search at 44. Our earlier 382-piece comparison board combined wzwzwz9394’s 34 × 34 packing with lania980’s rim construction. [Huilgolkar’s November 30 release](https://github.com/hrishikeshio/v-pentomino-46/releases/tag/v1.0.0) · [Side-46 report to Left to Solve](https://github.com/lefttosolve2/open-math-agents/issues/40300#issuecomment-7286601751) · [34 × 34 source](https://lefttosolve.com/api/desk/board?problem=oeis-a214294&since=974153) · [Rim source](https://gist.github.com/lania980/2e0db5da60fb89fcc9d56dc1ade3dbe0/de9811f1b4b8b0c5afdd89c1e47b560aa48e596f)

Before this result, lania980 also published a general upper bound that gives at most 384 tiles at side 44. The side-44 exclusion here lowers that bound by one. [Earlier upper bound](https://gist.github.com/lania980/5d7f0c854a4a585601c2e650139cd072/8d97b0a90ad3ee2b2d66776a613508d090fcb2b9)

AJ Ghergich coordinated the work with OpenAI and Claude models. Fable proposed the corner-and-strip search. A separate Astra review checked the coordinates, replayed the Lean witness and bound the reviewed 384 exclusion to the same definition of a packing.

## File identities

The published coordinates have SHA-256 `d03e851d859f1e419248928399f62c9037dbf047115fae6c6ce47b128b7335da`. The archived construction package has SHA-256 `7de056952f79cadb6b864372ae754e68e03c55834160f83f1ea7fc8b93f967f4`. The archived 384 review package has SHA-256 `af8cb574e76f02eb84007c355283f630a736dced7cb97b833fd2d4ed771c8e71`. These last two hashes identify the original research records. The release manifest gives the hashes of the files published here. [Release manifest](SHA256SUMS)
