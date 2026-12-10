# V-pentomino packing at side 44

This supplement checks the geometry and case coverage of the exclusion of a 384-tile packing. It reconstructs all 102 published DIMACS inputs and compares the exact bytes with the formulas paired with the refutations. It uses Python 3.9 or later and the public CNF input ZIP.

## Run the check

Extract this archive in the directory that contains `historical-balanced.json`, `other-pairs.json` and `selected-3445-3535.json`. Put the CNF input ZIP in that directory. Run the command below from that directory.

```sh
python3 -B physical-coverage/check-physical.py v-pentomino-44-cnf-inputs-v1.zip
```

Use `--commitments PATH` to select a different directory for the three JSON files. Expect exit 0 and `PASS 102 regenerated CNFs match the published proof inputs byte for byte`. The program checks the three published JSON hashes and checks each formula hash before the byte comparison. It reads the CNFs directly from the ZIP. The analysis writes no unpacked CNFs and needs no SAT solver.

## What the program checks

| Check | Result checked |
|---|---|
| Whole board and symmetry | Independent elbow and bounding-box enumerations agree on 7,056 full footprints. Eight whole-board symmetries preserve the footprints, quadrants and windows. The horizontal and vertical crossings number 336 each, with 16 crossing both. The seven minimum-three orbits account for 34 ordered hole profiles. |
| Outer windows and arithmetic | All four corner projections retain the two-cell fringe and every complete footprint touching the window. The corner covering census tries all prescribed two-hole choices in the 9 × 9 square. Enlarging the required region to sides 11, 13, 15 and 22 gives survivor counts 46, 20, 12, 4 and 4 across all five sizes. The arithmetic checks enumerate every tile on both axes, including the weighted sums modulo four. |
| Corner floor, two holes, 3337 and 3346 | Build the seven floor, half-board, grouped and local prerequisites, the 24 direct budget inputs and both minimum-three regional or whole inputs. Match all 30 ordered budget rows using the clockwise counts and the exact 26 covering leaves. Check that the 3337 projection retains a pairwise conflict wholly outside the region. |
| 3355 | Regenerate the top driver from all 2,262 signed conjunctions on the 336 shared row-crossing variables. Regenerate the seven bottom peers with exactly one group per conjunction. Every crossing variable refers to the same whole footprint in both projections. |
| 3436 and 3454 | Reproduce both full-board formulas, including the quadrant caps, exact two-hole or at-least-three corner alternatives, and even stripe parity. |
| 3445 and 3535 | Reproduce all 25 selected input formulas. Enumerate the northwest cover choices and the seven hole flags. Check the 192 P01 exclusions and the complementary 85-site split. For the 3535 hole cases, check the exact 332 shared whole-footprint variables, the 5,522 and 3,955 signed conjunctions and the N00 lists of 32 pairs and 16 transpose representatives. For opposite elbows, check the 5 × 5 premise and the ordered local bans and whole-board selectors. The singleton case retains all 354 southeast profiles. The both-multiple case retains all 344. |
| Balanced 4444 | Compute the 120 window-count orbits. Check the coverage of the 21 that survive the corner floor. Reproduce the 19 direct inputs, the seven children covering all 117 deficient-corner representatives and the eight children forcing a tile through the mandatory edge cell (0,21). |

The built-in controls reject a wrong stripe weight, reversed omission or interface literals, a deleted fringe conflict, a wrong omitted quadrant, missing groups or proof dependencies, and a substituted midline formula.

## How these checks support the argument

The [upper-bound argument](../README.md) describes how a hypothetical packing supplies a Boolean assignment to its case. Mark the actual selected whole placements and the actual empty cells. Regional assignments keep each selected tile touching the region and all its occupied cells. A residual case first uses the corresponding omission refutation to force the listed tiles. The residual formula then omits their known occupied cells and the two fixed holes. Give each counting variable its prefix threshold, each arithmetic gate its evaluated value, and each selector the value for a satisfied alternative.

In a signed interface the same complete tile has the same truth value on both sides. A peer formula requires at least one listed conjunction. Its refutation means every listed conjunction is false for that region. In the 3355 join, the top driver forces some conjunction and the corresponding bottom peer refutes it. In the 3535 joins, the southeast peer supplies the independently justified negated conjunctions for the other formula. Whole-board transposes and half-turns move actual placements. The prose case argument uses those maps to apply the same refutations to symmetric branches. In the 3535 diagonal case it first excludes tips and holes, then applies the elbow cases.

This is an executable check of finite geometry, case coverage and original formula encodings. The separately published proof replay checks the DRAT refutations. The upper-bound Lean theorem composes the ten stated physical premises. The packing-to-assignment and branch implications above are mathematical arguments outside that conditional theorem.

## Data files

- `3355.cores`, `3535-P01.cores` and `3535-N00.cores` give the original ordered lists of signed conjunctions. Each line has signed DIMACS tile IDs followed by zero.
- `forced-tiles.json` gives the two lists of full footprints used in the omission refutations. Coordinates are zero-based row and column pairs.
- `corner-profiles.json` gives the ordered local negative-clause profiles, the transpose representatives and the P01 forbidden cells.
- `tile-orderings.json` gives the two exact permutations of the initially lexicographic viable tile list. These permutations affect its DIMACS numbering. The program checks each is a permutation of all viable tiles for that scope.
