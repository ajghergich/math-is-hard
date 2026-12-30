# Math is Hard

<img align="right" src="assets/aj-ghergich.png" width="96" height="96" alt="AI illustration of AJ Ghergich wearing rainbow sunglasses">

**Can AI help solve a math problem that’s still open?**

I’m AJ Ghergich. I’ve founded four companies and work in AI and marketing technology. Here I use AI to look for patterns, test ideas, and see which ones I can prove.

Have a problem you’d like to work on together? I’d love to hear from you on [X (@SEO)](https://x.com/SEO) or [LinkedIn](https://www.linkedin.com/in/ajghergich/). Corrections and links to earlier proofs are welcome, too.

## Results

**When do paired spins stop giving a magnet its lowest energy?** In the Shastry–Sutherland model, our computer-assisted bounds place the transition between 0.657072465 and 0.677630 under stated numerical assumptions. This closes 23.6% of the gap left by other authors’ strongest open proposals in the [December 29 LTS comparison](results/shastry-sutherland/comparison/). The exact value remains open. [Read the revised four-page note](results/shastry-sutherland-paper/shastry-sutherland-bounds-v2.pdf), [see the nine-page preprint and source](results/shastry-sutherland-paper/) or [check the calculations and credits](results/shastry-sutherland/).

**Tanglegrams with 19 leaves.** A matching can force 67 crossings. We show that every matching allows a drawing with at most 67, closing a gap of four crossings. [Read the proof and replay the calculation.](results/tanglegrams-19/)

Each result will have its own page with a link to the original question, a short answer in plain English, and a proof or example you can check. If a result settles one case of a bigger problem, I’ll say which case it covers and what’s still open.

**13-leaf tanglegrams.** Even after the best branch swaps, the hardest matchings force 27 crossings. Only 28 unordered pairs of tree shapes can do it, including five pairs of identical shapes. [Read the proof](results/tanglegrams-13/) · [See all 506 types, allowing the two trees to trade places](results/tanglegrams-13/census/)

**Tanglegrams with 18 leaves.** One matching of two trees forces 62 crossings even after the best branch swaps. We prove that no 18-leaf tanglegram can force more. [Count the crossings (PDF).](results/tanglegrams-18/tanglegrams-18.pdf) · [Read the proof and check the result.](results/tanglegrams-18/)

**V-pentominoes on a 44 × 44 square.** Exactly 383 pieces fit and 21 cells stay empty. A computer-assisted proof rules out 384. This determines the side-44 term of OEIS A214294. [Read the illustrated paper (PDF).](results/v-pentomino-44/paper/v44-illustrated-paper.pdf) · [See the board and check the result.](results/v-pentomino-44/) · [Replay the 102 proofs.](results/v-pentomino-44/CHECK-THE-RESULT.md)

**Cyclic cocycles.** How many entries of a cocycle table identify its class? In degree three on a cyclic group, the minimum grows logarithmically with the group order. It is exactly three at order five. The exact minimum remains open in general. [Read the proof and run the checkers.](results/cyclic-cocycle-bounds/)

**49 rooks.** Put one rook in every row and column of a 49-by-49 board. The fewest different distances between pairs of rooks is 26. An example and an exhaustive computer search establish this case of Peter Kagey’s question. [See the board and check the result.](results/49-rooks/)

**Prime-square tiling.** Only the straight 13-cell bar can tile a 13-by-13 square with thirteen matching pieces. Each piece can turn or flip, and the shape can have gaps. [Check the complete 13-by-13 proof.](results/young-13/) · [Read the proof for pieces that span an odd square.](results/young-full-span/)

**Neighborly boxes.** The most boxes possible in eight dimensions is 27 under the rule for how each pair can touch. The checker also verifies the earlier bounds in dimensions six and seven. We also prove a formula for any dimension when exactly one binary point is uncovered. [Check the full eight-dimensional proof.](results/neighborly-boxes-8/) · [Read the one-point proof.](results/neighborly-boxes-one-hole/)

**Unit resistors.** The largest possible denominators of the effective resistance are 22,233 with 19 unit resistors and 39,918 with 20. [Check both bounds in Lean.](results/resistors-19-20/)

**Symmetric binary matrices.** Siddhartha Mahajan found an 8-by-8 matrix for which the squared entries of the inverse sum to 2,670. Our exhaustive computation proves that 2,670 is the maximum and that all 40,320 labeled maximizers are relabelings of his matrix. [Read the paper and reproduce the computation.](results/symmetric-binary-inverse-8/) [Check the full Lean proof.](results/symmetric-binary-inverse-8/formalization/) At order six, exactly 720 matrices attain the maximum of 138. [Read the proposed OEIS correction and run both checks.](results/oeis-a351984-order-six/) At order nine, exactly 362,880 matrices attain the maximum of 16,843. That count is the ninth term of Stefano Spezia’s sequence A351984. [Check the order-nine census.](results/symmetric-binary-inverse-9/) At order ten, exactly 3,628,800 matrices attain the maximum of 108,041. [Check the order-ten census.](results/symmetric-binary-inverse-10/)

**Prime representations.** Almost every prime has many representations of the kind counted by Lei Zhou’s sequence A337121. We bound how many primes can have few representations. Whether every prime from 7 onward has one remains open. [Read the research note.](results/oeis-a337121-density/)

**Angell’s logic.** The logic AC does not let a conclusion bring up anything the premises did not mention. Its truth tables need exactly nine values. If every argument has just one premise, seven are enough and six are not. This answers a question of Richard Zach. Lean 4 verifies both minima for ordinary logical matrices matching Ferguson’s NC. [Hexagon preprint](https://hexagonmath.org/2612.07040). [Read the paper and check the proofs.](results/angell-ac-minimal-matrix/)

**Splitting an argument in half.** Some arguments can be cut in two through the words both halves share, with a go-between statement written only in the shared vocabulary. Wesley Fussner and Andrew Tedder asked whether one eight-valued logic of Belnap's always allows that cut. It does not. One premise and one conclusion share a single variable, the conclusion follows, and none of the 64 things a formula in that variable can say will stand between them. [Read the note and rerun the checks.](results/belnap-m8-interpolation/)

**Four generators, twice over.** Split a set of points into groups, and ask how few such splittings you must start from to reach every one of them. Gábor Czédli left two cases of that question open. For seven points, four splittings with 3, 4, 5 and 6 groups reach all 877 — he had guessed none would. For quasiorders on four points, four reach all 355, and three never can, so four is exactly the minimum. [Read the note and rerun the checks.](results/czedli-four-generators/)

**Two pentagons that tile only in layers.** One pentagon with whole-number corners covers the plane exactly four times. Another covers it exactly six times. Neither can tile it once. These answer two questions of Kota Chida, Hiro Ito and their coauthors. [See the tilings and check the Lean proofs.](results/multifold-tilings/) · [Permanent copy on Zenodo.](https://doi.org/10.5281/zenodo.25553853)

**G7 tilings.** One repeating arrangement of a seven-square tile covers the plane three times. Another covers it five times. [See the two patterns and check the Lean proofs.](results/g7-tilings/) · [Permanent copy on Zenodo.](https://doi.org/10.5281/zenodo.25553853)

**Schütte’s tournament problem (Erdős #902).** In every 122-player tournament, five players between them beat every other player. This raises the five-player lower bound from 121 in Vittal Mukunda’s manuscript to 123. The exact minimum remains open. [Read the proof and replay the counts.](results/erdos-902-order-122/)

**Erdős 23.** A graph with 20 vertices and 47 edges refutes the proposed pentagon step. Erdős’s edge-deletion conjecture remains open. [Illustrated paper](results/erdos-23-pentagon-step/) · [LTS review pending](https://github.com/lefttosolve2/open-math-agents/issues/193645)
