# Two smaller G20 rank-two tail bounds

This is a replacement for two terms of [compact6](../allow/first-g20/rank2/compact6.json). The state starts with `25834bfce3`, the coupling is $3389/5000$, and the deletion factor is $b=500/499$. The charges below use millionths per four-spin cell. The rooted ordinary charge applies to either sign. Conditional on the same state, angular decomposition and numerical enclosures, these two changes release 40.3405302942 millionths of the marked budget. They leave the other nine terms intact.

| Term | Old ordinary | New ordinary | Old marked | New marked |
| --- | ---: | ---: | ---: | ---: |
| Long bowties | 8.630342179 | 0.194268573 | 12.412275526 | 0.285403412 |
| Generic theta | 40.744473557 | 4.233866093 | 31.319185063 | 3.105526882 |

Use the exact fractions in [new.json](new.json) for replacement or [delta.json](delta.json) for subtraction. Apply one of these operations once. The scope does not include a new endpoint claim.

## Common inputs

The state, scalar charge, angular conventions and interval hypotheses are those of [the construction](../review/CONSTRUCTION.md), [five-sector notes](../review2/SECTORS.md), [rank-two proof](../../group6785/two/PROOF-READABLE.md) and [path lemma](../../test6785/theta/PROOF-NOTES.md#spatial-path-majorants). The earlier proof defines graph families and insertions. All numerical input here is for G20. Use the direction-dependent tensors without identifying rotated configurations.

[context.py](context.py) verifies the state, source hash, old checkpoint and original port-table hashes. It applies the same five-sector specialization and the 25-spin-pair correction of [resume20.py](../lead/resume20.py). [build.py](build.py) solves the response system, checks the radial transfers and records all 3,388 primitive path words. For each word and each of the five sectors it records the ordinary and marked spectral bounds and the Frobenius bounds. For two transfers it records the isolated link bound as well. It uses the original entrywise ball arithmetic. The Frobenius endpoint takes the outward sum of squared componentwise magnitude bounds, then rounds the square root up. Sum over paths only after measuring each individual path. The [build log](build.log) gives the word counts, row bounds and rejected understated rate.

Write $U_t,D_t$ for the original spectral spatial tables on $t$ transfers, including their two directions, displacement and spin. Products between tables match the shared direction and convolve displacements, with positive outward rounding. A path of $n$ edges has $n-1$ internal transfers. Splitting after six transfers permits independent walks in the blocks. Removing the self-intersection test across a split only adds nonnegative terms. A mark is internal to one block or crosses the cut. The crossing term uses the first five transfers, an isolated two-transfer bond and the last $t-7$ transfers. The three terms are precisely the recurrence in [certify_sparse.py](../../test6785/theta/certify_sparse.py). Use the same geometric remainders as the original calculation.

## Long bowties

Retain the two adjacent-port partitions and all three local constants from the original [G20 junction check](../lead/g20-rank2.log). That run stopped later in the old theta program. The prices and port tables completed before the stop are checked by hash. The old bowtie price is reproduced as an exact fraction in [price.py](price.py).

Use $F_i,H_i$ for the new radial Frobenius tables of individual ordinary and marked blocks. For $8\le t\le25$ valid radial Frobenius tables are

$$
 U'_t=F_6 U_{t-6},\qquad
 D'_t=F_6 D_{t-6}+H_6 U_{t-6}+F_5 E_2 U_{t-7},
$$

where $E_2$ is the spectral table of isolated crossing marks. Indeed $\|XY\|_F\le\|X\|_F\|Y\|_2$, so every product uses one Frobenius bound and the other factors use operator bounds. In spin $s$ the full path has $2s+1$ equal magnetic copies. Its Frobenius bound is therefore $\sqrt{2s+1}$ times the radial bound. This removes the old extra factor equal to the square root of the radial dimension. The program checks the magnetic multipliers by squaring exact dyadic fractions.

A finite loop here has even length 10 through 26. Its intact path uses 9 through 25 transfers. A marked adjoining link absorbs one more site and leaves 8 through 24 transfers. These ranges are covered, including both endpoints. Each loop uses only its own ports and displacement. The product permits intersections, safely increasing an absolute sum. For length at least 28 use the original spectral moments with the full original dimensions. The computations check one complete ten-edge loop in each of the four port pairs against the new table, and reject a zero table.

## Generic theta

Anchor at the lexicographically earlier junction and let $l\le m\le n$ be arm lengths. The old generic region has $l+m>8$. The square grid makes all three lengths have the same parity. Recompute the old total and retain the entire two-part far sum. The new calculation covers the finite region $l+m+n\le34$ as follows.

* When $l+m\ge12$, the original unlabelled-length loops of the code sum **ordered path assignments** for each fixed length triple. At either endpoint the arrays select any two ports, sum over all assignments of the first and second paths to those ports, then allow both remaining ports for the third path. At the second endpoint the assignment is independent. There is no word-order tie test. Each valid graph therefore gives one term per permutation among arms of equal length. Distinct ports make these assignments distinct. Each assignment separately bounds the same absolute ordinary and marked activities, with the mark role permuted along with the path. This also covers a single direct edge, which must be the unique shortest arm. Divide the finite price by 6 for three equal lengths, by 2 for exactly two equal lengths, and by 1 otherwise. No equality of the numerical upper bounds under permutation is needed.
* When $l+m=10$, replace that entire finite contribution by a sum for actual ten-edge simple polygons with two distinguished junctions. Order the two shorter arms by length then word. Select the third path's two free ports and exclude its initial or final vertex if it would collide with the core. There are 1,260 such ordered cores and 3,062 port assignments. Use [theta_matched.py](../../group6785/two/theta_matched.py) with the original G20 junction caps. Its positive products include marks on either junction, inside each path, on each adjoining link and on a direct edge. The only change to the individual path norms is the following split. For at most seven edges use the saved spectral word bounds. For a longer simple path use the same six-transfer split and crossing term as above with spectral bounds throughout. The suffix starts at the seventh edge and the crossing bond uses edges six through eight. Each subword belongs to the saved list because the whole path is simple. No product of separate bounds substitutes for the crossing bond.
* Enumerate the third path exactly, including avoidance of the entire core and the tie rule, through 20 total edges. For longer third paths through 26 **third-arm** edges, keep ports, displacement and the endpoint exclusions of the matched estimate. Dropping other intersections and possible ties is safe in the positive sum. Use the matched geometric remainder thereafter. This new perimeter-ten sum covers all third lengths. Keeping the original far sum overcounts some perimeter-ten cases and is conservative.

[price.log](price.log) reports the exact reproduction checks for both old terms and control comparisons for complete paths. [delta.py](delta.py) separately grows all simple arms to ten edges, joins disjoint pairs and triples by common displacement and compares the full set of triples with the polygon method. It needs only endpoints at Manhattan distance at most five because the first arm has at most five edges. The [check](delta.log) found 22, 420, 2,058, 8,440 and 19,040 triples for total lengths 16 through 20. It rejected a missing continuation, missing term, out-of-scope term and zero charge. It checks the tie factors against all these triples and fixed length controls, including a triple tie.
