> **Method reference.** Use the formulas and arguments cited by the [G20 calculation](../../README.md). Earlier dimensions, trial prices and diagnostic examples on this page supply no G20 charges. Use the G20 inputs, arithmetic bounds and corrections listed there.

# Repair, signed classes and deletion bounds
## Method and controls

`check.py` imports the exact state and interval code from the frozen delta at D. It checks the manifest digest, the module hashes and the original LP3 chart. It sets the exact rational coupling in `exact_tensor` **before** importing its consumers. All modules with a coupling and all twelve link coefficients must agree. The onsite value must agree with the exact ket energy times the repair coefficient and coupling for every batch. The exponent in the repair is 24. The generated chart stores the rational weights, the source digest and the exact state digest. The second reconstruction reads those weights back and checks both identifiers. The ket passes the original angular templates, integer ladder identities, full Gram and positive repair checks. The control compares the two marginal calculations on the local contribution and the marked and ordinary square.

For the old LP3 control use only the original LP3 coupling and chart. This replays its local contribution, exact marginal check, cycles through eight and the first short theta. It also runs aggregation and bad coverage tests on the old logs. Each new candidate gets new logs for every batch. In addition to the archived negative controls, the new code checks that altered coupling and source identifiers fail.

The short-cycle calculation covers all even perimeters 4 through 18. The positive tail uses the checked spin-block quadratic maps and counts for perimeters 20 through 54 and the geometric estimates beyond 54. The signed branches include 14 theta graphs, two bowties and eight adjacent pairs of square lobes. The square bridge calculation covers all positive lengths. It excludes length one from the sum because the branches already pay it. Aggregation takes each binary64 endpoint as an exact rational. The new summation also checks that each batch has the requested exact state and that the separate derivative charges add to the same total.

## Changes in memo.py

For a fixed state and coupling the three unpaired leg indices can be put in sorted order before tensor evaluation, then transposed back. The cache does this only when there are no external fields. The ordinary or spin insertion and the centered site insertion have separate keys. For deletion in increasing lexicographic order the square northeast of a site always survives. The southeast square also survives if the south neighbor is absent. Each western square requires that the west neighbor and the corresponding diagonal are absent. The southwest square additionally requires that the south neighbor is absent. The check compares this formula with all original deletion bins for perimeters 4 through 12.

For individual traces of perimeters 10 through 18 use the same binary64 model as `ball.py`. Let A and B bound the Frobenius norms of all true transfer and paired insertion matrices, respectively, including their midpoints. Let u and v bound the corresponding Frobenius errors. The maximum dimension is 21. By submultiplicativity and telescoping, before roundoff the matrix errors for a product of n transfers or n−2 transfers and one paired insertion are at most

```
n u A^(n−1)
(n−2) u B A^(n−3) + v A^(n−2).
```

Absolute trace is at most five times Frobenius norm. A midpoint matrix product incurs Frobenius error bounded by the product of the Frobenius norms times e = 2^−40, plus 21 times the absolute underflow allowance. This follows by applying the original dot product error bound entrywise to the product of the absolute matrices, then using submultiplicativity. Trace summation obeys the analogous bound with the factor five. There are at most n products and trace reductions in any single trace. The total relative factor is at most (1+e)^n−1 ≤ 2ne, applied to the product of the midpoint norm bounds, then multiplied by five. As A and B are below one and n ≤ 18, the fixed absolute supplement of 10^−180 exceeds the propagated contributions of the original 2^−900 allowances. The code rounds the final rational bounds outward. It retains the original interval arithmetic for sums over positions and spins and the original signs, deletion weights and boundary coefficients. A comparison checks interval overlap on the first three polygons of each accelerated perimeter.

These checks use the binary64 assumptions and graph decomposition of the earlier work. They have no independent review for the new candidates.

## Transferring the deletion bounds

The prior deletion argument applies to a fixed state, a positive square weight s and a complete rooted ordinary comparison. Both square intervals are strictly between zero and 3/2500. The transfer below changes only the comparison parameters for that same state and coupling. It makes no assertion that the unpaid sums fit.

Set m = 1/625, p = the recorded q+, a = 625/624. Reduce m to m′ = 1/1000 and put b′ = 1000/999. The rooted positive and negative prices of each class can only decrease. Keep every old **candidate-specific** price already paid and require every unpaid class to use b′ or larger. For any p′ ≤ p these prices fit m′ and p′ exactly when the remaining sums fit the two old allowances reduced by m−m′ and p−p′, respectively. With the full comparison in place, delete the other n−1 vertices in the ordinary recursion, starting at the empty set. The resulting one-site ratio R lies in [1−m′, 1+p′]. This is an induction on the domain size. A nonempty component has at least one cell and a component through the deleted site has at most n translations of the same class.

For k available squares through the site, their positive contribution gives R ≥ 1−m′ + k s/(1+p′)^3. This lower bound improves the old one. The upper bound from excluding missing positive square majorants is R ≤ 1+p′−(4−k)s (b′)^3. On interior signed placements k takes the values 1 through 4. Using p′ = p−1/100000 makes the new bound at most the old one, since

```
3 (3/2500) ((625/624)^3 − (1000/999)^3) < 1/100000.
```

Hence a positive marked upper endpoint times the product of the inverse lower ratio bounds can only decrease. A negative endpoint times the product of the inverse upper ratio bounds also decreases. Retain the original signed prices and the entire boundary reserve. Absolute prices only decrease because b′ ≤ a. The resulting sufficient positive and negative allowances in millionths are (916.424272, 241.433345) for j3, or (855.682691, 428.454550) for k1. The energy and boundary columns stay as above.

A stronger version keeps p′ = p. Explicitly keep the old candidate's **positive square** plane majorant 4 a³s, which the base already pays at a using a square upper endpoint. For k surviving squares, pay each of their at most k contributions by a³s, and pay the other positive classes by their own plane bounds. Removing (4−k)a³s from the original positive comparison is therefore valid. This recovers the old upper endpoint exactly, without the 10 millionth reduction in positive room. This argument uses the retained square payment at a even when the unpaid classes are evaluated at b′. Both versions reduce negative room by 600 millionths.

For direct calculations at the original m, positive long estimates from the old LP3 proof need a weight correction even if their unweighted products could be retained. The factor a/(1000/999) equals 1665/1664. The positive tilt at t = 1007/1000 uses the maximum of n(a/t)^n on 21 through 499. Comparing consecutive terms puts the maximum at n = 186 because 185 < 625000/3368 < 186. The old maximum was at 167. The new maximum is about 68.45118, a factor of 1.11179 relative to the old one. The p parameter enters signed deletion bounds and the positive target only. Neither this weight calculation nor the reduction to m′ justifies transferring the local operators or unweighted sums between tensors.
