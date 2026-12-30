> **Method reference.** Use the formulas and arguments cited by the [G20 calculation](../../README.md). Earlier dimensions, trial prices and diagnostic examples on this page supply no G20 charges. Use the G20 inputs, arithmetic bounds and corrections listed there.

# A second pass using the computed normalization bounds

Use this step only after both ordinary sums and the gross marked sum have passed. See [sharpen.py](../aggregate/sharpen.py) and [the state construction](CONSTRUCTION.md). This step does not change any analytic or numerical price in the local or graph computations.

## A smaller interval for a deletion

Let $p'$ and $m'$ be the computed upper bounds for the two rooted sums rounded **up** to a grid of $10^{-9}$, with all prices still evaluated at $b=625/624$. They do not exceed the original $p,m$. The first induction already bounds the inverse factors in any component by b. Returning to the deletion identity gives
$$
 1-m'\le R(D,x)\le 1+p'
$$
for every finite domain containing x. There is no second convergence assumption.

Let s be the positive lower endpoint for the ordinary unit square in the local log. The single square occurs four times through a site. If k of its translates remain available, then
$$
 h_k=1-m'+k\,s/(1+p')^3 \ \le R(D,x)\le\
 H_k=1+p'-(4-k)s b^3 .
$$
For the lower bound include the positive square through each available position. For the upper bound split off the square contribution, charging $b^3$ times its actual ordinary weight on each available position. The plane bill for the four positions bounds four such prices. Consequently the missing positions release at least $(4-k)s b^3$. Every other plane comparison is unchanged.

## The negative square

Take a translate in the interior, so that all incident unit squares fit in the tile. Delete its vertices in increasing order of coordinate sum, with lexicographic tie breaking. The four k values are 4,2,2,1. If $d<0$ is the upper endpoint for the marked square in the local log, then an upper bound on the signed charge is
$$
 \frac{d}{H_4 H_2^2 H_1}.
$$
This replaces the unique perimeter-four line included in the signed cycle sum. The code checks its sign, the direction of the replacement and the exact equality of the old cycle sum with its recorded amount. The new value includes all four inverse factors. Keep the old signed bounds for the other low ranks.

## Positive bills on the interior

Define $\lambda=1/(b h_1)$ and $\eta=h_3/h_4$. Both are less than one. The ratios $h_{i-1}/h_i$ increase with i, so an inverse factor at a site with $k\ge1$ is at most $b\lambda\eta^{k-1}$.

For any set of n occupied sites of box width w and height h, delete in the same order. On the interior the square with the current vertex as its southwest corner survives, so $k\ge1$. The sum of the k counts every unit square meeting the set once, when the first vertex in that square is deleted. The lower-left corners of those squares form the original set expanded by $\{0,-1\}$ in both axes. Horizontal expansion adds at least one site in each occupied row. Vertical expansion adds at least one in each occupied column of the expanded set. Connectedness guarantees no gaps in either projection, so the count is at least $n+w+h+1$.

Thus the inverse product is at most $b^n\lambda^n\eta^{w+h+1}$. Apply the discounts to the gross absolute payments only, without making any sign inference. At sizes from 8, 12 and 18 use $w+h+1\ge7,8,10$, respectively, since $wh\ge n$. At width at least 16 and height at least 16 the exponents are at least 34 for n and 33 for $w+h+1$. At width at least 23 the respective bounds are 41 and 40. These n bounds follow from $E\le2n-w-h$ and $E-n+1\ge3$. Only the actual assigned graphs need satisfy the bounds. Any additional nonnegative terms in the estimates can be retained at the class discount. The completed ordinary sums are left unchanged.

## Boundary

Keep the first boundary term in full, including its extra reserve. To avoid relying on that reserve a second time the reader subtracts **another** $1/L$ in cell units. The number of square translates missing or touching a side is at most $L^2-(L-3)^2\le10L$. Twice the gross square price for each of these is sufficient and the checked gross price is less than 0.01. Other nonnegative payments need no compensation for missing placements. At most $4L$ translations of each fitting shape touch a side. Reimburse their full absolute price. The sum of these coefficients and $20\cdot0.01$ is strictly below one, as checked by the reader. This argument is independent of any assumed decay with distance from a side.

Use the exact convex combination with D in [the last step of the construction](CONSTRUCTION.md#boundaries-and-passage-to-the-full-lattice) to obtain the reported rational endpoint. The displayed lower threshold for t is open.
