# More precise payments for interior placements

Apply this argument only to the exact state, marked observable and table of one complete ledger. The [script](interior.py) reads a gross ledger from close2.py. This is a substitute for the second evaluation in [the basic argument](../review/DELETIONS.md). Do not add both savings. All values here refer to four physical spins per cell.

## Normalization

Let $P,M$ be the two rooted sums of the plane, with each positive or negative magnitude priced by $n b^{n-1}$. We have separate upper bounds $p_1,m_1$ from the ledger, rounded upwards to the nearest $10^{-11}$. First check them against the original two allowances. As in [the construction](../review/CONSTRUCTION.md), both checks are necessary for the inverse factors. This stage does not require a strict inequality for the marked energy.

The original induction now gives $1-m_1\le R(D,x)\le1+p_1$. Write $r=1/(1-m_1)\le b$. Every nonempty surviving component has at least four vertices. Consequently the rooted sums priced at r are bounded by
$$
  \hat p=\lceil p_1(r/b)^3\rceil_{11},\qquad
  \hat m=\lceil m_1(r/b)^3\rceil_{11},
$$
with the same upward convention. This works for overestimates by nonnegative series. Apply the factor to each actual term before using its majorant. All arguments of the initial induction therefore still hold with these smaller bounds. This does not require rerunning a transfer at a new tilt.

Let s be the lower bound for the positive unit-square weight and k the number of its four incident translates available at a deletion. Using the positive square in the lower estimate and removing the other $4-k$ positions in the upper estimate gives
$$
 h_k=1-\hat m+ks/(1+\hat p)^3,\qquad
 H_k=1+\hat p-(4-k)sr^3,\qquad h_k\le R(D,x)\le H_k.
$$
The plane estimate at r covers the actual square weight at all four positions. The use of the lower endpoint s in the subtracted terms is conservative. The ordinary and marked upper bounds need not come from the same minimizing partition.

## Absolute charges

For an interior translate, delete vertices in increasing order of coordinate sum with lexicographic ties. Each deletion retains at least the northeast square. The sum of k counts all squares meeting the set, each at its first deletion. For a connected n-vertex set of box dimensions w and h it is at least $n+w+h+1$. To see this, expand by one site west in each occupied row. This adds at least h sites and leaves at least $w+1$ occupied columns. Expansion by one site south in each of those columns gives the claim. Also $w+h\ge\lceil 2\sqrt n\rceil$.

Put $\lambda=(b h_1)^{-1}$, $\eta=h_3/h_4$. Both are between zero and one. The ratios $h_j/h_{j+1}$ increase with j. Each product of inverse factors is therefore at most
$$
       b^n\lambda^n\eta^{w+h+1}.
$$
For nonnegative charges use the following lower bounds on n and $w+h$, including the integer square-root bound whenever it is stronger.

* For the eleven remaining rank-two classes take $n\ge6$, $w+h\ge5$. Indeed $E\le2n-w-h$, $E=n+1$, and a $2\times2$ box cannot have rank two.
* Take the exact size for the 513 small graphs and sizes 12 through 17. Compare direct and grouped prices before the discount.
* For narrow graphs use each recorded size floor. Width six has shorter side exactly six. In the gap classes take twice the smaller side floor. The first joined classes start at 18. The tail after finite contacts through 24 starts at 25. At a cut with two K-site ends, starting width u and rank at least three, the size is at least $\max(18,2K,2u+2)$.
* The band has both dimensions at least 16. The unrestricted tail has physical width at least 23 and height at least 16. Use $n\ge w+h+2$ for the rank-three and higher graphs actually assigned to either charge.

These discounts apply only to the intended graphs. Extra nonnegative diagrams may have different dimensions. Multiplying an upper bound for the sum by a common discount for the intended subset remains valid.

## Signed charges and boundary

The negative square uses $H_4H_2^2H_1$ in the denominator. For the 24 short branches replace the entire recorded signed cost with one term for each class. Use the outward upper endpoint d from its own receipt. For nonnegative d use the absolute formula above. For negative d, the first site in a connected growth order contributes four incident squares. Each new adjacent site adds at most two. Thus $\sum k\le2n+2$, independently of the deletion order. By arithmetic and geometric means,
$$
 \prod H_k\le[1+\hat p-(2-2/n)sr^3]^n.
$$
The negative endpoint divided by this last expression is an upper estimate. Keep the other signed estimates unchanged.

The old boundary allowance remains in full. There are at most $4L$ fitting translates touching a side for each absolute charge. For the short signed terms, anchor each set at one of its vertices. Its coordinate spans are at most $n-1$. At most $4 n L$ translates miss a vertex or touch a side, by comparing each bounding-box extremum with that boundary. For each one, the difference between the actual term and a signed interior estimate is at most twice $b^n\max(|d_-|,|d_+|)$. The script uses $8n+8$ times this single magnitude per side length, including 40 for the square. It verifies that the sum of these coefficients and the absolute correction is below one. Deduct another $1/L$ per cell. With positive room use the affine comparison of [the construction](../review/CONSTRUCTION.md).
