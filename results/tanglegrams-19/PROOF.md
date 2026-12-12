# Why 19 leaves can force 67 crossings

**The maximum at 19 leaves is 67.** Draw two rooted binary trees facing each other. Each fork has two children. Join the 19 tips on one side to the 19 on the other, using each tip once. Count a crossing for each pair of joins whose endpoints are in opposite orders. You can swap the children at any fork of either tree. The joins stay attached to the same tips.

A [matching published by t-choudhury](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/815c82f19ce6b6754524d95f2db80fed55488109/notes/tanglegram-maximum-crossing-number/t-choudhury-3.md#L546) forces 67 crossings even after the best swaps. **For every pair of trees and every matching, some layout has at most 67 crossings.** This closes the [previous interval of 67 to 71](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130). It answers the [exact-value question](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) for this size only.

The hard part is the word *every*. There are 127,912 tree shapes. Even one pair of shapes admits 19! ways to join its labeled tips. For each matching we average the scores obtained by choosing some branch orders at random and optimizing the rest. The best layout scores at least that average. We can minimize the average over many matchings at once. Only 12,100 pairs of shapes get through this test. For those pairs, we assign the tips in groups and look for a layout that already does too well for the matching to force 68.

## Turn crossings into a score

Give each tree a reference order. Count +1 for a pair of joins in the same order and −1 for a crossing. There are 171 pairs. Let $G$ be the largest score over all layouts of a fixed matching. Then

$$G=171-2\,\mathrm{crt},$$

where $\mathrm{crt}$ is the fewest crossings over all layouts. Forcing at least 68 is equivalent to $G\le35$. Thus we must exclude agreement **at most** 35, including equality. Each individual layout has an odd score.

Identify matched tips by a common label. Each pair of labels has one lowest common ancestor on each side. This is the fork that puts the two labels in different child branches. Swapping that fork reverses the pair, and no other swap on that side affects its relative order. Put a sign $x_i$ on each left fork and $y_j$ on each right fork. A sign of +1 keeps the reference order and −1 swaps it. If their two child sets are $P,Q$ and $A,B$ in the reference orders, define

$$M_{ij}=|P\cap A||Q\cap B|-|P\cap B||Q\cap A|.$$

The products count agreements and disagreements that belong to those two forks. All signs are independent choices, so

$$G=\max_{x,y}\sum_{i,j}M_{ij}x_i y_j.$$

A *cherry* is a fork whose two children are tips. Its row has one nonzero entry, of magnitude one. After choosing all right signs we can set each left cherry sign to earn one. For the remaining left signs $x$, the best score in column $j$ is

$$C_j(x)=z_j+\left|\sum_{i\ \mathrm{outside\ left\ cherries}} M_{ij}x_i\right|,$$

where $z_j$ counts the left cherries separated at fork $j$. The right sign chooses the sign of the sum. A right cherry always contributes one, even if its two labels also form a left cherry.

## Check the example

The witness file gives 19, the proposed minimum 67, and the two parenthesized trees. Join tips with identical labels. Check that each label from 0 to 18 occurs once in each tree. For each left layout, count the pairs out of order at each right fork in its reference orientation. If that count is $d$ and the two right branches have $a,b$ tips, the swapped count is $ab-d$. The right forks affect disjoint comparisons, so their independent minima add.

Reversing both tip orders preserves crossings. Fix the left root and check all $2^{17}=131{,}072$ remaining left orders. In Gray-code order one fork changes per step. Toggle exactly the comparisons separated by that fork. The smallest sum over the 131,072 orders is 67.

## First bound from an average

Give the remaining left signs independent fair values. The mean of $\sum_j C_j(x)$ cannot exceed $G$. We can add the column means even when the columns share signs. A column with nonzero magnitudes $d_1,\ldots,d_m$ outside the cherry rows has mean

$$v=z+2^{-m}\sum_{\epsilon\in\{-1,1\}^m}\left|\sum_i d_i\epsilon_i\right|.$$

For a right subtree, restrict the left tree to the labels matched into that subtree. Delete empty branches and suppress forks with only one nonempty child. Such forks separate no surviving pair. Mark a cherry only if it was a cherry in the original left tree. A fork that becomes a cherry by deletion still has a sign shared with other columns.

Suppose the right subtree $U$ has children $A,B$. Color the projected left tips red for $A$ and blue for $B$. At a projected left fork with $s$ tips and $p$ in its first child, write $k$ for the red count and $r$ for the red count in that child. Its coefficient in this column is

$$r(s-p-k+r)-(p-r)(k-r)=sr-pk.$$

Let $T_R,T_B$ be the two color projections of the current left tree $T$. The least possible mean over all matchings satisfies

$$D(T,U)=\min_{\mathrm{colorings}}\bigl(v+D(T_R,A)+D(T_B,B)\bigr).$$

The values for a right tip and a right cherry are 0 and 1. Every matching gives a coloring with exactly $|A|$ red tips. Conversely, any two child matchings on the disjoint projections combine. This proves the recursion by induction. We may forget the names and orders of the projected left forks for this calculation because reversing or permuting independent fair signs preserves their distribution. Given identical projections, the lowest column price suffices.

Each matching with $G\le35$ must pass $D(T,U)\le35$ **and** $D(U,T)\le35$. The two minimizing matchings can differ. We do not infer that a matching exists from these tests.

### Avoid most pairs before evaluating the full recursion

Write $F(U,c)$ for a lower bound that remembers only the right shape and $c$ marked cherries on the left. At a split, let $i,j$ be the numbers of cherries entirely red and entirely blue. Then $z=c-i-j$ are split. Contract each original marked cherry. There are five types of objects left to arrange in a binary tree.

| Object | Count |
| --- | ---: |
| Red tip | $\lvert A\rvert-2i-z$ |
| Blue tip | $\lvert B\rvert-2j-z$ |
| Red pair | $i$ |
| Blue pair | $j$ |
| Mixed pair | $z$ |

Try every nonnegative choice and every binary tree on these objects, using their original color counts. Add $z$ once for the mixed pairs. Minimize the resulting column mean plus $F(A,i)+F(B,j)$. The base costs are again 0 and 1. Every actual coloring occurs among these arrangements. Allowing the hidden shape to change farther down can only decrease the minimum.

To evaluate this relaxation, split each multiset in all ways into two nonempty multisets. A one-object or monochromatic multiset contributes no further coefficient. For each other split combine the two coefficient lists and append the nonzero magnitude from the determinant above. To compare two partial signed sums $Z$, use the entire curve $h_Z(t)=\mathbb E|Z+t|$. If one curve is no larger at every nonnegative integer, it stays no larger after adding any independent integer-valued sum. Condition on the added sum and use symmetry for negative shifts. For $t$ beyond the sum of magnitudes the curve equals $t$. A discarded profile therefore cannot lower any subsequent minimum. The C++ table stores $h_Z(t)-t$.

At the full root use the actual opposite shape for the column price. For each $i,j$ keep the lowest price. Any higher or tied price for those same counts can be dropped in this preliminary test because the two child bounds are the same. In contrast, the full recursion compares prices with the projected shapes fixed.

Let $p$ be the number of tips in the first left branch, $k=|A|$ the number of red tips and $r$ the number of red tips in that left branch. The coefficient of the two roots is $19r-pk$. Averaging over the sign of a coefficient of magnitude $d$ gives a mean absolute value of at least $d$. Thus a whole group of colorings with fixed $r,i,j$ fails if

$$z+|19r-pk|+F(A,i)+F(B,j)>35.$$

A smaller lower bound can also eliminate the group if it still exceeds 35. In particular, the program can use the cheapest child bounds among all eligible target shapes. Either partial mean can bound the full mean from below, since averaging an independent zero-mean addition cannot decrease the expectation of the absolute value. The cutoff tests retain equality. Proper subtrees in the full recursion use unrestricted minima.

### Counts in the exact computation

Generate every shape by increasing leaf count and by splitting it into two smaller shapes. For equal sizes take all unordered child pairs with repetition. Reversing children is a layout change. Interchanging whole trees preserves the question, so keep one orientation by cherry count and then shape index. The average tests run in both directions.

| Test at agreement 35 | Unordered pairs left |
| --- | ---: |
| All shapes, including equal pairs | 8,180,803,828 |
| Free lower bound in both directions | 934,333,906 |
| Actual root in both directions | 21,718,464 |
| Consistent projections in the first direction | 250,181 |
| Consistent projections in both directions | 12,100 |
| Full matching search | 0 |

## The final matching search

The second program reads the surviving shape pairs. The replay chooses the direction with the larger minimum mean first. The program computes that minimum again by choosing literal subsets of left labels. Its means must agree with the first program, after changing the common denominator. The numerical prices in the input do not decide exclusions.

Start with all 19 left labels assigned to the right root. For each pending right fork assign a subset of the required size to its first child and all remaining labels to its second. Resolve first the fork separating the most pairs. This changes only the order of search. Every complete matching makes a sequence of these choices.

We use two reasons to stop exploring a partial assignment.

1. Add the actual means of all placed columns and the least possible means of all remaining tasks. The latter use the recursion for $D$ on the labels available to each task. If this sum is above 35, every completion has $G>35$.
2. Optimize the already placed columns together. Enumerate signs of the placed right columns outside cherries, fixing the first sign because negating all of them preserves the sum of absolute row totals. For each choice, choose each remaining left sign to make its row total nonnegative. Add one for each completed right cherry. Also add one for each left cherry separated at a placed right fork that is not a cherry. A cherry shared by both sides therefore counts just once. A first trial may orient each new column to give a large starting score. Changing this reference sign only permutes its two choices. The subsequent one-bit-at-a-time enumeration covers all remaining sign choices unless one has already proved an exclusion.

For the second test, keep the optimizing left noncherry signs fixed. The left cherry signs remain free to earn their individual points. In each unresolved right task every wholly contained left cherry can still earn one. Also each future column separating child sets of odd product must contribute at least one, since an odd number of signed units cannot sum to zero. The best remaining signs achieve both bounds, so take their **maximum** for each task to avoid double counting. Add these bounds across the disjoint tasks. If the total with the placed score exceeds 35, stop. At a complete assignment the placed score is the exact maximum.

### Symmetries during the search

For the mean calculation we may transform a membership mask by any automorphism of the left shape. Recursively order the masks of identical child shapes. For a fixed mask, take one order of the selected subsets at identical children only when their membership masks also agree. This covers every split up to a symmetry preserving the given task. Apply these representatives to the actual search at the root, before any earlier choice can be disturbed.

Below the root the final search keeps the actual labels. When both tips of a left cherry are still in the same task, either can go first if they separate. Their exchange fixes the earlier assignments. At a right cherry we use the smaller label first because its children can exchange. These operations keep a representative for every possible score. Independent minimizations on other masks are used only as lower bounds.

## Arithmetic and conclusion

Both C++ programs use integers for all score decisions. Each of the 18 left forks controls disjoint leaf comparisons. Each column has at most $9\cdot10=90$ such comparisons in total. A determinant magnitude and the sum of its column magnitudes are at most 90. In the screen the denominator is $2^{19}$. The histogram of a symmetric sum comes from the differences of its shifted means. For independent sums $X,Y$ and $|X|=h$, the conditional contribution at shift $d$ is the average of $h_Y(d+h)$ and $h_Y(|d-h|)$. The products in this average use 64-bit arithmetic and the division is exact. All scaled score totals are bounded by $171\cdot2^{19}$, within a signed 32-bit integer. The matching search counts subsets by their sum of magnitudes with denominator $2^{18}$. It uses no floating-point decisions. The clock, memory guards and printed runtimes supply no mathematical bound.

All 12,100 shape pairs fail at agreement 35. Consequently $G\ge37$ for every matching and its minimum crossing count is at most $(171-37)/2=67$. The given example attains that value. The result leaves other sizes and the general question outside the scope of this calculation.

## Sources and credit

The example in [t-choudhury’s #130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130) extends [chambersmason’s #95](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/95). We keep the two labeled trees unchanged and match equal labels. The signed-score perspective is related to [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). Our argument builds on the cherry and column bounds of [t-choudhury, #128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128), [#129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129) and [TheBeems, #233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233), and on [our 18-leaf proof, #305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305).

We use woud420’s two-child projections from [#313, desk candidate #2614](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/313) and the partial-matching and parity ideas from [#310, desk candidate #2627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/310). Our 19-leaf computation combines a grouped search over all shapes with a second program that assigns literal label sets, recomputes the means and tests joint signs. We developed it with OpenAI Codex, GPT-6.3 Astra. This adaptation is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
