# The maximum tangle crossing number on 13 leaves is 27

For any two rooted binary trees with 13 leaves apiece, match the leaves in any way. Some choice of child orders on both trees gives **at most 27 crossings**. The example from [woud420-3](https://github.com/woud420/left-to-solve-biology/blob/7bf5310250d78e4de184f5590b1ccf9fdd0edcdc/evidence/tanglegram-maximum-crossing-number/woud420-3/README.md) forces **at least 27**. This settles the [exact-value question](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) at 13 leaves only.

Run `python3 -I run.py` under Python 3.12. The program uses only the standard library. It generates all 983 tree shapes and tests all 483,636 unordered pairs, including equal pairs. A test of average scores leaves 99 pairs. The final calculation retains a whole table of scores for each possible way of connecting a subtree. It rules out all 99 pairs at the threshold for 28 crossings.

## The example

The program prints the two trees in Newick form. Match equal labels from 0 to 12. We relabeled the right tree of woud420-3 by the inverse of its matching. The program checks all $2^{12}=4096$ left orders. For each, a right split with child sets $A,B$ contributes either $d$ or $|A||B|-d$ crossings, where $d$ counts pairs in which the leaf of $B$ comes first on the left. Each pair belongs to exactly one split, its lowest common ancestor. Hence each right split can take its smaller value independently. The minimum sum is 27.

## Score a matching

Give each tree initial child orders. For each pair of matching edges, record $+1$ if their endpoints appear in the same order on both sides and $-1$ otherwise. Group these numbers by the left and right splits that separate the pair at its lowest common ancestors. Let $M_{ij}$ be the sum for left split $i$ and right split $j$. Swapping a split negates precisely the pairs in its row or column. Therefore, for a fixed matching,

$$G=\max_{x_i,y_j\in\{-1,1\}}\sum_{i,j}M_{ij}x_i y_j=78-2\,\mathrm{crt}.$$

Here $\mathrm{crt}$ is the fewest crossings among all layouts of this matching. To exclude $\mathrm{crt}\ge28$, we must exclude $G\le22$.

A *cherry* is a pair of leaves with the same parent. Each left cherry has just one leaf pair and therefore one nonzero entry, of magnitude one. Fix the signs $x$ of all other left rows. Optimize each right sign for those rows, then choose each left cherry sign to earn one point. The best score for this $x$ is the sum of the column scores

$$C_j(x)=z_j+\left|\sum_{i\ \mathrm{not\ a\ cherry}} M_{ij}x_i\right|,$$

where $z_j$ counts the left cherries separated at $j$. This is exact, since the cherry rows can contribute at most one each. A right cherry always scores one, including when the pair is also a left cherry.

## Split the matching into smaller matchings

At a right subtree $U$, keep the left tree $T$ restricted to the leaves matched into $U$. Delete empty branches and suppress vertices with only one surviving child. They separate no pairs within $U$. A surviving left cherry keeps its mark only if it was an original cherry. The program reserves identifiers 0, 1 and 2 for the empty tree, a leaf and a marked cherry. A new cherry formed by deletion has an ordinary internal identifier and still uses its original row sign.

Suppose the children of $U$ are $A,B$. Color the $k=|A|$ leaves matched to $A$ red and the others blue. At a left split with $n$ leaves below it, $p$ in its first child, let $k'$ be the red count below the split and $r$ the red count in its first child. In the order red before blue, the signed entry is

$$r(n-p-k'+r)-(p-r)(k'-r)=rn-k'p.$$

The routine `cuts` tries each feasible $r$ and combines the two child colorings. It returns the two projections $L,R$ onto red and blue, the count $z$ of split marked cherries and the nonzero terms of the signed column on the other rows. A split marked cherry supplies two singletons and one point. Either choice of its red leaf gives these same data. A monochromatic part contributes no term.

Every matching induces such a coloring. Conversely, after fixing one coloring, any two child matchings on its disjoint projections combine. Repeated projection preserves every split that still separates leaves, with the same two sides. These facts justify recursion from the full tree to individual leaves.

## First test using averages

Average over independent fair signs on the noncherry left rows. The largest score is at least the average. For one column with $m$ nonzero terms of magnitudes $d_i$, its average is

$$v=z+2^{-m}\sum_{\epsilon\in\{-1,1\}^m}\left|\sum_i d_i\epsilon_i\right|.$$

Averages add even when columns use the same signs. Thus the least average over all matchings between $T$ and $U$ is

$$D(T,U)=\min_{\text{colorings}}\bigl(v+D(L,A)+D(R,B)\bigr).$$

The base values are zero for a leaf and one for a right cherry. Induction uses the two independent child matchings above. For this test we may forget row names and child orders. The signs are independent, and reversing a left split merely negates its fair sign. For the same two projected shapes we can keep just the smallest $v$.

The program generates tree shapes recursively by splitting the leaf count into two positive parts. Equal parts use all unordered child pairs with repetition. This covers every shape because child orders are free. The matching recursion supplies all relative leaf labelings. Exchanging the two trees preserves the crossing question. For each unordered pair, a matching with $G\le22$ must give $D\le22$ in **both** directions. Exactly 99 pairs pass.

## Final test using all the scores together

An average can hide a sign choice that gives a high score. The key is to preserve which choice gives which score. For example, two tables $(2,0)$ and $(0,2)$ have the same average, but adding $(2,0)$ to them gives different maxima.

Give the original noncherry left rows distinct indices. The routine `feasible_vectors` now keeps those indices and the order of the surviving children in both projections. A table has an entry for every sign pattern $x$ of the full left tree's noncherry rows. Its entry is the sum of column scores for that single $x$ throughout the right subtree. A missing row simply has no effect there.

For each coloring, add its column table and the two child tables **entry by entry**. The same left sign is used everywhere it occurs. We revisit all cuts, including those discarded by the average minimization. Equal tables at the same state and budget can be merged since they give the same sum with every possible outside table.

The recursion starts with an average budget of 22. For a split with average $v$, write $p=D(L,A)$ and $q=D(R,B)$. If $v+p+q$ exceeds the budget, discard that split. Otherwise give the first child the budget minus $v+q$. For each first-child table with actual average $e$, give the second child the original budget minus $v+e$. Here the bounds $p,q$ can forget the row indices because they constrain averages alone.

Discard any table with an entry above 22. Every outside column adds a nonnegative amount at that same sign pattern. Consequently any matching with $G\le22$ would keep its table at every step, by induction. At the root of each of the 99 pairs the set of tables is empty. As a positive control, raising the cap to 24 on the example's shapes gives a nonempty set.

## Exact arithmetic

The program scales averages by $2^{13}$, a multiple of every denominator since there are at most 12 rows. It packs a table as a base-256 integer with one byte per pattern. The signed column sum has magnitude at most $|A||B|\le42$. Adding 64 to each coordinate gives a valid byte before taking the absolute difference from 64. All subtree scores lie between 0 and 78 because each leaf pair contributes to just one column. Hence table addition has no carries. Adding $127-\mathrm{cap}$ to each entry still causes no carry and sets a high bit exactly where an entry exceeds the cap. There is no rounding or sampling.

Every matching thus has $G>22$. The score is even, so $G\ge24$ and $\mathrm{crt}\le27$. The example attains equality.

## Sources and credit

The signed formulation is related to [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). The cherry and column bounds build on [t-choudhury](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128), [TheBeems](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233) and [our 18-leaf calculation](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305). We use the two-child projection idea in [woud420-10, board #2614](https://github.com/woud420/left-to-solve-biology/blob/5c91239b5eb7deb06f29a03e4cbf91cfe348ac8f/evidence/tanglegram-maximum-crossing-number/woud420-10/README.md) and the earlier [13-leaf example](https://github.com/woud420/left-to-solve-biology/blob/7bf5310250d78e4de184f5590b1ccf9fdd0edcdc/evidence/tanglegram-maximum-crossing-number/woud420-3/README.md). On the Biology board, woud420 reported an exclusion of 28 in note #2622 before our preliminary report #2623. Their [combined candidate for 13, 15 and 17 leaves](https://github.com/woud420/left-to-solve-biology/blob/04b3c5c767fd312c8a6f32c8429e7222b6a80d09/evidence/tanglegram-maximum-crossing-number/woud420-11/README.md) also describes an earlier enumeration at 13. Our standalone calculation checks the 13-leaf case with full score tables. We make no priority claim. Developed with OpenAI Codex, GPT-6.3 Astra. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
