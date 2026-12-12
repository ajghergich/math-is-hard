# All 13-leaf tanglegrams that force 27 crossings

**Exactly 28 unordered pairs of tree shapes attain the maximum of 27.** They use 22 shapes. Choosing just the right pair does not guarantee 27. The way the leaves match matters too. If we count two matchings as the same whenever we can rename the leaves by tree symmetries or exchange the two trees, there are **506 different ways** to attain the maximum. Keeping the left and right roles distinct gives **979**.

This is a classification for the 13-leaf case of [the LTS question](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number). [Woud420's combined result](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/310) already gives the value at 13. Here we recover all the maximizers. This calculation addresses only that size.

## Reproduce the classification

Run these commands in this folder with Python 3.12. The checker uses only the standard library. Each command repeats the calculation from scratch. On macOS and Linux, the last two commands compare the output with the supplied tables. A successful comparison prints nothing.

```sh
python3 -I run.py
python3 -I run.py --pairs | cmp - pairs.tsv
python3 -I run.py --classes | cmp - classes.tsv
```

The first command gives the counts and SHA-256 hashes of the two tables. The final interval [27,27] gives the maximum of the minimum crossing numbers. Open [pairs.tsv](pairs.tsv) for the 28 pairs or [classes.tsv](classes.tsv) for one representative of each of the 506 classes. Both files have a header row.

A tree is either a single leaf `x` or two trees in parentheses. For example, `((xx)x)` is a pair of sibling leaves joined to one more leaf. Sort the two child strings in lexicographic order at each fork, with `(` before `x`. Apply the same order to the two whole trees. Number the leaves from 0 to 12 in the order the `x` symbols occur in each string. Entry $i$ in `destinations`, starting at 0, gives the partner on tree 2 of leaf $i$ on tree 1.

- **Bijections.** Fix the displayed trees and distinguish all their leaf positions. Count each permutation of partners that forces 27. The sum is **2,248,576**, taking each unordered shape pair in its displayed order only.
- **Classes.** Ignore names and retain the rooted trees and which tips are joined. Each row of `classes.tsv` gives a class allowing exchange. The column `orientations` is the number of classes it represents if roles matter, one or two. The column `bijections_per_orientation` counts the bijections in one of those classes. For unequal trees take this number once for the displayed pair. For equal trees multiply by `orientations`. Summing these contributions reproduces the first count.

For example, the first pair consists of different shapes. Its 12 classes each contain 256 bijections in the displayed order. That gives $12\times256=3072$. Reversing the two trees gives 12 more classes if the roles matter.

## How the proof works

A matching may admit many drawings. We must rule out **every** drawing with fewer than 27 crossings for each reported example. We must also show that every matching that forces 27 belongs to one of the listed classes and none forces more.

Give a pair of matching lines one point if their endpoints stay in order and subtract one if they cross. A higher score means fewer crossings. We use one table per partial matching. Each entry answers the question “How well can I do on this part if the left tree makes these particular choices?” At a fork, we add the two child scores for the same choice, then account for pairs with one line in each child. For example, tables $(2,0)$ and $(0,2)$ have maximum 2 individually. Adding them gives $(2,2)$, whose maximum is still 2. Maximizing the parts separately would give the wrong answer.

Each rooted binary shape is a leaf or an unordered pair of smaller shapes. The program orders unequal child sizes and takes unordered pairs with repetition at equal sizes. This generates each shape once by induction. Exchanging the whole trees inverts a bijection and preserves the number of crossings. Testing unordered pairs including the diagonal is sufficient. There are 983 shapes, hence 483,636 pairs.


## Score a matching

Give each tree initial child orders. For each pair of matching edges, record $+1$ if their endpoints appear in the same order on both sides and $-1$ otherwise. Group these numbers by the left and right splits that separate the pair at its lowest common ancestors. Let $M_{ij}$ be the sum for left split $i$ and right split $j$. Swapping a split negates precisely the pairs in its row or column. Therefore, for a fixed matching,

$$G=\max_{x_i,y_j\in\{-1,1\}}\sum_{i,j}M_{ij}x_i y_j=78-2\,\mathrm{crt}.$$

Here $\mathrm{crt}$ is the fewest crossings for this matching. We retain **every** matching with $G\le24$, equivalently $\mathrm{crt}\ge27$.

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

Run this test with each tree on the left. If either minimum exceeds 24 then every matching falls short of 27 crossings. The two minima may come from different matchings. Only **2,661** shape pairs survive.

## Count every matching at the boundary

In `profile`, the original noncherry rows have permanent indices. Projecting a tree keeps the order of its leaves and the indices of all surviving rows. Each table records the sum of the column scores $C_j(x)$ within a right subtree for each fixed pattern of left signs. Negating all the signs preserves each entry, so we fix one sign if there is one. A left row absent from the projection simply contributes zero.

Use all colorings again, including any that were discarded in the average calculation. The red mask in `choices` lists the chosen positions. The one shortcut is at a marked left cherry that splits. Either leaf may go to the first child, giving the same two singletons at that cherry, the same ancestral counts and the same one-point contribution. Neither assignment affects any other sign. The program puts the first leaf in the first child and counts both choices. For $z$ separated cherries this gives a factor of $2^z$. If a cherry stays intact the choice is deferred. At a right leaf the only bijection contributes zero. At a right cherry both bijections score one, so we return a constant table with multiplicity two. This last case replaces the split recursion there, so a shared cherry is counted correctly.

For each split add its column and its two child tables entry by entry. Multiply the child counts together and by $2^z$. A bijection determines a unique actual red set and two child bijections, and these reconstruct the bijection. Thus we count every distinguished-position bijection once. Where two tables coincide for the same state, add the counts. Any outside table gives the same sum for both.

Two further tests speed up this calculation.

1. **Average budget.** Start at 24. For a split with average $v$ and child minima $p,q$, discard it if $v+p+q$ exceeds the current budget. Give the first child the budget less $v+q$. After choosing its table of actual average $e$, give the second child the budget less $v+e$. Every extension of average at most 24 survives. An average above 24 forces some entry above 24.
2. **Uncounted columns.** A split of sizes $r,s$ involves $rs$ signs of magnitude one. Its optimized score is nonnegative and has the parity of $rs$. Therefore it contributes at least $rs$ modulo 2 for every pattern. This lower bound equals $\lfloor(r+s)/2\rfloor-\lfloor r/2\rfloor-\lfloor s/2\rfloor$. Summing down a subtree of $m$ leaves gives $\lfloor m/2\rfloor$. The whole tree gives six. Outside this subtree at least $6-\lfloor m/2\rfloor$ points remain. Discard a subtree table if an entry exceeds $24-6+\lfloor m/2\rfloor$. The code also applies the same bound to unfinished children before adding their full tables.

Every root table that survives is attained and has maximum at most 24. Both tests preserve every such table. All the surviving maxima equal 24. At least one survives, so the exact maximum crossing number is $(78-24)/2=27$.

## Remove copies and check that the list is complete

The routine `trace` works backward from the root tables. At each valid split the mask translates child positions into parent positions. A word lists source positions in destination order. Invert it when necessary to use the displayed order. We now have candidates for the classes. A second calculation checks their scores and that the classes account for every bijection.

A rooted tree symmetry can exchange two child trees only if they have the same shape. Apart from such exchanges its action consists of independent symmetries of the children. By induction `automorphisms` lists exactly the possible actions on the leaves. An **orbit** of a matching is the set of distinct bijections obtained by applying tree symmetries.

For a permutation $p$ from the displayed first tree to the second, try each destination symmetry $b$. For the word $b\circ p$, the function `least` finds the smallest possible word under source symmetries. It does so recursively, putting the smaller block first when children are interchangeable. Both child blocks then have equal length. The least of the resulting words is the canonical representative of the orbit. Each distinct reduced word represents one source orbit. All those source orbits have size equal to the number of source symmetries, since a bijection can be unchanged by a source symmetry alone only when that symmetry is the identity. Multiply the number of distinct reduced words by that size. This counts the orbit exactly even if a combination of source and destination symmetries fixes the matching.

For each pair, the sum of the orbit sizes equals its count from the table recursion. The routine `direct_score` reconstructs the signed matrix on the original trees and tests all 4,096 left sign patterns, optimizing every right column separately. It checks the representative of each final class at 24. The inverse matching has the same score. Distinct orbits are disjoint, so equality of the counts proves coverage. The checker additionally finds that no maximizing matching admits a nonidentity symmetry preserving both roles.

If the two shapes differ, exchanging sides gives a second oriented class on the reversed pair. If the shapes agree, invert the matching and reduce it again. The checker pairs the two classes if they differ and keeps just one entry if they coincide. The resulting counts are

| Shape pairs | Pairs | Classes keeping the two roles | Classes allowing exchange |
|---|---:|---:|---:|
| Different shapes | 23 | 592 | 296 |
| Equal shapes | 5 | 387 | 210 |
| Total | 28 | 979 | 506 |

Among the 387 classes on equal shapes, 33 are unchanged by exchange. The other 354 form 177 pairs. The resulting 210 classes together with the 296 from unequal shapes give 506.

## Arithmetic and sources

All averages are scaled by $2^{13}$, a multiple of every denominator. Each table is a base-256 integer with one byte per sign pattern. A signed column sum has magnitude at most $rs\le42$, so adding 64 gives a valid byte before taking the absolute difference from 64. The sum of scores for disjoint sets of columns is at most 78, even when unfinished columns contribute their lower bounds. Adding 127 less the applicable cap causes no carry and sets the high bit exactly in bytes above that cap. Counts use unbounded integers.

This checker extends [our independent 13-leaf proof](https://github.com/ajghergich/math-is-hard/tree/c9e1e12a615744d519d6346fcc8831d00edfaa26/results/tanglegrams-13). The signed representation is related to [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). Bounds using sibling pairs came from work by [t-choudhury](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128), [TheBeems](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233) and [our earlier calculation at 18](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305). We use [woud420's method of retaining both projections](https://github.com/woud420/left-to-solve-biology/blob/5c91239b5eb7deb06f29a03e4cbf91cfe348ac8f/evidence/tanglegram-maximum-crossing-number/woud420-10/README.md) and the [parity bound in the combined certificate](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/310). Developed with OpenAI Codex, GPT-6.3 Astra. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
