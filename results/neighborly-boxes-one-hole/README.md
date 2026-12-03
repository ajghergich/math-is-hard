# Neighborly boxes with one uncovered binary point

In every positive dimension `d`, the largest family with **exactly one uncovered binary point** has `d + floor(d²/4)` words. In dimension nine this gives 29 words.

A word of length `d` uses `0`, `1`, and `*`. It covers the binary points that agree with its fixed digits. For example, `0*1` covers `001` and `011`. A conflict is a coordinate where one word fixes `0` and the other fixes `1`. We require one or two conflicts between each pair of distinct words. The lower limit makes their covered sets disjoint.

Jarosław Grytczuk, Andrzej P. Kisielewicz, and Krzysztof Przesławski give this word rule in Section 1.2 of *Neighborly boxes and bipartite coverings; constructions and conjectures*. Their Conjecture 3 asks whether the maximum with unrestricted coverage equals their explicit lower bound `b(d)` in every `d ≥ 2`. The result here assumes coverage of exactly `2^d − 1` binary points. [Word rule](https://arxiv.org/html/2402.02199v1#S1.SS2) · [Conjecture 3 and Table 1](https://arxiv.org/html/2402.02199v1#S1.SS4)

The eight-dimensional case with unrestricted coverage has its own proof. [Check the maximum of 27.](../neighborly-boxes-8/)

## Upper bound

**Choose a fully fixed word.** Let `h` be the one uncovered point. Give each binary point sign `+1` if its number of ones is even, and sign `−1` if that number is odd. The whole cube has sign sum zero by pairing points that differ in one fixed coordinate. The points covered by a word with a star also have sign sum zero, by pairing them along a starred coordinate. Since the covered sets are disjoint, the signs of the fully fixed words sum to the negative of the sign of `h`. At least one such word `W` has sign opposite to `h`. In every coordinate where `W` is `1`, swap `0` and `1` in all words and points and leave stars alone. These swaps preserve conflicts and coverage. They make `W` all zero and leave `h` with an odd number of ones, since `W` and `h` had opposite signs.

**Count words by their ones.** Every word other than `W` has one or two fixed ones, since these are exactly its conflicts with `W`. Each word covers the point with ones exactly at its fixed ones. Disjointness therefore gives at most one word for each set of fixed ones. Write `U_i` for the word with its only fixed one at `i`, and `B_ij` for the word with fixed ones at `i` and `j`, when these words exist. Only `U_i` can cover the point with a one just at `i`. Thus at most one `U_i` is absent. If both `U_i` and `B_ij` exist, `U_i` fixes `j` to zero. A star at `j` would let both words cover the point with ones at `i` and `j`.

**Bound the number of words with two ones.** Form a graph whose vertices are the `d` coordinates, with an edge `ij` for each `B_ij`. A triangle on `i,j,k` would have at least two of its `U` words, say `U_i` and `U_j`. Then `U_i` fixes `j` and `k` to zero. These give two conflicts with `B_jk`, so `B_jk` must have a star at `i` to avoid a third. In the same way `B_ik` must have a star at `j` because of `U_j`. Both `B_jk` and `B_ik` would cover the point with ones exactly at `i,j,k`. The graph therefore has no triangles.

The degree of a vertex is the number of edges at that vertex. Let `D` be the largest degree and `N` the set of `D` neighbors of a vertex with that degree. There are no edges within `N`, so the sum of the degrees outside `N` counts each edge at least once. That sum is at most `D(d−D)`, which is at most `floor(d²/4)` because `4D(d−D) = d² − (d−2D)²`. Equality in the product bound requires `|d−2D|` to be zero for even `d` or one for odd `d`.

Equality in the edge bound for `d ≥ 2` forces equality in these counts. No edge can have both ends outside `N`, since the sum would count it twice. Each vertex outside `N` has degree `D`, so it is joined to every vertex in `N`. Thus all edges run between two parts, each possible edge between the parts is present, and the sizes are `floor(d/2)` and `ceil(d/2)`.

**Rule out one extra word.** For `d = 1`, covering exactly one point requires one word. For `d ≥ 2`, the count is one for `W`, at most `d` words with one fixed one, and at most `floor(d²/4)` words with two. To exceed the claimed maximum, every `U_i` must occur and the graph must have all edges between two nonempty parts `X` and `Y` as above.

If `i,k` lie in the same part, the point with ones at `i,k` is covered because `h` has an odd number of ones. Only `U_i` and `U_k` can cover this point, since there is no `B_ik`. Exactly one covers it, so of the two symbols `U_i(k)` and `U_k(i)`, one is `*` and the other is `0`. Also, each `U_i` fixes every coordinate of the opposite part to zero, by the edges to that part.

Take `i ∈ X`, `j ∈ Y`, and `k ∈ X` with `k ≠ i`. If `U_k(i) = 0`, then `U_k` already conflicts with `B_ij` at `i` and `j`. This forces `B_ij(k) = *`, which agrees with `U_i(k)`. If `U_i(k) = 0`, then `U_i` already conflicts with `B_kj` at `k` and `j`. This forces `B_kj(i) = *`, so `B_kj` covers the point with ones exactly at `i,j,k`. To keep the cubes disjoint, `B_ij(k)` must be `0`, again agreeing with `U_i(k)`. Thus `B_ij` agrees with `U_i` throughout `X`, including their shared `1` at `i`. Exchanging the parts shows that `B_ij` agrees with `U_j` throughout `Y`.

On each part, take its all-zero word and the words obtained by restricting its `U` words to that part. The full family consists of every combination of one word from each part. Combining both zero words gives `W`, combining one zero word with a restricted `U` gives a `U` word, and combining two restricted `U` words gives the corresponding `B` word. A binary point is covered exactly when its restriction to each part is covered by that part's words. The point `h` must have an uncovered restriction in at least one part. Keeping that restriction and choosing any bits in the other, nonempty part gives at least two uncovered points. This contradicts the one-point assumption.

## A family that reaches the bound

Split the coordinates into parts of sizes `m = floor(d/2)` and `n = ceil(d/2)`. On a part of length `r`, use the all-zero word and one word for each possible position of the first `1`. Each such word fixes the preceding bits to `0` and uses stars after that `1`. For `r = 2` the words are `00`, `01`, and `1*`. For `r = 0` the list contains just the empty word.

These words cover each point in the part exactly once. Distinct words conflict just at the earlier first `1`, treating the all-zero word as having its first `1` after the end. Combining every pair of part words covers the whole cube, with one conflict for each part in which two combinations differ. The resulting full-cover product is the construction of Noga Alon for `k = 2` in word form. The first-`1` blocks also appear explicitly in later work by Alon, Grytczuk, Kisielewicz, and Przesławski. [Alon, proof of Theorem 1.1(ii), Section 3](https://web.math.princeton.edu/~nalon/PDFS/gp.pdf#page=4) · [Alon et al., Sections 2.8 and 3.1](https://arxiv.org/html/2212.05133v4#S3.SS1)

Delete the combined all-zero word. It covers just the all-zero point, so exactly one point is now uncovered. There are `(m+1)(n+1) − 1 = d + floor(d²/4)` words left, since `m+n = d` and `mn = floor(d²/4)`.

## Small checks

Run `python3 -B check.py` in this directory. The checker uses only Python's standard library. It exhausts dimensions 1 through 4 with the uncovered point fixed at all zero, since coordinate flips can move any uncovered point there. It takes the first point still to cover and tries every word that covers it and is compatible with the chosen words. In any valid family there is exactly one word covering that point, so this rule finds each family once. Coordinate order stays fixed, so families related by permuting coordinates count separately.

| Dimension | Families with the fixed hole | Maximum words | Families at the maximum |
| ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 1 |
| 2 | 3 | 3 | 1 |
| 3 | 32 | 5 | 12 |
| 4 | 794 | 8 | 36 |

The checker also checks every point and word pair in the construction for dimensions 1 through 9. It verifies that putting back the deleted word covers the whole cube, and checks that pairs with zero or three conflicts fail the pair rule. These runs check finite cases. The upper bound and the construction above prove the formula in every positive dimension. [Checker](check.py)
