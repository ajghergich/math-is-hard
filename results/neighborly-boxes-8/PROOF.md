# Proof of the eight-dimensional maximum

A **code** is a set of words in `{0,1,*}^d` such that each distinct pair has exactly one or two positions with opposite fixed digits. Write `D(u,v)` for the number of these positions, called conflicts. Write `C(w)` for the set of binary points agreeing with every fixed digit of `w`. Its size is `2^(d-r)`, where the **support** of `w` is its set of fixed coordinates and `r` is the size of that set. Two completion cubes are disjoint exactly when their words have a conflict. We use zero-based coordinate numbers in the data and checkers.

The maximum code size in dimension eight is 27, using the independently checked upper bounds of 16 and 21 in dimensions six and seven. The lower bound follows from explicit words. The upper bound combines the arguments below with exhaustive checks of finite case lists. [Grytczuk, Kisielewicz and Przesławski, §§1.2 and 1.4](https://arxiv.org/html/2402.02199v1#S1.SS4)

## From boxes to words

Use `[0,1/2]` for 0, `[1/2,1]` for 1, and `[0,1]` for `*`. Take the product of the eight intervals for a word. In a conflicting coordinate the two intervals intersect in a point. In every other coordinate their intersection has positive length. The two boxes have intersection dimension `8-D(u,v)`.

Conversely, take any finite family of pairwise 2-neighborly axis-parallel boxes, each of full dimension. Its intervals in each coordinate intersect pairwise, so they have a common point `p`. Indeed the largest lower endpoint is at most the smallest upper endpoint. Label an interval ending at `p` by 0, one starting at `p` by 1, and one containing `p` in its interior by `*`. A pair of intervals has intersection consisting of one point exactly when one ends and the other starts at `p`. The labels therefore preserve the dimension of every pairwise intersection. This proves equality of the geometric and word maxima. [Original paper, §1.2](https://arxiv.org/html/2402.02199v1#S1.SS2)

## The 27-word construction

Let `H = {00,01,1*}`. Independently choose `a,b` in `H` and use all words in each of the three templates

```text
0 a 0 b **
0 a 1 ** b
1 *** a b
```

Every pair of different elements of `H` conflicts once. Within a template the two `H` blocks give one or two conflicts for different choices. Number coordinates from 0, starting on the left. Between the first two templates the isolated digits 0 and 1 at coordinate 3 give a conflict. Their common `a` block can give one more. Between the third template and either of the first two, coordinate 0 gives a conflict. Just one pair of `H` blocks has the same positions, and it can give one more. This proves the lower bound. The [literal witness](data/witness27.txt) is the length-eight construction obtained by using two copies of the initial triple based on `H`. The checker reads those words directly and counts 135 pairs with one conflict and 216 with two. [Original paper, equation (2.2) and §2.3](https://arxiv.org/html/2402.02199v1#S2.SS2)

## Reduction of a hypothetical 28-word code

Every larger code contains a 28-word subset. From now on assume the code has exactly 28 words. The smaller-dimensional upper bounds used here, for dimensions 0 through 7, are `1, 2, 4, 6, 9, 12, 16, 21`. The [last section](#smaller-dimensional-bounds) gives proofs through dimension five and links to the complete checks in dimensions six and seven.

**Remove redundant fixed digits.** Replace a fixed digit by a star whenever that change preserves all distances in `{1,2}`. This process terminates since it reduces the total number of fixed digits. The distances stay positive, so no words merge. In the resulting code, every fixed digit of a word `w` has a **private partner**, a word whose sole conflict with `w` is at that digit. Otherwise the digit could still be erased. The private partners for different digits of the same word are distinct.

**Each sign occurs at least seven times in every coordinate.** Delete every row carrying one chosen sign in a coordinate. That coordinate has no conflicts among the remaining rows, so deleting it preserves all distances and leaves distinct words. At most 21 rows remain in dimension seven. At least seven rows were deleted. This applies to each sign separately.

**No support exceeds six.** If a word fixes `r` digits, the sign count gives at least `7r` as its summed distance to the other 27 words. All distances are at most two, and at least `r` of them are one by private partnership. Thus `7r <= 54-r`, so `r <= 6`.

**No support has fewer than three digits.** All stars would have distance zero to every word. A word fixing one digit would force the other 27 rows to have the opposite bit there. Those 27 rows would project to a valid code in seven dimensions. For two fixed digits, move them to the first two positions and flip both to zero. The other rows have prefixes `01`, `10`, `11`, `1*`, or `*1`. Write `A` for the `10` rows and `B` for the `01` rows. Each group contains at least six rows, since only the marked row and the `01` group start with a zero and only the marked row and the `10` group have a zero in the second position.

A tail coordinate is active in a group if that group uses both fixed bits there. Inactive coordinates contribute no distance within the group, so two active coordinates could support at most four rows by disjoint completion cubes. Both `A` and `B` need at least three active tail coordinates. Every `A` row already has two prefix conflicts with every `B` row. Thus at every coordinate active in `A` all `B` rows are stars, and conversely. The six tail coordinates split into the two active triples, and every group uses only its own triple.

In a three-coordinate code, singleton completion cubes can use at most four points, since opposite points would have three conflicts. All other cubes use at least two points apiece. Six rows require four singletons and two edges whose vertices occupy the four remaining points. These four edge vertices include exactly one from each opposite pair. The edges must be parallel. If their free coordinates differed, disjointness would require opposite bits on their sole shared fixed coordinate. Reflecting one edge would then make the edges intersect, producing a forbidden opposite pair of vertices. For parallel edges their two fixed bits cannot be opposite in both coordinates, for the same reason. The two edges fill a two-dimensional face. The other face consists of the four singletons. After relabeling the cube, the code therefore consists of the words `b h` for arbitrary `b in {0,1}` and `h in H`. This argument also proves that the three-coordinate maximum is six, since seven rows with at most four singleton cubes would use at least ten points.

Both `A` and `B` now have exactly six rows. An additional row with prefix `1*` would have no prefix conflicts with `A`. It would extend the code on `A`'s active triple to seven rows. The same argument excludes `*1` using `B`. There must be 15 rows with prefix `11`. Such a row has one prefix conflict with every word of either group, so on each active triple it has at most one conflict with each word of the local `b h` code. If it fixes `b`, its other two entries must be stars, because each of those coordinates has both signs in `H`. If it stars `b`, its local `H` pattern can be anything except `10` or `11`, each of which would oppose a member of `H` twice.

On each triple, choose the binary point by taking `b` uniformly in `{0,1}` and the other two digits uniformly in `{00,01,10}`, independently. Every allowed local word then has completion probability at least `1/3`. A word fixing just `b` has probability `1/2`. Every allowed pattern starring `b` contains at least one of the three sampled patterns. Use the two distributions independently. The 15 tails with prefix `11` give disjoint completion cubes, each with probability at least `1/9`. At most nine can fit, a contradiction.

## Completion volume and opposite points

Let `n_r` denote the number of words fixing `r` coordinates. Write `V` for the sum of their completion volumes. Disjointness gives `V <= 256`. Write `-x` for the point obtained by flipping all bits of a binary point `x`. Let `X` be the union of the completion cubes of the five- and six-fixed words, and let `-X = {-x : x in X}`. If `x` and `-x` both lie in `X`, they lie in different cubes because each word in `X` fixes some digits. Their words oppose on every commonly fixed coordinate. If either word fixes six positions, the two supports share at least three positions. Thus both words fix five positions and their supports meet in exactly two, covering all eight coordinates together.

Fix one five-fixed word `w`. Any of its partners that contains the complement of one of its eight points must fix all three of `w`'s stars. Split the eight points into four pairs with opposite assignments of the three stars. At most one point of each pair can have its complement in `X`. Covering both complements forces three conflicts between the covering words. A single word fixing the three stars cannot contain both of those complements either. Thus at most four points in each five-fixed cube contribute to `X` intersected with `-X`, and no points in a six-fixed cube do. It follows that

```text
256 >= |X union -X| = 2 |X| - |X intersect -X| >= 12 n5 + 8 n6.
```

Call the lower expression on the right `A`. In the bound `3V+2A <= 1280` a row of support at most four contributes at least `3*16=48`. A five-fixed row contributes `3*8+2*12=48`, and a six-fixed row contributes `3*4+2*8=28`. Thus `48*28-20*n6 <= 1280` and `n6 >= 4`.

For exactly four or five six-fixed rows, the two inequalities yield the following profiles. The final column is the count `256-V` of uncovered binary points, called holes.

| `n3` | `n4` | `n5` | `n6` | Holes |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 6 | 18 | 4 | 0 |
| 0 | 6 | 17 | 5 | 4 |
| 0 | 5 | 18 | 5 | 12 |

For four six-fixed words, `A <= 256` gives `n5 <= 18`. If all other rows have support at least four then `V = 400-8*n5`, which is at least 256. Any three-fixed row only increases this volume, by 16 for each such row. Thus the first line is forced. At five six-fixed words the same bound still gives `n5 <= 18`, and the volume with no three-fixed words is `388-8*n5`. Values of `n5 <= 16` exceed 256. At 17 and 18 the slack is 4 and 12, so a three-fixed row is still impossible.

## Exactly four six-fixed words

In this case the completion cubes partition the binary cube. We first show that some coordinate is fixed in every word. For any set `S` of coordinates define the sign of a binary point to be `(-1)` raised to the number of ones on `S`. Choose `S` to be the support of a maximal-support word in a tiling with more than one cube. `S` is nonempty. Over the whole cube the signs sum to zero. A cube that stars any coordinate in `S` contributes zero, by pairing points that differ in that coordinate. Every other cube has support exactly `S`, by maximality. Those cubes contribute signed volumes of equal magnitude, so both signs occur.

Take a pair of words on `S` with opposite signs. Their conflict count is odd and is at most two, hence it is one. Their cubes merge by starring the differing coordinate. The merged word has the same distance to any other word as a member of the pair that matches the other word there, or as either member if the other word stars that coordinate. Replacement therefore preserves all distances and the tiling. Continue until only the full cube remains. The last pair fixes just one coordinate with opposite bits. Every original cube belongs to one of these two sides and must fix that coordinate, say `c`.

For any six-fixed word the sum of the six opposite sign counts is at most `54-6=48`. At `c` its opposite side therefore has at most `48-5*7=13` words. All four six-fixed words lie on the larger side, since a pair of them on opposite sides would force both side sizes to be at most 13. Let `b` be the size of the smaller side. It tiles 128 points, so it has `16-b` four-fixed words and `2b-16` five-fixed words. The larger side has `b-10` four-fixed words, `34-2b` five-fixed words, and the four six-fixed words.

Every point from the small side has its complement on the large side. For each small-side five-fixed word, at least four complements of its eight points must lie in large-side four-fixed cubes, by the local opposite-point bound. These demands count distinct points. Thus `16(b-10) >= 4(2b-16)` and `b >= 12`. Now fix one six-fixed word on the large side. The complements of its four points must lie in small-side four-fixed cubes, because a word of support at least five would have at least three conflicts with it. A four-fixed word containing any such complement shares at least two fixed coordinates with the six-fixed word and can share at most two. It must fix both of that word's stars, so it can contain only one of those four complements. Therefore `16-b >= 4` and `b <= 12`. The smaller side has 12 rows, four of support four. Each of those four rows contains one complement from every six-fixed cube.

The four six-fixed words have a common star pair. If two star pairs were disjoint, each of the four small-side four-fixed words would fix all four stars and also `c`. That would require five fixed digits. If two different pairs share a star, choose a coordinate `z` in the second pair and outside the first. All four small-side words must fix the bit at `z` opposite to the first six-fixed word, whose complements they all meet. The second six-fixed word has complements with both bits at `z`, and both bits must be covered by these same four words. This too is impossible.

The parity sum on the common support shows that the four six-fixed rows have two even and two odd assignments. The even assignments are distinct and have distance two. By flipping and permuting their six fixed coordinates, make them `000000` and `110000`. The two odd assignments each have distance one to both even ones, so they are `100000` and `010000`. Thus the four rows give all four combinations of two varying bits and agree on the other four fixed bits. Coordinate `c` is one of the constant coordinates.

For any of the remaining 24 rows, let `h` count its digits opposite to the square on those four constant positions, and let `k` count the varying positions it fixes. One corner opposes all `k` fixed varying bits at once. Therefore `h+k <= 2` on every row, with sum at most 48. The sum of `h` is at least `12+3*7=33`, using the small side at `c` and the sign bound elsewhere. The sum of `k` is at least `2*(2*7-4)=20`, since each sign appears at least seven times at each varying position, with four entries per position belonging to the square. This gives the impossible inequality `53 <= 48`.

## Complete case lists for marked six-fixed rows

Mark a set of six-fixed rows from a possible code. Permuting coordinates and flipping any columns preserves all distances and all the conditions above. Mark order is arbitrary. For a fixed ordering of the marks, each column has two bit masks indicating which marks use zero and which use one. The masks determine the stars as well. Replace the pair by its order-independent form and sort the eight pairs. Equal keys are equivalent by signed column permutations. For an unordered mark set, store these keys for every ordering of its rows.

To generate the pair list, fix the first mark to `**000000`, which is possible for every single six-fixed word. Try all `C(8,6)*2^6=1792` literal words with that support size. At a later step use every allowed parent representative and again try all 1,792 new words. Keep a candidate only if it is compatible with the parent and every one-mark deletion occurs in the allowed parent list. These deletion filters are necessary for a normalized code because every subset of its marks also belongs to the code. For completeness, take any eligible child and send one of its parents to the corresponding representative. The same coordinate action sends the extra mark to a literal word in the full list tried by the checker. The table lookup determines its orbit exactly. The checker requires that every eligible child occur in the supplied list, that no two listed cases be equivalent, and that every listed case is reached.

The table gives all stages. A retained case simply has a proof obligation at a later step.

| Marks | Complete list from retained parents | Excluded at this step | Retained |
| ---: | ---: | ---: | ---: |
| 2 | 6 | 0 | 6 |
| 3 | 74 | 8 integer sums | 66 |
| 4 | 1,642 | 1,223 integer sums and two private-partner splits | 417 |
| 5 | 951 | 816 integer sums | 135 |
| 6 | 37 | 27 integer sums allowing further six-fixed rows | 10 |
| 7 | 0 | 0 | 0 |

The two private-partner splits concern `q102` and `q225` among the 419 quartets retained by the first sum check. In each, one specified fixed digit of a specified mark has no private partner among the marks. Enumerate all compatible words of support three through six whose only conflict with the mark is there. There are 86 and 30 candidates. The supplied transformations are coordinate permutations and bit flips fixing the chosen mark and its chosen coordinate and preserving the set of all four marks. The verifier checks that the transforms of the 63 and 22 representatives cover exactly all 86 and 30 candidates, respectively. The inverse transform puts any proposed code into a representative branch. Each of the 85 augmented mark sets has an integer contradiction.

The last row of the table eliminates every code with seven or more six-fixed words. Choose seven of them. All six-mark subsets would have to lie in the ten surviving classes because the 27 exclusions allow additional six-fixed rows. Every compatible new mark in the 1,179 literal extensions of these ten classes fails that deletion test. No assumption on the number of remaining six-fixed words or on symmetry of the entire code is needed.

## Integer sums used for marked cases

For each case use variables `x(w)` in `{0,1}` indicating the selected words. Each mark has value one. All optional words individually compatible with the marks are included. The general cases use supports three through six. The exactly-six cases allow extra words with support zero through five, which includes all allowed normalized extras. The following inequalities are used. Several instances of a rule may appear together in a single certificate entry.

1. **Size.** `-sum x(w) <= -28`.
2. **Slice.** Let `p` be a word fixing some coordinates. A word whose cube meets `C(p)` has no opposite digit to `p`. Any two such words have their conflicts outside the fixed positions of `p`. Projecting them off those positions preserves their distances, so their number is at most the smaller-dimensional bound for the number of stars in `p`. At a binary point this bound is one, by disjointness.
3. **Point and opposite point.** For a binary point `p`, count words fixing at least five digits whose cubes contain `p`, together with six-fixed words whose cubes contain `-p`. The total is at most one. Two words on one side would have distance zero, and one from each side would have at least three conflicts. A word in either group fixes some digits and cannot contain both points.
4. **Private partners.** For a selected mark `w` and a specified subset of its fixed coordinates, count words whose only conflict with `w` occurs in that subset. The count is at least the number of specified coordinates, because each coordinate needs a distinct private partner. The inequality uses a negative sign on both sides to give an upper bound.
5. **Total fixed digits.** Let `F` be the sum of the supports, and let `a_j,b_j` be the counts of zeros and ones in column `j`. Since both counts are at least seven, `(a_j-7)(b_j-7)>=0`. Summing gives `2*sum a_j*b_j >= 14F-784`. The left side is the sum of all row distance sums. The private-partner upper bound gives `2*sum a_j*b_j <= 28*54-F`. These bounds imply `15F <= 2296` and hence `F <= 153`.
6. **Incompatible words.** In an explicitly listed group of distinct words with no pair at distance one or two, at most one word is selected. The checker tests every pair in the group.
7. **Two vertices with thresholds.** Take two binary points that differ on a set of `h` coordinates. One group consists of words containing the first point and fixing at least `a` of those coordinates. The other group uses the second point and a threshold `b`. Each group separately has capacity one by disjointness. If `a+b >= h+3`, a word from each group has at least three commonly fixed coordinates with opposite bits. Hence their union has capacity one.

Each inequality has the form `sum c(w) x(w) <= b`. Multiply by the supplied positive integer weight and add, giving `sum C(w) x(w) <= B`. A lower bound on its left side is the sum of `C(w)` for all mandatory marks plus the sum of `min(0,C(w))` for all optional words. The **gap** is this lower bound minus `B`. A positive gap is a contradiction. This argument permits all optional membership variables to vary independently over the full interval from zero to one.

The arithmetic reader independently computes each coefficient and derived gap in exact integers. It checks one proof for every excluded case and every private-partner branch. In addition, it checks one exactly-six certificate for each of the 37 sextets. These 37 certificates exclude adding 22 further words when no further six-fixed words can occur, so they close the exactly-six case irrespective of its remaining support counts. Their minimum gap is 25,956. Twenty-five proofs use only point bounds, opposite-point bounds and size. Seven add incompatible groups. The remaining five use slice bounds in dimensions five through seven. Across all case lists and all purposes, the reader checks 2,196 integer contradictions.

## Exactly five six-fixed words

Both possible profiles have five marked rows from the 951-class list. The following checks replay all 951 representatives in both profiles, including those excluded by the general sums.

### Four holes

For any nonempty coordinate set `S`, the sign `(-1)^(sum of bits on S)` sums to zero over the full eight-cube and over any cube that stars a coordinate of `S`. Apply this to the partition of the full cube into word cubes and holes. Taking all eight coordinates, every word contributes zero. The four holes must consist of two even points and two odd points. Taking all but one coordinate gives zero again. Together with the parity split, this says that in each coordinate the even pair has the same sum of bits as the odd pair.

Take the even holes `x,y`. Wherever the even holes agree, the odd holes both have that bit. Wherever the even holes differ, one odd hole matches `x` and the other matches `y`. The four points consequently have the form `x, x^A, x^B, x^(A union B)`, where exponent notation means flipping the indicated coordinates. Here `A,B` are disjoint sets of odd size and the last point is `y`. Call this a rectangle. For `S` consisting of all positions except `i,j`, the sum of signs of the four holes is zero except when one coordinate of the omitted pair lies in each flip set. In that case the sum is four times `(-1)^(x_i+x_j)`. This follows by writing the sign on `S` as full parity times the sign of the two omitted bits. One starts with positive parity and each single flip set reverses it.

In these 28 sums on six positions, only the six-fixed rows whose stars are exactly `i,j` can contribute. Each has contribution `+4` or `-4` depending on its fixed digits, and the holes must cancel this contribution. At most five pairs can have nonzero hole sum, because there are just five six-fixed rows. Thus `|A|*|B| <= 5`. One flip set is a singleton and the other has size one, three or five. The verifier needs no axis restriction. It enumerates all even pairs, splits their differing coordinates into two odd sets in all ways, and tests the exact signed sums and avoidance of the five marked cubes. It finds precisely 5,602 distinct hole placements across 298 quintets and no placement for the other 653.

For each placement, the remaining 23 words must cover the 232 points outside the marks and the holes. They consist of six four-fixed words and 17 five-fixed words. Each partition certificate records one still-uncovered pivot point at every visited node. The verifier reconstructs the full candidate list from the marks, the holes and the allowed support sizes. At any node, every valid completion uses exactly one candidate containing the pivot. The verifier visits one branch for each such candidate, decrements its support quota and keeps only words compatible with it. Reaching a filled partition would fail verification. A node with no candidate covering the pivot is a valid leaf. The reader requires every generated placement to have one complete tree, with every recorded pivot and every child used. The 5,602 trees contain 121,135 pivot records.

### Twelve holes

There are 18 five-fixed words and five six-fixed marks. Their cubes cover `18*8+5*4=164` points. The inequality for `X` above must be an equality because `12*18+8*5=256`. Thus every antipodal pair of binary points meets `X` and every five-fixed cube has exactly four points with complements inside `X`. Its split into four pairs of star assignments has exactly one such point per pair. The complement of that point lies in a five-fixed cube.

For a quintet, enumerate all 1,792 five-fixed words and keep those compatible with every mark. For each antipodal point pair missed by the marks, define one **global requirement**. Some chosen five-fixed word must cover either point. For each possible five-fixed word `w` there are four **local requirements** that apply when `w` is chosen. Some chosen five-fixed word must cover a complement of one of the two points in each opposite-assignment pair of `C(w)`.

If a candidate `w` lies in a solution, the set consisting of `w` and all its live neighbors must contain all 18 chosen words. That set must meet the global requirements and all four local requirements for `w`. The checker removes any word failing one of these tests and repeats. If a compatible pair `w,v` is chosen, its common closed neighborhood must contain the 18 chosen words and satisfy both sets of local requirements and all global requirements. Remove an edge failing this test. Each deletion preserves every potential solution. After edge deletions, vertices can again be discarded by the corresponding closed-neighborhood test. A missing global requirement or fewer than 18 live words rules out the case.

This program excludes all 951 quintets. Forty-four begin with a missing global requirement, 806 lose one during word deletions, 92 retain fewer than 18 words during that stage, and the final nine fail the pair check. An unfinished case would fail the replay.

## Separate residual graph check

The orbit and integer checks already close the six-or-more branches. A separate graph certificate repeats the check on all ten sextets left by the unrestricted six-mark sums. It independently rejects the same 1,179 candidate seventh marks by exact equivalence of columns and row orders. Afterward the only extra word types are supports three through five. Make each compatible candidate a graph vertex and link two vertices when their words are compatible. Any full code extending the marks gives 22 pairwise linked vertices.

At a graph tree node, visit pivots in the saved order. The branch for a pivot selects it and excludes all earlier pivots of that node. The new live set uses only remaining neighbors of the pivot. The residual branch uses none of the pivots. Its tag can require a total of 28 words, at least seven rows with a sign in a specified column, a private partner for a selected word, or a lower bound on a support count. For the last type, the volume and opposite-point bounds at six marks allow precisely the profiles `(n3,n4,n5,n6) = (0,5,17,6), (0,6,16,6), (0,7,15,6), (1,4,17,6)`. These follow by substituting `n3+n4+n5=22` into `V<=256` and `A<=256`. The quota for a set of supports is the minimum number in that set across the four profiles.

The checker subtracts the contributions of the marks and all currently selected words from the quota. It then colors the remaining vertices that qualify for that quota. Vertices in one color class are pairwise nonadjacent, so a set of mutually linked vertices can take at most one from each class. If the checker constructs fewer classes than the still-needed quota, the residual branch is impossible. The checker recomputes edges, colors and the quotas. It accepts all 7,935 nodes in the ten trees. This is a second exclusion for these ten exactly-six cases, in addition to the integer sums.

The cases of four, five, six, and at least seven six-fixed rows cover every possible normalized 28-word code. They are all impossible. The exhibited 27-word code proves the stated maximum.

## Smaller-dimensional bounds

Only upper bounds are used. For zero, one and two coordinates, disjoint nonempty completion cubes give capacities 1, 2 and 4. The three-coordinate proof above gives 6. Here is an elementary check of the bounds 9 and 12 for four and five coordinates.

In any dimension `d`, a code whose words all have at most two conflicts with a fixed binary point has at most `floor((d+2)^2/4)` words. Flip the point to all zero. Then each word has at most two ones. Remove the possible unique word with no ones. Add a column with a 1 on a row with one 1 and a star on a row with two ones. This adds no pairwise conflicts. Each row now has two ones and can be represented by an edge on `d+1` vertices, one vertex per coordinate. Two words cannot use the same edge because they would have no conflicts.

For an edge `jk`, let `z(i|jk)` be one if its word has zero in coordinate `i` and zero if it has a star there, for `i` outside that edge. In a triangle `abc`, each pairwise sum of `z(a|bc), z(b|ac), z(c|ab)` is at least one, since it counts the conflicts between two incident edges. If `a'bc` is a second triangle on `bc`, add the two distances between disjoint edges, `D(ab,a'c)+D(a'b,ac)`. Expanding by the coordinates of their ones gives

```text
D(ab,a'b) + D(ac,a'c) +
z(b|ac) + z(c|ab) + z(b|a'c) + z(c|a'b).
```

The left side is at most four. The first two distances and the last two pairs of terms are four distances of incident edges, all at least one. Hence each equals one. If every edge of `abc` belongs to another triangle, all three pairwise sums of its three binary `z` values would be one. Their sum would be both even and three. Thus every triangle has an edge belonging to exactly one triangle.

A graph on `m` vertices with that triangle property has at most `f(m)=floor((m+1)^2/4)-1` edges. This holds directly for one and two vertices. For a triangle-free graph, the degrees at the two endpoints of each edge sum to at most `m`. Summing over all edges and using the sum of squared degrees gives `4e^2/m <= m*e` for `e` edges. Hence `e <= floor(m^2/4) <= f(m)`. In a graph with a triangle, choose an edge that belongs to exactly one triangle. Its endpoints have one common neighbor, so the sum of their degrees is at most `m+1`. Removing the endpoints loses at most `m` edges and preserves the triangle property on the remaining vertices. Apply induction and `f(m)-f(m-2)=m`. Restoring the possible removed word gives at most `1+f(d+1)` words, as claimed.

If a code contains a fully fixed word, it provides the required binary point. This gives upper bounds 9 and 12 in dimensions four and five. If there is no fully fixed word in dimension four, each cube uses at least two points and there can be at most eight. In dimension five, consider cubes using exactly two points. Two such words share at least three fixed positions, and must agree in at least one because they have at most two conflicts. Their cubes therefore cannot contain a pair of opposite points between them. The two points of an individual cube are also not opposite. There are at most eight such two-point cubes, since the 32 vertices form 16 opposite pairs. A code of 13 rows with no fully fixed word would use at least `8*2+5*4=36` points, which is impossible. This proves the two remaining local bounds.

For six and seven coordinates we use the upper bounds 16 and 21 reported by Grytczuk, Kisielewicz and Przesławski. They credit the computation to S. Łuba, *Systems of Unit Cubes in R^d*, master's thesis, University of Zielona Góra, 2023, in Polish. We independently reproduce those upper bounds with a search on ternary words. The proof first gives an upper bound of six in dimension three, then uses each dimension to limit the cases at the next. In dimension seven there are two possible cases for a family of 22 words. Both have a complete proof tree. The checker reads the trees and rejects any missing branch. [Argument, proof data and checker](small-dimensions/) [Table 1 and the accompanying statement](https://arxiv.org/html/2402.02199v1#S1.SS4) · [Bibliography, reference 9](https://arxiv.org/pdf/2402.02199v1#page=18) · [Łuba's public repository](https://github.com/saraluba/pracamagisterska)
