# Proof at side 13

Number the rows and columns from 0 through 12. A piece is a set of 13 distinct cells. Each placement can swap the two coordinates, change their signs independently, then add two integer offsets. A tiling consists of thirteen such images of the same piece. The images are inside the board, disjoint, and cover it. These rules are the ones used in the public catalog. The examples in the OEIS entry permit disconnected pieces. [Pinned Lean definitions](https://github.com/lefttosolve2/open-math-agents/blob/5133ef903f662bbe0f5b54061abb1dd6665d20f1/statements/oeis-a363381.lean#L32-L69) · [OEIS examples](https://oeis.org/A363381)

## Normalize at a corner

Let $P$ be the supplied shape. Let $T_0(P)$ be the placed tile containing $(0,0)$. Choose $Q=T_0(P)$ as the reference. The placements become $T_i T_0^{-1}$ acting on $Q$. Signed coordinate permutations with integer shifts are closed under composition and inversion, so the new list describes the same tiling with the identity placement at the corner. This works for all eight orientations on each copy, including reflections.

The minimum row and column of $Q$ are zero. Write $h,w$ for one more than its greatest row and column. The box has cells $[0,h-1]\times[0,w-1]$. The shape reaches both far sides, possibly with different cells. It can leave rows and columns empty. An allowed motion maps the shape's coordinate extrema to the extrema of the image of the whole box. Thus its image is on the board exactly when the image of this box is on the board.

Transposing the entire board preserves the origin and all tiling rules, and exchanges $h,w$. Use $h\le w$. Enumerating $1\le h\le w\le13$ and $hw\ge13$ gives 72 pairs. At $h=1$, these conditions force $w=13$ and all 13 cells of the row. The other 71 pairs split into 12 with $w=13$ and 59 with $w<13$. The verifier constructs this partition from the inequalities. [Corner normalization and box containment in Lean](lean/YoungCornerProof.lean)

## Exclude a nonbar that spans the board

Suppose a side of the reference box is 13. Call the corresponding coordinate $x$, and call the other coordinate $y$. Let $\chi(k)=(-1)^k$, and put

$$
A=\sum_Q\chi(x),\qquad B=\sum_Q\chi(y),\qquad C=\sum_Q\chi(x)\chi(y).
$$

In every copy the spanning coordinate on its board axis is either $x$ or $12-x$. Both give the same weight. The other coordinate has weight $d_i\chi(y)$ for a sign $d_i$ that accounts for its shift. Swapping the two axes preserves the product and the sum of the two weights. Write $D=\sum_i d_i$. The checkerboard sum on the board is 1. The two stripe sums, one for each axis, are 13 each. Counting them by pieces gives $CD=1$ and $13A+DB=26$.

It follows that $D=\pm1$ and $13$ divides $B$. Since $B$ is a sum of 13 signs, $B=\pm13$. Every $\chi(y)$ has the same value $\epsilon$, so $C=\epsilon A$. The checkerboard equation $CD=1$ gives $|A|=1$. The stripe equation gives $A+D\epsilon=2$, which forces $A=1$. Count stripes along the first board axis. A copy with its span on that axis contributes $A=1$. Each other copy contributes $d_iB=\pm13$. Thus the number with the span on the first axis is divisible by 13. All copies span along the same axis. Orient the board so this is the column axis.

Let $a_x,a_{12-x}$ be the prototype counts in a pair of mirrored columns. If $F$ copies preserve column order and $R$ reverse it, the difference of the board column counts is $(F-R)(a_x-a_{12-x})=0$. Since $F+R=13$, the multiplier is odd. Hence the two prototype counts agree. Either board column has 13 cells, so each prototype count is one. The middle column also has one prototype cell because each copy puts the same number of its cells there.

Let $u,v$ be the prototype row offsets of a mirrored pair of cells from its center-column cell. In copy $i$ the two rows are $\rho_i+s_i u,\rho_i+s_i v$, possibly in reverse order, where $\rho_i$ is the center row and $s_i=\pm1$. All three board columns have the same sum of row coordinates. Adding the two outer sums and subtracting twice the center sum gives $(u+v)\sum_i s_i=0$. The odd sum of signs forces $u+v=0$. Repeat with squared row coordinates. The linear terms vanish and the result is $13(u^2+v^2)=0$. All prototype row offsets are zero, so $Q$ is a bar. [General odd-side theorem and checked Lean proof](../young-full-span/)

## The checkerboard rule used in all finite cases

The weight of cell $(r,c)$ is $(-1)^{r+c}$. Signed coordinate permutations preserve this weight before translation, and each translation preserves all weights or reverses all weights. If a prototype has excess $e$, each copy contributes $+e$ or $-e$. Their sum is the board excess 1. Thus $e=\pm1$. One color occurs six times and the other seven times. A partial set with eight cells of one color is impossible. So is a set of all remaining candidates that cannot supply six cells of each color.

## Joint trees

The C reader keeps two sets. One is the selected prototype cells, and the other is the selected maps from its box into the board. The top-left root starts with cell $(0,0)$ and the identity map. The occupied cells are **all** images of selected cells under selected maps. They must be distinct. A complete encoding has 13 cells and 13 maps, reaches both far edges of its exact box, and occupies all 169 board cells.

Map codes $0$ through $7$ equal $4\,\text{swap}+2\,\text{reverse row}+\text{reverse column}$. Swap the axes first. Reverse coordinates within the resulting box, then place this box at a top and left offset. Exactness of the box gives precisely the allowed offsets. The inverse table for each board cell lists maps in code order, then top-offset order, then left-offset order, with prototype cells in row-major order. The reader merges maps only if they agree on the entire prototype box. The affine image of the origin and the step along each axis of length greater than one determine that agreement. For a symmetric prototype, several different maps may encode the same placement. This retains at least one encoding of every tiling.

The stream is a preorder sequence of unsigned 16-bit little-endian words. A word from 0 through 168 names an uncovered board cell in row-major order. Any completion covers that cell with one pair, a prototype cell and a map. The reader tries every pair in its inverse table. If one or both items are new, it tests all newly forced images against the occupied cells and each other. These are the new cell under previously selected maps, previously selected cells under the new map, and the common image when both items are new. It tests the caps of 13 cells, 13 maps, and seven cells of each color. A failure to add a cell to the old maps holds for every new map, so the reader can cache that failure within the current pivot. Every legal pair has a child tree. A pivot with no legal pairs closes the branch.

Word 65535 closes a node by counting. Each item in any completion can be added individually to the current state. The selected items and all possible additions must therefore contain 13 cells and 13 maps, reach both far sides of the box, and contain at least six cells of each color. The reader checks that a necessary condition fails before accepting this word. Word 65534 marks a solution. The reader reconstructs the exact coordinates and independently checks the size and exact box of the prototype, and the single coverage of all 169 cells. Any solution prevents an exclusion.

A valid child increases the number of selected items. Starting from the deepest branches, a valid closing word, or a pivot with all legal children excluded, excludes every completion at that node. The reader requires the full tree and exact end of file. [Joint reader](readers/joint/replay.c)

### Packing leaves

The packing reader also accepts word 65533. The following words give the choice of side, 0 for cells or 1 for maps, the number of groups, and then each group's length and item indices. The reader regenerates all individually feasible additions on that side. The groups must be nonempty and list every feasible addition exactly once. Two items in one group must have overlapping images under the currently selected items on the opposite side. At most one item per group can occur in a completion. Thus the selected count plus the group count must be strictly less than 13. This check uses each actual pairwise overlap. The same rule is used inside the four-corner reader. [Packing extension](readers/packing-reader/extended.c) · [Group checker](readers/packing-reader/packing_check.h)

## Shape-first trees

The C++ reader generates every set of 13 cells in the exact box that contains bit zero, reaches both far sides, and passes the checkerboard rule. Bit $rw+c$ represents prototype cell $(r,c)$. The reader visits these masks in increasing order by choosing the highest remaining bit first, from its least possible value upwards. The replay uses the whole range. A separate counting program visits bit positions from high to low, counts the ways to take or leave each bit and records the remaining size, number of black cells and whether each far edge has been hit. It confirms the number of roots in every stream.

For each root the reader starts from the literal corner placement. It generates the eight normalized orientations and merges identical cell sets. A node is one byte giving an uncovered board cell. The reader tries every orientation and each of its cells as a preimage of the pivot. This fixes the translation. It keeps every placement inside the board and disjoint from the cells already covered. It orders the resulting board masks by their numerical value, with bit zero at board cell $(0,0)$, and visits each distinct mask once. Each child adds exactly 13 cells. A thirteenth copy is a full tiling and makes the reader reject the proposed exclusion. An uncovered pivot with no legal placement closes a branch. Induction on the number of unfilled cells proves each accepted root impossible. The reader requires the complete stream with exact end of file. [Shape reader](readers/shape/replay.cpp) · [Independent root count](readers/shape/root_count.py)

## Four-corner forests

For $h,w<13$, a tile can cover at most one board corner. Covering any two would require a span of 13 along at least one axis. Thus four different copies cover the four corners. The top-left copy uses orientation zero. Each other corner has eight possible orientation codes. A code and its board corner fix the translation because a tile containing that corner must attain both coordinate extrema there. The code also fixes the one prototype cell that has to map to that corner. This gives $8^3=512$ triples in the order top right, bottom left and bottom right.

We can reduce these triples by changing which corner copy is the prototype. Let $T_i$ be the old corner maps. Let $S$ be a board symmetry that sends corner $j$ to the origin. Set $Q'=ST_j(Q)$. The new map at corner $S(i)$ is

$$
U_{S(i)}=S T_i T_j^{-1} S^{-1}.
$$

It sends $Q'$ to $ST_i(Q)$ and gives identity at the new top-left corner. The linear part gives the new orientation code. Of the two board symmetries sending a given corner to the origin, exactly one leaves the chosen ordering of an unequal box after accounting for the old anchor's swap bit. Both preserve the dimensions of a square. Thus there are four or eight eligible transformations, respectively. Composing two changes is a single change with the composed board symmetry and the last chosen reference. Reversing a change returns the initial encoding. The triples therefore form orbits, sets of encodings linked by these changes, and the least triple in each orbit represents it. Symmetric shapes can give several original encodings. Each can undergo the same changes, so at least one survives.

The symbolic program checks the partition of all 512 triples and returns 154 representatives for an unequal box and 92 for a square. A separate program transports the four literal box corners and checks all 2,048 eligible rectangle changes and all 4,096 square changes. The manifest's half-open index ranges cover every sorted representative exactly once for each four-corner box. The replay regenerates the rows from those ranges instead of taking a list of roots from the certificate. [Representative generator](readers/corner/manifest.py) · [Independent coordinate check](readers/corner/affine_controls.py)

The seed reader rebuilds all four anchored maps and the required source points. It takes the set of those points because several corners may require the same prototype cell. All products of the forced maps and points are mandatory images. A collision, too many items, or a checkerboard cap violation makes the seed impossible and requires word 65532. Otherwise the seed starts a joint tree with the same pivot, count, packing and solution rules. The remaining copies can use any legal translation and orientation. The reader accepts only a complete root per row and exact end of file. [Corner reader](readers/corner/replay.c)

## Combine the cases

The [manifest](manifest.json) assigns every shorter nonbar box to exactly one reader. It gives raw byte counts and SHA-256 hashes for 125 streams. Within each stream, its XZ parts are in the order in which the verifier expands and appends them. Those parts preserve the original bytes. A split inside a tree is a storage boundary. The reader receives the full reassembled tree or forest and decides whether the stated box is possible.

The readers together exclude all 59 shorter boxes. The spanning theorem excludes the 12 full-span nonbar boxes. The only possible shape type is the bar. The literal witness places one bar in each column and covers every cell once. The literal checker verifies congruence and coverage. Lean also proves the bar is a pattern under the pinned catalog definition. [Literal witness](controls/bar13.json) · [Lean bar proof](lean/Bar13.lean) · [Literal checker](controls/check_literal.py)
