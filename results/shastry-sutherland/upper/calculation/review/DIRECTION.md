> **Method reference.** Use the formulas and arguments cited by the [G20 calculation](../../README.md). Earlier dimensions, trial prices and diagnostic examples on this page supply no G20 charges. Use the G20 inputs, arithmetic bounds and corrections listed there.

# Short sides with separate physical directions

Use the [two-end proof](../../sprint6785-20261229/candidate/README.md#two-ends-and-the-intervening-strip). Replace its table, scalar price, absolute center, deletion bound, orientation step and ratio of seam price to paired internal mark. All geometry, cut coverage and error methods are unchanged except as specified here.

## Two assignments

If the physical horizontal width is at most the physical height, take the original orientation. For greater width rotate the coordinates so that a west port of the scanned drawing represents a physical south port. No spatial symmetry of the state is needed.

There is one exception for width five. Take all physical widths up to five in the first orientation, at any height. In the second cover physical heights up to five with physical widths at least six. At shorter side six the first orientation needs height at least six and the second needs height at least seven. For bands $[a,W]$ with $a\ge7$ the first orientation requires scan height at least $a$, and the second requires at least $a+1$. Thus every required graph has an assigned placement. Extra terms are nonnegative.

Let $j=0,1$ select these orientations. Let $R$ act on the physical costs by incrementing the direction labels cyclically and reading the corresponding **physical** costs. Swap the two diagonal sweeps. Transposing the full map leaves its norm unchanged. A horizontal pair maps to a vertical pair in forward order, a vertical pair to a horizontal one in reverse order. The boundary ports use the permuted site indices and shifted directions. For a positive vertical contact interchange the order after shifting, because physical west is a negative direction. Use the site permutations for complete groups from the two-end proof.

A cap scanned from the other end uses a half turn. In branch j use the componentwise maximum of $R^j$ and $R^{j+2}$ of each cost. This applies to both sweep prices of each ordinary group, both internal derivative prices, the two direct link entries and both exposed-contact entries. [half.py](../aggregate/half.py) checks the fourfold identity, the half-turn invariance of each selected table and domination by the fourfold maximum. The bridge matrices are complete physical contact prices, including the Hamiltonian couplings. The scalar absolute center used outside these matrices bounds both directions. Recompute port potentials and check their product inequalities on the selected table. Both ends can now use the same caps within each branch.

The four multiplicities in the code implement this rule.

* For the finite joins at widths through six, replace $1+[h>w]$ by 1 for the first branch and $[h>w]$ for the second. The height h includes the wrap at the seam. All original height and hit filters still apply.
* For the tail in the same widths take one of the original requested heights, 0 and 6 for width five or 6 and 7 for width six.
* In the fixed-size gap take the indicator $[\mathrm{dh}\ge j]$ for the height excess over $a$.
* In the unbounded gap take the single requested height $a+j$.

Add the two estimates for each class. Use the smaller of this sum and the prior four-rotation estimate separately for each nonnegative quantity and class. [The reader](balance.py) checks all 25 sums and choices. For A12 this gives 37.8939909 for the ordinary rooted bill against each sign and 148.195098 for the absolute marked bill, in millionths per four-spin cell. This saves 34.4230632 in the latter quantity.
