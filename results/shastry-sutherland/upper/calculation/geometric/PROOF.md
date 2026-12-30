# Marked interior costs for the two broad strips

This calculation for [shastry-sutherland-dimer-phase-boundary](https://lefttosolve.com/physics/p/shastry-sutherland-dimer-phase-boundary) concerns only the upper trial state G20 at $g=3389/5000$. It uses the [G20 local inequalities](../methods/highrank/d20/PROOF.md), [ordinary and mark prerequisites](../review2/HIGHER.md), [numerical assumptions](../review2/NUMERICS.md), the [archived transfer proof](../../sprint6785-20261229/candidate/README.md) and [interior deletions](../review2/INTERIOR.md). It does not re-establish those inputs or assert an endpoint by itself.

Apply the replacements below to `g20/ibest6.json` with `g20/best6.json` as the gross bill. Keep both ordinary sign bounds and the original boundary debit in full. All amounts are millionths per four-spin cell. The values in the last column are rounded down from the exact differences.

| Physical width | Height | Prior interior cost at least | New interior cost at most | Saving at least |
|---|---|---:|---:|---:|
| 16 through 22 | at least 16 | 23.66083819 | 1.22495320 | 22.43588499 |
| at least 23 | at least 16 | 13.47639297 | 1.61353017 | 11.86286281 |

These classes give a combined credit of at least **34.29874780**. They contain only the designated rank-three and higher graphs. They share no graph with the estimates for a shorter side at most 15. The classification uses the original physical coordinates throughout.

## Local comparison for a marked graph

Take any of the partitions below, independent of the position of the mark. Each block $i$ has an ordinary upper price $A_i$, a positive number $a_i\le A_i$, and an internal derivative upper price $D_i$ covering all site marks and internal link marks together. Only the chosen majorant needs to dominate $a_i$. A lower bound on a tensor norm is unnecessary.

Use a uniform diagonal sweep. The directed external edges increase $x+y$ or $x-y$. The [disjoint-group ordering argument](../../sprint6785-20261229/lead/WIDE.md#contracting-disjoint-groups) applies to all partitions here. In a singleton, pair, square or complete two-by-three perimeter a passage between an incoming and outgoing port can drop the sweep coordinate by at most one. Equality connects the two port sites by a lattice path inside that group on the same two consecutive diagonals, allowing the location of a missing middle rung. A directed cycle would have to drop one at every group. Disjointness would give a cycle in these two diagonals, which form a path. The argument still applies on opening a wire or replacing adjacent singleton sites by one direct link group. Thus a complete contraction costs at most the product of the directed norms. When using two sweeps for a geometric mean, take the mean for each individual *complete* scalar term before summing the upper bounds. Products of those means factor over the blocks.

For an external link with opposed ports $p,q$ on blocks $i,j$, bound its cost by $H_{pq}\prod A_\ell$. From the connection identity and the physical local table, one available price is
$$
 H_{pq}=|c|+
 \frac{v_p r_q+r_p v_q+\sum_{s,t} J_{st}z_{ps}z_{qt}}{a_i a_j}.
$$
Here the letters in the numerator are the vacuum, response and spin bounds at the indicated ports. The nonnegative $J$ entries include the multiplicities. For the center use the whole ordinary estimate. A pair exposes the appropriate singleton port, with its partner paid at the singleton ordinary price. If both blocks are singletons or pairs, a second complete estimate uses the direct link-only price times the ordinary prices of all displaced partners, divided by $a_i a_j$. Take the cheaper valid choice. For two bridge-special sites use the G20 special link price divided by $a_i a_j$. When one endpoint is special and marked, use its full physical singleton port or direct link. Its reduced price applies to unmarked passages as justified below.

Assign each block type a positive weight $\alpha_i$. For every port set
$$
 u_p=\max_{q\ \mathrm{opposite}}\frac{\alpha_i H_{pq}}{\alpha_i+\alpha_j},
 \qquad V_i=D_i/a_i+\sum_{p\text{ on } i}u_p.
$$
Each physical port is used at most once. Since $u_p+u_q\ge H_{pq}$, the internal and external terms give
$$
 |d(P)|\le \Big(\prod_i A_i\Big)\sum_i V_i.
$$
For any $K>0$ with $0\le V_i<16K$, set
$$
 A'_i=A_i\left(1-\frac{V_i}{16K}\right)^{-16}.
$$
For $x=\sum_i V_i/K$, we have $xe^{-x}\le1/e<0.368$, the last comparison following from the exponential series through $1/7!$. Also $-\log(1-y)\ge y$ for $0\le y<1$. Consequently
$$
                   |d(P)|\le0.368K\prod_i A'_i.                 \tag{1}
$$
Rounding $A'_i$ upward preserves (1). There is no further factor of the graph size.

### Exact local arithmetic

The input consists of 1,683 rows in [minimum-fit.json](../methods/highrank/d20/runs/d20/g20/patched/minimum-fit.json) and the [special rates](../methods/highrank/d20/runs/d20/g20/patched/minimum-meta.json). The scripts check the state, coupling and ledger hashes. Write $S=2^{60}$, $U=S^2$. Input integer prices have denominator $S$. For a pair, choose the cheaper of its directed ordinary price and the two-singleton product separately in each sweep, using denominator $U$. Each choice gives a complete upper estimate, including when a marked term requires a different partition.

Use integer square roots. At an ordinary geometric mean round down on grid $1/U$ for $a_i$, and up on grid $1/S$ for $A_i$, or $1/U$ for an adjacent pair. Round all numerator means and port products up on grid $1/U$. In a single sweep use that sweep's entry twice, giving the exact directed input at its own scale. For a bridge use the four guarded rational values from `g20/row1.json`, checked as $1.00001$ times the metadata decimals plus $10^{-12}$. Round its denominator price down and site derivative up on grid $1/U$, retaining the guarded ordinary price as $A_i$. The special link itself uses the fourth guarded value. [crosscheck.py](crosscheck.py) reconstructs the comparisons by physical mask tuples and exact rational arithmetic.

## Physical widths 16 through 22

Use [the two half-strip scans](../../sprint6785-20261229/candidate/README.md#widths-16-through-22-with-height-at-least-16) once on the physical axis. The graph fits in 22 columns aligned left. Connectivity forces an eastward crossing after columns 0 and 14 and a horizontal run meeting both vertical sides of each inner row. Apply the original grouping into horizontal pairs, remaining singletons and disjoint squares, with no discounts across the join. A row with just one incoming and one outgoing wire consists of a single path between two bridges. A separate horizontal segment would have a leaf. All its sites have degree two and transmit invariant vectors orthogonal to the vacuum on unmarked passages. Root the bridge tree at the mark and contract towards it. An incident marked link keeps its physical port prices or its checked special two-site price. This is the scalar bridge argument of the archived proof with the actual G20 bounds.

Use the geometric mean mode and $K=1100$. Set $\alpha_i=50$ for a square with $D_i>15a_i$, otherwise 7 for a block containing mask 15, otherwise 2 for a nonsingleton and 1 for a singleton. The complete list has 11 singletons, 49 horizontal pairs, 92 square masks and six special singletons. [The local check](cross.log) covers 440 port budgets and 24,592 contacts.

Use prices (1) with no additional site tilt. Round each ordinary-site or pair input up on grid $2^{-18}$, using the larger value under vertical reflection. Round the largest special site price up on grid $10^{-8}$. It is $739729/6250000$. For an aligned square the discount is the maximum, over the compatible physical masks and both scan directions, of its weighted square price divided by the two rounded pair prices. Round up on grid $10^{-5}$. All 30 nonisolated tag prices are at most 0.80915. The 31st tag is a detached square and has price zero because the actual graph is connected and larger than four vertices. Tags preserve the fixed grouping rule and the individual discounts are in $[0,1]$.

Use the [original row residual proof](../../sprint6785-20261229/candidate/README.md#row-transfer-and-tag-errors) and its binary64 arithmetic hypotheses. The rank proposals are $46,46,46,46,46,46,46,42,38,32,28,24$, within the original maximum 48. The checks on core dimensions, Gram errors, residuals and terminal dots remain in force. The one-wire subtraction in the scalar correction now uses $0.11835664-0.202545166015625$. Its absolute difference exceeds 0.07 and the dyadic second operand is exact. The first operand is below 0.15, so its conversion and the subtraction together cost less than $4u$ relative error, within the original $10u$ allowance for a local entry.

The [band receipt](band16.log) has fourth trace $0.17580324783299425$ with radius below $3.144\cdot10^{-9}$ and absolute sum below 32. The norm bound $0.64754$ has fourth power greater than the trace plus its radius and $10^{-8}$. Use that norm in both the error recursion and the geometric sum of all heights above 26. The finite joins at heights 16 through 26 and the tail together cost less than
$$
                 Q_b=\frac{8533}{2500000000000}.
$$
The reported `nano` is $3.413180708022318$, below $10^9 Q_b=3.4132$. The independent input replay uses the fixed norm bound, reconstructs the tag prices directly, and checks the rational ceiling after the same residual kernel.

## Physical widths at least 23

Keep the [original strip coverage and transfer](../../sprint6785-20261229/candidate/README.md#how-the-strip-transfer-counts-graphs). Replace its local weighted product as follows. Put $K=1800$ and $T=999/1000$.

### Directional matchings

Use the same corrected perimeters wholly inside each fragment. Their 83 keys have 92 physical mask patterns, counting both possible underlying masks 5 and 7 for an absent middle rung. Force each maximal corrected perimeter as a block, including any corrected square inside a rectangle. Each perimeter has at most two exterior ports. If two intersect and neither contains the other, each cycle must cross the boundary of the other at least twice. That uses all exterior ports and would make the union a connected component of at most eleven vertices. The graphs charged here are larger. Thus the forced blocks are disjoint.

[patterns.py](patterns.py) also checks this geometry directly. Each pair of perimeter masks is tested at every translation with nonempty intersection. Of 107,088 placements, 164 agree on all shared masks and on each internal incidence. The 32 compatible nonnested placements have no port leaving the union. The same [check](patterns.log) tests both sweep ordering criteria for all selected singletons, pairs, band squares and forced masks. It rejects an inconsistent pair and a broken perimeter.

Perform the following construction separately for each sweep $t$. Use singletons for the remaining sites and allow matched adjacent pairs. Prescribe a number $m_{te}$ of copies on each nonforced edge, meaning an edge whose two endpoints are outside forced blocks. Give it zero copies if it is at the unique minority incidence of a degree-three endpoint in this sweep. The minority is the one input among two outputs, or the one output among two inputs. For masks $7,11,13,14$ the respective minority directions in west, south, east, north order indexed from zero are $(2,3,0,1)$ for the first sweep and $(0,1,2,3)$ for the second. Otherwise give one copy when either endpoint has full degree four and two copies in all other cases. These are original degrees before removing any forced sites.

Apply (1) to the available singletons, pairs and forced blocks. Here $\alpha_i=\max(1,D_i/a_i)$. For each sweep the [cross-check](cross.log) covers 175 blocks, 425 port budgets and 22,671 contacts. Round $A'_{ti}$ up on grid $1/U$. For an eligible edge $e=ij$ put
$$
 r_{te}=\min\{1,A'_{t,ij}/(A'_{ti}A'_{tj})\}.
$$
For an ineligible edge take $r_{te}=1$. Drop all copies of an edge if the ratio is one. This only chooses a grouping for the estimate. It removes no physical edge, mark, or graph.

Every degree-four vertex now has at most four incident copies. A vertex of degree two or three has at most two eligible edges and hence at most four copies. Balance the bipartition with dummy vertices. The sums of degree deficits on the two sides are equal, so add edges to reach degree four allowing parallel edges. For any subset of one side its $4|S|$ edges go to at least $|S|$ neighbors. Hall's theorem gives a perfect matching. Remove it and repeat on the remaining regular graphs. After discarding the added edges, four matchings realize all the copies. Apply (1) separately to each matching and take their geometric mean, then the geometric mean over sweeps. The left side always refers to the identical full derivative. This gives
$$
 T^n |d(P)| \ \le\ 0.368K
 \prod_{i\ \mathrm{forced}} T^{|i|}\sqrt{A'_{0i}A'_{1i}}
 \prod_{u\ \mathrm{remaining}}T\sqrt{A'_{0u}A'_{1u}}
 \prod_{e\ \mathrm{nonforced}}(r_{0e}^{m_{0e}}r_{1e}^{m_{1e}})^{1/8}.
$$

### Writing the result as a strip product

Round the remaining site and edge factors up to multiples of $2^{-28}$. Write them as $W_u$, $E_e$, with $E_e\le1$. Apply these site and edge tables everywhere in the transfer. A forced block must pay its own weighted cost, all factors inside it and its exterior factors consistently. For each physical pattern form the product $G_i$ of its site and internal edge factors, any contained square discounts, and the smallest compatible exterior edge factor at each exterior port. For each key round up the maximum of
$$
              T^{|i|}\sqrt{A'_{0i} A'_{1i}}/G_i
$$
over its patterns to the same grid. All resulting discounts are strictly below one. The product with these discounts covers the forced block prices. Indeed every actual exterior factor is at least its local minimum. A link between forced blocks was included twice in the product of minima. Paying its factor once can only increase the upper product. This works also for fragment crossings. Each suppressed correction due to forgotten masks simply leaves a larger product. Both price constructions gave the SHA-256 digest `e99a25bb3f22a631e4696c46d16e4309a11bd841948e7ba61cd93972dffbafb0`.

### The infinite sum

Use the archived seven-column continuation. The side gauges use numerators 7550 and 9300 over 10000. They cancel between emission and receipt. The middle levels are $(6,4,4)$, the terminal levels at widths six and seven are $(7,7,7),(7,5,5)$, and the opening levels at widths $6,8,9,10,11$ are $(7,7,7),(4,4,4),(4,4,3),(3,3,2),(3,2,2)$. Forgetting an additional lower mask retains the incidence, maximizes the receipt quotient over the possible emitters and erases the discount suffix. It gives an upper estimate by the same compression argument. All other frontier and sweep rules are unchanged.

The [wide receipt](w1800.log) has fewer than 24 million arcs in each sweep, within the original 130 million arithmetic limit. The positive grid, vector tests and final inflation factors in the [rounding proof](../../sprint6785-20261229/candidate/README.md#rounding-of-the-positive-transfer) remain unchanged. The unrestricted entry is strictly below 0.915. The two terminal bills at each width are positive and below the certified fallback budget.

Read `stage verified sweeps` by dividing its integer arrays by $2^{58}$. Write $B_{i0},B_{i1},B_{i2}$ for the two rows following the unrestricted entry. Start $v_n$ at the terminal vectors for $n=6,7$. For each additional seven columns use
$$
 a_i=B_{i1}v_{n,1}+B_{i2}v_{n,2},\qquad
 z=\max_i\frac{a_i}{1-B_{i0}},\qquad v_{n+7,i}=a_i+B_{i0}z.
$$
A nonadvance can always restore $z$. We have $\max v_{n+7}=z\le q\max v_n$ with $q=\max_i(B_{i1}+B_{i2})/(1-B_{i0})\le0.027100862$. At each width $w=23,\ldots,92$, minimize $o_j\cdot v_{w-j}$ over all available openings. The [rational reader](invoices.py) checks that there is at least one. For each of the last seven widths add
$$
             \min_j \|o_j\|_1\max v_{w-j}\,\frac{q}{1-q}
$$
to cover the rest of its progression. The openings may differ for the single-width and progression estimates because each is a complete bound. Let $Q_w$ be the sum including these tails. Exact rational arithmetic gives $10^6(0.368)(1800)Q_w\le1.791381251$.

## Deletion factors and checks

For an interior translate the ratio product is at most $h_1^{-n}\eta^{w+h+1}$ by [the existing interior bound](../review2/INTERIOR.md). Here $h_j=1-\hat m+js/(1+\hat p)^3$, $\eta=h_3/h_4$, with the same $\hat p,\hat m$ and positive square lower bound $s$ as in `ibest6`. In particular $Th_1>1$ and $0<\eta<1$. The number of horizontal plus vertical links is at most $2n-w-h$ and at least $n+2$, so $n\ge w+h+2$. Using the mass estimates above, the respective charges are bounded by
$$
 10^6(0.368)(1100)Q_b h_1^{-34}\eta^{33},\qquad
 10^6(0.368)(1800)Q_w (Th_1)^{-41}\eta^{40}.
$$
Apply these common discounts only to the assigned diagrams. Surplus transfer paths have nonnegative weight. Boundary placements keep the old gross upper estimates and the original correction. No ordinary improvement is needed.

From this directory run

    python3 -B strips.py
    python3 -B patterns.py
    shasum -a 256 -c STRIPS.sha256
