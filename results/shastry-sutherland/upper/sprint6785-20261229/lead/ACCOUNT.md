> **Method reference.** Use the formulas and arguments cited by the [G20 calculation](../../README.md). Earlier dimensions, trial prices and diagnostic examples on this page supply no G20 charges. Use the G20 inputs, arithmetic bounds and corrections listed there.

## Normalization, signs and final comparison

Put $p=3278/10^6,\ m=621/10^6,\ b=1000/999$. We will check that the two sums over translation classes of
$n b^{n-1}\max(\pm w(P),0)$
are bounded by $p$ for the positive part and $m$ for the negative part. An upper bound on $|w|$ can be charged to each. For any finite domain let $R(D,x)=Z_D/Z_{D-x}$. Starting with $Z_\varnothing=1$, split the configurations according to the unique component covering $x$, if present. Then
$$
 R(D,x)=1+\sum_{P\ni x,\ V(P)\subseteq D}
 w(P)Z_{D-V(P)}/Z_{D-x}.
$$
There are $n$ translated copies of a class through $x$. Induction on the domain size, deleting the other $n-1$ vertices in the smaller domains, bounds the quotient between $(1+p)^{-(n-1)}$ and $b^{n-1}$ since $1/(1-m)\le b$. Thus $1-m\le R(D,x)\le1+p$, with positive partition sums. This step only needs ordinary charges. A marked component has $n$ inverse ratios and at most $L^2$ placements. The absolute per-cell charge is at most $b^n|d(P)|$.

Let $w_0$ be the checked positive lower square weight. If $k$ of the four unit squares through a deletion site remain available, then
$$
 h_k=1-m+k w_0/(1+p)^3\ \le R(D,x)\le\
 1+p-(4-k)w_0 b^3 .
$$
For the lower bound retain the surviving positive squares. For the upper bound remove the unavailable squares from the plane majorant. For an interior translate delete cells in increasing order of $x+y$, breaking ties consistently. At least the northeast square survives. For any such order the sum of $k$ counts each square meeting the set once, at the first deletion it meets. For a connected set of box width $w$ and height $h$, this sum lies between $n+w+h+1$ and $2n+2$. Expanding horizontally by one adds at least one cell per row, then expanding vertically adds at least one per expanded column. For the upper bound, start with four incident squares and add vertices in connected order. Each adds at most two.

In particular with $n\ge6$, $p\le0.003305$, $m\le0.000630$, $w_0\ge0.0007490182487$, the interior ratios are at least one, and the arithmetic mean of their upper bounds is at most $1+p-(2-2/n)w_0b^3<1.0021$. An upper derivative endpoint $z$ therefore costs at most $\max(z,z/1.0021^n)$. For the positive-price estimates use the exact tests in `account` with
$\lambda=0.998881,\ \eta=0.999261$.
They give $1/h_1\le b\lambda$ and $h_{j-1}/h_j\le\eta$ for $2\le j\le4$. This yields a further bound $(b\lambda)^n\eta^{w+h+1}$ on the inverse product.

The two length-six polygons have negative weights with magnitudes $u,v$ and $71/10^6\le u+v\le72/10^6$. Their footprints are $2\times3$ and $3\times2$ rectangles. If $A,B$ of their respective translates through a deletion site are unavailable, the lower bound improves to at least $h_k+A u+B v$, by removing their plane charges which included $b^5\ge1$. This quantity stays below $C=1.01$ by the program's inequality. Adding one increment $x$ decreases the reciprocal by a factor at most $1-x/C$. A connected set meets at most $6+3(n-1)$ translates of either footprint. A new vertex attached to an earlier neighbor shares at least three. Thus the sum of missing counts for each footprint is at least $3(n-1)$. The additional inverse-product factor is at most
$$
 [(1-u/C)(1-v/C)]^{3(n-1)}
 \le [1-(u+v)/(2C)]^{6(n-1)}
 \le \phi^{3(n-1)},\qquad\phi=0.99993 .
$$
These bounds apply to the actual assigned diagrams. Extra nonnegative terms in an upper estimate need satisfy no such geometric condition. In the finite calculation use the actual incident-square counts. On an unbounded row use the smallest applicable $n$ and smallest applicable $w+h+1$, or solve the size maximization with these factors included.

For the negative derivative of the square delete the four cells in lexicographic order. The available square counts are $4,2,2,1$. The counts of available six-site rectangles total 12 for each orientation, namely $6,2,3,1$ and $6,3,2,1$. Equivalently count every translate of the rectangle meeting the square once. Use the negative terms themselves, at least their magnitudes divided by $(1+p)^5$, to decrease the upper ratio bounds. For the arithmetic mean of the four ratios this gives
$$
 d_0=1+p-7w_0b^3/4-3(71/10^6)/(1+p)^5.
$$
Their product is at most $d_0^4$. The upper derivative endpoint divided by this number is an upper bound because it is negative.

### Complete assignment of translation classes

Use both physical orientations unless the calculation already covers every horizontal width. All branches of this list are evaluated by the program.

* Rank one uses the square, other simple polygons through length 18, then the return estimate from length 20.
* Rank two uses all cases through eight sites, then two square lobes connected by a path of at least two edges, then the remaining cases on 9 through 17 sites.
* Rank at least three uses the 513 small cases on at most 11 sites, then the finite census on 12 through 17 sites.
* For the remaining rank at least two from 18 sites, let $s$ be the shorter box side. Use the width-five padded calculation for $s\le5$ and the width-six calculation for $s=6$. Both use the rank threshold two in the finite part. The infinite estimates can include earlier ranks.
* For $s=7,8,9$ use two ends of nine cells with zero through three intervening occupied cells, followed by two ends of eleven cells with an arbitrary middle. For $s=10$ use two ends of nine cells. For $11\le s\le12$ use the same end size with 12 columns. For $13\le s\le15$ use two ends of eight cells with 15 columns. A box has at most $2n-w-h$ links by counting the horizontal and vertical runs. Hence $n\ge w+h+1$ at rank at least two. `longer` uses this lower bound for the actual assignments.
* For $s\ge16$ take physical horizontal width 16 through 22 in the row calculation and width from 23 to infinity in the strip calculation. Both orientations are already present. There is no cutoff on the final size or height.

A single diagram can be included as an extra nonnegative term in another class's upper comparison. Signed terms are charged only on their specified classes. All costs called millionths below are per four-spin cell, except the two dimensionless rooted sums, which use the same scale.

### Boundary and strict inequality

The cost of replacing an exterior closure by a matrix $X$, relative to the positive closure $\operatorname{diag}(s)$, is bounded by the Frobenius norm of
$\operatorname{diag}(s^{-1/2})X\operatorname{diag}(s^{-1/2})$.
Conjugating the two operator inequalities and contracting against the positive remainder proves this bound. Multiply by the physical operator norm if a spin is present. Taking $1/2$ per spin, `core` adds all four field bounds, the two missing absolute bond references, and two physical bundles per period, each of norm at most $3(1+2g)/4$. Their coefficient of $1/L$ is below 32.218. This pays for the actual interactions across copies.

For the signed square allow at most $L^2-(L-5)^2\le10L$ placements outside the two-cell interior. The program checks $10 b^4 |d_4|<0.02$. For other finite signed terms the number of missing or side-touching translations is at most $(n+4)L$, since a connected set has $w+h\le n+1$. With a fixed derivative, each inverse product is in $[0,b^n]$, allowing zero for a missing translate. Changing from an interior comparison can increase the charge by at most $b^n |d|$. The signed cycles reserve less than 0.001 in the boundary coefficient. The small rank-two and explicit bridge terms, finite rank two and higher-rank direct terms together use at most
$$
 17(0.000080+0.000002)+21(0.000006)+15(0.000080)=0.002720.
$$
Thus 34.229302 covers the local coefficient and these terms, plus the program adds 0.02 for the square. Positive estimates can discard missing placements. At most $4L$ fitting translates touch a side. Charge another $4/L$ times the entire undiscounted positive marked sum. A further reserve of $10000/L$ in millionths is retained.

The first two final slacks certify the ordinary induction. The third tests a separate gross charge ceiling of 250 millionths for the positive terms. The fourth subtracts, from the magnitude of the negative square bound, the exact upward bound on the reference excess over $-3/2$, the remaining signed and absolute derivative charges, and the boundary cost. The program rounds these slacks down in units of $10^{-12}$ millionths. If the fourth integer is $z>0$, then
$$
 E_{\rm spin}\le -3/8-z/(4\cdot10^{18})<-3/8.
$$
The product of normalized identical tiles has the same bound on tori with enough copies in each direction, hence in the thermodynamic limit. The dimer product always has energy $-3/8$, and the ground energy is a concave continuous function of the coupling as an infimum of affine energies with uniformly bounded slopes. A strict deficit at this $g$ and equality at zero preclude a return to equality at any larger coupling. This proves the upper implication.

At $g=1/2$ split each dimer plaquette into the two triangles sharing its diagonal, with weight $1/2$ on all three edges of each triangle. Every square-lattice edge is used once and every diagonal twice. The shifted triangle operator $H_\triangle+3I/8$ is one quarter of the sum $J$ of the three spin interchanges. The exact matrix check $J=J^T,\ J^2=3J$ proves positivity. There is one triangle per spin. The dimer product attains the resulting bound.
