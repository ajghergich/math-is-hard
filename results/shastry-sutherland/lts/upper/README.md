# A finite two-dimensional state at 1357/2000

We give a computable one-sided enclosure for the Shastry–Sutherland dimer phase boundary. The lower endpoint \(1/2\) is the allowed Shastry–Sutherland bound. For the upper endpoint we compare the energy at \(g=1357/2000\) with \(-3/8\) per spin. The trial state is a product of identical, very large square tiles. We use the local density matrices below to define a tile exactly, then bound its energy by summing connected diagrams. The computation includes a bound for the physical interactions across tiles.

The only computational inputs are in `run.py`. Run it with assertions enabled, Python 3.12 and NumPy 2. The decoded arrays supply a trial state, proposals for upper bounds, and choices of which estimates to use. Exact tests and upper comparisons in the program determine whether to accept them. The final test uses rational arithmetic. Progress lines and elapsed times have no mathematical role.

The numerical bounds use the arithmetic model specified below. In particular ordinary real operations and square roots use binary64 round-to-nearest with gradual underflow, unit roundoff \(u=2^{-53}\), finite inputs and intermediates where a finite result is used. A dot product of length \(k\) has absolute error at most \(ku/(1-ku)\) times the sum of absolute products, apart from underflow, with the analogous bound for a sum. No reduced-precision products or approximate fast matrix multiplication are used in these enclosures. The arguments allow fused multiply-add. Auxiliary optimizations and decompositions only propose values where the check encloses their effect independently. All final slacks are checked without a floating-point comparison of energy estimates. The arithmetic and geometry justifications are part of the certificate.

### How to review the comparison

The proof has three main steps.

1. Construct the four-spin density matrix, close a finite tile and differentiate its normalization. This expresses the energy as a reference term plus one marked connected diagram at a time. All placements are on an ordinary square grid of four-spin cells.
2. Bound the effect of the rest of the tile by deleting the marked sites one at a time. The signs matter. The square lowers the energy. In particular, four independent worst-case ratios on this term would waste much of the gain. The overlap counts of squares and six-site rectangles bound the product of all four ratios together.
3. Bound every other diagram. The proof below gives the assignment by cycle rank, size and box dimensions. Small diagrams use direct contractions or finite upper sums. Larger ones use end pieces with an intervening strip, the two half-box calculation, or the unbounded-width calculation. Each branch closes its own infinite tail.

The program builds some of the large transfers first to limit memory. Read the sections on normalization and assignment before the details of those transfers. The functions `core`, `check_prices`, `fin_total`, `longer`, `bands`, `unrestricted` and `account` connect the main estimates. The final array consists of the three ordinary, gross and discounted totals for sizes 12 through 17 of rank at least three, the same three for the end-piece calculations, two totals for widths from 26, a diagnostic square improvement, and four slacks. Each printed integer is a lower rounding in units of one part in \(10^{18}\). Only the last four are acceptance tests. The complete comparison uses the unrounded rational totals.

For a numerical cross-check, the reference excess allowance is 1453.339715951 millionths per cell. The normalized square supplies at least 1759.7302522618 millionths of decrease. In the reference execution the full upper charge including the reference and the tile boundary is below 1749.0458469200 millionths. The four rounded slacks in order are 19493673899680, 12679895446152, 17563347480617 and 10684405341821. The last gives an upper energy of \(-1500010684405341821/4000000000000000000\) per spin. The program requires positive slacks on each execution. These example numbers are not inputs.

## Lattice and trial state

A cell at \((x,y)\) has lower left corner \((2x,2y+1)\). Bit positions, in order from most significant to least significant, \(0,1,2,3\) denote offsets \((0,0),(1,0),(0,1),(1,1)\). Each internal side of the unit square has coupling \(g\). Toward the east use the ordered pairs \((1,0),(3,2),(3,0)\) of spins in the two cells. Toward the north use \((2,0),(3,1),(2,1)\). In each list the couplings are \(g,g,1\). The last pairs give the two alternating dimer directions and cover each spin exactly once. `verify_geometry` checks the lists against the lattice on a torus of ten spins per side. All rules repeat every two spins in each direction. At the dimer energy the reference per cell is \(-3/2\).

The four virtual directions are west, south, east, north, indexed \(0,1,2,3\), with \(i^*=i\mathbin{\mathrm{xor}}2\). The 11-dimensional leg has two scalar copies at 0 and 10, and three spin-one copies ordered by weights \(1,0,-1\). Incoming legs carry the dual action. Let \(B=(1,1,2,1,1,2,1,1,2,1,1)\). `recover` defines the signed integer array \(W\) by exact division of the stored coefficient products, insertion of blocks and propagation by the indicated quarter turn. The state is specified directly by the result, independent of any way of optimizing the coefficients. Set
\[
 A_{p,i_0 i_1 i_2 i_3}=2^{-61} W_{p,i_0 i_1 i_2 i_3}\sqrt{\prod_j B_{i_j}}.
\]
The program tests the whole array under the rotation, the chart and the digest. In the binomial basis the total weight and raising-operator tests use integers. A vector of weight zero killed by the raising operator has spin zero, by decomposing into irreducible representations. The chart \(s\) is positive, constant on each triplet, and has \(\sum s_i^2=1\).

With \(\alpha=1-2^{-24}\), \(r=\operatorname{diag}(s^2)\), define
\[
 \tau=1-\alpha\langle A,A\rangle,\qquad
 R_i=r-\alpha\operatorname{Tr}_{\ne i}|A\rangle\langle A|,
 \qquad
 \rho=\alpha|A\rangle\langle A|+
 \tau\,\frac{I_{16}}{16}\otimes\bigotimes_{i=0}^3 R_i/\tau .
\]
Here each of the four factors in the tensor product is \(R_i/\tau\). The partial trace defining \(R_i\) includes the physical system. All four residuals have trace \(\tau>0\). In the scaled coordinates used by `single`, the entries of a residual have the binomial square roots divided out. Nonzero entries connect equal \(B\) values, so its displayed row test is precisely strict diagonal dominance with positive diagonal in physical coordinates. Thus \(\rho\) is positive definite of trace one, with every virtual marginal equal to \(r\).

Take \(L=10^{10}\) cells per side. Conjugate each virtual factor by \(\operatorname{diag}(s^{-1/2})\) before contraction. On every interior virtual bond apply the effect \(|\Omega\rangle\langle\Omega|\), where \(\Omega=\sum_i|ii\rangle\), and on each unused leg apply \(\operatorname{diag}(s)\). Trace out the virtual factors. These effects act on disjoint legs and their product is positive and nonzero. The positive definite input therefore gives a positive physical operator of positive trace. Divide by its trace. The gauge, residuals, paired dual legs and boundary effects respect spin symmetry. In a closed expectation one can thus replace an interaction \(\mathbf S_a\cdot\mathbf S_b\) by \(3S_a^z S_b^z\). The internal four bonds can also be evaluated with \((2\,\mathrm{Swap}-I)/4\). All interactions here are spin \(1/2\).

## Exact reference, fields and square

In the double space of a leg set \(e=\operatorname{vec}(\operatorname{diag}s)\), \(Q_0=I-ee^T\). Closing an omitted leg means contracting with \(e\). Let \(T_{ij}\) be the two-leg ordinary reduction, \(H_i\) the one-leg internal energy, and \(z_i^a,Z_{ij}^a\) the one- and two-leg reductions with one \(S_a^z\). Let \(h\) be the internal scalar and put
\[
 b_j=\sum_{ab}3J_j^{ab}\langle z_j^a,z_{j^*}^b\rangle,\qquad
 M_j^a=\sum_b3J_j^{ab} z_{j^*}^b.
\]
The letter \(b\) without a direction will denote a separate ratio bound. The ordinary one-leg reduction is \(e\). For a missing side \(j\), add the field that replaces its closure by \(u_{j^*}\), plus the terms replacing it by \(M_j^a\) with \(S_a^z\) inserted, minus \(b_j\) times the unchanged closure. Choose the response \(u\) by
\[
 u_i=H_i-he+\sum_{j\ne i}
 \left[(T_{ij}-ee^T)u_{j^*}+\sum_a Z_{ij}^a M_j^a-b_je\right].
\]
There is zero contraction with \(e\) on the right. In particular \(T_{ij}u_{j^*}\) gives the same term as the projected map.

The program divides open-leg coordinates \(ab\) by \(\sqrt{D_{ab}}\), where \(D_{ab}=B_aB_b/(s_as_b)\). Pairing then uses the diagonal metric \(D\). In these rational coordinates \(E_{ab}=\delta_{ab}s_a^2/B_a\) is the vacuum, \(V=DE\), and the projection is \(I-EV^T\). Only the 43 zero magnetic-difference coordinates on each leg enter the source. `core` checks decoupling. Setting all other coordinates to zero solves their homogeneous equations. Uniqueness on this 172-dimensional subsystem suffices for covariance of this choice, since the quarter turn, transpose of double indices and spin reversal preserve the subsystem.

Use \(S=2^{272}\) and let \(L_0,y_0\) be the rational coefficient matrix and right hand side on the \(1/S\) grid. Their entry errors are at most \(1/S\). An approximate inverse gives a proposal \(K\) on the same grid. With \(v\) the proposed solution, the program checks by integer products
\[
 \delta=\|I-KL_0\|_\infty+172\|K\|_\infty/S<2^{-25},\qquad
 \frac{\|K\|_\infty}{1-\delta}
 \left(\|L_0v-y_0\|_\infty+(1+\|v\|_1)/S\right)<2^{-234}.
\]
The geometric series for the inverse gives this last quantity as an upper bound on \(\|u-v\|_\infty\).

The quarter turn increases every direction by one modulo four. Use the signed involutions on the old leg labels in `rotate`. On a double index apply the same permutation to both labels and multiply their signs, as in `turnwire`. The spin map is $(1,3,0,2)$, hence the new slots for ordinary, internal and four spin insertions pull the old slots in order $(0,1,4,2,5,3)$. The onsite sum is fixed. The two closed labels have unchanged binomial factors and cancelling signs. Thus `moved` needs integer sums only on $(0,1)$ and $(0,2)$. Each remaining ordered pair follows by these permutations and exchanging the two open axes for $(0,3)$ from $(3,0)$.

The corner lists $(3,2),(0,3),(1,0),(2,1)$ and $(0,2),(1,3)$ each advance by this turn. Its action preserves $D,E,V$, takes each contact to the next one and commutes with taking the opposite side. The exact zero-difference solution consequently transforms with the doubled permutation by uniqueness. Thus the full corner maps with their missing fields and output metrics transform in the same way. `turnkey` transports already rounded matrices from the first of each list with exactly the same entry error, since a signed permutation preserves the maximum absolute error. The exact bond center agrees by direct check. No covariance of a floor or of an approximate inverse is needed.

For a unit square `corner` uses two open directions. Ordinary matrices, centered internal-energy matrices with both missing fields, and four spin matrices carry the metric on the output. Project each occupied connection. Take the trace of the cyclic product, replacing each corner in turn by its marked version. At a marked link pair the two spin matrices on the unprojected link, project every other connection and subtract the center times the ordinary scalar. A vacuum closure at either endpoint vanishes against its other projected leg. Thus the two missing-field cross terms on this link vanish. The code keeps all magnetic blocks.

For a substituted field the input error is at most \(2^{16}2^{-234}+1/S\), since \(D<2^{16}\). At most \(16\cdot11^3\) pure terms per direction with coefficient below \(2^8\) enter an entry by the checked ket size, scaling and remaining binomial factor. The mixed term uses the checked bound \(|R'_{i,ab}|\le\tau\) on the scaled residual and at most 121 summands. The two-direction bound in `corner` including the right metric is below \(2^{-170}\). Projection multiplies it by at most 23, from \(1+2\sum_a E_{aa}\le23\), and one last rounding gives error below \(2^{-165}\). Matrix entries are below \(2^{12}\) in magnitude. Telescoping each four-factor trace and summing the absolute coefficients gives
\[
 64\cdot121^4\cdot4\cdot 2^{-165}(2^{12}+1)^3<2^{-90}.
\]
The resulting endpoints are rounded out on a \(10^{-25}\) grid. The exact scalar \(h+b_2+b_3+3/2\) is at most \(0.001453339715951\) by `single`.

## Why the diagrams compute the energy

Work to first order with \(t^2=0\). For a subset \(B'\) of the links in a finite domain, close omitted legs independently with \(e\). At order one insert the centered internal energy, every retained centered interaction, and all fields on missing sides. Denote the resulting scalar by \(Z(B';t)\). An isolated site has value one. Before its sole link interaction a leaf emits \(e+t u_i\) by the response equation. Adding the centered link interaction gives exactly the absent-side field at the other end. This equality holds with other legs open. Pair the two choices of a leaf link in
\[
 w(P)+t d(P)=\sum_{B'\subseteq P}(-1)^{|P|-|B'|}Z(B';t).
\]
They cancel. Disjoint components factor, and subset inversion sums precisely the families of vertex-disjoint connected nonempty link sets of minimum degree two. Neighboring occupied cells may have an omitted edge. All such choices matter. We count translation classes and explicitly restore multiplicities when taking advantage of rotations. Put \(n=|V(P)|\) and call \(|P|-n+1\) the cycle rank.

The ordinary connection in this transform is \(Q_0\). Let \(U,V'\) denote the two raw port maps, \(p_0=Ue,\ q_0=V'e\), and let subscripts \(a,b\) indicate inserted spins. At a present link \(i,j=i^*\) its first-order contribution is
\[
 -b_i UQ_0(V')^T-(Uu_j)q_0^T-p_0(V'u_i)^T
 +\sum_{ab}3J_i^{ab}(U_a-p_0(z_i^a)^T)(V'_b-q_0(z_j^b)^T)^T .
\]
Expanding gives the raw link mark less the two absent-side fields. The last term supplies one \(b_i p_0q_0^T\), and the first supplies the other. A derivative within a group includes its sites and internal links once. Joining groups adds every crossing mark once in addition to the two terms of the product rule.

Let \(Z_D\) denote the ordinary sum on a finite domain \(D\). With \(S_L\) the full tile, normalizing the first variation in its two representations gives
\[
 E_{\rm in}-L^2h-L(L-1)(b_2+b_3)+F_{\rm ext}
 =\sum_{P:\, V(P)\subseteq S_L} d(P)Z_{S_L\setminus V(P)}/Z_{S_L}.
\]
The sum includes placements. \(F_{\rm ext}\) is the normalized sum of artificial exterior fields. We bound its removal and the real interactions between tiles below.

## Normalization, signs and final comparison

Put \(p=3278/10^6,\ m=621/10^6,\ b=1000/999\). We will check that the two sums over translation classes of
\(n b^{n-1}\max(\pm w(P),0)\)
are bounded by \(p\) for the positive part and \(m\) for the negative part. An upper bound on \(|w|\) can be charged to each. For any finite domain let \(R(D,x)=Z_D/Z_{D-x}\). Starting with \(Z_\varnothing=1\), split the configurations according to the unique component covering \(x\), if present. Then
\[
 R(D,x)=1+\sum_{P\ni x,\ V(P)\subseteq D}
 w(P)Z_{D-V(P)}/Z_{D-x}.
\]
There are \(n\) translated copies of a class through \(x\). Induction on the domain size, deleting the other \(n-1\) vertices in the smaller domains, bounds the quotient between \((1+p)^{-(n-1)}\) and \(b^{n-1}\) since \(1/(1-m)\le b\). Thus \(1-m\le R(D,x)\le1+p\), with positive partition sums. This step only needs ordinary charges. A marked component has \(n\) inverse ratios and at most \(L^2\) placements. The absolute per-cell charge is at most \(b^n|d(P)|\).

Let \(w_0\) be the checked positive lower square weight. If \(k\) of the four unit squares through a deletion site remain available, then
\[
 h_k=1-m+k w_0/(1+p)^3\ \le R(D,x)\le\
 1+p-(4-k)w_0 b^3 .
\]
For the lower bound retain the surviving positive squares. For the upper bound remove the unavailable squares from the plane majorant. For an interior translate delete cells in increasing order of \(x+y\), breaking ties consistently. At least the northeast square survives. For any such order the sum of \(k\) counts each square meeting the set once, at the first deletion it meets. For a connected set of box width \(w\) and height \(h\), this sum lies between \(n+w+h+1\) and \(2n+2\). Expanding horizontally by one adds at least one cell per row, then expanding vertically adds at least one per expanded column. For the upper bound, start with four incident squares and add vertices in connected order. Each adds at most two.

In particular with \(n\ge6\), \(p\le0.003305\), \(m\le0.000630\), \(w_0\ge0.0007490182487\), the interior ratios are at least one, and the arithmetic mean of their upper bounds is at most \(1+p-(2-2/n)w_0b^3<1.0021\). An upper derivative endpoint \(z\) therefore costs at most \(\max(z,z/1.0021^n)\). For the positive-price estimates use the exact tests in `account` with
\(\lambda=0.998881,\ \eta=0.999261\).
They give \(1/h_1\le b\lambda\) and \(h_{j-1}/h_j\le\eta\) for \(2\le j\le4\). This yields a further bound \((b\lambda)^n\eta^{w+h+1}\) on the inverse product.

The two length-six polygons have negative weights with magnitudes \(u,v\) and \(71/10^6\le u+v\le72/10^6\). Their footprints are \(2\times3\) and \(3\times2\) rectangles. If \(A,B\) of their respective translates through a deletion site are unavailable, the lower bound improves to at least \(h_k+A u+B v\), by removing their plane charges which included \(b^5\ge1\). This quantity stays below \(C=1.01\) by the program's inequality. Adding one increment \(x\) decreases the reciprocal by a factor at most \(1-x/C\). A connected set meets at most \(6+3(n-1)\) translates of either footprint. A new vertex attached to an earlier neighbor shares at least three. Thus the sum of missing counts for each footprint is at least \(3(n-1)\). The additional inverse-product factor is at most
\[
 [(1-u/C)(1-v/C)]^{3(n-1)}
 \le [1-(u+v)/(2C)]^{6(n-1)}
 \le \phi^{3(n-1)},\qquad\phi=0.99993 .
\]
These bounds apply to the actual assigned diagrams. Extra nonnegative terms in an upper estimate need satisfy no such geometric condition. In the finite calculation use the actual incident-square counts. On an unbounded row use the smallest applicable \(n\) and smallest applicable \(w+h+1\), or solve the size maximization with these factors included.

For the negative derivative of the square delete the four cells in lexicographic order. The available square counts are \(4,2,2,1\). The counts of available six-site rectangles total 12 for each orientation, namely \(6,2,3,1\) and \(6,3,2,1\). Equivalently count every translate of the rectangle meeting the square once. Use the negative terms themselves, at least their magnitudes divided by \((1+p)^5\), to decrease the upper ratio bounds. For the arithmetic mean of the four ratios this gives
\[
 d_0=1+p-7w_0b^3/4-3(71/10^6)/(1+p)^5.
\]
Their product is at most \(d_0^4\). The upper derivative endpoint divided by this number is an upper bound because it is negative.

### Complete assignment of translation classes

Use both physical orientations unless the calculation already covers every horizontal width. All branches of this list are evaluated by the program.

* Rank one uses the square, other simple polygons through length 18, then the return estimate from length 20.
* Rank two uses all cases through eight sites, then two square lobes connected by a path of at least two edges, then the remaining cases on 9 through 17 sites.
* Rank at least three uses the 513 small cases on at most 11 sites, then the finite census on 12 through 17 sites.
* For the remaining rank at least two from 18 sites, let \(s\) be the shorter box side. Use the width-five padded calculation for \(s\le5\) and the width-six calculation for \(s=6\). Both use the rank threshold two in the finite part. The infinite estimates can include earlier ranks.
* For \(s=7,8,9\) use two ends of nine cells with zero through three intervening occupied cells, followed by two ends of eleven cells with an arbitrary middle. For \(s=10\) use two ends of nine cells. For \(11\le s\le12\) use the same end size with 12 columns. For \(13\le s\le15\) use two ends of eight cells with 15 columns. A box has at most \(2n-w-h\) links by counting the horizontal and vertical runs. Hence \(n\ge w+h+1\) at rank at least two. `longer` uses this lower bound for the actual assignments.
* For \(s\ge16\) take physical horizontal width 16 through 25 in the row calculation and width from 26 to infinity in the strip calculation. Both orientations are already present. There is no cutoff on the final size or height.

A single diagram can be included as an extra nonnegative term in another class's upper comparison. Signed terms are charged only on their specified classes. All costs called millionths below are per four-spin cell, except the two dimensionless rooted sums, which use the same scale.

### Boundary and strict inequality

The cost of replacing an exterior closure by a matrix \(X\), relative to the positive closure \(\operatorname{diag}(s)\), is bounded by the Frobenius norm of
\(\operatorname{diag}(s^{-1/2})X\operatorname{diag}(s^{-1/2})\).
Conjugating the two operator inequalities and contracting against the positive remainder proves this bound. Multiply by the physical operator norm if a spin is present. Taking \(1/2\) per spin, `core` adds all four field bounds, the two missing absolute bond references, and two physical bundles per period, each of norm at most \(3(1+2g)/4\). Their coefficient of \(1/L\) is below 32.218. This pays for the actual interactions across copies.

For the signed square allow at most \(L^2-(L-5)^2\le10L\) placements outside the two-cell interior. The program checks \(10 b^4 |d_4|<0.02\). For other finite signed terms the number of missing or side-touching translations is at most \((n+4)L\), since a connected set has \(w+h\le n+1\). With a fixed derivative, each inverse product is in \([0,b^n]\), allowing zero for a missing translate. Changing from an interior comparison can increase the charge by at most \(b^n |d|\). The signed cycles reserve less than 0.001 in the boundary coefficient. The small rank-two and explicit bridge terms, finite rank two and higher-rank direct terms together use at most
\[
 17(0.000080+0.000002)+21(0.000006)+15(0.000080)=0.002720.
\]
Thus 34.229302 covers the local coefficient and these terms, plus the program adds 0.02 for the square. Positive estimates can discard missing placements. At most \(4L\) fitting translates touch a side. Charge another \(4/L\) times the entire undiscounted positive marked sum of the families receiving these interior discounts. A further reserve of \(10000/L\) in millionths is retained.

The first two final slacks certify the ordinary induction. The third tests a separate gross charge ceiling of 250 millionths for the positive terms. The fourth subtracts, from the magnitude of the negative square bound, the exact upward bound on the reference excess over \(-3/2\), the remaining signed and absolute derivative charges, and the boundary cost. The program rounds these slacks down in units of \(10^{-12}\) millionths. If the fourth integer is \(z>0\), then
\[
 E_{\rm spin}\le -3/8-z/(4\cdot10^{18})<-3/8.
\]
The product of normalized identical tiles has the same bound on tori with enough copies in each direction, hence in the thermodynamic limit. The dimer product always has energy \(-3/8\), and the ground energy is a concave continuous function of the coupling as an infimum of affine energies with uniformly bounded slopes. A strict deficit at this \(g\) and equality at zero preclude a return to equality at any larger coupling. This proves the upper implication.

At \(g=1/2\) split each dimer plaquette into the two triangles sharing its diagonal, with weight \(1/2\) on all three edges of each triangle. Every square-lattice edge is used once and every diagonal twice. The shifted triangle operator \(H_\triangle+3I/8\) is one quarter of the sum \(J\) of the three spin interchanges. The exact matrix check \(J=J^T,\ J^2=3J\) proves positivity. There is one triangle per spin. The dimer product attains the resulting bound.

## Contracting disjoint groups

In each of the two sweeps direct occupied links toward increasing \(x+y\) or \(x-y\), respectively. For a fixed grouping, each tensor is a map from its incoming to its outgoing indices. A source or sink uses the Euclidean norm. Pass unused indices by identities. A topological ordering then gives the product of operator norms as a bound on contraction.

Here is why such an ordering exists for the group products used below. Within a group, going from any incoming to any outgoing port can decrease the sweep coordinate by at most one. For a singleton or pair this is immediate. In the five-site group only the vertex attached to the square can have open ports. A square's possible port sites with incoming edges omit its farthest forward corner, and the outgoing sites omit its farthest backward corner. The same check on a two-by-three rectangle uses the full perimeter. In coordinates directed to the northeast in \([0,2]\times[0,1]\), the incoming sites are on the west and south sides and the outgoing sites on the east and north sides. A drop of one is only possible from \((2,0)\) to \((0,1)\). The same argument works after reflection or exchange of axes. In every case of a unit drop the two port sites are connected geometrically inside the group along these two consecutive diagonals, possibly using the location of an absent interior rung. A directed cycle of groups would have to realize the maximum drop at every step because each intergroup edge increases the coordinate by one. It would give a cycle on the same two lattice diagonals, using disjoint paths in disjoint groups. The graph induced by two successive diagonals is a doubly infinite path. This is impossible. Cutting exposed wires or forming an adjacent pair for a single marked link preserves the argument.

Take a geometric mean only of complete bounds for the same quantity. Each summand of a marked contact can have its own pair of complete bounds. When an estimate uses products of local geometric means, multiplying out gives exactly the geometric mean of the two compatible estimates. A partner of a broken pair must be paid for as a singleton. Disjoint groupings of a region can differ between the two sweeps where both give complete estimates. Each ordinary choice in a sum pays for unmarked parts of that term.

## Local ordinary and first-variation bounds

At $g=1357/2000$, **check_prices** bounds operator norms between exterior wires on opposite sweep sides. Number W,S,E,N by $0,1,2,3$. Inputs are $\{0,1\}$ or $\{0,3\}$, outputs the rest. An empty side has dimension one. Axis order within a side and matrix transposition preserve the norm.

### Coordinates and accuracy

The virtual weights are $m=(0,1,0,-1,1,0,-1,1,0,-1,0)$ and binomial factors $B=(1,1,2,1,1,2,1,1,2,1,1)$. In mask $M$, bit $i$ denotes occupied leg $i$. For this mask, **openket** multiplies $2^{-61}W$ by $\sqrt{B_a}$ on every coordinate $a$ and additionally by $1/\sqrt{s_a}$ on occupied legs. The pure double tensor pairs two such kets $X_M$ over all physical and inactive labels with factor $\alpha=1-2^{-24}$. Each active pair $11a+b$ has Euclidean conversion factor $\sqrt{D_{ab}}=\sqrt{B_aB_b/(s_as_b)}$ from rational coordinates. Put $e=\operatorname{vec}(\operatorname{diag}s)$, $P=I-ee^T$. The checks give $\|e\|=1$, $\min s>0.01$, $\max D<2^{16}$. Closing with $e$ cancels both extra gauges. Project occupied ordinary legs with $P$. Both ends can carry this projection since $P^2=P$.

Errors and unqualified norms below are Frobenius. Write $\|\cdot\|_2$ for operator norm. Assume binary64 round to nearest, correctly rounded division and square root, finite arithmetic without overflow, and ordinary dot products allowing fused multiply-add and any summation order. For a length-$l$ dot use
$$
R(l)=(l+4)2^{-51}
$$
times the absolute-product sum, exceeding $2l\,2^{-53}/(1-2l\,2^{-53})$ for these lengths. Cauchy–Schwarz on absolute matrices gives the same coefficient times the product of norms, also after reshaping or disjoint blocking. Allow relative $10^{-8}$ for norms, since sum-of-squares lengths are at most $3811^2<2^{24}$. Use actual lengths for sharper estimates. Reserve $2^{-400}$ for underflow. Even $2^{60}$ flushed terms at $2^{-1022}$ amplified by $2^{400}$ fit this. Small-norm divisions in the bounds only normalize final matrices above $10^{-17}$ or their Grams. QR, eigenvectors, Cholesky factors and metric optimizers only propose test values.

The ket test below 2.9 gives exact norm below 2.91, error below $10^{-13}$ by 32 roundings per entry. Dropping gauges cannot increase the norm. A projection costs at most $4R(121)$ times the input norm including the vacuum rounding at relative $2^{-52}$, dot, scale and subtraction. It is the identity off weight difference zero.

For the exact one-leg residual $R_i$ of trace $\tau$, put $v_i=\sqrt D R_i/\tau=e+\delta_i$, where $\delta_i\perp e$ by the trace. Rational tests give $0<\tau<10^{-7}$ and $\|\delta_i\|^2<10^{-9}$ on every side. In the repair $\tau\bigotimes_i v_i$, each closed leg gives 1, each raw leg costs below $1.000000001$ and each projected leg below $t=\sqrt{10^{-9}}$. For two, three or four projections with the rest closed, omission costs below $10^{-16},3.163\cdot10^{-21},10^{-25}$ respectively. A lone projected leg vanishes exactly by the repaired marginal.

For two or three active legs, forming the ordinary product and projecting gives error below
$$
9\,[R(1936)+16R(121)+10^{-13}]+10^{-16}<1.7\cdot10^{-11},
$$
since there are at most $16\cdot11^2$ coincident physical and closed labels. The program allows $2\cdot10^{-11}$. The norm checks on the ten centers below 0.7 give exact norms below 0.71. The same assembly bound works on the collection of four-leg blocks, whose physical dot length is only 16.

For $K=X_{15}$ in 16-row form the pure raw square is $\alpha^2\|KK^T\|^2$. Split each wire orthogonally into $ee^T$ and $P$. Subtract $\alpha^2\|X_0\|^4$ and the ten pure projected squares. Dropping nonnegative degree-one subtractions gives an upper bound on the full projection. The test is below $0.769^2$. Both large terms are below 81 and the product length is 14641, so $10^{-5}$ covers norm and product errors. Restoring repair leaves norm below 0.77 on every cut.

### Spectral tests and ordinary pairs

In **eig** the measured residual $\|uI-G-LL^T\|<10^{-11}$ has order at most 121 with $\|L\|<16,\ \|G\|<64,\ 0<u<64$. Allow $256R(121)$ for the product up to norm slack and $2^{-51}(64\sqrt{121}+64+256)$ for subtraction. Thus $u+10^{-10}$ bounds every unit Rayleigh quotient even on nonsymmetric centers. **small** adds $2\cdot10^{-10}$ on the smaller Gram and $10^{-9}$ after the square root. The longest dot is 14641 even at a spin split with norm below $4.5+0.72$, so $R(14641)(5.22)^2<2\cdot10^{-10}$. A normalizing dyadic cancels on rescaling, with division and multiplication inside this slack.

Use signed charge $\sigma_i(m_a-m_b)$, $\sigma=(1,1,-1,-1)$, opposite at wire ends. Zero weight and the raising identity imply the lowering identity since $\|J_-X\|^2=\langle X,(2J_z+J_-J_+)X\rangle=0$. Thus the binomially scaled ket is a singlet, with dual actions on opposite legs. Partial trace, repair, chart constant on multiplets and $P$ preserve invariance. An ordinary Gram's top eigenspace is invariant and contains weight zero since all virtual spins are integers. Its norm is therefore attained on that sector. The difference multiplicities for $-2,\ldots,2$ are $9,30,43,30,9$. On a balanced cut each side has dimension $\sum_q d_q^2=3811$ at weight zero. **large** visits exactly these blocks. A two-leg extension from $j$ to $k$ multiplies the raw difference by $-\sigma_{\bar j}\sigma_k$, with $\bar j=j$ xor 2.

Here is the full residual argument for **big**. Regard its $3811$-square input $X$ and proposed $U$ with 8 or 24 columns as exact dyadics. The tests give $\|X\|<0.61$ and $\|U^TU-I\|_2<\epsilon=6\cdot10^{-11}$ by the measured defect plus $25R(3811)$. Put $A=XU,\ G=A^TA,\ P_0=UU^T,\ B_0=X(I-P_0),\ J=B_0^TA$. For unit $x$ let $a=U^Tx$, $b=(I-P_0)x$. Then
$$
\|a\|^2+\|b\|^2\le1+(1+\epsilon)\epsilon,\qquad
Xx=Aa+B_0 b+XP_0(I-P_0)x .
$$
These follow by diagonalizing $P_0$, whose nonzero eigenvalues lie in $[1-\epsilon,1+\epsilon]$. The last term costs at most $0.61(1+\epsilon)\epsilon$. Since $P_0^2\le(1+\epsilon)P_0$,
$$
\|B_0\|_2^2\le\|X\|^2-(1-\epsilon)\|A\|^2\le T
$$
for the computed **tail** $T$. In fact the squared norm of $X$ costs below $2.5\cdot10^{-9}$ by $R(3811^2)$, that of $A$ below $10^{-10}$ including formation, and the code adds $10^{-8}$. For the proposed dyadic bound $s_0>T$, the Schur complement on the Gram of $[A\ B_0]$ suffices if
$$
G+J^TJ/(s_0-T)\ \le\ s_0 I .
$$
Computing $A$ costs below $5.3\cdot10^{-12}$ by $R(3811)\,0.61\cdot5$, and computing $G$ below $7.4\cdot10^{-12}$ including both inputs. Computing $J=X^TA-UG$ costs below $1.3\cdot10^{-11}$ using $\|U\|_2\le1+\epsilon$, the $G$ error, 0.61 times the $A$ error, $R(3811)\,0.61\cdot0.62$ and $R(24)\,5\cdot0.39$. The checks $\|J_{\rm num}\|<0.01$ and computed gap above $10^{-4}$ give Schur matrix error below $4\cdot10^{-9}$. The principal terms are bounded by
$$
(0.0201\cdot1.3\cdot10^{-11}+R(3811)\,0.0101^2)/(0.999\cdot10^{-4}).
$$
The $10^{-8}$ test margin covers this and scalar rounding. The final $\sqrt{s_0}+10^{-7}$ covers the $\epsilon$ terms and input tensor errors. Even with the two-leg extension the input error is below $2\cdot10^{-9}$ by the local bounds, the raw norm bound 9 and the length-43 product.

One can compose adjacent maps with identities on idle wires. The program takes the minimum of the product inflated by $1.0000001$ and any applicable test below.

* **direct** exchanges sites or sides until one site $L$ has no exterior index on the first side. Write $C=LL^T$ on the common leg. If $R$ also has none, use $\langle C,RR^T\rangle$ for the square. If $R$ has none opposite, approximate $C$ by $SS^T$ and use the largest eigenvalue of $S^TRR^TS$. The residual costs below $2\cdot10^{-10}$ including rounding, with $\|S\|<1$ up to slack. Otherwise apply $C$ to the shared index of $R$ and pair with $R$ on all but the first-side wire for its Gram. These follow by summing the shared index twice. Four products or traces of length at most 14641 at norms below 1 cost below $10^{-10}$. Input changes cost below $2\cdot10^{-10}$ before the Gram, inside $2\cdot10^{-9}$ squared.
* A two-leg extension of a full site either preserves balance or leaves one wire alone. **bends** restricts that wire to zero weight and sums Grams over the other three charges. At restricted norm below 1 and gate norm below 0.71, length-43 gate products, Gram dots of length at most $43^3$, at most 125 block additions and the assembly errors fit $2\cdot10^{-9}$ squared.
* **metric** reverses the shared edge within the pair. The masks leave the second outgoing leg of one site as sole output and the second incoming leg of the other as sole input. Compose in reversed order. Factors $\sqrt{g_h}$ and their reciprocals on the shared label cancel. Grouping by the 15 unordered pairs of multiplets preserves spin invariance. Test the two one-wire Grams on 43 zero-weight rows, weighting the grouped summands by $g_h$ and the upward rounded reciprocal respectively. Increasing the latter increases the Gram in positive semidefinite order. The final $0.01<g_h<100$ and unweighted trace tests below 0.9 give restricted norms below 1 by positive diagonal sums. The input Gram perturbation costs below $101(2+10^{-10})10^{-10}$. Block dots of length at most $43^2$ or 121, at most $121\cdot125$ additions and 15 weights cost below $10^{-8}$ including weighting by the absolute Gram bound on concatenated slices. The $2\cdot10^{-7}$ reserve per squared factor covers the final product as well.

### Local insertions and crossings

Take the exact onsite mean $h$, bond centers $b_i$, response $u_i$ and one-leg spin emissions $z_{ia}$ of **single** and **core** in Euclidean coordinates. Let $c_{ab}=3J_i(a,b)$ from **contact**, using isotropy on completed spin pairings. Take $S_a$ diagonal and use
$$
S_a(q,q)=\tfrac12-\operatorname{bit}_{3-a}(q),\qquad
H=g\big(\tfrac12\textstyle\sum_{\rm four\ internal\ bonds}\operatorname{swap}-I\big)-hI .
$$
The message $m_{ia}=\sum_b c_{ab}z_{\bar i b}$ gives $b_i=\sum_a\langle z_{ia},m_{ia}\rangle$. The inverse defect test gives uniqueness on difference zero. Applying the left vacuum kills the connected kernel by the marginals and the source by its check, so $e^Tu_i=0$. Component error below $2^{-234}$ gives Euclidean error below $2816\cdot2^{-234}$. Scaling the stored integer by $2^{-272}\sqrt D$ at measured norm below 1 costs below $10^{-14}$ by 32 roundings. The tests give $\|u_i\|<0.501$, $\|z_{ia}\|<0.351$, $|b_i|<0.5$.

Let $U$ have port $i$ raw and the rest projected, and $U_a$ include $S_a$ at its endpoint. Put
$$
O=UP,\qquad p=Ue,\qquad r=Uu_{\bar i}=Ou_{\bar i},\qquad Z_a=U_a-p z_{ia}^T .
$$
A group derivative $D_G$ marks internal edges and sites, including fields on genuinely absent sides. Join on all common wires. Add $D_1O_2+O_1D_2$ and for each shared edge
$$
-b_i O_1 O_2-r_1p_2-p_1r_2+\sum_{ab} c_{ab}Z_{1a}Z_{2b}.
$$
Other wires stay projected. Indeed expanding $ZZ$ gives the retained spin pairing minus both omitted spin fields against the opposite vacuum closure plus $b_i p_1p_2$. Expanding $-b_i OO$ supplies the retained centering and the other $b_i p_1p_2$. The response terms complete the omitted-side subtractions. Each edge belongs to the first join of its ends.

For $p$ delete the bit, using zero at degree two. For $r$ the repair gains $\langle\delta_i,u_{\bar i}\rangle$ and costs below $0.501\tau t^l$ at degree $l$. The response leaf allows $3\cdot10^{-11}$. On a group center of norm bound $N$, radius $a$ and response center $v$, allow
$$
1.00001\,[a(\|v\|+10^{-14})+10^{-13}N].
$$
This covers the length-121 dot and vector perturbation. The four-leg singleton contracts the response between ket copies before unfolding the three spectator axes. It uses $3\cdot10^{-11}\|v\|+10^{-12}$.

The isotropic repair has zero spin trace. **s_local** weights one copy by $S_a$ and projects all other legs. It gives $z$ at degree one. Subtract $p z^T$ at degree three only, saving the square before correction. The longest dot has length $16\cdot11^3$, costing below $4.27\cdot10^{-11}$ at mass 4.5. Allow $5\cdot10^{-11}$ including conversions and shorter projected products. With $\|p\|<0.71$ and measured $\|z\|<1$, correction fits $2\cdot10^{-10}$.

For degree four the raw square is $\alpha^2\operatorname{tr}(G^2)$, $G=S_a KK^T$. Split the other wires orthogonally and subtract the seven proper-mask squares containing the raw port. **s_full** adds $\|p\|^2\|z\|^2-2\langle U_a z,p\rangle$ by applying $z$ between ket copies. The Gram error is below $3.1\cdot10^{-11}$ by $R(14641)$ at mass 4.5, the trace error below $4\cdot10^{-10}$. The seven squares sum to at most $4.5^2$. Allow $7\cdot9.1\cdot5\cdot10^{-11}$ for center changes and $10^{-9}$ relative by $R(121^3)$. The cross contraction costs below $3\cdot10^{-10}$ including the emission error times 4.5, its doubled pairing below $7\cdot10^{-9}$ including $R(121^3)$ and inputs, and the correction product below $3\cdot10^{-9}$. Adding $10^{-7}$ to a tested square below 0.49 gives norm below 0.75.

### Internal derivatives

For each omitted side $f$ form the matrix with entries
$$
A_f(q)_{ab}=\big[u_{\bar f}+\textstyle\sum_j S_j(q,q)m_{fj}\big]_{ab}/\sqrt{s_as_b}.
$$
The denominator restores both inactive gauges. **i_field** forms $HX_M+\sum_f(A_f X_M-b_f X_M)$ on the indicated axes. Contract with the original ket, scale by $\alpha$ and project all occupied legs for **i_site**. Spin and uncentered onsite insertions have zero trace on the maximally mixed physical repair, leaving multiplier $-h+\sum_f(\langle\delta_f,u_{\bar f}\rangle-b_f)$. At most two sides are absent and $|h|\le3g$, so $3g+2(0.501t+0.5)<3.04$ bounds its magnitude. Omission costs below $3.04\cdot10^{-16}$.

The tests on $H$ give norm below 5.1 and operator norm at most 3 by absolute row sums up to $10^{-13}$ conversion. **core** bounds each sum of response matrix norm, half the message matrix norms and absolute center by 7.08 including gauges. The varied ket has norm below 52 and error below $10^{-11}$ by $(3+2\cdot7.08)10^{-13}$ for the ket, $2\cdot3\cdot7.08\cdot10^{-13}$ for fields including four-term sums, $3\cdot10^{-13}$ for $H$, and $2\cdot10^{-12}$ for length-11 and length-16 products and additions. The double product costs $156R(1936)+3\cdot10^{-11}+52\cdot10^{-13}$ plus $156\cdot16R(121)$ for projections. All low-degree columns fit $5\cdot10^{-10}$. Singleton allowance is $2\cdot10^{-9}$.

Pairs test the link alone, then include both sites. For at most three exterior wires the direct sum costs, at coefficient mass at most $4+0.5+3(1+2g)<11.6$ and measured map norms below 1.2, less than
$$
11.6\,[2\cdot1.21\cdot5\cdot10^{-10}+1.21^2 R(121)+10^{-14}]<2\cdot10^{-8}.
$$
The code uses $5\cdot10^{-8}$. With more exterior axes use the Frobenius square of $\sum_j c_j A_j B_j^T$, namely $\sum_{ij}c_ic_j\langle A_i^TA_j,B_i^TB_j\rangle_F$. At a low-degree endpoint the Gram blocks cost below $2\cdot10^{-9}$ by the column errors and $R(14641)$.

For degree four keep the seam raw with $I,H$ and both active spins. Put $F_{rs,pq}=\sum_v K_{prv}K_{qsv}$ over spectator labels. Summing both spectator copies independently gives all-open Gram $\alpha^2 F(A\otimes B)F^T$ for operators $A,B$, rearranging $(r,s),(r',s')$ to $(r,r'),(s,s')$. Expand the three spectator projections once by idempotence. Add seven reduced pure Grams with signs $(-1)^{|M|}$ and unchanged operators. After projection the missing repair costs below $3.04\tau t^3(1.000000001)<10^{-20}$. The column transformation $R_0$ projects ordinary and site maps, subtracts $p z^T$ on spins and appends ordinary closures on $e,u$. Tracing the site diagonal block gives the full singleton square.

The following are bounds per block of **i_gram**.

* $F$ has norm below 9 and error below $6\cdot10^{-12}$ by $R(1331)$. The tensor product of operators has spectral norm at most 9 up to rounding, Frobenius norm below 26.1 and error below $1.2\cdot10^{-12}$. The all-open block costs below $1.5\cdot10^{-9}$ by $2\cdot6\cdot10^{-12}\cdot81+1.2\cdot10^{-12}\cdot81+R(256)(81\cdot26.1+81\cdot9)$ plus scaling.
* For reduced degree $k=1,2,3$ the physical-only varied ket has norm below 9 and error below $10^{-12}$. The double errors are below $2.7\cdot10^{-10},2.9\cdot10^{-11},7\cdot10^{-12}$ from $3\cdot10^{-12}+9\cdot10^{-13}+27R(16\cdot11^{4-k})$ and scaling. At measured reduced norms below 3 use 6.01 times each error plus $9.01R(121^{k-1})$. The multiplicities $1,3,3$ give total below $4.2\cdot10^{-9}$ including the all-open term and signed additions.
* The raw pure squared norm is below 6.6 by the full-mask test, the empty mass at most one and the ten measured squares. A symmetric insertion $A$ increases its norm by at most $\|A\|_2$. In an eigenbasis of $KK^T$ use $2xy\le x^2+y^2$ on the two eigenvalues multiplying each squared matrix entry and bound each row and column square sum by $\|A\|_2^2$. Thus the assembled Gram has norm below $70$ by $6.6(1+9+1/4+1/4)$. Each block column of $R_0$ has sum of block operator norms at most 1.351. The whole transformation has operator norm below 3, Frobenius norm below 23 and error below $10^{-13}$ from the vacuum and vector conversions. The transformed block error is below $1.1\cdot10^{-8}$ by $1.351^2\cdot4.2\cdot10^{-9}$ and $2R(484)\cdot23\cdot70\cdot3+2\cdot10^{-13}\cdot70\cdot3$. The trace costs at most eleven times the block error plus rounding, inside the $4\cdot10^{-6}$ squared reserve. Its square root is checked below 1.2.

Each final Gram block has measured norm below 1.2. With block error $E$ equal to $2\cdot10^{-9}$ or $1.1\cdot10^{-8}$ according as both degrees are below four or not, use
$$
11.6^2[2\cdot1.21E+E^2+1.21^2R(14641)+10^{-12}].
$$
This covers the at most 64 terms and scalar operations and fits respectively $9\cdot10^{-7}$ and $4.7\cdot10^{-6}$ before taking the square root.

### Group calculation

Name wires by west or south endpoint and positive direction. Symmetric difference of incident sets gives each subset's open wires. **group** joins disjoint children with at most three exterior wires per planned output. It uses leaves, binary joins on all common wires, triangles or a four-valent attachment. Cost only selects the tree. Cache keys record substitution, masks and ordered incidences. For closed cases subtract the same translation from every wire including the marked one and restore it on output. Each exposed substitution follows its wire. Sum child derivatives and all newly internal seam terms, including the three triangle edges.

The signed charges sum to zero, also for $H,S_a$ since they preserve physical weight. Responses, messages and dimension-one collapsed axes have charge zero. Deleting forbidden entries projects onto exact support. **join** matches opposite charges. For three three-wire children sharing one wire per pair use cyclic keys $(i,-j,j-i),(j,-k,k-j),(k,-i,i-k)$. Contract on $j$ then $(i,k)$ and add by exterior key. These exhaust the sum. In a nontrivial split one side has one wire. Its Gram is block diagonal. **block_caps** adds the block Grams and tests every charge after division by squared measured norm. Concatenated dot length at most $121^2$ and 25 additions fit $2\cdot10^{-10}$ at unit scale. For a scalar side use Frobenius norm. Inflate by $1.000001$ and add the radius.

At a four-leg attachment project ordinary consumed wires on the child, using symmetry of $P$, and project ordinary outputs. With two consumed wires group ket indices together and bra indices together. For child slice $X$ the map is $\alpha\sum_i K_i^T X (A K)_i$ with physical insertion $A=I,H,S_a$. In **restring**, if the spectator charge is $d$, the input ket charge $q$ pairs with bra charge $q-d$. Physical weight $g'$ sends these to $q-g',q-d-g'$ in reversed output convention. **layout** checks both permutations between the two orderings. With one consumed leg multiply into its ket index and fold the physical label into a length-176 dot. A response on an input expands its collapsed axis by the response vector before projection. On an output contract the projected axis with this vector. A vacuum uses the three-leg ordinary map. A spin leaves its selected axis raw and subtracts the contraction with $p z^T$ on the same axes. The other consumed projections in this subtraction are redundant by $P^2=P$.

Ket-bra transposition $T$ fixes the maps by real symmetry of insertions and densities. Spin rotation $F$ by $\pi$ about y reverses each triplet with minus sign on its middle label alone. The code checks this on $W$ with $q$ sent to $15-q$ and sign $(-1)^{\operatorname{popcount}(q)}$. Ordinary maps are fixed. Spin and spin emission both negate, leaving fields even. Uniqueness fixes the response under both symmetries. Thus derivatives are even and exposed spins odd under $F$. On the spectator or first triangle exterior keep nonnegative charge and one label per orbit of the charge-preserving $TF$. Recover omitted rows by $TF$ with parity, then negative charges by $T$. Fixed rows undergo at most a permutation. Each retained entry contributes to at most four positions, giving error factor two. Copy after spin subtraction, without assuming rounded symmetry.

With center norm bounds $x,y,z$ and radii $a,b,c$, a binary join costs
$$
xb+ya+ab+2\cdot10^{-11}xy .
$$
A dot has length at most $121^2$, except for a final three-wire contraction, where the last coefficient becomes $10^{-9}>R(121^3)$. A triangle before copying costs
$$
a(y+b)(z+c)+xb(z+c)+xyc+2\cdot10^{-11}xyz
$$
by telescoping and the absolute-product bound with dot lengths 43 and $43^2$ and at most 125 sector additions. At a four-leg site charge $fa+ex$ before copying. The pairs $(f,e)$ for ordinary, spin and other insertions are $(0.77,3\cdot10^{-11}),(0.77,2\cdot10^{-10}),(1.2,10^{-9})$. The first factors follow from the singleton Frobenius and closure bounds. For spin, the weighted ket product fits the ordinary allowance, and the correction costs at most $0.71 R(14641)+2\cdot10^{-11}$ apart from the $z$ operation, whose norm is below 1 and error below $5.1\cdot10^{-11}$ including $R(121)$ in either order. For $H$ use absolute-product mass at most 27 by its absolute row sums, dot lengths at most 176 and 16 and four projections. Even $27[2R(176)+R(16)+16R(121)+10^{-12}]$ fits the last coefficient. Vacuum and response use the reduced ordinary and vector errors already given. **record** inflates measured norms by $1.000001$. The code multiplies join errors by $1.00001$ or $2.00001$ including copying. It sums radii with absolute coefficient weights, inflates by $1.00001$ and adds $10^{-16}$ for a marked sum. The product reserves above have slack exceeding $10^{-13}$ times each absolute-product mass for coefficient conversion and fewer than 32 additions. Bond centers combined in one coefficient have the same sign by cyclic symmetry.

### Transport and comparison

A quarter turn sends $(x,y)$ to $(-y,x)$, increments directions modulo four and permutes spins by $(1,3,0,2)$, commuting with bit-order reversal. In **rotate** odd legs reverse within triplets, even legs retain labels, with signs $b=(-,-,+,-,-,+,-,+,-,+,+)$ and $a=(-,+,+,+,-,-,-,-,-,-,+)$ respectively. Opposite legs receive identical signed permutations, cancelling internally. Their doubled action fixes $e$, preserves $D$ and commutes with projection. The code checks ket invariance and contact transport exactly. The onsite bonds permute among themselves. Hence traces, repair and the exact response system are covariant. Uniqueness transports the response irrespective of flooring. External orthogonal changes preserve norms. Odd turns exchange sweep splits up to transposition.

Recover positions from incident legs and verify wire labels. Translate coordinate minima to zero, sort position-mask triples and minimize over rotations. Responses travel with site and direction. For spin include site, direction and spin before minimization to handle stabilizers. Reverse cap pairs for odd turns. **large** has one bare class. For extensions the sweep parity relative to the join and the relative exterior direction determine the class. Reuse the scalar bounds with no new error and check each destination price.

On a pair first turn a vertical edge to the horizontal, reversing endpoint order. A further half turn exchanges endpoints again and rotates both masks. Taking the smaller of these horizontal descriptions gives 28 representatives of the 98 pairs. The contact table transposes on reversal. Both the link alone and the link with the two site terms are unchanged up to exterior permutations. Swap their respective sweep entries exactly when the original edge was vertical. For the full spin square rotate the marked leg to direction zero, applying the inverse spin map per backward step. This is a Frobenius test, independent of sweep.

The low-degree columns in `i_col` reuse the corrected `s_local` map. Its $2\cdot10^{-10}$ radius fits the $5\cdot10^{-10}$ column radius. For unblocked axes of size 121 the only nonzero entries of $e$ have indices $12j$, so `project` can restrict both the dot and the update to those rows. Singleton spins below degree four and internal maps with at most three exterior wires use the same charge Grams and inflation as `block_caps`. A shared edge has opposite charges at its ends, so its contraction preserves zero total exterior charge even if exterior direction labels repeat. These changes retain the stated radii.

**check_prices** reconstructs a singleton, square, square with its unique attached site, or either orientation of the six-site perimeter. It checks perimeter edges, opposite mask bits and the bijection of actual and declared ports. Deleting a port gives a one-leg zero or the same geometry with one bit cleared. If no stored group remains, the last port has closed. **r_closed** splits the perimeter into two equal paths starting at the possible rung endpoints, indices 1 and $1+n/2$. Subsequent vertices have degree two. For center $A$ of radius $a$, appending a vertex costs $0.71a+2.1\cdot10^{-11}\|A\|$ by $R(121)$. Pair the paths reversing the two perimeter indices and matching any rung, using the three-wire reserve above.

The integer unit for **GROUP**, **PAIR** and **PORT** is $2^{-60}$. The exact comparisons cover $2(489+98)=1174$ ordinary entries, $2(489+2\cdot98)=1370$ internal entries, 2176 each for vacuum and response, and 4352 active spin entries. The unused spin channels bounded by $31/4$ are valid even by $(1+0.77)2.91^2/2$, using the spin trace bound and contracting all other ordinary factors at norms below 0.77. **check_contacts** verifies the two absolute centers and the six positive spin coefficients by exact rational comparison. A crossing in either sweep consequently costs the sum of the corresponding products of port caps for $rp,pr$ and the weighted spin terms, plus the absolute center times the two ordinary caps. For a pair's exterior substitution one can compose the altered singleton with the other ordinary singleton. In an acyclic order these bounds multiply with the untouched maps by submultiplicativity, using identities on idle wires. The two sweep bounds can also be combined by geometric mean term by term.

For the ordinary wide comparison divide integer site and edge prices by $2^{28}$ and divide occupied site prices further by $1.007$. For a site, a pair and each forced pattern, the tested product of sweep caps is at most the squared target times $0.9964^{2n}$ for $n$ sites. Pair targets multiply the two site prices by the edge price raised to the larger endpoint degree. A pattern includes the site prices, all internal edges and the least compatible price at each exterior edge, its own discount and both applicable contained face discounts for a rectangle. The hidden bottom middle mask has the two possibilities 5 and 7. Both are tested. This covers 11 sites, 98 pairs, 36 faces and 56 horizontal rectangles. Using these local inequalities on a whole drawing requires the covering and ordering argument separately.

## Finite drawings and simple polygons

Consider connected cell-lattice drawings up to translation, with n vertices of degrees at least two and rank r=links−n+1. Write W for the projected contraction and D for its centered derivative, summing single site and link marks including absent-side fields. Put b=1000/999. Each drawing covers a fixed vertex in n placements. Weight each sign of W by n b^(n−1), and |D| by bⁿ per cell. Signed and discounted weights use the interior deletion bounds.

Use the local enclosures proved for the state and group maps. Assume binary64 rounding to nearest including division and square roots. For a dot of length l use (l+4)2⁻⁵¹ times the absolute-product sum, bounding at most 2l rounding factors at unit roundoff 2⁻⁵³. Entrywise domination gives the same coefficient times the product of Frobenius norms for matrices. Unless specified, norms are Frobenius. For blocks up to 43 use 3·10⁻¹⁴ for products, 10⁻¹² for dots of length ≤43² and relative 10⁻¹¹ for norms. Even flushing subnormals in 2⁶⁰ such operations costs less than 10⁻²³⁰ before roots. Spectral and triangular proposals are checked by residuals.

### Coverage and rotations

The minimal w-column, h-row box has ≤n−h horizontal and ≤n−w vertical links. Thus w+h≤n+1−r. For 2≤w≤h the scan at r≥3, n=12 to 17 uses w≤7 and wh≤56. At r=2, n=9 to 17 use w≤8 and wh≤64, splitting at size 12. Filter by the stated link counts.

Scan rows upwards and sites eastwards. Mask bits 0,1,2,3 mean west, south, east, north. Given west and south, choose east and north, forbidding degree one and east exits from the box. Track the two vertical sides touched and the component partition of pending edges. Merge meeting inputs and renumber in first-occurrence order. A component losing its last pending link cannot grow again. Permit this only for final closure with no other pending class, both sides touched and at least w rows used. Require an occupied first row by testing the last site or pending edges there. Closure determines the last row.

In `fin_boxes` count one per occupied site. Backward minimization from zero after closure, 99 for impossibility, prunes only prefixes needing more than the remaining budget. Pack 128 times the shifted destination plus this cost. Four side-flag combinations times the partitions of at most ten labels including an absent class give ≤4·115975 states, fitting signed 32 bits after packing. The forward pass retains both 64-bit link words even when states coincide. Each drawing has one path.

One scan stores both rank classes separately as pairs of east and north edge words. For the rank-two cases of size at least nine we also use w+h ≤ n−2. Indeed if w+h = n−1, equality in both edge bounds forces every occupied row and column to be a single run with all intervening edges. For every simple cycle all grid edges on and inside it lie between extreme cycle vertices on their respective lines, hence are present. Each cycle is therefore a sum modulo two of unit-square boundaries. Distinct unit-square boundaries are independent, by taking a topmost square of any nonempty sum. Rank two forces exactly two such squares. Every other edge is a bridge. Contract each connected component of the union of the two squares. The resulting tree has leaves only at contracted components, since the original minimum degree is two. If the squares touch this gives only six or seven vertices. Otherwise they are disjoint squares joined by a path, already charged separately. The same tree argument applies whenever a rank-two graph contains two unit squares, so such pairs can be skipped before pricing. This pruning leaves the small scan through eight unchanged.

The checked quarter turn acts by matching signed orthogonal permutations at opposite ports, preserving metric and vacuum. Closing legs rotates the repair. Site and contact rules rotate together, so the unique response is covariant. Both closed scalars are invariant. Turn (x,y) to (−y,x) and advance directions modulo four. Keep the least row-major byte string among rotations of identical shape, two for nonsquare boxes and four for square boxes. If s rotations fix the drawing, its orbit has 4/s members up to translation. Weight the representative accordingly, even if directional caps differ. No reflection is used.

### Absolute prices on a finite drawing

Block options are singletons, linked pairs, unit squares, a square extended through its unique exterior link to another site, and 2 by 3 rectangles in either orientation. Require full perimeters. The lookup uses every mask, including any middle rung. Missing rows remove options. Contract all occupied internal links.

Orient by increasing x+y or x−y. Each external wire rises one. Within an a by b rectangle, after reflecting to the x+y sweep, input height is ≤max(a,b)−1 and output height ≥min(a,b)−1 above the lowest corner. A drop of one is possible only on a domino or six-site rectangle. All ports of an extended square lie at its extra site. For a horizontal rectangle the drop joins (2,0) to (0,1) via (1,0),(1,1) geometrically even without the rung. For a domino use its two sites. A cycle would force unit drops throughout. The disjoint paths inside its blocks would form with the wires a cycle on two consecutive diagonals, whose graph is a path. Hence topological application of blocks with identities on live wires bounds the contraction by the product of their operator norms. Removing wires preserves acyclicity.

The table supplies ordinary, internal derivative and port caps in both directions. For a crossing between two blocks write P for vacuum closure, V for response closure and Zᵢ for a spin port corrected by its vacuum term. Use the absolute cap

    P₁ V₂ + V₁ P₂ + Σᵢⱼ 3 Jᵢⱼ Z₁ᵢ Z₂ⱼ

times the ordinary completion off both blocks, plus the absolute center times a full ordinary cap. These are directed norm products for the two negative response terms, three spin terms and center subtraction. The program verifies the contact coefficients and centers. Alternatively use the pair link-only cap with a completion off the pair.

In `fin_dag` store the drawing index and covered mask of remaining sites. Skip a covered first site at zero cost. Otherwise place any disjoint block starting there. Shift past that site. Each partition gives one path and conversely. For each sweep the cheapest prefix plus suffix excluding a given arc, minimized over occurrences, gives an ordinary completion off that block. Auxiliary arcs force two disjoint groups exposing a crossing, possibly one singleton. For two singletons use the pair footprint. Each auxiliary arc has factor one so singleton filling can replace it without increasing charge. Use one common sweep and completion per joint product. The center term can use an independent full bound.

Multiply each internal derivative cap by its ordinary completion and minimize over sweeps. Add crossings leaving east or north. For a pair sum endpoint bills minus the common link. Larger blocks use their exterior lists. This pays each site and link once. Different summands can use different completions as each bounds its own closed term. `fin_mark` minimizes their total over partitions excluding auxiliary arcs.

### Integer rounding and totals

Table entries use scale 2⁶⁰. Form the port sum at scale 2¹⁸⁰, shifting two-factor terms by 60 bits. With Q=8192, code c means 2^(c/Q). Starting from two on the 2⁻⁹⁰ grid take 13 floor and ceiling square roots. Outward multiplication brackets 2^(k/Q) for 0≤k<Q. At Q the lower bound is two. Normalize a positive input into [1,2), round up on the grid and choose the first lower bound reaching it. This upper code includes the removed binary exponent times Q. Add codes for products. For c=Qj+k, 0≤k<Q, decode using the upper integer Uₖ at scale 2⁹⁰ to numerator

    1 + floor((Uₖ−1) / 2^(−j+30−6))

at denominator 2⁶⁶. This is an upward ceiling. The code shifts in two stages, first 30 and then −j−6, checking the latter is nonnegative.

Eight-byte entries or integers at most 8192 shifted by at most 2047 give table integers ≤2²⁰⁶⁰. Thus any positive joint input lies between 2⁻¹⁸⁰ and 2⁶¹⁸³. With at most 17 additional ordinary factors of nonpositive code, all sums fit the 2²⁶ sentinel. The graph index and mask fit signed 32 bits for 4096 drawings of ≤17 sites. At most 17 singletons, 34 pairs and 68 larger placements with ≤3 ports each give fewer than 42000 auxiliary unions per drawing. The expanded arc offsets use only addition and subtraction modulo 2³². Each final index equals its list start plus the within-list position, so lies in range. Each decoded crossing part fits 61 bits. Each minimized link and internal price is below 2⁵⁴. Thus 17 groups and 34 links cost below the 2⁶⁰ sentinel. Even two sentinels fit signed 64 bits. Check batch maxima times four times batch size before summing. Totals use Python integers with a 63-bit check before binning the cumulative marked sum.

Translation counts at sizes 12 through 17 are 1927, 6616, 28942, 100716, 406185 and 1441676. Divide sums by 2⁶⁶ before weighting. For occupied set V, `squares` counts incident squares by |V+{0,−1}²|=n+k. First deletion of a corner counts each once, giving extra exponent k. The program checks the bins sum to the marked numerator and applies λⁿ ηᵏ φ^(3(n−1)) only to the interior marked price.

### Rank two on 9 through 17 cells

The degree excess above two is two. Following each edge from a junction through degree-two vertices to the next junction therefore gives exactly one of three types.

* Three paths join two trivalent vertices. Retain the two shorter paths.
* Two loops meet at one four-valent vertex. Retain the shorter loop.
* Each of two trivalent vertices has its own loop and the vertices are joined by a path. Retain the shorter loop and the joining path through the other junction.

Omit two unit squares joined by a path, charged separately. Break ties by direction words. Retain two free ports on the core. With retained cycle length l, joining length k (zero in the first two cases) and v internal vertices on the remaining path, n=l+k+v. Turning the first retained step west and reversing loop traversal preserve the scalars.

Initially charge all 207350 drawings by the absolute calculation at denominator 2⁶⁶·999¹⁷ after weighting. Among the 1100 core keys of greatest marked cost replace only those with l+k≤9 and k≤4 by the following signed calculation.

Let U,G denote the ordinary core and its internal derivative. At each free port j subtract from G the tensor product of the vacuum closure there and the vector uⱼ used by the adjacent site's response on the opposite port. This accounts for the negative vacuum-response term. The reverse term vanishes, since a degree-two vertex closed on one leg leaves a one-leg ordinary reduction projected off its vacuum. Keep the corrected spin maps separately. For path vertex i write Xᵢ for its ordinary map, Jᵢ for its centered site derivative minus the incoming link center times Xᵢ, and Zᵢ for the sum of paired spin maps on i and i+1 with their three contact coefficients. With A₀=I, A₁=X₁, H₁=J₁, form

    Aᵢ = Aᵢ₋₁ Xᵢ
    Hᵢ = Hᵢ₋₁ Xᵢ + Aᵢ₋₁ Jᵢ + Aᵢ₋₂ Zᵢ₋₁.

Take entrywise inner products of Aᵥ with U for W and of Aᵥ with G plus Hᵥ with U for D. Subtract the last link center times W. Add both terminal spin contacts by replacing the endpoint factor in Aᵥ and using the matching core spin map. This partitions all first-order terms. Signed magnetic differences at the core ports are q,−q and at each path vertex −q,q. Swapping ket and bra reverses both and preserves the closed scalar. Evaluate q=0,1,2 with weights 1,2,2.

For the core use the group error bounds. For vacuum closure norm x and radius e add 0.5e+10⁻¹²x to the derivative radius, using response norm below 0.5 and conversion error below 10⁻¹³. The remaining subtraction error is below 10⁻¹⁴ times the final derivative norm, absorbed at closure. The closure has only zero charge on both ports. Set t=0.35 and δ=3·10⁻¹¹. Bounds on each path block are t for X, 1 for J and 0.31 for either spin map, allowing a factor 1.000001 on these center checks. Input errors are at most 2·10⁻¹¹, 2.1·10⁻⁹ and 2·10⁻¹⁰ respectively. The last two follow from the site and spin allowances and absolute center below 0.5. The sum of contact magnitudes is below 8. The resulting Z error is below 2·10⁻⁹ by 8 times the two spin substitution bounds with factor 0.311 and the length-43 product rule. Use norm cap 8 for Z.

For Aᵥ, an endpoint spin path, and Hᵥ use respectively

    eA = v δ t^(v−1)
    eS = 3·10⁻¹⁰ t^(v−1)+(v−1) δ t^(v−2)
    eH = v · 4·10⁻⁹ t^(v−1)+(v−1)(v δ+5·10⁻⁹)t^(v−2)
         +8(v−1)(v−2) δ t^(v−3).

These follow by changing one factor at a time. There are v site insertions with v−1 ordinary factors each and v−1 bond insertions with v−2 ordinary factors each. In each expanded term at most 13 matrix products and 26 scalar additions on any path contribute less than 10⁻¹² times the product of center norms, inside the displayed allowances. For core norm x and radius r joined to path cap y and radius e use

    (r+2·10⁻¹¹ x)y+xe.

The respective y are tᵛ, t^(v−1), and v t^(v−1)+8(v−1)t^(v−2). The extra coefficient covers the final dot of length at most 43² and scalar combinations. Include half the ordinary error for the terminal center and eight times the largest spin-pair error at each end. Multiply the common bounds by 5.3 and add 10⁻²⁰. The multiplicity is five, leaving more than the factor 1.000001¹³ needed for norm guards and the rounding of the error formulas.

For radii a,d sum the positive parts of W+a, −W+a, D+d, −D−d and the quantity |D|+d with orbit weights. Convert each sum to a rational and multiply by 1.0000001, except divide the fourth by this factor for a lower bound. The positive sums have at most 207350 terms. The dot rule costs less than 10⁻¹⁰ relatively. The first two sums use the rooted factor. For the interior derivative subtract the fourth divided by 1.0021ⁿ from the third. With p,w₀ as in the polygon calculation, the deletion ratios are at least one, and their geometric mean is at most their arithmetic mean, bounded by 1+p−(2−2/n)w₀b³≤1.0021 using at most 2n+2 incident squares. The latter bound follows by growing a connected set one site at a time, introducing at most two new squares each time after the first. The fifth sum uses bⁿ. Including all unaltered prices, the four caps in positive, negative, signed and absolute order are 4.71, 10.16, 2.87 and 4.82 millionths. The boundary coefficient for these signed replacements can use 21 times the last cap.

### Simple polygons and the square

Rank one forces degree two everywhere, hence a simple polygon. In a cyclic word of incoming labels a,b,c the next steps are opposite b and opposite c. Consecutive labels cannot be opposite. The four corners and two opposite pairs give all two-leg reductions. Use the ordinary matrix M, centered site J with both absent-side fields, and spin matrices Sᵢ. The rational matrices include the diagonal metric on the right. Conjugation by its square root makes the metric Euclidean and interchanging legs becomes transposition. Write e for the unit vacuum, P=I−eeᵀ and β for the link center. Set T=PMP and

    Y[abc] = (P J[ab] P − β(opposite b) T[ab]) T[bc]
             + P (Σᵢⱼ 3 Jᵢⱼ Sᵢ[ab] Sⱼ[bc]) P.

Take the trace of the ordinary product. For the derivative replace two successive factors by Y once at each cyclic position and sum. Each site and its following link occur once. Spin insertion keeps the shared wire raw and projects the outside wires. Vacuum closures vanish as above. Magnetic conservation gives block sizes 43,30,9 at absolute differences 0,1,2 and multiplicities 1,2,2 by ket-bra exchange.

Here `corner` rounds at scale S=2²⁷². With response error ε=2⁻²³⁴ the entry error is below

    2(16·11³·2⁸(2¹⁶ε+1/S)+121·2¹⁶ε)2¹⁶+1/S < 2⁻¹⁷⁰.

For each missing leg the field sum has at most 16·11³ terms of coefficient below 2⁸ by the integer ket bound and scaling. The repair contributes at most 121 errors with metric below 2¹⁶ since each repair entry is bounded by its mass. Apply the outgoing metric and final floor. For the square multiply the four rational matrices with a right projection on every wire except the raw spin contact. In this basis the projector is I−EVᵀ with V the metric applied to E. The projection enlarges the entry error by at most 1+11·2, plus one floor, giving error below 2⁻¹⁶⁵. Four substitutions in each trace, at most 121⁴ terms and total coefficient sum below 64 give error at most 64·121⁴·4·2⁻¹⁶⁵(2¹²+1)³<2⁻⁹⁰. Round both endpoints outward at scale 10²⁵. This square enters the deletion calculation separately.

For the other polygons metric conversion costs at most 5·10⁻¹⁵ relatively on nominal entries. The tested raw norms below 2,4,1 give input error below 4·10⁻¹⁴. The projector costs below 2·10⁻¹⁴ and has operator norm one and Frobenius norm below 7. Two projections cost at most twice 7·3·10⁻¹⁴ times each raw norm in products. Including input errors gives 2·10⁻¹² for T and 3·10⁻¹² for projected J. The contact coefficient sum below 8, the same projection bounds and the product rule give 5·10⁻¹¹ for either Y or a pair of T. The tests at 0.349 and 0.099 ensure exact norms below t=0.35 and 0.1 respectively for T and Y.

The invariant double-wire space has dimension 13. There are four matrix units between the two spin-zero copies and nine normalized identities between the three spin-one copies by irreducibility. These are the orthonormal rows of V0. The three scalar bridge tests compress T, projected J and Y minus the site product to this space. For each compressed G and proposed bound c=0.1, 0.114 or 0.013, the residual for (c²−10⁻⁸)I−GGᵀ−LLᵀ is below 10⁻¹¹ with ‖L‖<1. Compression and the extra site product cost below 2·10⁻¹⁰ by the same product bounds. Even with ‖G‖≤4.1 the Gram perturbation and residual together are below 10⁻⁸. Thus ‖G‖ in operator norm is at most c.

### Signed perimeters through 18

Anchor the leftmost lowest vertex at the origin. It must have the east and north neighbours. Depart east, visit distinct vertices no earlier than the origin in row order, and finish at (0,1). Prune by Manhattan distance to this last vertex. This lists each polygon once. The counts for even n from 4 to 18 are 1,2,7,28,124,588,2938,15268. The first is a control only. For lengths at least eight we cache the two closed quantities by the least cyclic shift of the successive direction differences modulo four. These differences determine the directed walk up to choice of start, translation and quarter turn. The two exact closed quantities are invariant under these operations. Apply the representative's radii to each original polygon separately, retaining each original placement and its own deletion counts. Prefix and suffix products evaluate the cyclic traces, including the pair straddling the word end. Use radii

    rW = 5 n · 10⁻¹¹ t^(n−1)
    rD = 5 n · 10⁻¹¹ (10+2n) t^(n−3).

Each T substitution costs at most 2·10⁻¹² times the other norms. Each Y substitution costs 5·10⁻¹¹ times t^(n−2). Product roundoff adds at most 3·10⁻¹⁴ per multiplication times the norm product, with at most √43 extra for a final trace. The final entrywise sum costs at most 10⁻¹² times the norm product. These fit the radii after summing n positions and multiplicity five.

Use p=0.003305, m=0.000630 and w₀=0.0007490182487. At each lexicographic deletion let k count newly touched squares. The positive quadrant gives k≥1. The ratio bounds are

    Lₖ = 1−m+k w₀/(1+p)³,    Hₖ = 1+p−(4−k)w₀ b³.

Round each binary derivative center upward at scale 2⁷². Divide by the product of Lₖ for a nonnegative result, Hₖ otherwise, and add bⁿ rD. The two sign parts of the ordinary center round up separately, each with rW added before rooting. The two six-link rectangles have negative ordinary intervals and their summed magnitudes lie between 71 and 72 millionths, as checked before rounding. For boundary translations use (n+4)bⁿ times the upward absolute derivative including error, since w+h≤n.

### Infinite polygon tail

For even n≥20 fix a starting triple a,b,c. Count directed rooted polygons with these labels by an upper count N of nonbacktracking first returns, allowing other repeated vertices. In `cycle_returns` start east, try each allowed second step, store position and incoming label and stop on first return. Exclude the last step west since it would reverse the first step cyclically. The distance test keeps every return by the cutoff. Rotating the labels counts all first directions, without rotating any matrix. Also N≤3^(n−2) by the remaining choices.

Let X be the remaining ordinary word product of length n−2 from c to a. Accumulate C=Σ XXᵀ over all nonbacktracking words with those ends and displacement modulo four equal to the sum of the unit vectors b,c, canceling the first two steps. This includes every required suffix. Start with identity at equal ends and displacement zero for length zero. Prepending i to j acts by T[ij] C T[ij]ᵀ and shifts by the step opposite j. For Z=T[ab]T[bc] or Y[abc] use an orthonormal eigenbasis u of ZCZᵀ. Cauchy-Schwarz gives

    Σ over polygons |tr(ZX)| ≤ Σᵤ Σ |uᵀZXu|
       ≤ √N Σᵤ √(uᵀZCZᵀu).

Indeed the square of each scalar is bounded by ‖XᵀZᵀu‖². There are 36 triples. Sum with block multiplicities and bⁿ and divide by two. Both orientations include all n roots and all marks. This leaves the required rooted factor for ordinary terms with an extra b, and one sum over marks for derivatives.

Use ρ bounding the maximum operator norm of Σⱼ T[ij]T[ij]ᵀ. Conjugating the inequalities −eI≤ΔC≤eI shows that the uniform operator error grows by at most ρ per step. This applies also after dropping displacement. The last tabulated n=L is 38 except 24 for dimension h=9. Sum over the 16 displacement bins, bounded in operator norm by 16(prev+e), where prev is h times the maximum absolute computed entry. For later lengths use Σ√λ≤√(h Σλ) for eigenvalues of ZCZᵀ, with Σλ≤‖C‖op ‖Z‖². Each further two steps gains ρ² on C and nine on the count bound. With q=3ρb² the remainder per triple before multiplicity and division by two is bounded by

    bᴸ √(3^(L−2) h·16(prev+e)) ‖Z‖ q/(1−q).

Use ‖Z‖≤0.35²<0.123 for the ordinary pair and ‖Z‖≤0.1 for the mark.

For either spectral check the proposed eigenvectors have norm below 7, orthogonality defect below 10⁻⁹ and reconstruction residual at most 10⁻⁹ times scale. The scale is one for the map norm test and h times the largest absolute computed entry for the final sandwich, checked above 10⁻¹²⁰. Proposed absolute eigenvalues are at most 1.01 times scale. Product rounding adds below 10⁻¹¹ at these scales. Passing to the orthogonal polar factor moves the basis by at most the true defect in operator norm and its reconstruction by less than 3·10⁻⁹ times scale. By the min-max principle 10⁻⁸ times scale covers eigenvalue uncertainty, comparing the exact symmetric matrix directly with this orthogonal reconstruction. The map test adds more than 0.0000149, covering also three products with T input errors. It checks 0<ρ<0.30.

For C, prev also bounds the computed Frobenius norms. The input substitutions and products in one sandwich cost at most (2·0.35·2·10⁻¹²+10⁻¹³)prev. Summing three fits 10⁻¹⁰ prev. Starting from zero error, propagate

    e′ = 1.0000001(ρe+10⁻¹⁰ prev)+10⁻²³⁰.

For the final sandwich add 1.000001(‖Zcomputed‖+10⁻⁸)²e, plus 10⁻⁹ prev for the two Z substitutions and products, plus the spectral allowance above. Add this to each proposed eigenvalue before truncating at zero and taking its square root. The remaining scalar operations are positive except for the guarded denominator 1−q>0.09. With fewer than 10⁵ terms and powers through 38, the final inflation 1.00001 and upward rounding at 10¹⁸ cover conversion, arithmetic and square roots. The full nonsquare polygon caps are 30.34 positive, 435.05 negative and 79.40 signed millionths. The signed boundary coefficient is below 0.001.

## Short connected diagrams and two squares joined by a path

Use the repaired cyclic ket at $g=1357/2000$. Count edge sets up to translation with axes fixed. For $n$ cells and $e_G$ chosen edges the connected rank is $e_G-n+1$. The following are upper charges in millionths per cell. The negative column bounds the magnitude.

| Class | Positive rooted | Negative rooted | Signed energy |
|---|---:|---:|---:|
| Rank two through eight cells and all longer square pairs | 137.521 | 84.844 | −15.126 |
| Direct part of rank at least three through eleven cells | 3.72 | 1.13 | 0.56 |

These are `LOW[0]` and `CONFIG[104]`. Separate calculations pay the 104 remaining small higher-rank cases, other rank-two diagrams at sizes 9 through 17 and the large-size remainder.

### Enumeration and signs

In a minimal $W$ by $H$ box each row with $l$ vertices has at most $l-1$ horizontal edges. Columns give $e_G\le2n-W-H$. Since $2\le W\le H$ after transposition and $n\le WH$, rank two requires $n\ge6$, $W+H\le n-1$, hence $W\le3$ through eight cells. Higher rank requires $n\ge8$, $W+H\le n-2$, hence $W\le4$ through eleven.

`fin_boxes` sweeps this maximum length. West and south bits are known. Choose east and north bits, forbidding edges out the east side and vertices of degree one. Frontier labels merge incident components and are renamed by first occurrence. A component leaving the frontier cannot rejoin. Accept only the sole component on its final exit, requiring both extreme columns touched and height at least width. A blank first row is forbidden. The backward minimum of further occupied sites prunes only infeasible prefixes. The forward pass keeps actual edge bits, giving one history per drawing. Include the transpose exactly for unequal sides, interchanging west with south and east with north. `fin_graphs` tests the edge count.

The 24 short rank-two diagrams have counts $2,2,20$ at sizes $6,7,8$. The sum of degrees minus two per vertex is two. Following degree-two chains gives two loops at one four-valent junction or, at two trivalent junctions, either three joining paths or one path and two disjoint loops. Indeed the number of joining paths is positive and odd. When both disjoint loops are squares and the path has $L$ edges, $n=L+7$. Only the eight cases $L=1$ are among the 24.

Set $b=1000/999$, $c=10000/10021$. For a closed ordinary activity $w\in[x-r,x+r]$ the two rooted charges are $nb^{n-1}\max(0,\pm x+r)$, allowing all $n$ choices of root. For a derivative in $[t-h,t+h]$ pay
$$
 D_n(t+h)=\max(t+h,c^n(t+h))
$$
on each interior translate. Indeed, in lexicographic deletion the square extending in both positive directions survives each step. With $p\le0.003305$, $m\le0.000630$ and square lower weight $w_4\ge0.0007490182487$, each ratio is at least $1-m+w_4/(1+p)^3>1$. Its upper bound with $k$ surviving squares is $1+p-(4-k)w_4b^3$. Summing $k$ counts incident squares once. In a connected growth order the first vertex adds four squares and each subsequent vertex at most two. Thus the ratios' arithmetic mean is at most $1+p-(2-2/n)w_4b^3\le1.0021$ for $n\ge6$. The geometric mean gives inverse product in $[c^n,1]$. At the boundary charge at most $b^n(|t|+h)$ extra. A negative upper endpoint remains nonpositive or the term is absent, so losing the full credit suffices. For a positive endpoint use the gross bound.

### Joining open ends

In orthonormal wire coordinates let $e$ be the vacuum. At a port $j$ with opposite $\bar j$, use projected ordinary map $U$, internal derivative $D$, vacuum closure $p_0$ before projection, response closure $Uu_{\bar j}$ and spin-$z$ insertion $S_a$ corrected by subtracting $p_0 z_{ja}^T$ with one-leg spin trace $z_{ja}$. Write $\beta_j$ for `ib[j]` and $(a,l,\gamma)$ for `contact(j)`, including the singlet factor three. Besides each child's derivative, each joined edge contributes
$$
 -\beta_j U_1U_2-(U_1u_{\bar j})p_2-p_1(U_2u_j)
 +\sum\gamma S_{1a}S_{2l}.
$$
Products contract all common wires. Expanding the spins subtracts the two fields and restores the common vacuum term since $\sum\gamma\langle z_{ja},z_{\bar j l}\rangle=\beta_j$. The singlet correlation identity applies to the complete term with one insertion.

A group with no exterior wires returns the two scalars. A last binary join over three wires uses $(121^3+4)2^{-51}<10^{-9}$ for its absolute-product allowance. Cached partial maps may translate all wires together, including any marked wire. Their keys keep the ordered masks, incident wires and substitution, with output labels translated back.

At a square end store $U,S_a$ and
$$
 H=D-p_0 u_j .
$$
This absorbs the opposite response term. At an interior degree-two site vacuum closure leaves one projected ordinary leg, zero by the repaired marginal identity. Hence both response and spin subtractions there vanish. For its ordinary and internal derivative matrices $X,G$ and incoming and outgoing spin matrices $L_l,R_a$, the update in `grow` is
$$
 \begin{aligned}
 F&=-\beta_j UX+\sum\gamma S_a L_l,\\
 U'&=UX,\qquad H'=HX+UG+F,\qquad S'_a=UR_a .
 \end{aligned}
$$
The last end, with stored data $V,K,T_l$, gives $w=UV$ and
$d=HV+UK-\beta_jUV+\sum\gamma S_aT_l$. The two adjusted derivatives supply both response terms. All these open ends have total magnetic difference zero, hence the full calculation here uses 43 coordinates.

Choose the first port and either square orientation. Reject repeated vertices and require the last square to miss the entire preceding set. Each placement has two traversals by reversal. Divide sums by two. For lengths 2 through 6 pay $nb^{n-1}(|x|+r)$ on each sign and $D_n(t+h)$ on energy. Length one is a control only. Counts for lengths 1 through 5 are $8,20,60,156,440$.

Use the local Frobenius error bounds $2\cdot10^{-11},2\cdot10^{-9},2\cdot10^{-10}$ for the ordinary, site and spin matrices and $10^{-13}$ for the converted response. For operands with center norm bounds $x,y$ and radii $r,h$, `combine` sums
$$
 |\gamma|(xh+yr+rh+2\cdot10^{-12}xy)
$$
over the products, inflates by $1.00001$ and adds $10^{-19}$. Dots have length at most 43. This includes coefficient conversion and up to six terms. Measured center norms use the factor $1.000001$. When a norm is taken after restriction to the scalar subspace, `cap1` adds $10^{-11}x+10^{-18}$ besides the input radius and inflates the measured restricted norm by $1.00001$. `Q` takes exact rationals of the stored results for billing.

### Infinite continuation of the square pairs

The unmarked one-wire map at a cut is invariant under spin rotations. In the orthonormal gauge these invariant vectors are intertwiners of the single-leg space, which consists of two copies of spin zero and three of spin one. The four singlet matrix units and the nine triplet identifications divided by $\sqrt3$ give the orthonormal rows of `spin0`. An ordinary transfer preserves this space. In a first-order term the unmarked parts on either side of the mark are invariant. Thus an end mark requires only its projection onto this space and an interior mark requires only its compression between two such spaces.

Use the scalar operator bounds
$$
 m_0=0.1,\qquad s_0=0.114,\qquad l_0=0.013
$$
for an ordinary transfer, a marked site and a marked interior link including its two adjacent sites. In `cycle_blocks` these are the compressions of $T,J,Y-JT$. Indeed $Y$ includes the first site insertion $JT$. Its remainder is the centered bond between two degree-two sites, with projected exterior legs, zero vacuum terms and the three spin contacts. All ordered nonreversing choices are tested. For each computed compression $G$ with proposed cap $a$, the program checks the factorization residual of $(a^2-10^{-8})I-GG^T$ against $LL^T$ below $10^{-11}$ in Frobenius norm with $\|L\|_F<1$. The factor need not be an accurate Cholesky factor. The degree-two error bounds for these arrays, including compression, are below $10^{-9}$ in norm. In detail, the metric conversion of entries with error below $2^{-170}$ and raw norm at most four costs below $10^{-12}$ per matrix. With dots of length at most 43, two projections leave errors below $4\cdot10^{-12}$ per matrix. Since $\|T\|_F<0.35$, the two occurrences of $JT$ cost together below $5\cdot10^{-11}$. Raw spin norms below one and $\sum|\gamma|<8$ give below $10^{-10}$ for the projected contact sum. Compression by orthonormal rows preserves these bounds up to $10^{-11}$ for arithmetic. The Gram checks cost below $10^{-11}$ more. Thus $\|G\|_{\rm op}\le a$ and perturbation by $10^{-9}$ fits the remaining squared slack for $a\le0.114$.

Let $u,v,f$ be the checked scalar bounds `us,vs,fs` on $U,H,F$ at an end and its first attachment. They are below $0.000662,0.000403,0.000078$. All four directions, the two end orientations and all three possible onward directions occur in this maximum. With $k$ interior vertices there are at most $8\cdot3^k$ placements, from four initial directions and two choices at each end divided by two. Dropping self-avoidance here only raises a positive bound. Set $z=3bm_0$, $R=z^6/(1-z)$ and $A=R(6+z/(1-z))$, the sums of $z^k,kz^k$ for $k\ge6$. Since $n=8+k$, this remainder costs at most
$$
 \begin{aligned}
 &8b^7u^2(8R+A) &&\text{on each rooted sign},\\
 &8b^8\left(2uvR+
 \frac{2ufR+u^2s_0 A}{m_0}
 +\frac{u^2 l_0(A-R)}{m_0^2}\right) &&\text{on the derivative}.
 \end{aligned}
$$
The four derivative terms cover the two ends, two attachments, $k$ interior sites and $k-1$ interior links. This is absolute throughout, so overlap with positive large-size estimates is harmless.

### Selecting and closing the higher ranks

For $8\le n\le11$ and $e_G\ge n+2$, `high` and `small_cases` use the same sorted list of 513 keys. A key is the sorted list of edges $(x,y,j)$ at their west or south endpoints, with east $j=2$ and north $j=3$, translated to minimum coordinates zero. The transpose sends it to $(y,x,5-j)$ edgewise. The 104 set bits of `SELECTION[104]` take the finite prices. The other 409 entries are billed individually. A quarter turn acts on edges by
$$
 (x,y,j)\longmapsto(-y-[j=3],x,5-j)
$$
followed by translation to minimum coordinates zero. Use the least of the four sorted lists as the cache key. The ket identity, the contact permutation and equal orthogonal transformations at opposite ends of each wire imply equality of the exact closed scalars. The unique response transforms with the same rotation. Thus the 107 computed representatives cover all 409 entries. The priority mask changes only which representative is computed first. Every entry pays once regardless of stabilizer or the choices on other mask bits.

If a full group plan is absent, `grid` checks a partition into a center and four planned groups $H_i$, indices modulo four. Each group has just three external wires, a spoke $Z_i$ to the center and seams $E_i,E_{i+1}$ to its neighbors. All eight wires are distinct. Consecutive spokes are adjacent at the center. Compute each group's ordinary map, internal derivative and port substitutions by the group rules.

The nine-cell exception has all edges of the $3\times3$ grid, checked by the mask list. In row order from zero the four outer groups are $(0,1),(2,5),(7,8),(3,6)$. A quarter turn about cell 4 cycles the groups, the seams and the spokes. It preserves the total of each link's substitutions, including its centering term. Charge one group's internal derivative, one seam and one spoke four times each, with their full radii. Charge the central derivative once. This uses covariance of the exact scalars and permits different numerical approximations for the rotated groups.

For one scalar product, pair groups 0 with 1 and 2 with 3. In each half and each magnetic difference $q$ on the joining seam, stack the two groups' matrices $P,R$ with that wire as columns, using opposite charges on the two sides. The external charges determine $q$, so the blocks $PR^T$ have disjoint support and their squared norms add. Interchange ket and bra on every wire. This orthogonal involution $J$ takes $q$ to $-q$ and fixes the exact maps. The spin-$z$ operator and centered physical insertion are real symmetric, the density and spin trace are symmetric and the response is unique under transposition. The singleton vacuum and response indices need no permutation. Thus it suffices to form the blocks for $q\ge0$ and use their transposed copies for $q<0$.

Use the stored finite compression proposals $W,T$ only after checking their measured norm sum below $10^6$. On a nonzero rank proposal also check each measured norm of $P,R,U_*,V_*,W,T$ below $2^{30}$ before any parity averaging. Form $U_*=\operatorname{fl}(PW)$ and $V_*=\operatorname{fl}(RT)$. For $q>0$ take $U=U_*,V=V_*$. At zero charge replace each pair of columns by the rounded averages with their $J$ images times a common sign. The program verifies exactly that the resulting $U,V$ have that parity, so $UV^T$ is invariant. The choice of signs is arbitrary. Here $J$ acts on the two external wires on the corresponding side, exchanging charge blocks as well as their ket and bra indices. Put $D=\operatorname{fl}(P-UT^T)$. Use $UV^T$ as the retained product. Exactly at the stored centers,
$$
 PR^T-UV^T=DR^T+(P-UT^T-D)R^T+U((RT)^T-V^T).
$$
No eigensolver accuracy or orthogonality assumption enters. Use the computed $U$ itself. For a zero rank limit the product is replaced by zero. Charge the entire Gram upper bound of $PR^T$ to the squared discrepancy in that block. Its retained norm and retained arithmetic cost are zero. The rank limits at $|q|=0,1,2$ are $10,6,2$ for the nine-cell rank-four case and $7,4,0$ otherwise.

Use Frobenius norms and the binary64 error model with dot cost $\rho(l)=(l+4)2^{-51}$ times absolute-product mass. Let $x,y$ be the inflated center norms of the two input maps and $r,h$ their radii, with the preceding group's absolute underflow reserve. Check $x+y+r+h<100$. Put $e_0=2(xh+ry+rh)+10^{-100}$. Restricting to nonnegative charges cannot enlarge the input discrepancy. Including the reflected copies at most doubles it by the triangle inequality. Count each strictly positive charge twice in the squared norms and the sums below. Put $\delta=\|U\|_F\|V_*-V\|_F$ at zero charge. For each of $PR^T,DR^T,UV^T$ compute a squared norm from the inner product of the two column Grams. There are at most 43 columns and $43^2+2\cdot30^2+2\cdot9^2=3811$ rows by charge conservation. Use the stated gradual underflow model. In addition to the relative bounds, allow $10^{-300}$ per scalar operation. In one dot of length $l\le2^{24}$ these absolute errors cost at most $4(l+1)10^{-300}$, since each passes through additions with total rounding factor below two. Thus each measured norm here has relative allowance $10^{-8}$ plus absolute $10^{-140}$, including a zero result. Indeed the error in a sum of squares from underflow is below $10^{-290}$ and $|\sqrt a-\sqrt b|\le\sqrt{|a-b|}$. The norm length bound also covers the block sums in the three-wire input, with at most $121^3$ entries. In particular the true stored norms of $P,R$ are below 101, and those of $W,T$ below $1.01\cdot10^6$. The products and the parity averages therefore have norms below $2\cdot10^8$, and $D$ below $3\cdot10^{14}$.

For factors $A,B$ in any of the three products let $s_A,s_B$ be their squared Frobenius norms, each below $10^{29}$. The Frobenius error of the first column Gram is at most $\rho(3811)s_A+10^{-285}$ by Cauchy–Schwarz on absolute entries and at most $43^2$ dots. Its computed trace has error at most $10^{-11}s_A+10^{-285}$ by the diagonal sums. The same bounds hold for $B$. The Gram inner product uses at most $43^2$ terms, hence has total error below $10^{-11}s_As_B+10^{-250}$, including both Gram perturbations. The trace product has absolute underflow contribution below $10^{-250}$ as well, since each additive error meets at most one factor below $10^{29}$. Therefore clamping the dot below at zero and adding $10^{-10}$ times the computed trace product and $10^{-180}$ suffices, even if a trace vanishes. These reserves also cover rounding of the positive correction and additions. Sum over charges and take square roots, obtaining $a,d,k$. The half has full norm, discrepancy and retained norm bounded respectively by
$$
 1.00001\left(a+e_0,\quad
 d+e_0+\delta+2\cdot10^{-11}\left(xy+\sum_q\|U\|_F\|T\|_F\|R\|_F\right),\quad k\right).
$$
The $\delta$ term covers the change in the stored $V$. The other two rounding costs use products of inner dimension at most 43 and one subtraction. The factor two permits the reflected copies in the $xy$ term. The common inflation covers relative rounding of the measured norms and $\delta$. The length-43 or shorter product and subtraction errors from underflow have norm below $10^{-285}$ before multiplication by the remaining factor. In $\delta$, the sum of triple norm products and $M_i$ below, each norm's $10^{-140}$ error meets at most two factors below $10^9$, with at most five charge copies. The additive errors here total less than $10^{-119}$. Even including the $2^{-400}$ input reserves multiplied by quantities below 101 in $e_0$, these cost less than $10^{-114}$. The $10^{-100}$ term covers them in the half and discrepancy bounds. A retained norm with no kept blocks is exactly zero.

Write the bounds for the two halves as $(a_i,d_i,k_i)$. Across this cut the center acts from $(Z_0,Z_1)$ to $(Z_2,Z_3)$ with identities on the two seams. The ordinary operator norm is at most $f=0.261$ by `cap[15]`, since the two sweeps and their transposes cover adjacent pairs. Use $f=1.2$ for a marked center. The site and spin inequalities are `i_verify` and `s_full`. A vacuum leaves the three-leg tensor, and the projected response has norm below $0.5$. Telescoping in either order gives the discrepancy allowance
$$
 1.00001 f\min(d_0a_1+k_0d_1,\ d_1a_0+k_1d_0).
$$

The retained contraction uses a different order. Contract $E_0,E_2$ first. The retained halves transform under $J$ by construction. The exact center, including its special port actions, has the same symmetry. Thus at the retained inputs the terms for $(q,r)$ and $(-q,-r)$ agree. Keep $q>0$ with all $r$, and $q=0$ with $r\ge0$. Count each term twice except the origin. This also doubles its arithmetic error allowance, already counted in the full charge sums. For each pair of internal charges $q,r$, the two remaining arrays have spoke pairs $(Z_0,Z_3)$ and $(Z_1,Z_2)$ and a common pair of retained column labels. Conservation gives the spectator difference $p=q-r$. With the sign convention of the center, the incoming ket and bra have charges $j,j-p$. A physical component of weight $g$ gives outgoing charges $j-g,j-p-g$ in the reversed convention. `layout` checks the permutations between the two double-wire indices and the ket and bra blocks. `apply0` evaluates
$$
 \alpha\sum_s K_s^T X (O K)_s
$$
and pairs this output with the opposite array. Here $K$ is the gauged ket and $O$ is the identity, centered site operator or spin insertion. Within this grid the program caches the physical matrix product for a charge block. Its key gives both charges and all bytes of the binary64 operator, and the gauged ket is fixed. Project all ordinary spokes. Expand a singleton by $e$ for vacuum and by the projected response for a response. For a spin subtract the ordinary action with that spoke replaced by $e$ times its inner product with the spin trace. This implements the corrected spin on either side. At least three other legs are projected for a special port. The omitted ordinary repair is bounded by $\tau(10^{-9})^{3/2}$ there.

For half $i$ set $M_i=\sum_q\|U\|_F\|V\|_F$. At fixed charges the product of the two seam norms is bounded by the product of the four factor norms, also for absolute inputs. A seam contracts at most 43 entries per product and sums at most five blocks. Errors including the successive norm-one projections, changes of basis and port conversions cost below $10^{-11}$ times the respective factor norms. The absolute-product bound on the raw center is $3(2.9)^2<26$ by Cauchy-Schwarz, using the ket norm and maximum absolute row and column sums of the symmetric physical operator. This bounds the sum of absolute masses over physical and charge blocks, since they partition the full sum with absolute entries. The spin and its correction together fit the same bound. The physical multiplication, two ket products and physical sum have lengths at most $16,43,43,16$. Including ket and operator conversion they cost less than $10^{-11}$ times this bound. The last inner product uses at most $12^2\,43^2$ entries and costs below $1.2\cdot10^{-10}$ times absolute-product mass. At most 1250 such scalar terms are added even with spin corrections. These bounds fit $2\cdot10^{-8}M_0M_1+10^{-17}$ per contraction, with room for measured norms and coefficient rounding.

For the final underflow check, $M_i<3\cdot10^{17}$ and the same upper bound holds for each half norm and discrepancy by the preceding factor bounds and five blocks. Thus the additive mass errors cost less than $10^{-99}$ in their product. Each seam array has norm below $10^{20}$ even allowing five products of factors of norm below $2\cdot10^8$, the port operations and disjoint charge blocks. A local additive error in the retained calculation can meet at most two such seam arrays, the two ket factors, one physical operator and the projections. A dot or matrix product propagates an input error by the other factor's norm. Using the absolute-product bounds above, even a factor $10^{60}$ covers propagation through the two seams, all physical and charge sums, the spin correction and doubling. There are fewer than $2^{60}$ operations per contraction, since there are at most 25 charge pairs, 1250 final terms, 100 retained label pairs and matrix dimensions at most 43 in each ket product. The absolute contributions from underflow thus fit well inside $10^{-17}$, including scalar products in the discrepancy allowance and the final coefficient sums.

Sum five internal derivatives including the central site, then the seam identity on each of the eight exterior wires. The centering term on each wire uses the same ordinary scalar. Sum absolute coefficient times each radius, including the repeated ordinary radius, then inflate by $1.00001$ and add $10^{-16}$. This accounts for all correlations without an independence hypothesis.

### Boundary debit

A connected order starts at a single cell and each new cell extends at most one side. Thus $W+H\le n+1$, so at most $(n+4)L$ translates are lost or touch the boundary of an $L$ by $L$ box. The checked gross sums, using $b^n(|t|+h)$ and the absolute continuation, are below $0.000080$ for the 24, $0.000002$ for the longer pairs and $0.000080$ for the 409. The signed members have at most $8,13,11$ cells respectively. Thus the sum of their boundary losses per cell is at most
$$
 [17(0.000080+0.000002)+15(0.000080)]/L=0.002594/L .
$$

## Two ends and the intervening strip

The `longer` calculation at \(g=1357/2000\) covers connected square-grid edge sets up to translation with minimum degree two, \(n\ge18\) occupied sites, rank \(e-n+1\ge2\) for \(e\) edges, and shorter side at most 15. For ordinary contraction \(w\), centered variation \(d\) and \(b=1000/999\), `ADD` bounds \(10^6\sum n b^{n-1}|w|\) on each sign and \(10^6\sum b^n|d|\) before deletion discounts. Extra terms are nonnegative.

### Ranges and orientations

For a \(p\times q\) box, counting links along nonempty rows and columns gives \(e\le2n-p-q\), hence \(n\ge p+q+1\). Caps are the first and last occupied sites in scan order, counted without empties.

| Columns \(W\) | Short side | Sizes | Caps and middle |
|---|---|---|---|
| 5, 6 | at most 5, or 6 respectively | 18 to 24 | movable cut, each length at most 12 |
| 5, 6 | same | from 25 | 12 each, nonempty middle |
| 7, 8, 9 | \(W\) | 18 to 21 | 9 each, exact middle size |
| 7, 8, 9 | \(W\) | from 22 | 11 each, arbitrary middle |
| 10, 12 | 10, or 11 through 12 respectively | from 18 | 9 each, arbitrary middle |
| 15 | 13 through 15 | from 18 | 8 each, arbitrary middle |

Place diagrams flush left. At \(W=5\) take physical widths at most five at any height, then physical heights at most five with widths at least six after a quarter turn. Require a hit in column zero in both cases. For each remaining band \([a,W]\) require hits at zero and at or beyond \(a-1\), and height at least \(a\). Count again for heights at least \(a+1\). The first placement covers width at most height. The second covers width greater than height after a quarter turn. Each is injective, with possible positive surplus.

Thus the size floor at \(W\ge7\) is \(\max(18,2K,2a+1)\) for cap length \(K\). Otherwise use actual size or 25. Expanding occupied sites by \(\{0,-1\}^2\) indexes incident unit squares. This adds at least one per row then one per expanded column, hence at least \(p+q+1\) extra squares. Use \(2a+1\) in wide bands and eight otherwise since \(pq\ge18\). Floors apply only to assigned diagrams.

### Prices and marks

Apply the local acyclic sweep bound. In either diagonal sweep a directed norm is the operator norm from inputs to outputs. Each sweep bounds a contraction by the product of directed norms for disjoint groups covering its sites, also with an internal variation or two exposed groups for a link mark. The choices are singletons, adjacent pairs, unit squares, a square with its unique attached site and six-site rectangular perimeters. Use actual masks including all interior links.

A quarter turn increments west, south, east, north cyclically and swaps sweeps up to reversing all arrows, which transposes a contraction. It preserves horizontal pair order and reverses vertical pair order. Site permutations for the square, attachment, horizontal and vertical rectangles are \(1230,12304,543210,210543\) with zero-based perimeter indices. Rectangle types interchange. Rotate ports likewise, exchanging ordered endpoints when north becomes west. Three successive maxima with the next rotation cover all four positions, including half-turned upper caps.

For vacuum, response and spin bounds \(v,r,z\), use \(C_{ij}=v_i r_j+r_i v_j+\sum J_{st}z_{is}z_{jt}\) on opposed ports. The checked \(J\)'s include the spin multiplicity. Absolute centers are below \(1/5\). Besides either sweep one may take the geometric mean of two complete bounds on the same quantity. This factors over products, with contact terms added before taking the mean. For two singletons minimize the resulting \(C\) with the direct centered link price. If chosen, that price already covers the whole link.

For each mode choose port factors \(c_i c_j\ge C_{ij}\). The five residual updates only propose potentials. In doubled log units the target is the sum of sweep exponents or twice one exponent. After the row maximum and upward averaging with the half turn, `narrow` checks every inequality. Rounding half-exponents up preserves feasibility and reversed ports have identical prices.

For each piece let \(A,D\) price the ordinary and internal marked terms. For each exposed wire minimize the port factor times the ordinary completion outside its group, giving \(U_e\). A singleton is always possible. On opposite pieces of ordinary prices \(A,B\) the optimizing groups are disjoint. Charge \(U_eU_f+AB/5\) times all other ordinary prices. Include \(A/10\) per exit in \(D\). For direct joins multiply aligned port prices. Otherwise add \(U_e^2/(2A)\) to \(D\), since squaring \(U_e/A-U_f/B\) gives \(U_eU_f\le BU_e^2/(2A)+AU_f^2/(2B)\). This includes bypass wires. For fixed keys and middle steps the admitted end choices form a Cartesian product. Thus sum fields before squaring. The inequality applies to the factored sums, including nonnegative surplus choices.

`fin_price` records east and north exits with absent targets separately from internal links. Larger port groups give hooks there. An attachment requires its fifth site. Filling the first free site with each possible disjoint tile gives the minimum ordinary product by induction. Forward and reverse costs at a tile give its outside completion. Log-zero tiles reserve contact unions. Elsewhere singletons can replace them at cost at most one. Their marked sentinel exceeds every accepted bill.

Multiply each combined group mark by its outside completion. For internal edges minimize the completed direct link against the completed two-port contact plus center times whole ordinary price. Minimize over partitions adding group marks and edge bills. Only the east or north source pays each seam. A pair sums its two outgoing bills and removes its shared seam once. Larger groups pay only outgoing intergroup seams. Group marks cover all intragroup edges. For a middle pair use the cheaper ordinary pair or singleton product in each sweep, the pair variation and each exposed singleton port times the opposite singleton. Splitting pays both incidences of the shared link.

### Bridge reductions

Load counts wires crossing a prefix cut. Loads one just before and after a site imply one input and one output, both bridges since each is the only edge across its cut. This holds also within a projected cap component. No selected edge goes to a different cap component, and the load includes all exits to future sites.

Use \(0.1\) ordinary and \(0.114\) site variation at such a singleton. Separating these sites at their bridges gives a tree since no bridge lies on a cycle. Root at the mark, or anywhere for an ordinary term. Each unmarked branch gives an invariant vector orthogonal to the vacuum by edge projection. Test against a unit vector for its sweep bound, inserting child vectors or covectors according to the arrows. The singleton thus acts on invariant vectors, also at a site mark between ordinary branches. A covering group or incident link mark retains its full original price.

An intertwiner vanishes between inequivalent irreducibles and is scalar between equivalent copies. Thus the doubled invariant basis consists of four matrix units on the two trivial copies and nine normalized identities between the three spin-one copies, exactly `V0` in `cycle_blocks`. Project off the unit vacuum whose scaled diagonal is the chart. For each ordered pair the code factors \((c^2-10^{-8})I-GG^*\) for the invariant compression \(G\) of the ordinary or site matrix with the corresponding bound \(c\) above. We justify the residual margin below.

### Geometry and shared end prices

Scan left to right, bottom to top. Before column \(x\) store vertical slots and an entering horizontal slot, with equal positive labels for processed connectivity. Consume the horizontal and current vertical inputs, merge their classes and choose east and north exits. Start a class at an occupied site without inputs. Exclude degree one, east at the last column and disappearance of the merged class. Every component of a proper prefix of a connected diagram must reach the frontier. Empty steps require no inputs. The first row must be occupied and thereafter some live slot must be consumed within \(W\) steps. This proves completeness of the delay loop. Scan backwards by a half turn.

At five and six columns relabel by first occurrence. Wider caps use three bits per slot. A new component opens east and north, forcing the next step to consume west. Thus start labels \(\lfloor(j+1)/2\rfloor\) at occupied indices \(j=1,\ldots,K\) are distinct and at most six. XOR with repeated labels and OR with shifts by one and two tests field equality at each low bit. Multiplying the spaced indicators by the XOR of the labels relabels without carries.

The mask word determines all edges. West consumes the preceding site's east. South consumes the oldest unmatched north because next-row targets occur in source order, with all earlier rows settled. Relative positions in each component follow. Component translations preserve every option since groups require connected edges. Queue order is columns \(x,\ldots,W-1,0,\ldots,x-1\) omitting inactive slots. Store these fields then zeros, with horizontal separate. Undo this permutation for aligned joins. It is common within pooled keys, so preserves sums of squares. Right padding embeds narrower words into wider scans. Cache hits check word equality. At length eleven reuse the geometric-mean entries from six columns, including their component prices, in nine columns. Pad the vertical queue by three zeros and retain the separate horizontal slot. The word, all component edges and the order of exposed slots are unchanged.

At five and six columns propagate processed site sets by union on joined slots. For disconnected ends the first live vertical slot selects one proper component since only one can rely solely on the horizontal slot. Its masks and the complementary masks give legal shorter words. Each component reaches the frontier, so no full empty row intervenes after its start. Remove leading empty rows and trailing empties. Slots restrict to queue subsequences. Multiply ordinary prices, use \(D_0A_1+A_0D_1\) and multiply each port by the other ordinary price. There is no linking edge. A one-site word opens east and north.

### Exact cuts at five and six

Try each legal lower delay. Match next columns by negation modulo \(W\), reverse vertical slots and fix the horizontal slot. Require identical occupancy and one class in the union of both slot partitions. This is equivalent to connectivity since all components meet the cut. Height is the lower complete rows plus delay wraps plus upper occupied height.

With \(K=12\) and \(18\le n\le24\) minimize load just after index \(j\in[n-K,K]\), earliest on ties. An earlier index \(i\) of no greater load disqualifies \(j\) unless \(n\ge K+i+1\). Reverse indices correspond to later cuts so only strictly smaller loads count. The load changes by outgoing minus incoming degree, so the mask word suffices. Empties preserve load. These two threshold maxima implement exactly the rule. Summed degree excess over two equals twice rank minus two. Clip at two and require at least two. Pool by state, last row, hits, excess and thresholds. The state fixes the last column. After admission drop thresholds and clip height at \(W+1\). For each Cartesian join minimize \(AA',DA',AD'\) and the aligned sum of \(UU'\) separately across complete modes.

### Middle recurrence

Fixed equal caps use geometric means and squared incidences. Track ordinary, variation and middle size times ordinary. A piece of size \(s\) prepended to \((X,Y,Z)\) gives \(b^s(AX,AY+DX,A(Z+sX))\). Take single-wire sites singly. Otherwise pair a site with its eastern neighbor if linked and still in the middle. An east link to the upper cap requires a final singleton. Take all others singly. If only the second pair member qualifies for bridge pricing the split alternative prices the same two-site step.

At five and six columns pool by state, height and hits. Track missing hits and height floor, decreasing on wraps to a minimum of zero. Test upper height and reversed hits at termination. Let \(T\) terminate, \(E\) take the final east exception then terminate and \(P,Q\) prepend singles and pairs. Allow every legal leading delay per step or termination. The checked \(V\ge T+E+PV+QV\) dominates every finite length sum by positive induction, hence its limit. Use \(E+PV+QV\) for nonempty middles. After joining the lower cap add \(2K\) times ordinary to the moment and divide by \(b\). Multiply both results by \(b^{2K}\).

### Projected frontiers from seven through fifteen

For `gap` insert the horizontal slot before column \(x\). Choose the leftmost largest gap between successive occupied positions. Split there if no component crosses, otherwise merge all. One bit has no split. In `nxt` replace positions \(x,x+1\) by north and east. The merged class comprises outputs and survivors of consumed classes. Reject its disappearance at an occupied step, then reproject. On wrap shift left one bit for the empty horizontal slot. This only merges connectivity and never removes a wire. A projected class cannot disappear while a true constituent must continue.

Reverse terminal bits, shifting left once on a whole row since its first bit was empty. Match opposite next columns modulo \(W\). Two splits at one gap cannot connect. Reject both split only at unique maximum gaps since reversal may change a tie. Keys include height and hits at \(0,\ \ge a-1,\ W-1,\ \le W-a\). The first two supply lower contacts, the last two upper after reversal. Remove supplied flags from each request, including both sites of a pair. Admission depends only on pooled keys and middle steps.

For \(K=9,N=22-2K\), at level \(l\) admit terminals of height exactly \(l\). For \(t=0,\ldots,N-1\) remaining sites, empty steps preserve \(t\), singles use \(t-1\), final east exits require \(t=1\), pairs use \(t-2\) two columns ahead. Keep ordinary and variation only with final size \(2K+t\). Sweep backwards. Wraps use level \(l-1\), initially zero. Only the first partial suffix row may be empty, so \(K+t+1\le K+N\) levels suffice. Add \(h-1+[x=0]\) completed lower rows for cap height \(h\) and count both height floors.

In the arbitrary-middle computation a live wire forces its target to be occupied in the future, whether by a middle site or by the final cap. At column \(i\) a vertical wire to the left of the cut's horizontal slot has its column unchanged. To its right the column equals the bit index minus one. The horizontal target has column \(i\). Thus column zero is forced by bit \([i=0]\). A column at least \(a-1\) is forced by any bit with index at least \(a-[i\ge a-1]\). For each general suffix erase those requests before computing its price. The transfer computes only the remaining requests and copies each result to the corresponding unshortened indices. On every true drawing each erased request is guaranteed, including at a row wrap. This defines a positive transfer that still covers all the required drawings. The comparison test uses that same transfer.

For arbitrary middles level one admits all terminal heights. Keep general and termination-only suffix vectors. Both allow termination and empty steps. General suffixes also take singles with a general successor, final east exits with a termination-only successor and pairs with the general successor two columns ahead. Pairs cannot start at the last column. A supersolution of this backward row bounds every finite number of wraps by induction. Recompute starting columns from it. Higher levels require terminal height at least \(l\), using \(l-1\) on wrapping. For each floor \(g=a,a+1\) use level \(\max(1,g-h+1-[x=0])\). Convert moments as above except at 15 columns.

At 15 columns let \(c=200\). For each cap or middle piece of size \(s\) having prices \(A,D\) after adding the squared incidence allowances, use the single positive price
\[
    A(1+t/4)^4,\qquad t=(D/A+s/4)/c.
\]
The tilt \(b^s\) is unchanged. On a path of total size \(n\), write \(T=\sum t\). The product of the extra factors dominates \((1+T/4)^4\) by expansion with nonnegative terms. Differentiation gives the maximum \(27/64\) of \(T/(1+T/4)^4\) at \(T=4/3\). Hence the scalar sum times \(27c/64\) covers the full marked sum since \(\sum D/A\le cT\). Multiplying it instead by \(4\cdot27c/(64b)\) covers \(n/b\) times the ordinary weight. The argument applies after pooling since each product still uses independent choices on its two ends. The scalar comparison test uses the same guard and positive induction as the vector test.

### Arithmetic

Assume round-to-nearest binary64 with \(u=2^{-53}\), usual absolute-product bounds, relative power errors below \(10^{-13}\) and bridge matrix norms accurate within \(10^{-11}\) absolutely. For clarity, the bridge norms are Frobenius norms. For inputs of norm below 5 with at most \(43^2\) entries, the ordinary sum-of-squares error bound followed by one square root is less than \(10^{-11}\) in absolute norm, so the latter accuracy follows from the basic model. The scalar power condition applies to the small integer powers used in the charges. Trial vectors can be arbitrary. The final tests use their stored values as exact inputs.

Corner entries before scaling have error below \(2^{-170}\). Scaling by at most 256 costs at most \(10u\) relatively. Measured raw norms are below 2 and 4 in dimension at most 43. Thus the Frobenius norm error is below \(10^{-12}\), likewise for the vacuum projection and invariant basis. A matrix product costs at most \(\gamma_{43}\|A\|_F\|B\|_F\) in Frobenius error, with \(\gamma_j=ju/(1-ju)\). Hence the four products and inputs perturb \(G\) by less than \(10^{-9}\). The factor norm below one and residual below \(10^{-11}\) bound the negative part of the computed difference by \(10^{-10}\), including Gram products and subtraction. At norm below 4.1 the exact Gram matrix changes by less than \(8.3\cdot10^{-9}\). Thus the \(10^{-8}\) margin proves all three bridge bounds.

Thirteen integer square roots at 90 fractional bits bracket \(2^{1/8192}\). Floor and ceiling products enclose its powers. The first lower grid entry reaching the normalized input gives an upper log. `nucost` rounds half-exponents up, uses the ceiling of the upper mantissa at 60 bits and multiplies by \(1+10^{-13}\) to cover conversion. Use the enlarged prices even in denominators since the squared-incidence inequality permits any ordinary upper bound.

Input numerators have at most 63 bits over \(2^{60}\). Contacts add at most five products at scale \(2^{180}\). Thus logs and 12-site sums fit within the \(2^{26}\) sentinel in magnitude. Five residual updates fit 64 bits even tripling the bound each time. Mask words use 48 bits, component sets 12, packed frontiers at most 48 and position indices below 180. Tags and path multiplicities below \((8\cdot10^6)^2\) fit signed 64 bits.

In a partition a first site starts at most seven larger groups, one square, two rectangles, its square attachment and three attachments with extra site first. Per exposed direction at most 13 larger groups occur, two squares, five rectangles and six extra-site attachments. Including contact reservations gives at most \(3+7+7\cdot3\cdot14+2\cdot13=330\) starts. Layer zero has one state per end. Later at most \(2^{10}\) states per end have the next bit clear and as many set. Thus \(6000\cdot1024\cdot331<2^{31}\) bounds cumulative transitions. Keys are below \(6000\cdot2^{12}\). The artificial marked cost \(2^{60}\) exceeds accepted bills below \(2^{55}\).

The minimum ordinary input numerators for sizes \(1,2,4,5,6\) are respectively 224899570795980064, 24862371402153957, 140239272148992, 16799764578304 and 945698111488. In particular prices exceed \(2^{-10}\) per site multiplicatively, also after bridge substitution. Every nonzero elementary `nucost` is between \(2^{-128}\) and \(2^{129}\) by the log guard. Ordinary completions are at most two. Hence even a hook multiplied by all other component factors exceeds \(2^{-250}\) when positive. Squaring, dividing by an ordinary value, and summing the indicated end counts stay in normal range. The same holds for component marks using the positive site bounds. In the exact-frontier check positive candidate entries exceed \(10^{-110}\), and positive arc coefficients exceed \(10^{-38}\). For projected rows each occupied coefficient exceeds \(0.01\) and positive incoming entries exceed \(10^{-190}\). A row uses at most 15 occupied steps along a product path. End fields exceed \(10^{-40}\) ordinary and \(10^{-80}\) marked. Even the final dots remain normal. The finite branch has at most three middle sites.

The only price subtraction removes the shared seam \(s\) once. Across 196 directional pair entries the largest ratio of direct link to internal mark is \(5399/2799<2\) at masks \(13,5\), axis 0, sweep 1. Doubling shifts the upper log by exactly 8192. Rotation maxima preserve that inequality, and both prices have the same outside cost in every mode. Thus \(s\le2t\) for retained pair mark \(t\). With other outgoing sum \(r\), the bill operands have absolute sum \(r+2s\le r+4t\le4(r+t)\). Allow factor five including rounding. Taking a minimum preserves common relative bounds. A local piece needs fewer than 10,000 roundings along any product path, including the small contact sums. A pooled bin has fewer than eight million inputs. Squaring a pooled field and dividing by another propagates a relative bound \(\delta\) by at most \((1+\delta)^2/(1-\delta)-1\) on the upper side and the corresponding lower bound. For the scalar end inflation, the relative sensitivity to \(A,D\) is bounded by three and four respectively. Indeed the two logarithmic derivatives are \(1-4r,4r\) with \(r=(D/A)/(4c+D/A+s/4)\) between zero and one. Thus allowing sixteen eight-million-term bins for the inflated cap and two more for terminal summation is sufficient, still below the 200 million allowance below. The checked \(t/4<10^4\) keeps the fourth power in range. Each exact-frontier map has fewer than eight million entries, and the terminal compatibility sum has at most 877 partitions of seven slots for a fixed state. In a projected row each source has at most 20 continuations per column. Allow three eight-million-term bins per terminal field, tripled for the squared ratio, plus four eight-million-term maps. Even 200 million accumulated roundings with the piece errors and small powers give less than \(5\cdot10^{-8}\) relative error in one supersolution test. It is smaller than the respective guards \(10^{-7}\) and \(2\cdot10^{-7}\). Therefore acceptance implies the exact positive inequalities on the given binary64 candidates.

In the direct finite join, each lower bucket has at most \(6\cdot877\cdot96\) upper buckets from delays, partitions and at most \(8\cdot4\cdot3\) height, hit and excess choices. For each total size there are at most seven splits, each with fewer than eight million lower buckets. Thus fewer than three billion additions accumulate the batches of 10,000 dot terms, costing less than \(4\cdot10^{-7}\) relatively. Other exact joins use one checked right side and a lower dot. The projected output needs at most 14 further row evaluations, including lower dots with fewer than eight million terms per level. These errors are covered by the final factors \(1.000001\) through width six and \(1.00001\) thereafter. Taking the next integer after scaling gives upper rational amounts with seven and five fractional digits respectively in millionths. Further accounting uses rational arithmetic.

## Widths 16 through 25 with height at least 16

Use this estimate once, in the original orientation. The estimate covers all sizes in this range of horizontal widths. There is no upper bound on height. Place the leftmost column at zero and the bottom row at zero in a strip of 25 columns, allowing extra placements and disconnected drawings in the bound. There must be an eastward crossing of the cut after column 0 and one after column 14, since the diagram is connected and reaches column 15. The two crossings can occur on different rows. Also each interior row has a run with both south and north incidence. Follow a path from bottom to top and take its last entry from below before the first exit above that row. The intervening sites form the required run, possibly a singleton. These tests are necessary regardless of additional bonds.

Use \(t=51/50\) per site. Scan each horizontal run from left to right and charge disjoint pairs, with a possible final singleton. The ordinary price is the geometric mean of the two sweep caps, using the better of the pair and independent costs in each sweep. Round up after applying the tilt, on the \(2^{-18}\) grid via `rate`. Use the larger price over a vertical flip. Scan the two halves of the box separately from their outer row towards the join. A pair with both outgoing vertical wires may issue a tag on the right column with the number (0, 1 or 2) of other external edges of the pair. A pair already used in a square cannot issue a tag. On meeting an aligned pair with both incoming wires and at most three exterior edges on the square, consume the tag and merge the pairs. An isolated square cannot occur on the physical side. In that case charge zero. Otherwise `factors` takes the maximum over all possible older pair masks consistent with the tag and both sweep directions of the tilted square price divided by the two rounded pair prices, rounded up to a multiple of \(10^{-5}\). All 31 keys have factors at most one. The selected squares are disjoint. The row states are absence, presence without a tag, and presence with each of the three possible tags.

There is one improvement for a row with exactly one incoming and one outgoing wire. Each such crossing is a bridge since it is alone on its cut. The row consists of a single horizontal path between them. A separate finite run without vertical incidence would have a leaf. Every vertex along this path has degree two and both its edges are bridges. Apply the scalar bridge estimates above, with cost 0.1 per vertex before the tilt and 0.102 after it. These rows never need to issue or receive an aligned-square discount. When a bridge is cut, every unmarked piece attached by one leg yields an invariant vector orthogonal to the vacuum. Contract from the leaves of the tree of pieces towards the mark, or towards any root for the ordinary contraction. A special vertex off the mark transmits only this scalar sector. At the mark itself retain the indicated port and the physical orientation of the marked blocks. This also handles a marked link between two special sites, at cost 0.013 in place of two factors 0.1.

For the marked sum `row_ports` assigns nonnegative allowances to 440 exposed ports of 158 possible blocks, including special vertices with internal price 0.114. Use the internal price divided by the unmarked price, plus the sum of these allowances. The code bounds this by 19.5 times block size, using exact comparisons. For each of 24,592 directed contacts the two allowances cover the normalized link cost, by the product estimate or by insulating the link with separate remaining sites in the two blocks. The two-special case needs a total of 1.3. Thus all choices of mark together cost at most \(19.5n\) times the ordinary product at size \(n\). The partition depends only on the drawing. Symmetrizing and rounding the ordinary comparison upwards preserves this estimate.

### Row transfer and tag errors

In `bands`, the bottom transition starts in a separate idle state. Its first occupied cell must emit north, by minimum degree and the lack of south or west incidences. Each nonempty bottom row occurs once. The inner row operator is \(K-N+S\). The first term admits all local masks, the second those with no through run. It resets the record of south and north contacts at each horizontal break and rejects contact with both sides in the same run. The correction \(S\) removes the previous single-wire path price by alternating pending and paired statuses, then adds its bridge price, also allowing the one-site path. Its end states in the horizontal direction are 0 and 1. Both other operators start and end at 0.

Let \(C\) be the nonnegative row matrix on the \(2^{25}\) untagged vertical masks from the same rule with no square discounts. The through condition kills the empty state. The flip maxima make \(C\) symmetric. For each word of length four in \(K,N,S\), `tr4` contracts four vertical bits in cyclic order at each column, trying both first bits and requiring the fourth output to match, with the indicated horizontal end conditions. Rotation of the word leaves its trace unchanged. Summing these products with the sign of the number of \(N\)'s gives \(\mathrm{tr}(C^4)\). A second sum uses absolute local terms. The guarded trace test gives \(\|C\|_2\le\mathrm{tr}(C^4)^{1/4}<0.818\).

At each occupied column transform the four tag coordinates with the lower right block \(H\) of `U`. Its inverse is the corresponding block of `W` before rounding. For any \(\beta\in[0,1]^4\),
\[
 \|H^{-T}\beta\|^2=(5\beta_0/6)^2+\sum_{j=1}^3(4\beta_j-2\beta_0)^2/49\le 48/49
\]
by testing the corners. Keep the identity on absence. For a fixed untagged future the pair locations are independent of the tags. Whether a pair at right endpoint \(i\) receives a discount and whether it then issues a new tag depend only on the incoming tag there and the untagged row. Thus the entire future discount factors over input positions into vectors \(\beta\) as above, including for inconsistent initial tags. By Cauchy the effect of a transformed signed error for each mask is bounded by its Euclidean norm on that mask. The two flag bits at positions 0 and 14 record the union of horizontal crossings so far. They do not affect the physical transitions. For a fixed untagged future each initial flag pair has exactly one output flag pair. Summing over the initial flags costs at most two by Cauchy. Consequently an error of norm \(e\) after transformation contributes at most \(2e(0.818)^j\) after \(j\) more rows, in the Euclidean norm over masks of the sum of absolute errors over flags. This follows by domination by \(C^j\) after taking out the discount factors. The accumulated error obeys `newerr = .818*err + 2*e`. The first checked update includes the bottom row.

At heights 16 through 26 join halves of sizes \(\lfloor h/2\rfloor,\lceil h/2\rceil\) on equal vertical masks with the flags jointly covering both cuts. For half size eight include only the equal join, then both joins for each larger half up to thirteen. If the two signed trials after summing flags and projecting tags have norms at most \(p,g\) and errors \(E,J\) in the preceding stronger norm, the exact nonnegative flag-summed norms are at most \(p+E,g+J\). Expanding about the exact placements bounds the join error by \(Eg+Jp+3EJ\). For height at least 27 use two thirteen-row halves, omit flag requirements and bound the intervening one or more rows by \(C\), for at most \(0.818(p+E)^2/0.182\). No square discount need cross a join. The final test bounds the tilted sum by \(67\cdot10^{-9}\). The comparison in the accounts uses \(h+w+1\ge33\) and the size peak for this tilt.

### Arithmetic for the row residuals

All candidate array entries in a completed update are treated as exact binary64 numbers. The factorization routine supplies a proposal. For arithmetic in the check assume ordinary binary64 round-to-nearest and the dot-product absolute-error model in the introduction, with unit roundoff u=2⁻⁵³ and the usual γ_n = nu/(1−nu). Each dot error is bounded by γ_n times the sum of absolute products. Standard multiply-add or fused multiply-add within the same bound is sufficient. Assume finite operations, ordinary square roots and gradual underflow. The additions to the radii below cover underflow. There is no assertion about an arbitrary BLAS with a weaker error model.

* Trace. Each trace term has depth at most 25 × 4 dots of length ≤20, plus one addition per column, local price conversion and the outer orbit sum. The K and N entries on untagged inputs are dyadic. The only inexact S constants are 0.102 and its difference from the unscaled one-wire price with tilt, whose magnitude exceeds 0.09. A bound of 10u times each local absolute entry suffices. Thus 10⁻¹⁰ times the computed absolute sum, plus 10⁻²⁵, covers all errors including its own rounding. There is a further 10⁻⁸ gap to the norm test.
* Right factors. For every proposed core except the first, flatten the core along the left bond. The checked Frobenius error in its row Gram matrix is below 10⁻⁹. Rows have at most 520 entries and there are at most 52 rows. Even using γ_520 times the squared Frobenius norm, the true error is below 2 × 10⁻⁹. Consequently any suffix of the trial has operator norm ≤1.0000001. This applies also to the previous trial used as input.
* Norm of an update defect. Use four tensor trains X, the K, −N and S images of the previous trial and the negative proposed trial. Put signs only at column zero. For every unordered pair propagate a prefix matrix A from scalar one by summing X_sᵀ A Y_s over physical symbols s. The helper `pack` lists the nonzero columns of each computed matrix separately for each symbol. The helper `gram` evaluates exactly these submatrices and adds them back at the listed indices. An omitted output entry for this symbol is zero because its left or right input column is zero. This does not shorten either dot or change the error model. The same rule applies separately to the absolute-product estimates. At the end sum the scalars, doubling off-diagonal pairs. This is the squared Euclidean norm of the defect, including flags. At each step bound the fresh local error with A held equal to its calculated value. Pair that error with the **exact** suffix contraction and sum. This telescopes the exact and computed contractions, so errors in A do not get charged twice.
* Local matrix entries. Use the nonnegative arrays bg computed with absolute inputs and absolute gauge coefficients before cancellation. They estimate the corresponding mathematical absolute-product majorants. Each tag penalty is one rounded quotient of integers ≤100000, and each raw row coefficient has error ≤10u times its absolute value. A transformed coefficient sums at most eight nonzero products since the inverse has at most two nonzeros in one column and U has at most four in one row. At most ten inputs are contracted in fields. Even allowing one rounding for each addition and each multiplication, 55u times the majorant covers a formed entry. In the initial update the input itself is the transformed bottom row with no cancellation, raising this to 95u. These bounds allow the individual represented values of U and W to round. In a prefix update the two dots have lengths equal to the two dimensions of A. At most ten symbols are added. The product of the two input-entry errors adds less than u times the absolute product bound. Thus the Frobenius error is bounded by the computed t multiplied by (sum of the two dimensions + 10 + 120, or + 200 at initialization) times 1.12 × 10⁻¹⁶, with the final inflation below. The bnd calculations use abs(x)+10⁻¹² bg to majorize local absolute values.
* Suffix contraction. If suffix matrices R and T have uncontracted bond indices as rows, ||RTᵀ||_F ≤ sqrt(||RRᵀ||_F ||TTᵀ||_F) by Cauchy on the two column Grams. During initialization form each self Gram with nonnegative entries dominating absolute values. For a trial suffix its self Gram has Frobenius norm at most sqrt(rank) times 1.0000001². For an operator applied to the previous trial, summing over the input trial index costs its operator norm squared, by the bound on right factors. The squared Frobenius norm of the operator suffix, including its uncontracted horizontal indices, is the trace of the nonnegative self Gram in bounds. This bounds the Frobenius norm of the image self Gram up to 1.0000001². These are precisely the respective square-root factors in bnd. All positive norm estimates have relative rounding well below 10⁻⁵. Even an unstructured sum in the largest local norm has fewer than 3 million terms. Other positive contractions have at most 25 rounds of two dots and the symbol sum. The final 1.0001 inflation covers those estimates, the right-factor corrections and summing the radii. The ten signed scalars use a further 3 × 10⁻¹⁵ of their absolute sum.
* Terminal dots. Summing tags is matrix L of norm one. Each of two flags gives either an all-ones matrix or one with upper left entry zero. Each has norm at most two. Let R be the product of both first-core Frobenius norms. Exact prefix norms are at most 4.00001 R by right isometry. Suffix environments have Frobenius norm ≤4.00001 sqrt(52). Inductively computed prefixes have norm ≤5 R apart from underflow. Each update including L and flag summation uses fewer than 300 roundings per product path, counting two dots of length ≤52 and the five-symbol projections. L has nonnegative entries with cancellation ratio ≤3 in their construction. Each later core has Frobenius norm ≤1.00001 sqrt(52). Thus each fresh error has Frobenius norm ≤300u × 2 × 1.0001 × 52 × 5 R < 2 × 10⁻¹¹ R. This also holds for the initial cores with factor R directly. Propagation to any intermediate cut costs ≤4.00001 by right isometry and the remaining flags. The sum paired with terminal suffix environments is below 10⁻⁶ R. The code adds this amount.
* Underflow costs less than 10⁻³⁰⁰ per operation. Positive Gram propagation costs at most 500² per step using the checked input norms or operator tensors of size ≤10⁴ and entries ≤4. Even allowing 10¹³ operations and extra factors 10²⁰, the result after 25 steps is below 10⁻¹²⁰ before a square root, 10⁻⁶⁰ afterwards. The cyclic trace uses four length-20 dots with entries ≤1 then adds two values per column. The same argument applies with factor 2 × 20⁴. The 10⁻⁴⁰ defect reserve and 10⁻²⁰ final reserve suffice. The 1.00001 final multiplier covers scalar recurrences and summing the joins including nonnegative error allowances.

## Widths from 26 to infinity

We work on the physical horizontal axis. Fix an exact width \(m\ge26\). Its actual assignments have height at least 16. Set \(B=2^{28}, t_0=1007/1000,c=0.9964\). The product \(A(P)\) uses one factor \(W_u/(B t_0)\) per occupied mask \(u\), one factor \(H_{uv}/B\) or \(V_{uv}/B\) per horizontal or vertical occupied edge, and the applicable face and rectangle factors divided by \(B\) wholly inside each of the fragments specified below. Use the initial decoded strip table here. The symbol `W` is later reused for the ket. Direction bits in a mask run from west to north in the order given above. The correction keys record pairs of masks in two consecutive rows along a run. A lower mask is represented by zero when the vertical bond is absent. In a three-column correction this can happen only at its middle, and both possible underlying masks 5 and 7 are checked.

### Ordinary and marked estimates for the same product

Use the four- or six-site perimeter as a forced block for each correction. If a rectangle contains a corrected square, use the rectangle once with the square factor included. Distinct maximal corrected blocks cannot overlap in a connected diagram of this size. Each of two intersecting nonnested perimeters needs at least two links across the boundary of the other because it is a cycle with vertices inside and outside. The code checks one or two exposed ports on each perimeter. This uses every port of either, so the union would be an entire connected component on at most eleven cells. If all vertices of a smaller perimeter lie in a rectangle, it is one of the contained squares. The fragments are disjoint.

For a forced group \(i\) use normalization \(G_i\) equal to its unit-fugacity sites, internal edge factors, corrections, and all actual exterior edge factors. A link between two forced groups will have its factor twice, which only decreases the product. The program tests ordinary prices even with minima over compatible external masks. For a remaining singleton use its unit-fugacity site normalization. For a matched edge \(uv\) use the two site normalizations times the edge factor to power \(k=\max(\deg u,\deg v)\) using the full degrees. `check_prices` gives an ordinary bound \(c^{|i|}G_i\) on each block by testing the product of the two directional caps against the square of this number. It checks all 11 site, 98 oriented pair and 92 forced-mask cases.

On edges between remaining vertices give edge \(uv\) matching probability \(1/k\). The sum at each vertex is at most one. Multiply the edge weights by 12, add dummy vertices to balance the two sides of the bipartition, then add edges to fill the equal total deficits, permitting parallel edges. The 12-regular bipartite multigraph decomposes into twelve perfect matchings by Hall's theorem and induction. Remove the added edges. This realizes the stated marginals, with no independence required. Hence the geometric mean of \(\prod_i G_i\) over matchings is at most \(A(P)\).

`mixed_bound` checks internal derivative and port allowances with exact integer square roots and rational comparisons. Numerators round up, denominators down. The positive denominators used for singles and pairs are no larger than their \(G_i\), as checked by `scales`. For a forced block, use all minimum exterior factors, except that at a marked contact one can use the actual opposite mask there. The code tries the port formula from the connection identity, with each term charged in absolute value, or a direct marked pair with any displaced partners paid for. This checks all 34,023 oriented combinations. Let \(v_i\) bound a block's normalized internal derivative plus its port allowances. Additional nonnegative incidence allowances \(q(u,d)\) are tested so that
\[
 v_i\le 14.5|i|\quad\text{for forced blocks},\qquad
 v_u+\sum_d q(u,d)\le14.5,\qquad
 v_{uv}\le v_u+v_v+k(q(u,d)+q(v,d^*)).
\]
The matching probability cancels \(k\) and each incidence is spent at most once. Thus the arithmetic mean of \(\sum_i v_i\) is at most \(14.5n\). Every mark meets at most two blocks of size at most six. Pay the \(c\) improvement on all untouched groups. For each matching the full derivative is bounded by \(c^{n-12}(\prod_iG_i)\sum_i v_i\). Taking geometric means and bounding the last geometric mean by the arithmetic mean yields
\[
 |w(P)|\le c^n A(P),\qquad |d(P)|\le14.5n\,c^{n-12}A(P).
\]

### How the strip transfer counts graphs

Write \(m=p+7d+r\) with an opening \(p\) chosen from 3, 4, 6, 8 and terminal \(r=6\) or 7. `unrestricted` tests that a choice exists for each required width. For widths 26 through 32 one can use \((p,d,r)=(6,2,6),(6,2,7),(8,2,6),(8,2,7),(3,3,6),(4,3,6),(4,3,7)\), respectively. Increasing \(d\) covers the remaining widths. Align the leftmost occupied column at zero. Take the connected component of the occupied links inside the opening that contains the lowest vertex of the first column. Translate its bottom row to zero. This fixes the translation once. The component touches the first column and must send at least one edge east. For subsequent visits divide these same columns into seven-column strips aligned at the right of the opening, padding on the left. No internal edge of the opening connects this initial component to its remainder. Use strips of width seven after the opening, except for the final \(r\) columns. Fragments are components inside these strips. Every physical link crossing between fragments is still charged.

When a fragment is processed it pays a gauge for each outward pending edge. At receipt the next fragment pays the actual edge factor divided by the gauge already paid. These gauges telescope. `limits` uses the west and east prices multiplied by 0.746 and 0.935, rounded up on a \(2^{-58}\) grid. On a prescribed row the known target within the strip can be absent from the current fragment, or present with its specified incoming link. Omitting the target leaves its prescribed link pending. In a free row an exterior incidence is an emission. The distinguished target must be consumed.

`frontier` scans each fragment left to right and bottom to top. Choose the two outgoing bits, with exterior bits at the strip sides as allowed in the relevant mode. Interior west and south inputs come from earlier outputs. Reject degree one, disallow an empty first row, and track the equivalence classes of pending wires joined in the portion already visited. One component disappearing while another remains is impossible on a proper scan of a connected fragment. When no wires remain after an occupied step, finish the current row with empty positions and return to the root. The empty starting row cannot be repeated. Begin the fragment at its first occupied row. Extra disconnected scans admitted by the following relaxation have nonnegative weights.

If the number of active wires exceeds the chosen threshold, join classes with overlapping or adjacent spans in cut order. The running last occurrence of each old label ensures that no class is split. An old class with an actual future connection cannot disappear prematurely under these merges. The other compression independently retains only some exact lower vertex masks. A forgotten mask still has a south incidence. Pay its north gauge when it is first emitted, and on receipt maximize the quotient of the vertical factor by that gauge over all possible emitters. Erase the lookback for unknown masks. This can only suppress discounts. The horizontal predecessor and the longest useful suffix of the last two-row words are remembered until the end of a horizontal run. A completed key applies its discount including both lengths if applicable. All multiplications forming the positive coefficients are rounded up on the \(2^{-58}\) grid before conversion to binary64. These operations majorize the product \(t_0^n A(P)\). Bit fields are disjoint, with 33 vertical bits, 3 west bits, 8 prefix bits and at most 20 connectivity bits. Destination membership is checked explicitly. The size of every cyclic state set is checked to be below \(2^{30}\) so the indices fit the native signed indexing type. For a nonterminal east output and an opening left contact, the program checks that all false flags precede all true flags. Slices at this checked boundary give the same two sets of arcs.

For an unrestricted visit select a lowest pending target among the two sides of the chosen strip, giving priority to the west target on a tie. Prefix rows below it allow only free emissions. The forward row sums bound every such prefix. The distinguished row has one or both prescribed incidences, tested using the actual source masks. Consume the west one if present, otherwise the east one. When both are prescribed and both target vertices are in the fragment, both must be consumed. `full` allows a second prescribed incidence to be deferred only when its target site is empty in this fragment. In rows above, the backward comparison takes the maximum over free and prescribed choices after summing the row, with a maximum over eligible preceding masks at a prescribed site. Thus a single tested `entry` below one bounds every unrestricted continuation step. The forward and backward root values apply to a completed fragment or an empty prefix or suffix. They are held fixed, while all nonroot entries must dominate one more row. Iteration and least squares supply proposals only. Induction on the number of rows then bounds any finite height.

Keep the rightmost strip reached by a processed vertex or pending target. If it has inputs, process it first, starting with its lowest pending target. Until the next advance it has no prescribed edge from the east. Use \(k=1,2\) for one or at least two west inputs. If \(k=1\), allow only free rows above. Otherwise permit further prescribed west inputs. Three channels count the number of east outputs up to saturation at two. `fresh` bounds the sum for each resulting \(q=0,1,2\), combining the counts below, in and above the distinguished row. The opening uses the corresponding output count and a flag for left contact. At the terminal forbid east emissions and require a touch of the final column. A contact flag records success anywhere in the fragment. Upon a miss restore the multiple-input budget, even on a single-input visit. Both tested terminal costs with this fallback are at most that budget. The next guaranteed visit can therefore use its tighter checked value. After success an unrestricted visit is allowed, padding to seven columns if needed.

Denote the two rows of `fresh` by \(B_{kq}\), divided by \(2^{58}\). Initialize \(h_{0,k}\) with the appropriate terminal bound. For \(d>0\) use
\[
 a_k=B_{k1}h_{d-1,1}+B_{k2}h_{d-1,2},\quad
 Z_d=\max_k a_k/(1-B_{k0}),\qquad h_{d,k}=a_k+B_{k0} Z_d .
\]
All denominators are positive. A nonadvance can restore \(Z_d\), even if some earlier inputs remain. If no input into the rightmost strip remains, any step farther left costs at most one and any arrivals restore a price at most \(Z_d\). An advance creates exactly its east count of new pending inputs, truncated at two. This proves the bound by induction on remaining available vertices in a finite surrounding box, after normalizing by the outstanding gauges. A completed configuration with an unfulfilled obligation contributes zero. Nonnegative exhaustion removes the box. The same argument applies before the first terminal contact, with the tested fallback in place of \(Z_d\). It permits all returns to earlier strips.

For each width minimize the complete opening dot product against the two continuation values. `unrestricted` rounds up on a \(2^{-160}\) grid. The worst continuation contracts every seven extra columns by at most
\(\max_k (B_{k1}+B_{k2})/(1-B_{k0})\)
in the exact recurrence. This number is strictly below one. For each of the last seven widths bound its remaining progression by the geometric series using the sum of opening charges times the larger continuation bound. Each choice is a complete estimate for that progression. Two different stopping indices are checked. This covers all widths without a numerical truncation assumption.

### Rounding of the positive transfer

Use round-to-nearest binary64, \(u=2^{-53}\), and the usual absolute dot-product bound \(\gamma_k=ku/(1-ku)\) times the sum of absolute products. Products and sums here are nonnegative. An individual sweep uses fewer than 130 million arcs in all its columns combined. A path through the successive binned sums therefore has rounding depth below 130 million plus 200 operations even if every arc of a column contributes to one bin. Splitting a flag channel into two sets only adds one addition and uses disjoint incoming sets for the branch in question. A maximum preserves a common relative estimate. Converting each positive grid entry and multiplying the side factors costs at most a few roundings per column. Even four such sweeps have accumulated error below \(10^{-7}\). The vector tests use factor 1.0000002 and the reported bounds use 1.000001. The tested nonzero proposal entries exceed or equal \(10^{-25}\). Nonzero coefficients on the integer grid are at least \(2^{-58}\). At most eleven columns and two side multipliers occur in one row. The tests also reject a positive computed output at a zero proposal. There is no extrapolation error term to estimate since acceptance tests the unmodified output of a row multiplication on the final proposal. The iteration changes a separate copy. At the stopping test the proposal itself has not changed.

For \(t=t_0/c\), multiply the total tilted sum by \(M(b)/b\) for the ordinary charges and \(14.5M(b)/c^{12}\) for the gross marked charge, where \(M(z)=\max_{n\ge1} n(z/t)^n\). The ratio of consecutive terms gives the integer maximizer in `account`. Use \(M(b\lambda\phi^3)\eta^{43}/\phi^3\) instead of \(M(b)\) for the interior marked estimate. The exponent 43 follows from \(26+16+1\).
