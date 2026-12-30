> **Method reference.** Use the formulas and arguments cited by the [G20 calculation](../../README.md). Earlier dimensions, trial prices and diagnostic examples on this page supply no G20 charges. Use the G20 inputs, arithmetic bounds and corrections listed there.

# Bounds for the three cycle-rank-two graph families

Calculation for the Shastry–Sutherland upper endpoint at $g=1357/2000$. The inequalities are for exact locally canonical invariant tensors under SIMPLE.md. The rank-two programs are floating-point screens. Use the interval program and its exact state for the separate sparse-network class.

## Scope and placement weights

Let $E,n$ be the edge and vertex counts of a connected square-grid graph of minimum degree two. Cycle rank two means $n=E-1$ and $\sum_v(\deg v-2)=2$. Suppressing degree-two vertices gives the three classes.

- Two trivalent vertices form a theta graph with three paths between them, or a dumbbell with disjoint lobes and a bridge path.
- One degree-four vertex gives two cycles meeting at that vertex. Each cycle uses adjacent ports there. Opposite ports of a simple curve would leave the other two on opposite sides of it. The other cycle could not connect them without a further intersection.

Use $a=50/49$. Each translated shape covers a specified cell in exactly $n$ placements. Charge $n a^{n-1}|w|$ to both normalization sign allowances, and charge $a^n|d|$ per cell to the energy. The latter counts a translation class once. The prior computation pays through nine edges.

## First-order edge subtraction

Write $e$ for the vacuum vector and $Q=I-ee^\top$. The ordinary activity contracts $Q$ on each occupied edge and closes all remaining legs with $e$. Inclusion-exclusion gives this formula by taking the difference of $I$ and $ee^\top$. At a marked occupied edge the first-order difference is

$$
\sum_{\alpha,\beta}J_{\alpha\beta}\,T_u[S_\alpha] I T_v[S_\beta]
-b\,T_u I T_v-C_u T_v(e)-T_u(e)C_v.
$$

The last two terms differentiate the omitted-edge choice. They can contribute when the cut leaves ordinary exterior legs at a junction. They vanish when the ordinary endpoint has only one exterior $Q$ leg, because its one-leg contraction is the vacuum. All other occupied edges retain $Q$. The local first variation adds the centered physical insertion and the missing-side fields only on exterior sides. The invariant remainder of a graph extracts the scalar spin average when a mark is represented by three times its $z$-axis term. The fused adjacent mark in kernel.py uses all three axes, with a minus sign for the product of the two real representations of $iS^y$.

The ordinary path is a direct sum of radial products $X_s$ tensored with magnetic identities. The multiplicity dimensions after dropping the spin-zero vacuum are 12, 21 and 9. The first variation marks a single interior vertex or two consecutive interior vertices.

## Spatial path majorants

scalar.py enumerates all admissible words within blocks of $B=6$ transfers. It keeps displacement and both direction labels. It forbids intersections with vertices within the block and its predecessor. This condition holds for genuine simple paths. A simple loop that fits inside one block can return to the predecessor on its final edge, so the closed-path routine enumerates these loops separately. Removing intersection tests between longer blocks only adds words.

Let $L_r,J_r$ be the directional and spatial sums of spectral norms for the ordinary and differentiated products within a block of $r$ transfers. Let $H_2$ sum the norms of the centered two-transfer edge insertions alone. Positive spatial convolution and submultiplicativity give the block recurrence when $t>B$:

$$
U_t=L_B U_{t-B},\qquad
D_t=L_B D_{t-B}+J_B U_{t-B}+L_{B-1}H_2 U_{t-B-1}.
$$

The first two derivative terms charge marks inside the two pieces. The last charges the edge crossing their cut. It leaves the exact residual number of ordinary factors after removing those two transfers. The direct controls compare all self-avoiding words at several lengths through nine and catch deletion of the crossing mark in an exact unit example.

In spin block $s$, take $\lambda_s^B$ at least the largest row sum of $L_B$ after summing position and terminal direction. Choose $C_s$ at least the largest such row sum of $L_r/\lambda_s^r$ for $0\le r\le B$. The summed ordinary path norm from any fixed first direction is at most $C_s\lambda_s^t$. Set $m_s$ to a common row-sum upper cap for $J_r/(r\lambda_s^r)$ for $1\le r\le B$, and $h_s$ to a row-sum upper cap for $H_2$. For a mark in a block or at its cut, separately bound the unmarked prefix and suffix. The resulting differentiated cost is at most

$$
C_s^2\lambda_s^t t\left(m_s+\frac{h_s}{B\lambda_s^2}\right).
$$

A merged endpoint mark removes one transfer and admits at most three directions for the newly exposed leg. Multiply by the removal weights before summing the zeroth and first geometric moments. For rate $r=a\lambda_s$ and $t=t_0,t_0+2,\ldots$, the mean index is $t_0+2r^2/(1-r^2)$. The p3 interval caps are in the checked log.

## Theta graphs

Anchor at the lexicographically smaller junction and order its three paths by length and then direction word. The first two paths make a simple polygon. Choose their two junctions on each polygon up to translation and then extend the third arm. This visits each translation class exactly once. The independent short census gives 14 classes through nine edges. The added levels $E=10,\ldots,14$ give 6, 62, 60, 338 and 430 classes.

For a specified pair of shorter paths, fuse them into the two junction tensors. This leaves a bilinear form $Y_s$ on each spin block of the long arm. Fuse the short-arm and junction marks into $Y'_s$. Marks on the long path use the centered long-path product, or one shorter path with a merged junction. A direct short arm uses the full missing-half-edge formula. Pairing the residual matrix with the long transfer costs $\|Y_s\|_*\|X_s\|_2$. Restrict the first and last legs of the long arm by the short polygon before using the positive path majorant.

For a longer short-pair perimeter, multiply spin-specific path sums by the junction Frobenius constants. Their displacements must match. The two shorter arms exclude their two occupied ports on either end from the third. The direction-pair table enforces this restriction for ordinary and marked sums. Ties and intersections may be overcounted. The direct short mark has its own two-junction bound. For the far total-edge tail retain the matched displacement of the two shorter arms when their second length is at most 26. The long arm then has at most two candidate first directions. Above that second-length threshold allow all three arms to vary independently with 24 distinct ordered start-port choices. This drops conditions only in positive bounds.

## Dumbbells with one nonsquare lobe

Let $N,D,Z$ be a lobe's ordinary, differentiated and spin emissions on its connector. Let $c,h$ be its ordinary norm and derivative after the connector is closed. A bare leaf emits $e,u,z$. Set $U=N-ce,\ V=D-cu-he,\ W=Z-cz$. Replacing one endpoint of the bridge by a bare leaf and eliminating that leaf leaves the opposite lobe. The two cross terms and one bare/bare term subtract the product of the two disconnected lobes, as required by first-order inclusion-exclusion. Equivalently, in a wholly projected loop calculation the spin emission must subtract $w_{\rm cycle}z$ and the differentiated emission must subtract $w_{\rm cycle}u$, since $c=1+w_{\rm cycle}$.

The ordinary bridge uses spin zero. Interior marks use its scalar-path derivative. A marked bridge end uses the appropriate spin emission and the centered ordinary correction. A direct bridge uses the two spin emissions with the same centered correction. For long lobes, bound their radial linear emission map in Euclidean norm and use $\|X_s\|_F\le\sqrt{p_s}\|X_s\|_2$, where $p_s$ is the radial dimension. Use the spatial return table before the cutoff and a geometric tail after it. The two orientations of a long lobe are divided out. Fixing one bridge direction and bounding the total for every exit by the maximum, there are four directions and two representations by full reversal. Count the square/nonsquare, nonsquare/square and nonsquare/nonsquare products. The all-square family uses a separate check.

## Bowties

bowtie.py closes the two ports of a short lobe into the degree-four junction before estimating the second loop. Grouping virtual ket and bra indices avoids a full rank-four double-index array. The first variation uses the same two endpoint corrections as the theta contraction. The raw and fused checks include a square/rectangle example and catch the lost six-edge return if an open path filter is used.

For two long loops use the two partitions into adjacent-port pairs. Fix each loop's traversal by its departing port. Bound each radial transfer in Frobenius norm by $\sqrt{p_s(2s+1)}\|X_s\|_2$, including the interior and adjacent marked terms. The central Frobenius norm is checked without forming the double layer by expanding the two-vacuum projections in its squared norm. For each constituent with all four legs open, the full squared norm is $\operatorname{tr}((O G)^2)$ with $G$ the weighted-ket physical Gram matrix and $O$ the symmetric physical operator. A short/short tie can be charged twice. The estimates cover every required topology.

## Arbitrary networks with long suppressed arms

After suppressing degree-two vertices, write $j,k$ for the numbers of junctions and arms. The range is $\lceil 3j/2\rceil\le k\le2j$. A self-return uses the Frobenius norm of its path. For a nonloop arm absorb its operator into one endpoint. Repeated Cauchy–Schwarz on the other shared indices bounds the resulting contraction by the product of junction Frobenius norms. This argument also applies to the first variation, using the local, interior, or merged-endpoint norm as appropriate.

Explore from the lexicographically first junction using a fixed deterministic rule for available ports. The root has five possible incidence sets. Arrival at a new site allows at most four given its first port. Arrival at a known site fixes its junction by position. There are at most $\binom{k}{j-1}$ schedules for when new junctions are found. The constraints discarded along the exploration increase the bound. For a closing arc the set of possible old locations has at most $j$ positions. Sum its $j$ largest displacement cells before bounding the tail. An opening arc cannot return to its departure coordinate. The final sum is explicit in $j,k$ until a geometric remainder takes over.

For the seven-edge extension the one-leg operator norm of a trivalent tensor is below 1/4. A pair sharing one or two arms is contracted over all of them together. If the trivalent endpoint uses two shared arms, its unfolding is the transpose of the one-leg unfolding. This saves a factor $(1/4)/K$ compared with two separate Frobenius costs, where $K=19/20$ is the universal cap. Self-returns already present at the original endpoints retain their paid Frobenius cost. A mark can alter one junction or one arm. The saving applies if an ordinary eligible trivalent endpoint is available.

A trivalent vertex without an eligible nonloop neighbor sends three parallel arms to a degree-four vertex. The other possibility is an isolated two-junction theta, excluded by scope. Distinct such vertices require distinct degree-four neighbors. If trivalent vertices outnumber degree-four vertices by at least two, a usable trivalent vertex remains ordinary at a single mark. The number difference is $7j-4k$.

When $j=3,k=5$, two trivalent vertices are available unless one forms a triple bundle with the degree-four hub. In that exception the hub has one remaining arm. It reaches the other trivalent vertex, whose remaining two ports form a self-return. Anchor at the hub. There are four choices of its bridge direction and at most three incidences at each trivalent arrival. Follow the triple in fixed port order. This gives two opening arms and three closures whose target sites are each determined, so the single-cell spatial cap applies. The exact summation reports this contribution separately.
