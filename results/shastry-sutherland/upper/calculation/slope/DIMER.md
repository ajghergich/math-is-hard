# A dimer-only insertion on G20

For the upper comparison in [the question](https://lefttosolve.com/physics/p/shastry-sutherland-dimer-phase-boundary), use the same normalized tile product as the G20 energy calculation. Let D denote its expectation per spin of the dimer bonds alone. The [rational ledger](g20collect.log) gives

$$
                         D\le 111601/10^7.
$$

An [absolute version](audit.py) gives $D<0.0112$ without any signed placement rule. Both are conditional on the G20 local and transfer checks, the ordinary deletion inequalities below and the numerical assumptions in those checks. These are bounds for one state. No energy inequality at another coupling or ground-state assumption is required.

## State and prerequisites

Use the [G20 manifest](../ordinary/d20/g20/manifest.json), [chart](../allow/first-g20/state.json), [state construction and reciprocal gauges](../ordinary/d20/PROOF.md) and [tile prescription](../review/CONSTRUCTION.md#state) with the G20 input. The identifier is `25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780`. There are four spins per cell, $L=10^{12}$ cells on each tile side and two positive-direction dimers per cell. In [diagonal.py](diagonal.py) set the nearest-neighbor coefficient to zero **only in the observable**. The source, exact chart, attenuation, repair and physical state are fixed. No spatial rotation of the trial tensor is assumed.

For a connected graph P on n cells with minimum degree two, let w be its ordinary projected contraction. Assume the G20 plane sums of $n b^{n-1}\max(\pm w,0)$ over translation classes are at most $p=3/250$ and $m=1/500$ respectively, with $b=1/(1-m)=500/499$. The [finite deletion argument](../../test6785/repair/p3-review/REVIEW.md#normalization-energy-and-the-boundary) then bounds the ratio for deletion of a vertex between $1-m$ and $1+p$ in every subdomain. Its induction uses the ordinary partition only. The dimer mark can thus use exactly the same bounds, paying $b^n|d(P)|$ per cell for any translation class where d is its new marked contraction. There are at most $L^2$ fitting translates. No factor n is due on the marked sum since d already sums all marks.

Use the [finite expansion](../../sprint6785-20261229/candidate/README.md#why-the-diagrams-compute-the-energy) with the new coefficient. Write $e=\mathrm{vec}(\mathrm{diag}(s))$ and $Q=I-ee^T$. The ordered directions are W,S,E,N, the opposite of j is $j^*=j\mathbin{\mathrm{xor}}2$, and the spin indices on the four dimer ends are $(0,1,3,2)$. Let $z_j$ be the one-leg emission of that longitudinal spin, $m_j=3z_{j^*}$ and $c_j=z_j^Tm_j$. The on-site Hamiltonian vanishes. For an omitted side the response field is $u_{j^*}$, the spin field is $m_j$, and the scalar subtraction is $c_j$. At the other three sides of an open leaf sum these three terms. This is exactly the response equation in [Cavity](../../test6785/repair/lp3-review-delta/local_checker.py). The projected right side and the transfer $T-ee^T$ give $e^Tu_j=0$. The scalar component of the leaf equation vanishes since the spin field contracts to $c_j$. Thus dropping a leaf with its link installs the same omitted field, and subset differencing cancels all such graphs. Only leafless connected components survive, with a single mark in one component. The reference is $c_E+c_N$.

The [new local receipt](g20diag.log) checks a left inverse residual below $9\cdot10^{-11}$, verifies the exact rational reference against the enclosure and checks the leaf identities numerically. It obtains
$$
 U=0.06168419\ge\max_j\|W_j u_j\|,\quad
 M=0.72932380\ge\max_j\|m_j\|,\quad
 C=0.01511542\ge\max_j|c_j|.
$$
The reciprocal gauges here are the frozen G20 gauges. The interval radius $10^{-9}$ per entry dominates their certified error $1.11\cdot10^{-12}$. The same receipt gives six site and eighteen link Frobenius prices for two-leg endpoints with the two exterior gauges applied.

For each side define $F(v)=\mathrm{diag}(s^{-1/2})\,\mathrm{mat}(v)\,\mathrm{diag}(s^{-1/2})$. Relative to the ordinary boundary effect, the artificial terms cost at most $\|F(u_{j^*})\|_F+\|F(m_j)\|_F/2+|c_j|$ per exposed cell. This uses positivity of the remaining contraction and the spin norm $1/2$. Add all four sides, the missing reference terms $|c_E|+|c_N|$, and $2\cdot3/4$ for the two families of physical dimers between tiles. The result from `boundary_allowance` is below 23 per side length, hence below $23/L$ per cell.

## Rank one

Use [the interval cycle code](../../test6785/repair/lp3-review-delta/certified_cycles.py) with [series.angular](../lead/series.py). The old fixed basis dimensions and spin loop are replaced. For virtual spins $(0,1,1,1,0,2,1,0)$ the number of ordered pairs containing J is
$$
 p_J=(26,49,31,9,1)\quad (J=0,1,2,3,4),\qquad \sum_J(2J+1)p_J=400.
$$
The exact [angular coefficients](../../test6785/repair/lp3-review-delta/exact_tensor.py) check the raising equations and normalization for every requested pair. The reversal with alternating signs identifies dual spins. By rotation invariance each ordinary transfer is identity on a magnetic multiplet times its multiplicity matrix. The ordinary reconstruction from these five sectors is checked entrywise. Only one marked insertion occurs. In its trace against the ordinary product, off-diagonal spin or magnetic components vanish. One may use its average over equal magnetic indices with the final trace multiplied by $2J+1$. This does not assume that the entire marked matrix is invariant.

Let $T_{ab}$ be the ordinary transfer from label a to b, zero on immediate reversals. A mark at the first vertex or its next link replaces two consecutive transfers by $Y_{abc}=A_{ab}T_{bc}+B_{abc}$, with site insertion A and link insertion B. Both endpoints of B have two legs so their vacuum ports vanish after the spectator projections. The full inner bond in `Cavity.bond` is valid here. A prefix, the marked block and a suffix give each term of the derivative, including a separate wrap term. The direct and reduced square enclosures overlap for both traces. In particular the ordinary weight is positive and the dimer derivative is positive.

In each spin sector conjugate by direction-dependent multiplicity bases, writing $R_{ab}=L_a^{-1}T_{ab}L_b$ and changing the mark by the same two endpoint maps. The factors cancel around a cycle. The constant 0.184 is only for proposing these bases. The inverse residual and the positive Gershgorin lower bound on a congruence of
$$
             qI-\sum_b R_{ab}R_{ab}^T
$$
justify each rate q. The five rates are $30169/10^6,12041/10^5,939/250000,3/10^6,3/10^6$. All satisfy $3b^2q<1$. These cycle gauges are separate from the reciprocal gauges of the branching tables.

For perimeters 4,6,8,10 the walk starts at the leftmost lowest vertex and takes its forced eastern edge first. The last edge comes from the north. A self-avoiding walk with these choices counts each unoriented cycle once up to translation. The counts are 1,2,7,28. In the interior, during lexicographic deletion let k be the number of surviving incident squares at each deleted vertex. The northeast square always survives at that step. For positive ordinary square weight w₄, use
$$
  1-m+k w_4/(1+p)^3\le R_{\mathrm{del}}\le
       1+p-(4-k)w_4 b^3.
$$
The lower estimate retains k positive squares and the upper one removes the unavailable terms from the full plane allowance. Use the product of the inverse lower bounds for nonnegative upper derivative and inverse upper bounds for negative upper derivative. For coordinate spans x,y at most $(x+y+4)L$ nominal translates miss the tile or touch its boundary. The upper error per such placement is at most $b^n \max|d|$. Indeed a nonnegative bulk charge can simply be discarded in this difference. When the bulk charge is negative, the actual contribution is nonpositive or missing and the magnitude of the bulk charge is bounded by that amount. This is the returned boundary coefficient divided by L.

For longer cycles fix first labels a,b′,c and let $l=n-2$. For each initial and terminal label define
$$
 H^{(0)}_{ij}=\delta_{ij}I,\qquad
 H^{(l+1)}_{ij}=\sum_k R_{ik}H^{(l)}_{kj}R_{ik}^T .
$$
It sums $XX^T$ for all ordinary continuations X. Its maximum operator norm is at most $q^l$. The same positive map contracts a symmetric error in this maximum norm by q. Each iteration adds a measured Frobenius radius for recentering, including interval evaluation of the products. For the transformed Y and a count bound N for possible completions, Cauchy gives
$$
 \sum_X|\mathrm{tr}(YX)|\le
   \sqrt{N p_J\,\mathrm{tr}(Y H^{(l)}_{ca} Y^T)} .
$$
Indeed $|\mathrm{tr}(YX)|\le\sqrt{p_J}\|YX\|_F$. An operator error ε in H costs $\epsilon\|Y\|_F^2$ in the trace. Thus the trace dimension in this test is the actual $p_J$, up to 49. Each polygon supplies both orientations at each mark. Summing over starts and dividing by two is sufficient, since reversal leaves the complete derivative unchanged. Multiply by $(2J+1)b^n/2$ after summing the rooted bounds.

Through n=40 the integer walk count `first_returns` allows intersections away from the starting vertex, forbids immediate reversals and fixes the first two steps and final step. The distance filter only discards paths unable to return by 40. Rotations here count walks, without equating their weights. From n=42 use $N\le3^l$ and $H\preceq q^l I$. For $r=b\sqrt{3q}$ this gives
$$
  (2J+1) b^2\sqrt{p_J}\,\frac{r^{40}}{2(1-r^2)}
            \sum_{a,b',c}\|Y_{ab'c}\|_F .
$$
The five finite and infinite positive costs together are below 0.000554 per cell. The [binary64 enclosure code](../../test6785/repair/lp3-review-delta/ball.py) uses entrywise radii, upward bounds for absolute products, $(k+4)2^{-50}$ for a reduction of length k, and a $2^{-900}$ absolute reserve. The length guard is $2^{24}$. Open reductions have inner dimension at most $16\cdot20^4$, the inverse test has dimension 1600 and transfer joins have dimension at most 400. No fixed eleven-dimensional trace estimate is used.

The reference, signed short cycles, both boundary allowances and the absolute long-cycle cost total at most **0.03438979** per cell. Alternatively use only absolute short-cycle costs. The returned short-cycle boundary coefficients sum to less than 0.0227. They weight every absolute upper derivative by $b^n(x+y+4)$, and $x+y+4\ge6$. Thus 0.0227/6 pays for every short cycle, including boundary cases. This alternative needs only the original deletion bound $b^n$.

## Rank at least two, local prices

Use the non-native [G20 table](../methods/highrank/d20/runs/d20/g20/patched/minimum-fit.json) and [metadata](../methods/highrank/d20/runs/d20/g20/patched/minimum-meta.json), with the [local D20 argument](../methods/highrank/d20/PROOF.md). Keep the ordinary, vacuum and corrected spin entries. They concern this state and gauge, independently of the observable. Replace **every** center, response, coupling and derivative entry as follows.

For a group with raw port j write V for its ordinary tensor with all other spectator legs projected, and $V_a$ for insertion of its dimer spin there. Before applying the gauges define
$$
 O=VQ,\qquad p_0=Ve,\qquad r_0=Vu_{j^*},\qquad
 Z=V_a-p_0 z_j^T .
$$
Use o for the ordinary directed price of O after gauging every leg, and P,Z′ for the vacuum and spin prices with only spectator gauges. The unweighted spin port remains in its original direction. By $Qu=u$ and $W_j^{-T}=W_{j^*}$, contracting the weighted ordinary tensor against $W_{j^*}u_{j^*}$ gives $r_0$. This costs at most $Uo$ in either sweep, by attaching a vector as an input or a covector as an output.

For an occupied contact the [seam identity](../methods/highrank/LOCAL.md#local-seam-identity-and-grouping) becomes
$$
                 -c_j O_1 O_2-r_1p_2-p_1r_2+3 Z_1 Z_2 .
$$
Here the subscripts denote endpoints. Expanding the last term gives the physical dimer, the two negative omitted spin fields and the positive vacuum center. Expanding the first gives the remaining centering terms. Accordingly pay the center as C times the ordinary completion, and charge $U(o_1P_2+P_1o_2)+3Z'_1Z'_2$ for the other terms. For the link-only pair use C times its joined ordinary cap in the center term. For two degree-two endpoints also minimize with the direct Frobenius cap from the new receipt. In this case both $p_i=0$ and the seam reduces to the full centered inner bond after the two exterior projections.

A **missing** side j can be opened as an extra port. Its whole insertion equals
$$
      Vu_{j^*}+3V_a z_{j^*}-c_j p_0 = r_0+3Z z_{j^*}.
$$
Consequently this side costs $Uo+MZ'$ using the augmented mask. There is no additional center. A singleton always has the required augmented mask. A larger group may also be used when the new port is exterior, its geometry is unchanged and the required table entry exists. The new one-leg source or sink cannot create a directed cycle. A degree-two singleton can instead use its direct Frobenius price for the sum over missing sides. A degree-four singleton has no site term.

In each spin product the exact unweighted complement is invariant and contains no other mark. Interpret the two ends together by the [normalized spin stack](../methods/highrank/ROTATIONS.md#spin-contact-between-two-disjoint-groups), including when the other end is the isolated emission $z_{j^*}$. For that emission the three rotated norms coincide, so the price of its normalized stack equals the longitudinal norm. Invariance equates the average of the three Cartesian contractions to the longitudinal contraction, and the auxiliary spin index uses the same arrow as the raw wire. These prices need only bound complete scalar terms. In particular no stacked price is used as a longitudinal estimate against an arbitrary marked exterior.

[The builder](dimer.py) adds site and internal contact contributions. For a pair this adds the two site prices times the opposite ordinary singleton price to the link price. In a larger group each summand may use its own covering of the unused sites by ordinary singletons, linked pairs and fully contained squares, taking the minimum product. The [two monotone orders](../../sprint6785-20261229/lead/WIDE.md#contracting-disjoint-groups) are acyclic, also inside each refined group. Each occupied intergroup edge increases the sweep coordinate by one. Within the listed groups a path can drop at most one between entering and leaving. A directed cycle would require unit drops throughout, which would make a cycle on two successive lattice diagonals. Those diagonals induce a path. A refined graph is acyclic since any cycle leaving a refined group would induce a nonempty closed directed walk in the coarser graph.

The code rounds charges up to positive multiples of $2^{-60}$, using one unit for an exact zero where logs require positive inputs. The only physical contacts are E(3,0) and N(2,1) with coefficient 3. The extra slots for old nearest-neighbor interactions receive one unit each as nonnegative surplus. The [second enumeration](audit.py) uses an independent shape layout and adds optional subtiles successively to a table indexed by covered subsets. It checks both sweeps on all 489 groups, 98 pairs and 1088 ports, the site and link minima, scales and direction assignments, and rejects a deliberate reduction of a six-site price.

## Absolute sums by size and width

For a box of width w and height h the edge count satisfies $E\le 2n-w-h$, since every occupied row and column loses at least one edge relative to its site count. Rank at least two means $E\ge n+1$, so $w+h\le n-1$. Both sides are at least two and a two-by-two box has rank at most one. Thus n starts at six.

* At n=6 to 17 [branching.py](branching.py) uses the [finite enumeration and covering](../../sprint6785-20261229/candidate/README.md#coverage-and-rotations) from the pinned [source](../../sprint6785-20261229/candidate/run.py). Use `fin_boxes(...,pair=True)` to give width up to $\lfloor(N-1)/2\rfloor$, height through $N-1-w$ and area at most 64 at each ceiling N=8,11,17. Replace the final edge test with $E\ge n+1$. Retain 6,7 from the first run, 8 through 11 from the second and 12 through 17 from the third. Transpose every nonsquare box for the other orientation. A square scan already covers both. No orbit reduction occurs. The rank-two counts begin 2,2,20. The remaining counts at rank at least three agree with 513 through 11 and 1927,6616,28942,100716,406185,1441676 thereafter.
* For this finite run divide the center, coupling, response and derivative numerators separately by 4096 with upward rounding. Every additive marked term contains exactly one divided factor and the ordinary completion is unchanged. Thus restoring the factor 4096 after the directed integer price computation is valid even after minimization. The remainder of `fin_price` uses its original upward logarithm, product and $2^{-66}$ decoding. Each price sum is split into int64-safe chunks before Python integer aggregation. Pay $b^n$ after summing.
* For n at least 18 use the **unscaled** modified table. Let s be the shorter side. For s at most five and for s equal to six, use the [two-end recurrence](../../sprint6785-20261229/candidate/README.md#two-ends-and-the-intervening-strip) in widths five and six. Use ends up to ten, the movable cut for n=18,19,20 and a nonempty middle thereafter. The finite-cut excess threshold is two because $\sum(\deg-2)=2(\mathrm{rank}-1)$. The last tag 21 in each width includes **all** n from 21. For s=7,8,9 use ends of nine at n=18,19 and ten from 20 on. For s=10, or 11 through 12, use ends of nine at width 10 or 12 respectively. For s=13 through 15 use ends of eight at width 15. These latter comparisons allow extra nonnegative terms.
* The short-side recurrence takes maxima over all quarter-turns with the indicated sweep swaps. At width five it covers physical widths through five at all heights and then rotated drawings of heights through five and widths at least six. In a band starting at a it covers height at least a and counts again from a+1, so all drawings with shorter side in the band fit. The cuts and upper caps retain their full turns. The [adapter](../g20/shortside.py) uses $b=500/499$, the new center allowance and half that allowance per exit. Retain the G20 ordinary scalar bridge bound only where the sole cut wire forces an ordinary branch into spin zero. Even with a mark elsewhere the other branch is ordinary. The marked scalar site price here is the maximum of the six full degree-two site prices. Incident contacts can use their full prices.
* Keep the [short-strip arithmetic assumptions](../../sprint6785-20261229/candidate/README.md#two-ends-and-the-intervening-strip), including nearest binary64, the stated dot bounds, relative power error below $10^{-13}$ and the final upward reserves $1.000001$ and $1.00001$. The dimer table has numerators below $2^{63}$. In both sweeps each ordinary block exceeds $0.09^{|i|}$, singles exceed 0.19 and the clipped pair exceeds 0.015. The direct link is at most its full pair mark, so the subtraction of one repeated seam has at least the original relative reserve. The adapter relaxes the old 0.01 test to $10^{-6}$. In fact every occupied middle ordinary price exceeds 0.01, also after a split into a singleton and special bridge. Every marked middle price exceeds 0.001, by the checked site plus center, pair mark above 0.08 or the special price. At most one marked factor occurs per product. In a projected row even fifteen factors, one as small as 0.001 and the others at least 0.01, times the guarded $10^{-190}$ input and $10^{-80}$ end field stay above $10^{-302}$. No old small-state matrix norm or scalar bridge value is needed.
* When both sides are at least 16, keep the physical horizontal axis. Use [the band sum](../g20/band1.json) for widths 16 through 22 and [the unrestricted sum](../g20/wide1.log) at every width from 23. These ordinary transfers have no rank restriction. The n floor for the band is 33 here. Both logs use the same ordinary table as the new calculation. The tilt and mark conversions follow below.

## Uniform bounds for the two wide sums

Use a fixed oriented covering. Each block i of size $n_i$ has ordinary cap $a_i$ and internal dimer derivative price $d_i$. For a pair take the smaller of its ordinary cap and the singleton product in this sweep. A pair port uses the corresponding singleton P or Z′ times the other singleton cap. Its response can use $U a_i$ because either ordinary upper estimate is a map bound **before** absorbing the vector. For special scalar sites in the band, the full response may need the full ordinary price instead. Use
$$
   \rho=U\max\bigl(1,\max_{m:\deg(m)=2}o_m/a_{\rm special}\bigr).
$$
In denominator tests the raw special price is no larger than its inflated price in the band. Taking the smaller of it and the full cap only increases the tested ratios. The center multiplies the complete ordinary product. For each contact divide the other terms by both ordinary factors, use the response bound $\rho a_i$, and split $3xy\le3(x^2+y^2)/2$. Thus it suffices to check at every block
$$
 \frac{d_i}{a_i}+\sum_{j\text{ exposed}}
 \left[\frac C2+\rho\frac{P_{ij}}{a_i}
                 +\frac32\left(\frac{Z'_{ij}}{a_i}\right)^2\right]\le K n_i.
$$
This gives $|d(P)|\le Kn\prod_i a_i$ by addition over all internal and external marks. It holds separately for both sweeps and hence for their geometric mean. It also holds for the geometric mean over allowed matchings, since $Kn$ is constant. The diagnostic `uniform charges` in the table builder is unused.

[outer.py](outer.py) verifies these bounds with exact fractions. In the [row comparison](../../sprint6785-20261229/lead/BANDS.md) take singles, scalar bridges, pairs and four-site squares with at most three exposed ports. The resulting cap is 177. The row operator uses a maximum under vertical reflection and may leave both pairs in place instead of insisting on a discount. These changes preserve the ordinary bound. In the [unrestricted comparison](../../sprint6785-20261229/lead/WIDE.md) take singles, pairs and the [forced horizontal blocks](../g20/corrections.py) of type 4 or 6 with at most two exposed ports. The resulting cap is 701. Use the actual G20 ordinary factors with no extra contraction factor. The bipartite matching marginals and forced-block discounts apply unchanged, as only the ordinary product enters the ratio test.

A tilted positive sum at tilt t needs the multiplier $K\max_n n(b/t)^n$. Consecutive-term comparison gives the maximum at $\max(n_{\min},1+\lfloor b/(t-b)\rfloor)$. For the band $t=51/50$ the maximum is at 56. For the unrestricted sum take $t=1009/1000$ and allow all n from one. [collect.py](collect.py) uses the [G20 integer recurrence](../g20/close2.py) to check the sweep fields, openings, terminal widths and two finite cutoffs with a geometric remainder in each residue class. It also requires every finite and short-side class once and rejects missing-class controls.

| Payment per four-spin cell | Upper bound, rounded out |
|---|---:|
| Reference, rank one and boundary | 0.03438979 |
| Ranks at least two through 17 cells | 0.008625329 |
| From 18 cells with shorter side through 15 | 0.001329809 |
| Width 16 through 22 at height at least 16 | 0.000039004 |
| Width at least 23 at height at least 16 | 0.000256162 |

Divide the sum by four. For the simpler absolute estimate replace the first line by $0.030174+0.0227/6+0.000554+23/L$. The other four together cost less than 0.010251. The [audit](audit.py) obtains $134287000069/12000000000000<0.0112$.
