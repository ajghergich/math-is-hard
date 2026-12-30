# G20 rank-two budget adjustments

The candidate applies to the exact state, coupling $3389/5000$ and deletion factor $b=500/499$ of [compact6](../allow/first-g20/rank2/compact6.json). It replaces exactly three of eleven components. The state identifier is `25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780`. The three positive estimates concern disjoint rank-two graph families. See [the two other adjustments](TWO.md) for the bowtie and theta arguments.

| Charge in millionths | Ordinary, either sign | Marked, per four-spin cell |
| --- | ---: | ---: |
| Original eleven terms | 139.055460573 | 110.181871413 |
| Saving on bowtieLong | 8.436073605 | 12.126872113 |
| Saving on thetaGeneric | 36.510607465 | 28.213658181 |
| Saving on dumbbell | 22.689433339 | 26.913164611 |
| Total saving | 67.636114409 | 67.253694905 |
| Revised eleven terms | 71.419346164 | 42.928176508 |

Use exact fractions from [three.json](three.json). Use either the `replacements` by name or the `total` savings once. Check the three old components for equality before applying to any later checkpoint. The totals shown here are for compact6. The packet makes no claim about other graph ranks, the boundary, the energy inequality or an endpoint. It inherits the exact state, response, spin identities, floating-point hypotheses and graph decomposition of [the construction](../review/CONSTRUCTION.md), [the angular supplement](../review2/SECTORS.md) and [the rank-two proof](../../group6785/two/PROOF-READABLE.md).

## Dumbbell decomposition

A nonsquare dumbbell has two disjoint simple polygons, one or both of perimeter at least six, and a joining path. Orient each polygon from its smaller incident port at the joining point. Call its ports $u<z$ and the connector port $j$. The twelve triples $(u,z,j)$ are all used. A square paired with another square is already covered elsewhere. For each loop perimeter $n$, charge $b^n$ times the norms of its emissions. Count the two orientations of each bridge and divide by two. Relaxing disjointness between lobes and the path increases these nonnegative prices.

For an ordinary path around the polygon let $P_s$ be its radial matrix in spin $s$, and $D_s$ the corresponding sum of internal marks. These are the same indexed products as [the radial table](build.py). The path includes the two end edges. Its transfer count is $n-1$. Let $A_s(i,k)$ denote an ordinary one-transfer matrix, and let $Q=I-ee^T$ project away the vacuum. In the projected loop convention the cycle activity is

$$
 w=\sum_s(2s+1)\operatorname{tr}(P_s A_s(z,u\mathbin\oplus2)).
$$

Write $N,H,Z_i$ for the root tensors after closing the ordinary, differentiated, and physical $S_i^z$ loop, including the unused leg's response in the differentiated term. The disconnected loop is subtracted as in [dumbbells.py](../../group6785/two/dumbbells.py). The required outputs are the scalar coordinates of $QN$ and $Q(H-wu_j)$, and the spin-one, magnetic-zero coordinates of $Z_i-wz_{j,i}$. Here $u_j,z_{j,i}$ are the original response and bare spin emissions. A term proportional to the derivative of $w$ times $e$ vanishes. The unmarked exterior is scalar. A lone physical z insertion transforms as a spin-one vector with magnetic weight zero. These facts justify the output projections, including when the connector carries the mark. The marked scalar output is needed only against an ordinary scalar environment. This argument uses no spatial rotation symmetry.

## Computing the loop maps

[lobes.py](lobes.py) obtains each of the following linear maps on radial matrices.

* The ordinary map $U$ closes the ordinary root. The site map $S$ closes the centered site insertion from `FrobeniusChecker.linear_action`. There are four spin maps $W_i$. The subtraction of the disconnected cycle is made inside $S$ and $W_i$ by subtracting the output vector times $(2s+1)A_s(z,u\mathbin\oplus2)^T$. Thus contraction against $P_s$ supplies exactly the trace formula above.
* For each root end $a\in\{u,z\}$ and possible following port $x\ne a\mathbin\oplus2$, form the scalar-output end map before closing the shortened path. It is the sum over physical coefficients of the spin-inserted root fused to the corresponding degree-two spin insertion, minus the ordinary fused root times the baseline link energy and minus the root applied to the missing field times the vacuum. The other omitted-side term vanishes on the projected path leg. This is precisely [the adjacent rule](../../group6785/two/frobenius.py) applied to the scalar output. Projection on the connector commutes with every such action on the loop leg.
* On a loop with direction word $a_0,\ldots,a_{n-1}$, the ordinary and spin outputs are $U(P)$ and $W_i(P)$. The differentiated output is
$$
 S(P)+U(D)+L_{a_1}(P_{\rm suffix})+R_{a_{n-2}\mathbin\oplus2}(P_{\rm prefix}),
$$
where the suffix drops the first edge, the prefix drops the last, and each map sums the five spin contributions. The formula is the expansion of [short_loop](../../group6785/two/common.py) with the two end links already grouped.

The contraction uses only connector coordinates of magnetic difference zero. For the required exact output bases, magnetic zero forces the two single-leg weights to coincide. The vacuum is diagonal and $Q$ preserves that subspace. Hence only these 116 coordinates are necessary. Loop coordinates retain the full norm error, including possible leakage. The following details specify how [the existing error rules](../review2/SECTORS.md) apply.

1. Flatten the gauged ket to $X$, with the two loop indices and the connector as rows and the physical and unused leg as columns. Use $Y$ for the second ket, with the selected operation. For the identity or the local insertion also include the separate repair product. Divide the rows by signed pair weight $t$ on the two loop legs and single connector weight $h$. The total is $t+\sigma_j h$, using positive signs on west and south and negative signs on east and north. Each column of the center of $X$ is checked to belong to at most one total. Discard the parts of the center of $Y$ outside that assignment, charging their Frobenius norm $f$. For equal connector weights the retained product can pair rows only with equal $t$. Thus the program computes only products within $(t,h)$. It verifies the permutation of all 3,853,520 stored entries. No product block has more than 928 rows.
2. For center norm bound $N_X$, error $r_X$ and $c_X=N_X+r_X$, and similarly for $Y$, the raw product radius is
$$
 c_Y r_X+(r_Y+f+\gamma_{320}N_Y)N_X+400^3\epsilon_{\rm tiny}.
$$
Subtract and add exact $Y$ times the center of $X$, then use the absolute matrix product bound on each retained block. The squared errors sum over disjoint blocks and are bounded by Cauchy–Schwarz. Output restriction cannot increase the norm. The repair densities must have zero center outside magnetic zero. Their complete radii enter the outer-product bounds. The original rational attenuation and repair coefficient are applied separately.
3. Multiply the 116 connector coordinates by the chosen scalar or vector basis. Its exact operator norm is at most one. The radius is $r_G+(r_B+\gamma_{116}N_B)N_G+400^3\epsilon_{\rm tiny}$ for input $G$ and basis $B$. Use [mag.py](../lead/mag.py) on the other two axes for merged neighbor actions and angular rotations. As before, all discarded matrix centers contribute to the radius. For each spin sum the equally labelled magnetic diagonal blocks. The sum has norm at most $\sqrt{2s+1}$ times the full Frobenius radius because the blocks are disjoint. The program adds the measured ball-sum rounding error.
4. For the finite direct calculation, apply these maps with the [enclosed matrix arithmetic](../../group6785/two/frobenius.py) to each loop before taking norms. For a map with center matrix $M$ and radius $r$, the upper bound used in the tail is $\sqrt{\|M^TM\|_2}+r$, with a validated Gram bound. Use the root of the sum of squares of the four spin-map bounds for the stacked spin output in each sector. No radial dimension factor is needed when the input already has a Frobenius cap.

## Lobes and bridges

Use all rooted simple loops of perimeters 4, 6, 8 and 10. [ledger.py](ledger.py) checks respectively 8, 24, 112 and 560 loop and connector choices. For perimeters 12 through 26, use the radial Frobenius spatial bounds of [TWO.md](TWO.md) in each spin. For each ordinary input sum the map norm times the ordinary radial cap. For a derivative add the site map applied to that cap, the ordinary map applied to the internal derivative cap, and the six end maps against their own one-edge-shorter spatial caps. Beyond perimeter 26 use the original spectral moments from transfer count 27 in steps of two, multiplied by the square root of the radial dimension. The shortened end moment divides the ordinary moment by the rate in that sector. The first moment counts transfers, so add one ordinary moment to count all loop vertices.

[bridge.py](bridge.py) uses the saved spin-zero blocks for the bridge. Denote the maxima for an ordinary interior transfer, a marked site, and a marked interior bond by $m,a,h$. The crossing block in the saved table subtracts the spin-zero site times ordinary transfer from the combined two-site mark. This leaves exactly the spin-zero bond projection because the following ordinary transfer preserves each spin. Use the physical coefficient operator bound $J$ and the scalar baseline magnitude $e_0$ on a bridge consisting of one edge. For an attachment to an internal vertex, let $Z$ stack its four physical link matrices from the spin-one basis at the lobe to the projected scalar output. In those coordinates the attachment is $WZ-b_j U A_0$, where $b_j$ is the link baseline and $A_0$ the ordinary transfer. The program measures the direct grouped norm on short lobes and also has the general cap $f\|W\|+e_0m\|U\|$, with $f\ge\|Z\|_2$ from a checked Gram. All exit directions enter the maximum.

For fixed initial direction there are at most $3^k$ bridge words with $k$ interior vertices. The series ratio $r=3bm$ is strictly below one. Let $(x,p,d,w,v)$ be the five nonnegative lobe sums of ordinary norm, vertex-count times ordinary norm, differentiated norm, stacked spin norm and attachment norm. Each term includes $b^n$. Take the maximum of each sum across connectors. For a second such vector $(y,q,d',z,l)$, the ordinary charge for one ordered pair and direction is

$$
 b^{-1}\left(\frac{py+xq}{1-r}+\frac{xy r}{(1-r)^2}\right).
$$

The marked charge is

$$
 \frac{dy+xd'}{1-r}+Jwz+e_0xy+
 \frac{3b(vy+xl)}{1-r}+
 xy\frac{3ba+9b^2h}{(1-r)^2}.
$$

These terms count the two lobe marks, the direct link at $k=0$, the two attachments at $k\ge1$, the $k$ site marks and the $\max(k-1,0)$ internal bond marks. Multiply the square and nonsquare pairing by four and the nonsquare and nonsquare pairing by two. This uses all four initial directions and divides by full reversal, since each actual bridge has two distinct ends and two traversals. The same rule appears in [the original account](../../group6785/two/dumbbells.py).

## Evidence and replay

* The [emission log](lobes-full.log) compares scalar, derivative, four spin outputs and three attachment directions against the original uncompressed one-loop formulas on a square and a rectangle in each of two orientations. Deleting a marked end fails each comparison. It records the hashes of all [twelve port files and bridge constants](lobes/).
* The [account log](account.log) rejects a missing or duplicated assignment. [three.py](three.py) uses a second rooted-loop enumeration, compares every finite emission with a separate bound from the recorded operator norms, checks the original square maxima as a numerical control, and repeats the bridge series with the formulas above. The [combined log](three-final.log) rejects a deleted loop and a halved bridge price and checks exact differences against compact6. These controls do not replace the algebra or arithmetic assumptions.
* Preliminary tests stopped at a syntax error, a grid object identity assertion, another syntax error and a checker namespace collision. The successful runs use a shared output grid and an explicit checker import. None of the failed logs contributes a number.
