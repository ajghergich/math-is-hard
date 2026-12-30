# Signed three-by-three contractions from two-wire groups

## Geometry and scope

[The joint worker](joint20.py) keeps the two unweighted wire matrices for four measured open groups. Each is a two-by-three rectangle, with all seven internal edges present and two extra wires at the two ends of a long side. It attaches three degree-two vertices on that side. These vertices have two internal edges and absorb the two extra wires. This gives the nine-site diagram consisting of the full three-by-three grid minus the middle spoke on that side. The eleven active links consist of seven plus two plus two. On suppressing the degree-two vertices this graph is a tetrahedron. A rule restricted to binary joins of up to three output wires misses it. The open rectangle can use the triangle contraction already justified in [the local argument](PROOF.md).

| Open group | Directions leaving the rectangle | Closed index |
| --- | --- | --- |
| 196 | W,W | 304 |
| 89 | S,S | 73 |
| 14 | N,N | 51 |
| 164 | E,E | 59 |

No orientation stands in for another. The worker constructs the complete edge set and checks the index in the pinned source. [The reader](joint_check.py) works in reverse. It checks the actual indexed edge set, determines the unique side of three degree-two sites, and recovers the six rectangle masks on the other side. The recorded group and its earlier ordinary and response measurements must agree.

## Two-wire closure

Let A and B denote the unweighted, fully projected ordinary blocks of the rectangle and the three-site chain. Use D for the full internal derivative of one of these blocks. For each common wire q use the symbols p, r and Z from [the local seam identity](../LOCAL.md). The operation dot pairs both common wires, after ordering the axes by lattice labels. The writer compares the complete ordinary and derivative contractions with

    W = dot(A,B)
    Y = dot(D(A),B) + dot(A,D(B))
        + sum over q of [−b_q W − dot(p_q(A),r_q(B))
                           + sum over a,j of 3 J_q(a,j) dot(Z_q,a(A), Z_q,j(B))].

All channels on a chosen port leave the other common wire projected. The omitted product r_q(A) p_q(B) vanishes exactly. A tail endpoint has degree two. Closing its external leg by the vacuum leaves just one projected leg, which is zero by the exact repaired marginal. The same argument applies to an endpoint of a shorter or longer ordinary two-legged path. On the rectangle, p is precisely the tensor with the corresponding side omitted, because contracting with e performs the identity trace. The worker evaluates that smaller-mask tensor, reinstating an axis of length one and charge zero for pairing with the response. The other two open channels on the base side are the original raw spin insertions. No reciprocal gauges, adjusted marked representatives or twirled spin norms enter this signed calculation. The coefficient of each spin product is the original 3J because the complementary unmarked network is rotationally invariant. The two scalar centers include each of the new links exactly once.

The contractor retains the records returned by the existing charged kernel before it takes local prices. The active-derivative records have not been modified by an invariant-complement argument. Apply [the existing errors](PROOF.md) to the two-wire centers, the projections, the exact vacuum deletion and the trivalent contractions. The final pairing uses all shared sectors with opposite signed charges. For center Frobenius bounds f,g and Frobenius radii r,s, an upper bound on the scalar error is

    1.00001 (fs + gr + rs + 2·10⁻¹⁰ fg) + 10⁻²⁰.

The maps are real. Each binary64 dot has at most 116² entries. At most nine dot centers are summed. Cauchy–Schwarz gives a total absolute-product mass at most fg over all sectors. Thus even the earlier model with R(400²) = 160004·2⁻⁵¹ bounds all the dot and addition errors by less than 2·10⁻¹⁰ fg. The outer factor covers rounding the positive error formula. The worker stores and sums the binary64 values as exact rationals thereafter. A term with scalar center x and radius r, weighted by a coefficient with center c and radius e, contributes cx and error (|c|+e)r + e|x|. The center uncertainty 10⁻⁹ is checked against the independent local horizontal or vertical interval. The coefficient allowance 10⁻¹⁴ is checked against the corresponding exact 3 or 3·3389/5000. Both unit coefficients are exact.

## Reporting

For validation the program first splits each of the two rank-two six-vertex rectangles in both permissible ways into a square and a two-site chain. It requires overlap with the separate [short branch records](runs/d20/g20/branches.jsonl), absolute center discrepancy below 10⁻¹² and disjointness after a sign reversal. This checks all four port directions including the nonzero vacuum-response correction and the signs of the spin products. It also repeats the original signed-square controls.

The reader checks the exact additions, radii, center coefficients and geometry. It does not reconstruct the individual numerical dots. It rejects a changed grid, a reversed coupling, an omitted summand or an understated ordinary or derivative radius. Its two exported prices are 9 b⁸ (|W| + r_W) and b⁹ (|Y| + r_Y) with b = 500/499. It makes no cancellation between diagrams. Each is a separate direct upper bound on the diagram under the earlier hypotheses. Charge its smaller value against the previous respective bound exactly once. No change to the packed prices or the earlier wide and medium calculations is necessary. If extending the pack separately, keep all new file names distinct.
