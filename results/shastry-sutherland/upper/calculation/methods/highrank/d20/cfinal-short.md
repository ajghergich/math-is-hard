# Optional short-diagram credits

Use this note with the frozen G20 best6 interior and dimer comparisons. It uses the same tile, ordinary bounds, repair, gauge and local errors. It replaces part of the marked energy estimate. It does not check the dimer estimate. Read [the ledger definitions](../../../review2/INTERIOR.md) and [the signed receipt argument](cfinal-proof.md) first.

[The arithmetic reader](cfinal_short.py) has two modes. By default it uses the original cuts17 and direct42 files unchanged. It needs no new census. With `--with-finite` it also uses [the new finite estimate](cfinal1.json). The two modes are alternatives. The reader reports each row as a complete alternative. Never add the reported gains from two different rows.

## Availability of the shortest positive branches

Write P and M for the tightened ordinary bounds called p-hat and m-hat in the interior note. Let r = 1/(1−m₁), where m₁ is rounded upwards as in that note, and s the lower endpoint of the positive ordinary square. For every vertex deletion x in a domain D,

    R(D,x) = 1 + sum over A containing x with A inside D of
                       w(A) Z(D without V(A)) / Z(D without x).

The plane positive rooted sum at r is at most P. If an individual positive placement is unavailable because it meets a previously deleted site, its full plane price w(A) r^(n−1) can be removed. This price is included in the exact rooted sum even when the majorant used larger values. To see the inclusion directly, the exact rooted sum at r is bounded by the exact rooted sum at b times (r/b)³, since n≥4. The upper estimate rounds outwards after this operation. Therefore it majorizes the actual sum at r with the multiplicities of all placements present. No lower bound on the slack of a component estimate is needed.

For the first four [short branch records](../../../allow/first-g20/branch-0.log), the lower endpoints wᵢ are strictly positive. Their edge sets are distinct up to translation. Two contain six sites, with a different orientation of the full two-by-three rectangle. The other two are the two seven-site bowties. A polygon with the same vertex set as a rectangle has a different edge set. There is no duplication with the square or with any other summand. At a deletion let uᵢ be the count of placements containing x and at least one earlier deleted vertex. Count each placement once even if it contains several earlier deleted vertices. The stronger upper bound is

    H* = 1 + P − (4−k) s r³ − sum over i of uᵢ wᵢ r^(nᵢ−1).

Here k counts incident squares avoiding previous deletions. Use the square's lexicographic order. Translating each of the nᵢ possible roots of branch i to x gives the following table.

| Deleted site | k | u₀ | u₁ | u₂ | u₃ |
| --- | ---: | ---: | ---: | ---: | ---: |
| (0,0) | 4 | 0 | 0 | 0 | 0 |
| (0,1) | 2 | 4 | 3 | 4 | 4 |
| (1,0) | 2 | 3 | 4 | 4 | 5 |
| (1,1) | 1 | 5 | 5 | 6 | 5 |

The square has negative derivative upper endpoint d. Divide d by the product of the four H* values. This is a decrease of the signed upper bound. The reader takes the decrease only on placements at least one cell inside the tile and keeps all previous edge allowances. The simple square improvement exceeds 1.632064235 millionths per cell.

## A second use of the square lower estimate

Use the following refinement instead of the simple estimate. For a tested placement at distance at least two from the boundary, maintain the set E of earlier deletions. At the current point x, take an incident square Q disjoint from E. The ordinary factor of Q in R(D,x) is w(Q) times three reciprocal deletion ratios. Delete x, then the other three vertices in lexicographic order. At each of the three deletions y let j count the incident unit squares at y missing none of the sites still needed, that is, those disjoint from E, x and already deleted vertices of Q. The distance assumption puts all those squares in the tile. The previous lower bound hⱼ = 1−M+j s/(1+P)³ applies to that deletion.

The three reciprocal factors have product at most B(Q) = product of 1/hⱼ, and the reader verifies B(Q) ≤ r³. In addition to the terms removed in H*, remove s (r³−B(Q)) for each available Q. This follows by comparing the plane charge of this particular positive square with its actual term. Bounds used for the different Q need not occur in one common deletion order. Count each square once, either as unavailable or as available. The nested upper bound stays positive.

Apply this test to each of the negative square and four negative short branches as the *outer* placement. The earlier square denominator was H₄ H₂² H₁. The earlier short denominator was [1+P−(2−2/n)s r³]ⁿ. The new calculation uses the actual deletion sequence and checks each comparison. No sum uses both the simple and nested square credit. The resulting gains exceed 2.154162629 millionths for the square and 0.386714465 millionths for those four branches.

## The two six-edge polygons

This step is optional. It uses the sign rule in [the archived signed component bounds](../../../../test6785/repair/lp3-review-delta/certified_cycles.py), specialized by [the G20 base](../../../lead/g20base.py). All six-edge simple polygons are two-by-three rectangle perimeters. Both lexicographic deletion sequences have the multiset of available-square counts 4,2,2,2,1,1. Use the original b = 500/499, m = 1/500, p = 3/250 and the exact ordinary square weight s₀, with s ≤ s₀ ≤ S from the separate local interval. The previous interval evaluation enclosed the two products of reciprocal factors

    A = product of 1/[1−m+k s₀/(1+p)³],
    C = product of 1/[1+p−(4−k)s₀ b³].

The old sign rule multiplies a nonnegative upper endpoint by an upper enclosure of A and a negative one by a lower enclosure of C. Let

    t = product over k of [1−m+k S/(1+p)³]/hₖ.

The reader verifies 0 < t < 1. For nonnegative endpoints the interior estimate using hₖ is at most t times the old bound. For negative endpoints use 1+P−(4−k)s r³. This is positive and at most 1+p−(4−k)S b³. Thus the new reciprocal product is at least C. Multiplication by the negative endpoint gives a bound no greater than the old one, which itself is no greater than its product with t. Both orientations admit the same t. Summing gives at most t times the original aggregate, including all its upward rounding. This argument does not assume that the two signs agree. It requires the aggregate to be positive only to yield a saving. The [archived six-edge row](../../../allow/first-g20/cycles-explicit16.log) is positive. The credit exceeds 0.539888644 millionths per cell.

## Placement counts and review limits

In each such replacement the gain is secured only on placements with the specified distance h from the tile boundary. A w by v box has exactly (L−w+1−2h)(L−v+1−2h) such placements. Divide by L² and keep the old allowance for every remaining placement. The previous proof bounds the charge on the complement by the old nominal per-placement estimate plus its full original boundary correction. Every removed interior placement was itself eligible for that old nominal bound. Thus the smaller payment can be used there alone. The two rectangle orientations have identical counts, including at the boundary. The signed 38 direct intervals in [the companion calculation](cfinal-proof.md) concern rank at least three. None of them is a square, one of the first four branches or a six-edge polygon.
