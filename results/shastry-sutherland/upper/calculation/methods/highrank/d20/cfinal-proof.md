# A finite supplement for G20

## Decision and scope

The [finite comparison](cfinal_credit.py) saves **more than 11.022151702 millionths per cell** over the G20 best6 interior bill, using only previously measured prices and intervals. The gain is specific to the verified ordinary support, the 42 direct prices, the archived 17-site census and the interior discount. It leaves both ordinary ledgers and all dimer estimates unchanged. The strongest finite-only comparison here gives an affine threshold of approximately 0.67773917343. At 0.677740 the remaining margin per spin is greater than 0.471013 millionths. These are conditional numerical comparisons requiring the original hypotheses. The [short-term supplement](cfinal-short.md) is optional.

Read [the geometric argument](STRIPS.md), [the additive argument](CUTS.md), [the earlier local assumptions](PROOF.md), [the interior comparison](../../../review2/INTERIOR.md) and [the G20 conventions](../../../review2/HIGHER.md). Do not add the present credits to a bill that already replaced these costs. The original comparison is unchanged.

## Two complete estimates of each scalar insertion

[The constructor](cfinal.py) reads the same 1,683-row table. As an extra option it uses the four unclosed six-vertex records in [joint.jsonl](runs/d20/g20/joint.jsonl). The calls in [capture](joint20.py) retain the output of the same [occurrence](groups.py) function used for the other full measurements. They only keep a reference to each requested charged tensor for later evaluation. The closed nine-vertex scalar does not provide an open norm. For each such group take the measured **raw** derivative upper bound in each sweep, and the smaller available upper bound for each active spin channel on the eight ports. All four ordinary rows, eight vacuum rows, eight response rows, and the remaining 1,671 other entries of the original table stay as before. The overlay checks the geometry and the frozen output hashes. It requires the vacuum references to match the group with the same exterior bit removed.

For a fixed physical graph consider a particular elementary scalar appearing in the finite proof. Examples are a derivative internal to a specified translated group, an isolated link variation, the scalar center times the ordinary graph, and one of the five two-endpoint products for a specified link. Each first has a bound using horizontal strips and another using vertical strips. The underlying physical scalar is identical in both estimates. The strip orientation changes the order of contraction of the complete diagram. It does not change the state, projection or component label. Each separate witness satisfies the strip rule. The invariant-complement substitution, if used in a witness, is made on a complete closed insertion. The crossing spin stack is matched within that witness.

Select the smaller bound **for the same scalar** before adding prices. For a crossing this means taking the sum of the five componentwise minima and comparing with both prior joint bounds on those five terms. Add the lesser center charge and take the minimum with each admissible direct link price. Internal derivatives and the complete ordinary bound may choose their own axis. Apply the original difference and partition argument to the resulting positive scalar prices. In particular no product joins a horizontal-strip factor with a vertical-strip complement.

The call on transposed storage exchanges coordinates and toggles the flag that restores physical direction labels. Singletons use their site, pairs use their lower endpoint along the physical edge and larger fragments use the first site of their row schema. Each key consists of the diagram number, physical anchor coordinates and the exact fragment identifier. The transpose restores those coordinates before constructing the keys. Two anchors of a given schema cannot describe different placements at a single coordinate. The integer encodings have disjoint fields, with coordinate radix 32 and fragment radix 1,024. Both key lists must be duplicate-free and have identical sorted values. The domino range must map onto itself, so the edge correspondence carries the same physical ray, direction and ordered list of three interaction labels. The five slots are the two prescribed vacuum-response orders followed by those three labels. The code tests duplicates and a wrong key as controls.

All strip prices retain the archived upward log conversion and the final upward 2⁻⁶⁶ grid. A sum of five decoded terms below 2⁵⁸ and one decoded scalar below or equal to 2⁶¹ fits signed 64-bit arithmetic. The chosen link charge is checked against both old bounds. The [successful run](cfinal1-run.log) preserves every ordinary entry and all counts through 17. The check on all small rows compares against the original unmodified census as well. A separate comparison requires the new marked prices to be no larger than the 17-site cuts on each small row and each medium size and width. The [output](cfinal1.json) retains the digest of the old table, since that table remains the common input to every regime. The replacement header identifies the added joint measurements and the prior finite file. Retain that header.

The independent signed cover trial used the old table and explicit witnesses. It found another 0.11391748 millionths before discounting. That trial and its 513 signed covers are not used in any result on this page.

## Repricing the 38 signed receipts

Take the same dyadics as [the first 25 inputs](../../../small/higher/g20/REVIEW25.md) and [the additional 13 inputs](../../../review2/verify38.py). For each of these graphs the marked scalar has interval with center d and radius h. Let y = d + h. The apparatus that proves the enclosure must remain in force. Every old absolute payment is recovered from the exact dyadics. The checks also reverse a center independently in each of the three source logs. This preserves the absolute fee while invalidating the signed digest.

For a fitting placement P let R denote the ordinary ratio after deleting all its n vertices. The original ordinary proof gives

    0 < (1 + p)⁻ⁿ ≤ R ≤ bⁿ,     p = 3/250,     b = 500/499.

For nonnegative y the marked contribution is at most bⁿ y. It is also at most the independently verified absolute fee, so take their minimum. For negative y the contribution is at most zero. These rules still give nonnegative upper fees. The same interior discount applies to them, because each estimates a nonnegative upper bound for the positive part of the actual marked scalar. This includes the competing grouped estimate. Use the original, larger boundary reserve without reduction. For the four new K4 closures the calculation retains the original absolute fees.

A further optional credit is valid for y negative. Then d(P) R ≤ y (1+p)⁻ⁿ for **every** fitting placement, including the boundary. A fixed translation key of box dimensions w by h₀ has (L−w+1)(L−h₀+1) such placements in the L by L tile. Subtract

    (−y) (L−w+1)(L−h₀+1) / [L² (1+p)ⁿ]

once, from the already clipped zero fee. This avoids a sign or boundary assumption about missing placements. Only 11 of the 38 short direct intervals have a strictly negative upper endpoint. The advantage for the others comes entirely from reducing the nonnegative upper bound. No sign statement about the entire state or an unmeasured diagram is required.

[The additive reader](cfinal_credit.py) first checks that the ordinary inputs are unchanged. It reproduces the exact old small and medium gross and discounted payments. The interior square lower endpoint is the binary64 number emitted by the original program, recovered exactly as in the original reader. The marked credits apply after direct and grouped minima and before the final affine conversion. Let c(n) denote the previous interior discount for size n, equal to λⁿ η^(2+floor(sqrt(4n−1))). The nonnegative saving is the sum of c(n) times the exact old fee minus new fee for that same size. Add the optional negative placement credit separately. The boundary penalty, root limits, discount parameters and all other components remain unchanged.

| Change on best6 | Gain in millionths per cell, rounded down |
| --- | ---: |
| New sweep and open prices on 8 through 11 | 2.079342333 |
| New sweep and open prices on 12 through 17 | 1.314186150 |
| Clip the 38 existing signed intervals after those changes | 6.407909716 |
| Count the negative upper endpoints over fitting translations | 1.220713503 |
| Combined | 11.022151702 |

For a final positive margin A in units of one millionth per cell, the original dimer comparison uses g = 3389/5000 and k = 3/2 + 4(7/625). The sufficient condition is t > gk/(k + A/10⁶). The code checks the neighboring millionths and the sign of the slack exactly. It uses the original [affine comparison](../../../review2/affine.py) as an input hypothesis. No claim here establishes that dimer estimate independently.
