# Replacement local comparison and the 0.657072465 endpoint

Use the [primary calculation](PROOF.md) and the [strict pair estimate](STRICT.md) on the same witness. This supplementary comparison replaces the entire primary local allowance. It retains the columns, the spin projection, both transfers and every reflected sector of the primary pair. The [local program](controls/tight_local.py) stops before the pair test. Its output alone cannot certify an endpoint.

The local operator K can be changed by terms whose sum on the lattice vanishes. The [local arguments](local-args.json) contain, in order, 8963, the nine signed site weights, the 108 signed matching weights and the list of trial charges in billionths. Use c = 1 + 1/8963 throughout this calculation. The common denominator d is lcm(15728640000, 840 × 78643200) = 330301440000. It includes the factor 840 in the spin ladder construction for the overlap.

## Operators and spatial cancellation

The program labels the two spins in dimer i by 2i and 2i+1, with 0≤i≤8. Order the 36 pairs of distinct dimers lexicographically. Each pair has three perfect matchings of its four spins. Fix the lowest index. Match it in turn to the second, third and fourth indices in increasing order. In each case match the remaining two indices. This gives the 108 ordered entries in [matching code](controls/matching.py). A matching e acts by a permutation R_e, the product of its two disjoint spin exchanges. No sign from fermionic statistics occurs in this spin tensor product.

The R_e are real symmetric involutions. They commute with total spin and with global bit complement. Each fixes the singlet product exactly. For the internal pairing each singlet changes sign. For either crossed pairing the two dimers exchange, with zero or two order reversals. The code tests the action on the vacuum integers for each nonzero coefficient. The nine site weights u and 108 matching weights w in [the local arguments](local-args.json) define

    d = 330301440000,
    K₁ = K − (2/d)Σ_j u_j P_j − (1/d)Σ_e w_e R_e.

Both integer lists sum to zero. The matching term has no factor of two. The zero sum makes it annihilate the vacuum. The exact permutations of the four spatial stabilizer elements preserve the weight on every matching, so the whole operator preserves each character.

For each placement, apply all eight point actions to each matching. Preserve the pairing when sorting vertices and the two edges. Subtract a common even translation from every endpoint, with coordinates given by the even floors of the lexicographically first endpoint. This is a canonical key modulo even translations. Equal keys give the identical operator after summing translations, including the identical action on the four affected tensor factors. Require the total signed coefficient of every key to vanish on each placement. This proves the sum is zero on the same large tori as the original proof. One need not show linear independence of distinct permutation matrices. The [independent geometry check](controls/geometry.py) instead uses the least representative over choices of anchor. It also recomputes all stabilizer images, singlet signs and site coefficients. It finds 74 keys for the combined inventory on each placement.

The sum of the eight images of any single P_j over even translations is 4D. The same is true on the rotated placement. The [site checker](controls/site_local.py) enumerates the images for all nine positions on both placements. In each case it requires four copies of each cell dimer class. Thus the extra term contributes zero to the lattice sum on each placement separately. This remains true after multiplication by c.

Each P_j is spin invariant, is unchanged by bit complement and annihilates the singlet product. The integer weights are constant on spatial orbits, so the sum respects the original eight character spaces. Recheck local positivity on each of those spaces. The primary character columns and both transferred frames remain unchanged.

### Site subtraction

Twice P_j equals I plus the exchange S_j of the two spins. Because the nine integers sum to zero, the site part of d(K−K₁) is Σ_j u_j S_j. In the orbit basis U, start with the original integer A=dU\*KU. For every ket x and exchange j, subtract u_j times the two signed orbit phases at the row and column for x and S_j x. The code checks each permutation and skips absent orbit rows. A fixed orbit contains at most eight kets. Thus the magnitude of every partial change to an entry is at most 8Σ|u_j|. The code checks that this plus max|A| is below 2^53. The intermediate products fit signed 64-bit integers since |u_j|≤10^9. Symmetry is checked on the whole matrix.

### Matching subtraction

For an orbit basis U in magnetic number zero, let the starting integer matrix be dU\*KU. Perform the [site subtraction](controls/site_local.py). For each matching with nonzero weight, XOR the two bit positions on each of its edges exactly when they differ. The lookup checks membership and involution. For each ket x for which both signed rows exist, subtract

    w_e phase(x) phase(R_e x)

at row row(x) and column row(R_e x). This is exactly the matrix entry rule for U\*R_eU. All kets are included, with absent rows contributing zero. The sum remains symmetric. The code checks each weight has magnitude at most 10^9, and each orbit has at most eight kets. The worst added magnitude of any entry at any time is at most 8Σ_e |w_e|≤864000000000. The starting bound plus this amount must be below 2^53. All products and accumulations fit signed 64-bit arithmetic. The large dot products, vacuum test, adjusted subtraction of the triplet count, integer division and rounding enclosures retain the [range checks below](#scaling-and-residual).

## Triplet count

Number the 18 spins in SITES, with the two members of each dimer consecutive. Let S_j exchange those two members. The eigenvalues of the exchange are −1 on their singlet and +1 on their triplet. Thus 2N=9I+Σ_j S_j on the patch. This operator is spin invariant, is unchanged by each spatial permutation of the dimers and commutes with bit complement. It preserves the eight character subspaces. It kills the vacuum.

Read U as the orbit matrix, with entry U[x,row[x]]=phase[x] for each present row and zero elsewhere. Each spin exchange is computed by flipping both bits if they differ, followed by a lookup in the sorted list of kets of magnetic number zero. The program tests the image and involution. For each exchange add phase[x] phase[S_j x] to the entry for the two orbit rows, skipping absent rows. The result after including 9U\*U is exactly X=2U\*NU. The diagonal orbit weights are between one and eight. For each input orbit row at most eight terms contribute per exchange. Hence |X_ab|≤9·8+9·8=144. The orbit sums use signed 64-bit integers. Every ket has fewer than 19 bits. There are 48,620 of them. The vacuum coordinate vector has 1-norm at most 512.

Let the adjusted block be A₁/d=U\*K₁U. A trial of p billionths uses k=ceil(pd/(18·10^9)). First form A₁−kX. The code requires max|A₁|+144k<2^53 before the multiplication and subtraction, and checks the vacuum products with integer bounds. At this step the new congruence is the adjusted one with (18k/d)N/9 subtracted. Different characters may use different k.

## Scaling and residual

The [scaling routine](controls/scaled_local.py) uses A₁ in both occurrences of the adjusted numerator. The integer center for the scaled, charged block is

    A₁ − kX + floor(A₁/8963).

After division by d, the difference between the exact target and this center is in [0,1/d) entry by entry, including negative entries. The [residual test](packet/run.py) therefore charges an additional entry error of 1/d, or n/d in operator norm for a block of order n. Entrywise flooring gives no matrix ordering. The true operator annihilates the vacuum. The rounded center need not preserve this kernel.

Both integer inputs have magnitude less than 2^53. Their sum has magnitude below 2^54 and passes a separate strict 2^53 guard before conversion. The exact vacuum dot products have a 2^62 guard. Here the absolute weight sums are 4,980,964 and 14,350,364. The resulting entry change before the charge is at most 154,650,624. The charge at k = 349441 adds at most 50,319,504 in magnitude.

Let m and M be the minimum and maximum diagonal of U\*U for the block. The supplementary calculation checks the incoming primary cushion 2^−21 and uses μ = 2^−25 in its place. The [charge routine](controls/local_occupation.py) forms the center with Q + ZZ\* − (h + μ)I, with h = 3/20. It requires the residual test to succeed at cushion μm. If that test returns w₀ > 0, adding back μU\*U gives a lower bound of w₀I in orbit coordinates. This gives at least (w₀/M)I on the physical subspace, which dominates (w₀/M)N/9 because N ≤ 9I.

Use the first successful trial for each of the eight characters. If any character has no success, the calculation fails. Take

    α = min over characters of [18k/d + floor(10^12 w₀/M)/10^12].

The [output reader](check.py) also checks each reported residual against (μm − n/d)/M. The first seven metric ranges are (4,8) and the last is (8,8). These caps check consistency. The positive lower bounds themselves require the matrix calculations under the [arithmetic contract](PROOF.md#arithmetic-contract).

## From the local estimate to the lattice

On the magnetic-zero sector the eight estimates give

    cK₁ + Q + ZZ* ≥ hI + αN/9.

Separate the vacuum by its true kernel and exact orthogonality. Apply the original spin projection on the same columns, with the same cost. Both K₁ and N commute with the spin action, so the result extends to all magnetic copies. Restoring the vacuum column gives

    cK₁ ≥ h′I − WW* + αN/9.

Add the original **unscaled** transfers. Their lattice sum cancels, and the positive excess can still be discarded. The same pair test now supplies t₀(N_A + N_B)/9 in addition to α(N_A + N_B)/9. Take t₀ = t or the [strict price](STRICT.md) t₀ = t′. The lattice has 72 occurrences of each dimer in the pair sum because the shared dimers count twice. Thus

    8c(D + bS) ≥ 8(t₀ + α)D.

Divide by 8c and then by 1 − (t₀ + α)/c, after checking positivity. The resulting lower endpoint is bc/(c − t₀ − α).

## Exact combination

The [supplementary output](records/local.stdout) gives the following eight charges.

| Character | Trial in billionths | Integer k | Residual in trillionths | Verified charge |
| --- | ---: | ---: | ---: | ---: |
| (1, 1, 1) | 19043 | 349441 | 1730 | 27302558253/1433600000000000 |
| (1, 1, -1) | 19043 | 349441 | 2213 | 136516253409/7168000000000000 |
| (1, -1, 1) | 19043 | 349441 | 2682 | 136519615201/7168000000000000 |
| (1, -1, -1) | 19043 | 349441 | 2211 | 136516239073/7168000000000000 |
| (-1, 1, 1) | 19043 | 349441 | 2372 | 136517393121/7168000000000000 |
| (-1, 1, -1) | 19043 | 349441 | 1878 | 136513852129/7168000000000000 |
| (-1, -1, 1) | 19043 | 349441 | 2342 | 136517178081/7168000000000000 |
| (-1, -1, -1) | 19043 | 349441 | 17714 | 136627364577/7168000000000000 |

For each character use 18k/330301440000 plus the last downward residual in units of 1/10¹². Take the smallest charge, α. Keep the **unscaled** matrix transfers, original projected frame and all 20 reflected sectors. The only local surplus used now is α. Discard the uniform σ=14227583/1000000000000 and all other alternative local charges.

    b = 6523/10000
    c = 8964/8963
    α = 27302558253/1433600000000000
    t = 238/32853
    t′ = 842392471662563567331010350769405857457/116272387741826257500000000000000000000000

The direct result without the strict improvement is bc/(c−t−α)=275392591196405760000000/419120830542208440293933, rounded down to **0.657072068**. For the stronger estimate the same two-side comparison gives the price t′ before the new local term. The lattice sum, after division by 8c, is (1−p)D+bS≥0. Consequently

    p = (t′+α)/c = 52991478413268238062791622567945766047240887/7295859786024114005610000000000000000000000000
    b/(1−p) = 4759089338423529565859403000000000000000000000/7242868307610845767547208377432054233952759113
    floor(10^9 b/(1−p)) = 657072465.

The [thermodynamic limit and interpolation](PROOF.md#limit-and-enclosure) apply at this new endpoint. Rounding downward gives **131414493/200000000 = 0.657072465**. The upper endpoint 1 follows from the same Néel product estimate. The next billionth exceeds this particular lower estimate. This does not rule out a stronger bound.

## Controls

The [small tests](controls/small.py) compare signed orbit sums with direct actions on up to four dimers. The original test named `placement` in the local program fails at the earlier symmetry assertion. For a test of the final cancellation check, add (2,−1,−1) to each of the four triples starting at indices 0, 3, 6 and 9. This preserves both the total and the spatial symmetry. Both the [independent check](controls/geometry.py) and the numerical matching code reject the damaged placement sum.

The coefficients were proposed by numerical searches over restricted sets of operators and modes. The two certificate calculations use the actual integer data. They make no assumption that a minimizing physical state is in the search set.
