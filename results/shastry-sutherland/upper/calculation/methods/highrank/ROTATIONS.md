> **Method reference.** Use the formulas and arguments cited by the [G20 calculation](../../../README.md). Earlier dimensions, trial prices and diagnostic examples on this page supply no G20 charges. Use the G20 inputs, arithmetic bounds and corrections listed there.

# Rotating an isolated mark

These refinements use the hypotheses and coordinates of [the K12 local comparison](LOCAL.md) at 13563/20000. They concern one marked occurrence at a time, including an occurrence in the redistributed table. Read the original bounds first. Keep its arithmetic assumptions, state identifier and gauge. The refinements require the same gauge to commute with all spin rotations on **every spectator**. The interior raw axis of a marked crossing has no gauge. An unverified native gauge does not suffice.

## A whole mark on an open block

For a closed diagram take the group containing the unique mark and write its exact open tensor as Y. The unmarked complement has tensor C on the dual spaces of those legs. The pairing is invariant, and C is invariant by the argument in LOCAL.md including the exact repair and e closures. If R is a simultaneous rotation on all exposed legs, then ⟨C,RY⟩=⟨C,Y⟩. This equality survives contraction in either sweep. First take this equality for the unweighted closed diagram. Then insert all reciprocal gauges. Multiplying by these gauges preserves the scalar and the local rotations commute with them. The same identities hold for the gauged Frobenius products below.

The exact Y is invariant under rotations around the physical z axis. Each physical field, chosen S_z and omitted-site message has weight zero. The corrected response has weight zero by uniqueness. Select two rotations R₁,R₂ carrying the z axis to the x and y axes. The average

    T = (Y + R₁ Y + R₂ Y) / 3

has the same closed scalar. All three squared norms equal ‖Y‖². Every off-diagonal inner product is ⟨Y,R₁Y⟩. Indeed rotations carrying z to any orthogonal axis differ by rotations around z on the left and right. This is the same for R₁⁻¹R₂, since x and y are orthogonal. A rotation by π/2 about y has real entries in the chosen basis, so this inner product is real. Consequently

    ‖T‖² = (‖Y‖² + 2 ⟨Y,R₁Y⟩) / 3.

No restriction on the highest spin in the mark is needed. This gives a Frobenius upper estimate for each directed operator norm. It is legal to use it in both orientations, independently of the orientation and independently of the ordinary cap.

### Evaluate the mixed Gram

Write Y=Σ c Aₐ B_bᵀ with the endpoint column maps in [pairwise.py](pairwise.py). To rotate Y, rotate every spectator and put the same real orthogonal matrix on both sides of a raw seam column. It cancels on that column. A scalar seam column needs no rotation. Thus the mixed inner product uses the same Gram formula as the squared norm, replacing each AₐᵀAᵤ by Aₐᵀ(R₁Aᵤ) and similarly for B. Here R₁ includes the raw seam when present. For masks below 15 rotate the actual computed column arrays including the size-one vacuum and response conventions. The triplet rotation matrix used on each side of a double leg has rows

    [ 1/2, −1/√2, 1/2 ]
    [ 1/√2,    0, −1/√2 ]
    [ 1/2,  1/√2, 1/2 ].

The dual action is the same real matrix. Its action on a scalar copy is one. The code uses their Kronecker square.

For mask 15, the ordinary channel, centered onsite channel and vacuum channel are invariant under the simultaneous rotation including the raw seam. The response channel becomes the ordinary map on the rotated response. Each spin channel replaces S_z by S_x, and z by R₁z in the correction. This holds also on the repaired state because the maximally mixed physical part has zero spin emission. The physical S_x matrix flips bit 3−a with coefficient 1/2. A resulting spin sector has total signed charge ±1. For fixed spectator charges, get these two profiles by changing the shared-leg charge by ±1 from the longitudinal value. Omit charges outside [−2,2]. For spectator sums ±3 no longitudinal column exists, so the mixed product vanishes. For a separate squared-norm control include these remaining transverse profiles too. Transposition still relates opposite profiles since S_x and the real y-axis rotation preserve real symmetric double matrices. The code checks the full before and after squared norms in every channel.

### Mixed-product radii

Use the 8·10⁻⁶ column radius from LOCAL.md. At low degree the extra rotations cost less than 10⁻⁸ per map since at most three matrix products have length 144, the rotation Frobenius norm is 12 per double axis and the computed maps have norm below 10. Each raw S_x insertion on mask 15 is a permuted physical slice times an exact half. Use the same bounds as the S_z case, allowing the extra rotation of z or u with error below 10⁻¹¹. A 9·10⁻⁶ radius ε per new channel suffices. Bounds on computed and exact column norms use f from the original Gram plus 2·10⁻⁵. Rotation preserves the exact norm.

With those endpoint bounds x,y, put p=Σ |c|xy. The code gives both exact maps' differences from their respective computed centers radius

    δ = 1.0001 [ Σε |c|(x+y+ε) + 10⁻⁹ p + 10⁻¹⁷ ].

The 10⁻⁹ term covers perturbed coefficients as in LOCAL.md, with exact zero for a fully removed link center. Product sums on low-degree mixed Grams have shared length at most 144². The four-leg products use the same chunked Gram rules as the original computation. Thus 4·10⁻⁹ p² + 10⁻²² covers either computed squared norm or computed mixed inner product, including the last weighted sum. Use `upper` equal to the square root of the first computed squared norm including this reserve, plus δ. Both exact norms are at most upper. The additional error of either quadratic expression is at most 2 upper δ + δ². The program adds a factor of at least 1.00005 on these corrections and 10⁻¹⁵ after taking the square root. The signed centered entries in the unshifted and shifted calculations use their matching endpoint decomposition.

The [collector](polar.py) also compares both Gram results on all 54 short pairs with direct sector contractions. The direct comparison with the null insertion is a control. The inequality for the averaged Frobenius norm uses only the exact rotation and weight-zero properties.

## Spin contact between two disjoint groups

Let A_z and B_z be the open corrected spin maps at the endpoints of the marked contact. Remove both groups, leaving their shared raw wire as a free leg on each side, paired by the identity tensor in the complement. The rest of the complement, including any other common projected wires, is unmarked and invariant. It may be disconnected. For the corrected spin map the raw insertion and the correction p zᵀ each transform as the same physical vector. The first statement follows from the invariant local density by taking the partial trace with a physical observable. For the second, p is invariant, and the one-leg spin emission has the same covariance. All other joins of ordinary tensors are equivariant. Write B(A,B) for contraction with this fixed complement, including the identity on the shared wire. Then

    3 B(A_z,B_z) = B(A_x,B_x) + B(A_y,B_y) + B(A_z,B_z).

For an ordered contact coefficient 3J, one can therefore use the following normalized open tensors with the same coefficient. Append a three-dimensional index to the shared axis of each endpoint. Stack its three spin maps on this index and divide by √3. Contract the new indices by the identity. The physical y component can be complex. The scalar uses the usual bilinear wire contraction and spectral bounds use Hermitian adjoints. The transformation to real spherical-component matrices below only inserts a signed permutation on the shared three-dimensional wire.

For either sweep, direct the extra index **parallel to the existing shared wire**. Equivalently enlarge that wire by a factor of three. The contracted graph has the same vertices and the same arrows as the original directed covering. Thus an admissible order of contractions is unchanged and the usual product-of-operator-norms estimate applies. Do not add a reversed arrow. The endpoint consisting of the new stack divided by √3 has norm at most the old z price, independently at each endpoint. Indeed the x and y tensors are joint unitary rotations of the z tensor on each side of any directed cut, with equal operator norm. The square for a stack on one side is bounded by the sum of the three squared norms by Cauchy–Schwarz. Thus an original price can safely remain in a table when no new test is made for that endpoint. When a smaller cap is used, interpret **both** sides as stacked, including the side whose older cap survives. This can be done separately for each physical contact. The center, response and vacuum terms retain their original estimates. Use this improvement only for a crossing in which those two groups contain the sole spin pair. It is not a bound on a single z channel in an arbitrary marked environment.

### Small-side Grams

At a single unmarked wire opposite the enlarged side, the normalized Gram is the rotational average of A_z A_z* in that wire's coordinates. This follows from covariance of the vector map and ∫ n_i n_j = δ_ij/3 for uniform unit vectors. The rotations of the other side cancel in the Gram. In the angular basis of [gauge.py](../../ordinary/gauge.py), Schur's lemma gives the multiplicity block at spin l as

    G_l = (Σ_{m=−l}^l C_{lm}ᵀ G_m C_{lm}) / (2l+1),

where G_m is the longitudinal Gram at raw magnetic weight m. The fully rotated Gram repeats this block across the 2l+1 weights. For the contragredient orientation the representation uses the dual magnetic basis, giving the same average since the dual action is common to all multiplicities. The code converts the signed sector index back to raw m. These columns are the checked normalized integer columns of the common gauge.

For the complementary case where the smaller side is the marked wire, use the real forms

    L A_z = −(A_x−i A_y)/√2,
    Lᵀ A_z = (A_x+i A_y)/√2.

Here L is the signed total ladder from LOCAL.md. The formulas follow by differentiating U A(O) = A(U_phys O U_phys*) and using the spin commutators [S_±, S_z]=∓ S_±. These two matrices and A_z differ from the Cartesian stack by a unitary change of the auxiliary index. Their bilinear pairing uses the two crossed spherical components with minus signs, plus the z term. Their stack Gram therefore has the same spectrum as the Cartesian stack Gram.

If the signed weight of a component is h = −1,0,1 and the original marked leg has signed charge q, assign q−h to its enlarged index. It is the negative of the sum of the remaining charges. For each fixed profile on the other wires, concatenate the three marked rows with charges q = −Σ(other charges)+h. Supply zero rows for a missing but allowed component. Add the resulting Grams across profiles of equal enlarged charge. Different enlarged charges have orthogonal supports on the other wires. The largest block has order at most 36+54+36=126.

[spin.py](spin.py) applies the checked small Rayleigh test to the normalized Grams. For the explicit stack, divide by √3 and the Frobenius norm f of the computed longitudinal tensor. Each computed ladder image has norm between 0.5 f and 2 f by the guard. The normalized squared mass is at most 3. Products have effective length at most 3·144², so the normalized Gram error fits 2·10⁻¹⁰. For the multiplicity average the normalized mass is one before compression, and each C has operator norm one, Frobenius norm below 5.3 and entry conversion below 5·10⁻¹⁶ relative. The length-144² Gram product and the two products of order at most 54 per compression, summed with weights totaling one, fit the same allowance. Use the same 10⁻⁶ relative normalization slack as before.

The change from input errors to the square root of the averaged Gram norm is Lipschitz with constant one in Frobenius distance. Indeed it is the norm of the map obtained by stacking the rotated tensors with weights of unit squared sum. This expectation can also be written as a map to a space of square-integrable functions. Apply the triangle inequality to that map. In the explicit ladder implementation a radius r on A_z instead incurs at most √((1+2·6²)/3) r < 5.1r since ‖L‖ ≤ 2d ≤ 6 on d exposed legs. The two ladder evaluations use only signs, additions and submatrices of the double raising matrix. Their assembly error is below 2·10⁻⁹ f. The code independently compares every low singleton with a newly inserted physical S_x and checks the two Gram methods where both are available.

### The two-wire side at a degree-four site

For a spin contact at mask 15 take the two-wire side opposite the enlarged index. Its Gram after stacking is rotation-invariant by the same argument. For the onsite centered mark at mask 15 use either two-wire side. It is already invariant, since all four legs are occupied, H and the identity commute with rotations and no omitted-side field is present.

For any positive semidefinite invariant Gram write G as the direct sum of M_l⊗I_(2l+1) over integer spins l=0,…,4. Here each M_l acts on the multiplicity space and is positive semidefinite. Its charge-m trace ρ_m is Σ_{l≥|m|} tr M_l. Therefore

    ‖G‖_op ≤ max_{0≤l≤4} tr M_l = max_{0≤l≤4} (ρ_l−ρ_{l+1}),

with ρ_5 = 0. This only requires traces. On a fixed side, add the sector Frobenius squares with that side's signed charge m. For the spin use one third of the z contribution and two thirds of the x contribution. A rotation around z takes x to y and preserves each charge sector. For the centered site apply the last gauge on the exposed column via its Gram. A given spectator profile fixes its remaining longitudinal charge, and the gauge does not mix charges. This is why the per-sector squared norms can be added without cross terms.

[polar15.py](polar15.py) accounts separately for the missing transverse profiles and for the mirrored sectors. The sums are symmetric across ±m. The code checks this numerically, compares the total transverse and longitudinal squares and checks the agreement of the four versions of the fully gauged site charge bounds. Multiplying a computed map by the difference of the two orthogonal charge projections has operator norm at most one. If its center has norm f and error ε, the square difference therefore has input error at most (2f+ε) ε. Use ε = 8·10⁻⁶ on the spin maps and 4·10⁻⁵ on the final centered map. The measured f is below 3. Each sector square has at most 54⁴ terms. In the weighted centered calculation use the same bounds as for the original trace against WᵀW, with the sharper verified gauge norm ≤ 2.05. Specifically the column Gram error coefficient 5·10⁻¹⁰ times the multiplier norm below 33.1, plus the product and summation errors, contributes below 3·10⁻⁸ times the squared pre-final-gauge column norm. That norm is below 1.72 in the recorded K12 pair run and is recoverable from the column-square tests. These arithmetic errors and final trace differences fit 2·10⁻⁶ in addition to the input-error reserve. The full trace upper bound is independent of the earlier Frobenius bound. Keep the smaller of the two. The shifted onsite mark in the second decomposition retains its earlier value.
