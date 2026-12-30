> **Method reference.** Use the formulas and arguments cited by the [G20 calculation](../../../README.md). Earlier dimensions, trial prices and diagnostic examples on this page supply no G20 charges. Use the G20 inputs, arithmetic bounds and corrections listed there.

# Optional ordinary four-four prices

This component concerns the four contact prices for masks (15,15), two axes in each of two sweeps. It uses the exact state and reciprocal gauge under the same manifest as the ordinary base and direct three-four calculations. The [code](pair44.py) replaces the former large coupled-matrix trial after the failed K12 comparison. The original K12 table remains unchanged and needs none of these tighter prices. For assumptions and invariance see the review notes, [the sign-sector construction](../d14/ARGUMENT.md) and [the positive Gram comparison](../DENSE.md).

## Reconstructing the coupled matrix

For each double wire use magnetic label m and sign t of C = TF. The state, repair, projected reciprocal gauges and ordinary operator obey the exact selection rules given in the sign-sector construction. In particular, T exchanges the ket and bra, F is the real rotation through π about y, and their product preserves the magnetic label. The action of T between opposite magnetic labels is an exact signed permutation preserving the sign t. The four-wire calculation keeps nonnegative charge leaders and reconstructs their opposites by T. On either spin list the numerical assumptions for the sign-sector construction hold, since the K12 chart, dimensions, gauge bounds and measured norms have stricter guards. An upper error radius 4·10⁻⁷ in Frobenius norm covers the assembled four-leg center even after reconstructing each opposite total charge once more.

Use side order o₁,o₂. The shared endpoint labels are p on the first map's o₁ side and b = p xor 2 on the second map's o₂ side. Let c be the first companion on o₁ and d the second companion on o₂. The first site has matrix X from o₂ to o₁, the second has the same two side orders. The product with spectators has central coordinates (c,s,d), where s is the shared index. The sign convention σ on W,S,E,N is +,+,−,−. On the exterior weight-zero restriction we have

    h = σ(c)m(c) + σ(p)m(s) = σ(d)m(d)
    k = σ(b)m(s) + σ(d)m(d) = σ(c)m(c).

In particular |h| and |k| are at most two. If t and v are the C signs on (c,s) and (s,d), and w is the exterior sign, then the central labels are forced,

    c = (kσ(c), wv),   d = (hσ(d), wt),   s = ((h−k)σ(p), wtv).

The side Gram of X in each sector (h,t) is bounded on the left by p₀I+UUᵀ and on the right by p₀I+VVᵀ. Here p₀ is the maximum of all checked positive shifts. On the right use the opposite magnetic label and the same sign. For either choice of the first side use the corresponding family in place of U or V. These families act independently on all other wires. Extend the first family by the identity on d, and the second by the identity on c. Restricting to a sector w of the central space retains the indicated spectator labels. All constraints are enforced on each factor separately by its own side label and spectator. No compression of an active spectator or of the shared summation is used.

The coupled matrix in [combine](pair44.py) is UᵀV for the extended factors. In block ((h,t),(k,v)) it has rows indexed by a first mode and a coordinate on d, with columns indexed by a second mode and a coordinate on c. It sums the product of the two factors over the coordinates on s. An absent charge/sign combination contributes zero. This gives one orthogonal block for each w. Reconstructing an opposite total charge by the T permutation on a Gram factor is sufficient. The arbitrary basis on the other side of that factor cancels in the Gram. The [small reference](test44.py) compares both blocks for every direction and sweep to direct contractions. It uses uncompressed factors on four-state virtual legs. Its log shows all eight comparisons passed, deliberately lowered controls failed, and a scalar example with true price 0.041 gave a verified trial 0.0410996211 rounded up. This control exited 0 in 0.81 seconds, with maximum resident size 200.55 MB rounded up.

## Positive bound

Use the Gram comparison in [DENSE.md](../DENSE.md#four-legs-and-four-legs). For clarity, take A = p₀I+UUᵀ and B = p₀I+VVᵀ. The squared norm is at most the top eigenvalue of A½ B A½ by monotonicity in each positive Gram. Put r = t₀−p₀² for the trial squared price t₀. For diagonal bounds D ≥ UᵀU and E ≥ VᵀV require both rI−p₀D, rI−p₀E positive definite. It suffices that

    ‖ t₀^(1/4) (rI−p₀D)^(−1/2) Uᵀ V (rI−p₀E)^(−1/2) t₀^(1/4) ‖op ≤ 1.

Indeed, the desired order is equivalent to VᵀA(t₀I−p₀A)⁻¹V ≤ I. Multiply through by r and apply

    r A(t₀I−p₀A)⁻¹ = p₀I + t₀ U (rI−p₀UᵀU)⁻¹ Uᵀ.

Upper-bound VᵀV by E and the inverse by (rI−p₀D)⁻¹. Moving the resulting p₀E to the other side gives the test. Directed upper rounding of each diagonal scale is valid because recovering its exact value uses only additional diagonal contractions.

## Arithmetic checks

Use the earlier binary64 model. Each side block has order ≤4906. The rank is at most 128, and the numerical checks in [factor_check](../dense44.py) have the same bounds as in the earlier positive Gram comparison. With the factor norm below 12, input norms below 3.1 and measured residual below 5·10⁻¹⁰, the 2·10⁻⁹ reserve on p₀ covers the rounded products. The column Gram uses a diagonal bound increased by the off-diagonal Frobenius norm and 10⁻¹⁰. The off-diagonal norm is below 10⁻⁶. The product error r(4906)·3.1² and norm errors fit this addition. Each column is repeated on an orthonormal spectator basis, so the same diagonal bound applies to each copy.

Each of at most 100 disjoint blocks in UᵀV has a product of inner length ≤37 and factor norms ≤3.1. Thus the joint Frobenius error is at most 10 r(37)·3.1² before scaling. The two row factors are positively verified by rational inequalities as in the earlier proof, both below 100. Including the entrywise scaling roundoff, the error in the scaled matrix Z is below 2·10⁻⁸. The test requires the computed norm below 40 and uses the Gram ZᵀZ of order ≤4906. It checks a Cholesky factor L of (1−2·10⁻⁶)I−ZᵀZ, with ‖L‖ < 72 and measured Frobenius residual below 10⁻⁸. The product error r(4906)(40²+72²), subtraction errors and this residual fit 3·10⁻⁸ on the square. Hence the true scaled operator norm is below

    √(1−2·10⁻⁶+3·10⁻⁸) + 2·10⁻⁸ < 1.

The power iteration and bisection only select a proposal. No eigenvalue estimate from those operations enters the proof. After square root and a 10⁻¹⁰ rounding addition, the checker takes the maximum of the two signed bounds and adds 9 times 4·10⁻⁷ for the two physical tensor radii. The norm product error is below (2·3.01+4·10⁻⁷) times that radius. An accepted price is the minimum with the separately verified product bound.
