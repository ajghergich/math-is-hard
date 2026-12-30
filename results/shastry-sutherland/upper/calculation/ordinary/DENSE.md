> **Method reference.** Use the formulas and arguments cited by the [G20 calculation](../../README.md). Earlier dimensions, trial prices and diagnostic examples on this page supply no G20 charges. Use the G20 inputs, arithmetic bounds and corrections listed there.

# Alternative estimates on pairs with four-leg sites

These arguments use the [gauge, radii and notation of the local check](PROOF.md). They address the cases in which the three-leg site has one exterior wire on each side, or both sites have degree four. These alternatives become usable on the state only after the corresponding calculation passes.

## Shared conventions

Place the common leg p and its companion c on the same side of the first four-leg map. The other two legs are on its opposite side. A second map has common leg b = p xor 2. The signs σ on W,S,E,N are +,+,−,−. Let z denote the ket magnetic weight minus the bra magnetic weight. The total charge on the common side of the first site is h = σ(c) z(c) + σ(p) z(p). It must meet charge −h on the other side. The function maps collects the full matrix Xₕ with these labels. Its dimensions for |h| = 0,1,2,3,4 are 5670,4536,2268,648,81. Restricting the outside of a pair to total zero on each side keeps only |h| ≤ 2 when one spectator wire absorbs h. A full Gram calculation may also retain the other charges.

The checker can generate a negative weight block from the positive one by exchanging ket and bra on every leg. This is an exact permutation on the desired tensor. The inputs and Q are real, the gauge commutes with that permutation, and the real marginal is symmetric. The corresponding center error is at most √2 MASS since a computed entry can be used at most twice, with the total positive-block squared error bounded by MASS². On a product of two sites the center error in operator norm is at most 5.0 MASS if only one site uses the permutation. If both use it, 2√2·3.1 MASS plus the quadratic error fits 9.0 MASS.

## Three legs and four legs

In [dense34.py](dense34.py), the second site has exterior wires d on the side of p and t on the opposite side. Form the Gram on (c,d). Write the second site as Y[s,d,t], with shared index s. The first Gram P has entries

    P[c,s,c',s'] = ∑ₐ X[c,s,a] X[c',s',a].

Here a combines both remaining wires and conservation makes P diagonal in total charge h. The product Gram is

    G[c,d,c',d'] = ∑ₛ,ₛ' P[c,s,c',s'] ∑ₜ Y[s,d,t] Y[s',d',t].

Enforce σ(c) z(c) + σ(d) z(d) = 0, and likewise on the primed copy. For each choice z(c), z(c'), z(s), total charge fixes z(s') and the three-leg constraint fixes z(t). The checker sums all possibilities and skips only labels outside [−2,2]. This calculation keeps all external and shared modes of the zero-weight Gram.

The center has total first-site norm below 3.1 by the check on f. The second center norm is below 1.2. The first Gram costs at most r(5670)·3.1² in Frobenius error and the second at most r(54)·1.2². Rearranging these entries makes the last operation a matrix product with inner length at most 144². Alternatively the sum of at most five blocks of lengths ≤54² has that same reserve. Its error and both input perturbations are below 4·10⁻¹⁰. A power of two rescales the matrix for the Schur test in big. The allowance 2·10⁻⁹ after scaling back pays all these errors on the square, and 5.0 MASS pays both tensor errors.

## Four legs and four legs

In [dense44.py](dense44.py), the second four-leg site has one other wire d on the side of b. The central space between the two site actions has indices (c,s,d). The zero-weight restriction on the exterior is equivalent on this space to

    σ(c) z(c) + σ(p) z(s) = σ(d) z(d).

Write k = σ(c) z(c). The second site sees charge k on (b,d). Hence the first and second sites use only −2 ≤ h,k ≤ 2. For each h,k the three raw weights are respectively k σ(c), (h−k) σ(p), h σ(d). This determines the ordering in combine. A first-site mode tensored with a spectator d can overlap a second-site mode with spectator c only in those coordinates. Sum explicitly over the common s.

Let P be the first output Gram on the central space, including the identity on d. Let Q be the second input Gram there, including the identity on c. The squared product norm is ‖P¹ᐟ² Q P¹ᐟ²‖op. Increasing either positive Gram can only increase this largest eigenvalue. For P use the equality to ‖Q¹ᐟ² P Q¹ᐟ²‖op. The function factor_check tests upper bounds P ≤ pI + UUᵀ and Q ≤ pI + VVᵀ, with U and V consisting of the retained mode columns and the spectator identities. Their columns need no orthogonality. A common p works by taking the maximum across sectors.

Suppose UᵀU ≤ D and VᵀV ≤ E for diagonal D,E. For a proposed t put r = t−p² and require both rI−pD and rI−pE strictly positive. Write A = pI+UUᵀ. Then tI−pA is positive definite. It suffices that

    Vᵀ A (tI−pA)⁻¹ V ≤ I.

Indeed this is the norm test on (tI−pA)⁻¹ᐟ² A¹ᐟ² V. Multiply the identity

    r A (tI−pA)⁻¹ = pI + t U (rI−pUᵀU)⁻¹ Uᵀ

by tI−pA to verify it. Increasing the diagonal bounds shows that the following is sufficient,

    ‖t¹ᐟ⁴ (rI−pD)⁻¹ᐟ² Uᵀ V (rI−pE)⁻¹ᐟ² t¹ᐟ⁴‖op ≤ 1.

The upper bounds D,E come from the measured diagonals of the column Grams plus their off-diagonal Frobenius norms and allowance. The rational check on each row factor gives a directed upper bound. Replacing both diagonal factors by entrywise upper bounds is safe because restoring the desired factors multiplies on each side by a diagonal contraction.

### Numerical reserves for the four-leg comparison

The matrices entering factor_check have norms below 3.1. The inner lengths for the two Grams are at most 5670 and 256. For the residual of the shifted difference the factor has norm below 12 and the measured residual is below 5·10⁻¹⁰. The reserves r(5670)·(12²+3.1²) and r(256)·3.1² with scalar rounding fit the 2·10⁻⁹ shift. The upper bound on the column Gram has allowance 10⁻¹⁰ against r(5670)·3.1² and rounding on the off-diagonal norm below 10⁻⁶. The cross product in each of at most 25 disjoint blocks costs at most r(54)·3.1². Both row factors are below 100. Repeated rescaling through at most eight trials has total relative error below 10⁻¹⁴ apart from underflow. These errors are below 3·10⁻⁸ in operator norm, including any rescaling of the initial product error.

Apply the same Schur test as in the ordinary check with n ≤ 12300, k ≤512, ‖X‖² <400, ‖U‖ <24, ε = 10⁻⁷, v = 10⁻⁵ and t₀ = 1−2·10⁻⁶. Here X denotes the scaled cross product and U a new trial subspace, independent of the mode factors above. The orthogonality discrepancy is below 10⁻⁹ + r(n)·24². The A error is below 3·10⁻⁹ from r(n)·20.1·24. The G and J errors are below 1.4·10⁻⁷ and 3·10⁻⁷. The tail addition of 10⁻⁴ covers r(n²)·400, r(nk)·401 and the A error. The Schur term has reserve r(n)·1000, and the factor reconstruction uses r(k)·30² and a residual below 10⁻⁸. All these errors fit v. Thus the operator norm of the scaled cross product is at most √t₀ plus 3·10⁻⁸, below one. The last step takes the square root of the accepted pair price squared and adds the physical tensor allowance.

### Stronger test using the fourth moment

The first run of dense44.py failed its tail condition. This was a failed sufficient test. The [revised checker](power44.py) uses the same factor inequalities and central matrix, releases unused tensor blocks before the eigenvalue trials and applies the following change to the Schur test. Take Y = XᵀX and the exact orthogonal projector P onto the span of the trial U. Let G = UᵀYU. The squared Frobenius norms of the four blocks of Y relative to P and I−P add to ‖Y‖². Thus the norm on the orthogonal complement satisfies

    ‖(I−P) Y (I−P)‖op ≤ √(‖Y‖² − ‖G‖²/(1+ε)²).

Indeed U = PU and ‖U‖op² ≤ 1+ε, which gives ‖PYP‖ ≥ ‖G‖/(1+ε). All mixed blocks have nonnegative squared norm. This bounds exactly the same lower diagonal block in the Schur test. It requires no lower estimate of a spectral gap.

The moment calculation uses 384-column slabs of X. It takes each diagonal square of Y once and each lower off-diagonal rectangle twice. The multiplication error on the lower blocks has joint Frobenius norm ≤ r(12300)·400. Copying the off-diagonal blocks multiplies this bound by at most √2. With measured fourth moment below 200 the effect on the squared norm is below 2·10⁻⁷. Each norm square in the summation has length at most 384·12300, which costs below 6·10⁻⁷ on the total, including the final positive additions. With measured ‖G‖ <15 the earlier G error and its norm calculation cost less than 5·10⁻⁶ on the square. The 10⁻⁴ addition **inside** the square root pays these errors and the scalar arithmetic. The same full block residual estimate with v = 10⁻⁵ then applies.
