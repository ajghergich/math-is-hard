# Strict pair estimate

The [primary run](records/primary.stdout) gives a strict bound on a matrix norm. The unused margin increases the coefficient of the triplet count from t to t′. This calculation uses no local margin. All numerical inputs here are outward integer bounds.

Use the [primary comparison](PROOF.md#pair-test). Here B denotes its matrix B₀. The price is t, the nominal shift is h, the effective shift is h′, the positive reference is B, and the embedded factors F₀,F₁ concatenate to F after common-vacuum deletion. Let G = F\* B⁻¹ F on the retained coefficient space. Let r < 1 be the upward enclosure of the largest whitened cross norm. Each whitening is a direct sum of the small matrices checked by the program. Denote by kᵢ the maximum of the verified rational norm bounds on side i. Thus k₀k₁ is `qnorm` in the verifier. The diagonal inequalities and I−Gᵢᵢ ≤ I force kᵢ ≥ 1 because at least one small matrix on each side is nonempty.

## A bound from the integer outputs

Write p for the nonnegative projection allowance and a for `sqrt_up(bound)` in `make_priced_frame`. By construction h−h′=p(2a+p). The original frame error is at least p. Its norm bound is at least a by monotonicity of `sqrt_up`. In `transfer_frames` each of these bounds is multiplied by a quantity at least one because the vacuum coefficient is included in `op2`. Subsequent error terms are nonnegative. Thus the two embedding radii dᵢ satisfy dᵢ ≥ p, and the transferred norm bounds aᵢ satisfy aᵢ ≥ a.

In the unbiased occupation test the maximum reciprocal is exactly 1/[2(h′−t)], attained at all twelve triplets. In each nonempty cross block the charged radius η includes

    k₀ k₁ [d₀(a₁+d₁)+d₁ a₀] / [2(h′−t)] ≥ k₀ k₁ (h−h′) / [2(h′−t)].

The effective shift field is floor(10¹² h′). Therefore if its reported value in those units is d, set L=d/10¹² and U=(d+1)/10¹². Use this estimate only if t<L≤h′<U<h. With R the minimum of the upward printed bounds for η, converted from the same units, conclude

    k₀ k₁ ≤ M = 2R (U−t) / (h−U).

Although R is a minimum, every block charged the same global product term. The use of (U−t)/(h−U) is valid by monotonicity. It follows that k₀² + k₁² ≤ 1+(k₀k₁)² ≤ 1+M², by (k₀²−1)(k₁²−1) ≥ 0. If the trace also prints a separately verified upward enclosure for k₀²+k₁², take the smaller of these two upper bounds. Call the chosen bound T.

## Return to the physical space

Set λ=(1−r²)/T. In the whitened coordinates the quadratic form of I−G is at least x²+y²−2rxy on a vector with side lengths x,y. This dominates λ(k₀²x²+k₁²y²). Both remaining diagonal coefficients are nonnegative and the determinant is

    1−r²−λ(k₀²+k₁²)+λ² k₀² k₁² ≥ 0.

This argument also covers a missing side. The maps are invertible, and λ(k₀²x²+k₁²y²) dominates λ times the original squared norm. Consequently I−G ≥ λ I. The rectangular matrix B⁻¹ᐟ² F has squared norm at most 1−λ. Hence B−FF\* ≥ λB on the complement of the common vacuum.

Let N=N_A+N_B, with shared multiplicity two. On that complement B = 2h′I−tN/9 ≥ (L−t)N/9 because N≤18I and h′≥L. The modified pair therefore dominates t′ N/9, for t′=t+λ(L−t). The original pair inequality here refers to the modified operators with the stabilizer transfers. On the common vacuum the new right side vanishes and there is no coupling. The same orbit sum, interpolation and boundary argument apply to b/(1−t′), with b=6523/10000. Round the resulting rational lower endpoint down if desired. This extension does not claim an infinite-system gap.

## Exact price used in the supplement

The [arithmetic helper](controls/strict.py) selects the smaller upper bound on the sum of squared whitening norms. In this run the directly printed sum wins. With the values from the primary output,

    t = 238/32853
    L = 149999548358/10^12
    r = 999985127017/10^12
    T = 7078342175255/10^12
    λ = 29745744794376681711/7078342175255000000000000
    t′ = 842392471662563567331010350769405857457/116272387741826257500000000000000000000000.

For an additional consistency check, the [sector reader](controls/trace_bounds.py) uses the rounded radius and reserve of each of the 20 sectors. The function

    η + sqrt((1−η)²−ρ)

decreases in both variables on the range used here. For its upper bound use the printed radius minus one trillionth, the printed reserve and an allowance of 2^−80 for the upward root in the program. For a lower bound use the printed radius and the printed reserve plus one trillionth. The reader encloses the square roots on a separate grid of step 2^−106 and checks consistency with the reported aggregate. The sectors alone give the weaker upper bound 999985127018/10^12. Both cross bounds give the same billionth floor in the [combined calculation](LOCAL.md#exact-combination).

The [joint reader](check.py) uses the whole pair output together with the supplementary output. The arithmetic helper by itself does not verify execution or matrix positivity.
