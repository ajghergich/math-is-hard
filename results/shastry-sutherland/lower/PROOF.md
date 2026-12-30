# Primary lower bound of 32853/50000

The [primary program](packet/run.py) and [integer witness](README.md#cold-replay) give the interval **[32853/50000, 1]** for the [Shastry–Sutherland dimer transition](https://lefttosolve.com/physics/p/shastry-sutherland-dimer-phase-boundary). The [recorded output](records/primary.stdout) contains the integer bounds used below. The [strict pair estimate](STRICT.md) and [supplementary calculation](LOCAL.md) give the stronger lower endpoint 0.657072465.

Use the [arithmetic assumptions](#arithmetic-contract) throughout. An asterisk denotes the adjoint. A matrix inequality means that the difference is positive semidefinite.

## Lattice normalization

Put P_d = 3I/4 + S_i·S_j on a physical dimer d. It projects onto the triplet. On an even periodic square with n spins write D = Σ_d P_d and S = Σ_square S_i·S_j. Then H(g)+3nI/8 = D+gS. The product of dimer singlets has expectation zero in the shifted Hamiltonian. Each dimer is a singlet and different dimers have zero one-spin expectations.

Let A be the nine dimers in STAR in the program, B=R(A), R(x,y)=(1−y,x). Six dimers are shared. Let N_A and N_B count the triplets on each patch. Sum a local operator over R^k and R^k G for k=0,1,2,3 with G(x,y)=(y−1,x+1), then over every even translation. Denote this linear sum by Ω. Keep all multiplicities, including repeated placements.

Fix b=6523/10000. The local K consists of the exact Pauli polynomial of the program plus the four-element spatial stabilizer average of its ordered six-dimer overlap difference. A Pauli word at one site uses I, X, Z or XZ. The triplet projector is (3I + X⊗X + Z⊗Z − XZ⊗XZ)/4. The functions `wallpaper`, `physical` and `check_wallpaper` collect all 11,296 words modulo the even translations and compare their integer coefficients after clearing denominators. On one cell the constant is 6. Each of two dimers contributes coefficients +1,+1,−1 and each of eight positive-direction square bonds contributes b times these three coefficients. There are no other terms. The two ordered overlap lists cancel with signs +1 and −1 under the same sum, checked before applying any table entries. Thus Ω(K_A)=4(D+bS). Right multiplication by R preserves the orbit modulo translations, so Ω(K_A+K_B)=8(D+bS). Independently `check_occupation_cover` gives Ω(N_A+N_B)=72D. The 48 copies for the distinct union are a geometry control only. The six shared dimers count twice in the charge.

It suffices to find modified operators K′_A,K′_B with the same summed orbit and

    K′_A + K′_B ≥ (t/9) (N_A+N_B),      t=238/32853.

This gives (1−t)D+bS ≥ 0 and b/(1−t)=32853/50000. A uniform gap inferred on the nonvacuum of the local union is only t/9. The program checks a stronger occupation-dependent inequality. No uniform infinite-volume gap is asserted.

## Local comparison

The exact checks verify the spatial and spin symmetries, the overlap kernel on its singlet product and the full local vacuum kernel. The overlap tables are symmetric in every magnetization and commute with spin raising. The polynomial passes the commutator tests. K is invariant under the total spin action. Global bit complement is a spin rotation up to phase. In magnetization zero, use two commuting spatial reflections and bit complement. The eight signed-orbit bases are orthogonal between characters, with full rank in sum, 48,620 = binom(18,9). Inside one character the two signs from conjugating the overlap by a stabilizer element multiply to one. The unaveraged difference therefore suffices on the diagonal character blocks. The average removes every other block.

Let v be the normalized local vacuum, Q=vv\*, and Z the nonvacuum dyadic amplitude columns reconstructed with their orbit signs at denominator 2^44. The signed orbit basis U need not be normalized. For each character the program verifies the congruence

    U* [K + Q + ZZ* − (h+β+μ)I] U,       h=3/20,   μ=2^−21,

with β the accepted nonnegative increment for each character. The residual procedure below uses an entry enclosure. Its loss is strictly smaller than μ times the smallest diagonal of U\*U. Exact vacuum orthogonality Z\*v=0 and Kv=0 then give K ≥ h(I−Q)−ZZ\*. All eight arrays are checked, with ranks 712, 680, 679, 720, 681, 711, 710 and 671.

For each column labelled s, project it onto the exact spin-s eigenspace to get X. On spin r different from s, the Casimir minus s(s+1) has absolute eigenvalue |r(r+1)−s(s+1)|. The program evaluates the residual on the integer grid using the two ladder maps. Squaring and summing the divided residual bounds gives an upper bound ε on the Frobenius norm of Z−X. Projected columns of different spin or character are orthogonal. Within each equal label projection is contractive, so the maximum enclosed absolute row sum of the original Gram blocks bounds ‖X‖² by u₀². Therefore the cost in the quadratic operator is at most ε(2u₀+ε). Write h′=h−ε(2u₀+ε), W=[√h′ v, X]. We have K ≥ h′I−WW\*. Copy each spin-s multiplicity vector identically into all 2s+1 magnetic components. Both sides are spin invariant and every integer spin occurs at magnetic number zero, which extends the inequality to the full 18-spin space. Here h′ is at least 149999548358/10^12.

## Moving the local deficits

All remaining operations in this section act on multiplicity indices of a fixed spin with the identity on magnetic copies. The integer factors C₀,C₁ are scaled by 2^−34, with one extra 1 on the vacuum and no vacuum mixing. Set Hᵢ=Cᵢ Cᵢ\* and

    E = blockdiag_χ (H₀+H₁−2I),

where χ uses only the two spatial signs. The exact integer check proves E ≥ 0. Entries are at most 2^36 in absolute value before scaling. Splitting at 18 bits gives limb dot products bounded by 2^15·2^36 = 2^51. Reconstruction uses unbounded integers. Each symmetric excess block passes diagonal dominance with nonnegative diagonal or exact fraction-free elimination. A positive pivot takes a positive multiple of its Schur complement. A zero pivot must have a zero remaining row. Every division has zero remainder.

In A coordinates define the two changes

    Δ₀ = W(I−H₀+E)W*,      Δ₁ = W(I−H₁)W*.

Take K′_A=K+Δ₀ and K′_B the rotated copy of K+Δ₁. The exact orbit test `verify_transport` compares ordered sites after all four stabilizer actions on each placement. Hence each orbit sum can first average the two changes over that stabilizer. Its representation on the columns is diagonal with character χ, since spin projection and raising commute with the permutations. Averaging keeps only entries within a spatial character. The sum of the surviving coefficient changes is 2I−blockdiag_χ(H₀+H₁)+E=0. Thus Ω(K′_A+K′_B)=Ω(K_A+K_B). Locally WEW\* ≥ 0. The two modified lower estimates have deficits (WCᵢ)(WCᵢ)\*. This freedom changes the pair being tested and preserves precisely the lattice operator required.

## Pair test

The tensor embeddings extend WCᵢ by the identity on the three spectator dimers and use the common spatial order on the six shared dimers. Set

    B₀=2h′ I−(t/9)(N_A+N_B).

For c shared, l left exterior and r right exterior triplets its value is 2h′−t(2c+l+r)/9. The exact check gives h′>t and B₀>0. The two local-vacuum times spectator-vacuum columns jointly account for 2h′ on the common vacuum. Every other column is orthogonal to that vector and B₀ preserves the splitting. Drop those two columns. Call the remaining embedded matrices F₀,F₁. It is sufficient and necessary for this comparison on the complement that

    I − [F₀ F₁]* B₀⁻¹ [F₀ F₁] ≥ 0.

This is the Schur complement criterion for B₀ ≥ F₀F₀\*+F₁F₁\*. Write Dᵢ=I−Fᵢ\*B₀⁻¹Fᵢ and X=F₀\*B₀⁻¹F₁. Verify invertible Qᵢ with Qᵢ\*DᵢQᵢ ≥ I and prove ‖Q₀\*XQ₁‖ < 1. Congruence and the inequality 2‖u‖‖v‖ ≤ ‖u‖²+‖v‖² give the required positivity. Any physical direction outside the column span after conjugation by B₀^−1/2 carries the identity. The finite list of modes entails no assumption that a minimizing state lies in that list.

### Spin and reflection

Couple each dimer to its singlet or triplet and then use successive angular momentum addition. A path records all intermediate spins and triplet counts. The program constructs the coupling coefficients from exact ladder norms and highest weight vectors, so a spin change of basis repeats the same multiplicity matrix at every magnetic number. A local spin s coupled with spectator spin f contributes exactly once at each total J in |s−f|,…,s+f. Within each J, the inverse B₀ is a scalar on fixed occupations. A same-side Gram entry is thus a sum over common and internal-wing channels, repeated for the spectator paths with the same occupation. For the cross product let j denote shared spin, e and f the left and right wing spins, s and k the two local spins. The two coupled bases are ((j,e)s,f)J and ((j,f)k,e)J. Their overlap is the scalar computed by `spin_recoupling`, obtained in the highest magnetic component. Contract the common path index and exchange the internal wing index with the opposite spectator index. This accounts for the four-index transpose in `parity_matrix`.

There is one common reflection of the union. The program identifies it by the two checked local permutations and tests agreement on all shared sites, the involution on all 24 sites, each factor's commutation with its own spatial sign and both wing actions. The vacuum signs are +1 and −1. In the prescribed order each wing exchanges its first two dimers without reversing endpoints. Only the left wing reverses the last dimer, with a minus sign there for a singlet. A lone triplet in the exchanged pair gives normalized sum and difference paths. Two triplets have exchange sign (−1)^j₁₂, since the intermediate spin-one space is antisymmetric and the spin-zero and spin-two spaces are symmetric. Two singlets are unchanged. Thus the local sign times the opposite wing sign is the union parity. For each J the dimensions add to the unsplit width after deleting the common vacuum coordinate. Blocks may be rectangular. If one side is empty its cross norm is zero. The two original frames each have 295,771 columns after deletion, counted once per magnetic multiplet. All 20 nonempty (J,parity) pairs from J=0 through 9 were checked.  Higher physical spins have no deficit columns.

### Arithmetic contract

Use integer and rational reconstruction as specified in `run.py`. For floating arithmetic assume binary64 round-to-nearest, unit roundoff u=2^−53, and ordinary dot products of length k with absolute error bounded by γ(2k+2) times the sum of the absolute products, γ(m)=mu/(1−mu). The residual method allows the linear algebra routines producing proposals to be inaccurate. It does depend on this model for the operations checking those proposals. No comparison is made with a rounded printed decimal.

1. Integer assembly tests bit widths before conversion. For a proposed Cholesky factor the code checks shape, finiteness, lower triangular form and size. It clips tiny entries. In a dot of two rows, Cauchy bounds the absolute product sum by the larger row-square bound. The checker adds the entry enclosure of the target and the rounding error of the residual subtraction. For an n by n symmetric residual an entry bound e gives operator error at most ne. The tested cushion minus this loss is the reserve. Congruences use the actual signed orbit sizes.
2. For transferred frames the true projected error is at most ε times a Gram-row bound on ‖Cᵢ‖, plus the vacuum coefficient error and γ(2m+2)‖Z_full‖_F max_s ‖Cᵢ,s‖_F for the stored multiplication of maximum width m. The exact Gram traces and absolute row sums give these bounds. The displayed frame radii are about 7.88427e-07 and 7.84837e-07. The program uses the rational radii.
3. A dimer tree stage has at most four nonzeros in each row and column. Its coefficient error is at most 2u, giving stage error at most 4(2u+(1+2u)γ(8)) < 41u. Nine stages, final coupling of at most seven terms and the orthogonal wing rotation fit γ(1536) times the frame Frobenius bound. The two clips cost less than 2^−290 together. The resulting embedding error extends in operator norm over spectator and magnetic copies. A frame norm bound a and error d cost at most d(2a+d) in a same-side Gram. For the cross product use d₀(a₁+d₁)+a₀d₁. Multiply both by the maximum exact reciprocal of B₀.
4. For each same-side matrix subtract its error and clipping cost from the diagonal with outward rounding. This gives a lower center. Verify the proposed whitening against that center by enclosing both products, symmetrization and diagonal subtraction, then use the residual check. For cross entries, each contraction roundoff uses the absolute sum of product bounds for the contributing path blocks. The longest common dot, number of summands, reciprocal conversion, and recoupling coefficient grid error are included. Sum squared errors of disjoint blocks, and propagate through the two whitening operators using their verified norm bounds. Add the errors of the two extra products and all cutoffs. The reflected implementation uses restricted subblocks with the full path norms as upper bounds. A reciprocal here is greater than 1/2. A raw weighted dot of clipped components remains on a binary grid no finer than 2^−1009. Whitening inputs clipped at 2^−280, and final factor inputs clipped at 2^−400, keep checked products normal. The residual subtraction also includes the subnormal remainder.
5. Let C be the final computed rectangular block and η the total operator radius. The program verifies the smaller of the left and right Gram tests, e.g. (1−η)²I−C\*C ≥ ρI with ρ>0. Hence the exact norm is at most sqrt((1−η)²−ρ)+η. The code takes an outward rational square root and compares with 1. Here η ≤ 10244407/10^12 and every nonempty block has ρ ≥ 29745440/10^12. The exact outward upper bound on the maximum cross norm is 999985127017/10^12. The local reserve is at least 14227583/10^12. See the complete [per-block outputs](records/primary.stdout).

## Contraction and radius

The two-sided transform of a rectangular block uses all modes of its spin, sign and spectator label together. Keep the original orientation through that step. A slab partitions one side into whole groups. For fixed shared spin and occupancy, the cache key of the left component specifies its modes, including the condition that removes the vacuum, and the opposite path sign, spin and occupation. These suffice to determine the internal indices. The same holds on the right. Thus grouping does not alter the contraction. The raw product errors for disjoint rectangles add in squared Frobenius norm, as do the two whitening multiplication errors. The embedding error is charged once at full size. Only after whitening, transpose if necessary so the matrix has m rows and n columns with m ≥ n.

## Measured storage errors

Finite binary32 storage must keep the stored normal values, with exact promotion to binary64. Only below-diagonal panel rectangles use this representation. The greatest measured upper allowance for the Gram cast error before propagation is 10930840/10^12.

## Storage and error budget

Take the whitened cross Y oriented with m rows and n columns, m≥n. Split the rows into B complete slabs of maximum height L along whole whitening groups. Use column panels with starts j=0,b,2b,…, width w=min(b,n−j), and P=ceil(n/b). In this storage calculation b denotes the panel width. The diagonal square of a panel is binary64. The (n−j−w) by w rectangle below is binary32. The storage is 8D+4T bytes where D is the sum of the w² and T=(n²−D)/2. Only the lower triangle of a diagonal square is used.

Form one partial Gram at a time. For each of its panel tails, subtract the binary64 slab dot products from the previous stored values in binary64. Call the result R. Cast, set values below 2^−100 in absolute value to zero, and read back the stored values S. Measure R−S in binary64. The norm allowance E for all such storage steps is the sum over slabs of an upper bound on

    sqrt(2 Σ_tails ‖R−S‖_F²).

Within one slab the tails are disjoint. The factor of two accounts for their mirror images. Do not multiply this norm allowance by n. This calculation makes no presumption of accuracy for the storage cast.

Write Y with the final clip at 2^−400. An ordinary binary64 input of magnitude at least 2^−400 is a multiple of 2^−452. The same is true for the reloaded normal tails. Thus the dots, subtractions and later factor residuals under the ordinary rounded operations have grid 2^−904 or coarser. The positive diagonal shift exceeds 2^−40. This argument uses ordinary binary64 arithmetic, including fused multiply and add on the same inputs, without an intervening rescaling on a different grid. In `defect_square`, bound the magnitude by 2^90 before applying the exact scale 2^400. A nonzero squared value is at least 2^−1008 and below 2^980. There are at most 2^30 values. The sum is bounded well below overflow. For a computed squared sum a on k entries use

    a / [2^800 (1−γ(2k+2)) (1−u)²].

The last factor covers the subtraction before scaling. The residual already includes the ordinary subtraction allowance, so this additional factor there is conservative.

Let η be the full cross radius and set t₀=1−η. Choose the Schur cushion μ at least E+2^−15. Set s=t₀²−μ and d to its nearest binary64 value. Let M be an upper bound on the largest squared column norm of Y. By Cauchy, the sum of absolute products in each Gram entry is at most M. For the ordinary source products, updates and final shift the entrywise error is at most

    e = γ(2L+B+8)(M+|d|)+|d−s|.

This follows by expanding the recurrence for each stored entry. In addition to the source terms, each cast discrepancy enters after a subtraction and is multiplied by at most B+1 subsequent scalar rounding factors. The same bound applies entry by entry to its symmetric extension, so the total storage contribution to the operator norm is at most (1+γ(B+1))E.

## Verification of the actual factors

Reconstruct one active target panel in binary64. For earlier panel i and active panel j in zero-based panel indices, its needed rows begin at (j−i−1)b in the earlier stored tail. For the resulting slice U subtract U times the transpose of its first w rows. These are precisely the earlier columns in the active lower triangle. Propose the new lower factor square and clip it at 2^−400. Store the proposed factor tail in binary32 with the same cutoff at 2^−100. Promote this stored factor V back to binary64. Verify the active residual by subtracting V times the transpose of the new square. Strict upper entries of the square must be zero. No future factor column contributes to this lower panel. Later updates use the same stored values that were checked.

Let H bound the original stored center entries, R₀ the largest squared norm of a full factor row, and W the upper bound on the Frobenius norm obtained by summing twice the squared norms of the observed lower residual panels before taking a square root. The factor row sums use the checked factors and an allowance of γ(4n+2). All partial absolute product sums for one entry total at most R₀ by Cauchy. Each dot uses at most b terms and its result sees at most P scalar subtractions. The final operator loss is at most

    n [e+γ(2b+P+8)(H+R₀)] + (1+γ(B+1))E + W.

The checker requires this to be below μ. Thus t₀²I−Y\*Y dominates the verified factor product plus the strictly positive reserve μ minus that loss. This gives the stated cross bound even if any proposed Cholesky factor or inverse was inaccurate.

## Storage of the larger local frame

The program converts the exact integers in row slices of 1,024, with the same bound on each cast. It computes the Frobenius upper bound for the original frame before it writes any products. For a fixed spin it processes side 0 into a distinct buffer, then writes side 1 into the input array only after computing its whole row tile. The spin column sets are disjoint. Each output cell is used only after its original contents have had their last read. The first column stays at the vacuum value throughout. The transfer coverage checks use the integer factors and do not read the overwritten rows. Hence the previous transfer bounds apply. The chosen panel width is 640 with a row target of 2,400. An oversized individual group stays intact. The error formulas use actual maximum group height and actual panel count.

The program also takes k₀ and k₁ as the maxima of the rational square-root norm bounds used by each side's whitening. It uses k₀k₁ in every cross radius and prints the upward integer ceiling of 10¹²(k₀²+k₁²). The [strict-price calculation](STRICT.md) uses this field. The base endpoint needs no additional extrapolation.

## Additional local reserve

Let U be a signed orbit matrix. Write m and M for the smallest and largest diagonal entries of U\*U. Each block has a trial increment β of 14, 11, 6 or 0 millionths. Use a proposal only after its own residual check passes. The congruence for that block uses h+β+μ in place of h+μ. Let w be the strictly positive return of `prove_positive`. The bound on the congruence error, including the residual of the proposed triangular factor, is at most μm−w. Adding back μU\*U gives

    U* [K + Q + ZZ* − (h+β)I] U ≥ wI ≥ (w/M) U*U.

Here μ is the local cushion. The check therefore returns β+w/M. Use the minimum over all eight characters. Let σ be the downward integer bound on that minimum in units of 10^−12. Vacuum orthogonality and the same spin repair cost give

    K ≥ (h′+σ)(I−Q) − XX*
      = h′I − WW* + σ(I−Q).

The comparison on magnetization zero extends to all magnetic copies by spin invariance. The extra term is untouched by the transfers. Since N_A≤9(I−Q_A) and N_B≤9(I−Q_B), the two additional terms dominate σ(N_A+N_B)/9 on the union. Only the nonvacuum projector is being used here. No mode-weight or rounding estimate from the search enters.

Consequently the primary pair calculation at price t remains valid. When the separate strict comparison supplies the price t′=t+λ(L−t), both estimates apply to disjoint terms of the same lower bound. Their sum gives t″=t′+σ, with the same b and the same ordered lattice sum. This conclusion needs the downward bound on σ, not the displayed three-significant-digit block estimates.

The accepted increments in program order are 7/500000, 7/500000, 7/500000, 7/500000, 7/500000, 7/500000, 7/500000, 7/500000. The downward field gives σ = 14227583/10^12. The primary comparison discards this extra term. The [supplement](LOCAL.md) replaces this local term entirely. Only the [strict pair price](STRICT.md) is carried forward.

## Limit and enclosure

All placements embed on each sufficiently large even torus, for example even side at least 8 as checked by the spans. Ordered equalities modulo even translations stay equal upon periodization. The finite inequality gives shifted ground energy at least zero there. The product gives equality. Deleting or adding the boundary bonds between open boxes and tori changes the operator norm by at most a fixed constant times the perimeter, since the interactions have bounded range and norm. Dividing by the area gives the same thermodynamic energy. For 0≤g≤32853/50000 the shifted operator is a convex combination of D and the verified shifted operator. The product still attains −3/8 per spin. For g>1 the square-lattice alternating product with opposite spins on neighboring sites has energy 1/8−g/2 per spin, strictly less than −3/8. This gives the upper 1 in the stated interval independently of the separate upper-bound study.
