> **Method reference.** Use the formulas and arguments cited by the [G20 calculation](../../../../README.md). Earlier dimensions, trial prices and diagnostic examples on this page supply no G20 charges. Use the G20 inputs, arithmetic bounds and corrections listed there.

## 1. Exact finite state from a rounded tensor

The raw ket at a cell has one physical index p of size 16 and four virtual indices in west, south, east, north order. Let A denote this local vector. In the search each single-leg density is the same r = diag(s²), with s positive and sum s² = 1. The virtual vector space consists of integer spin multiplets. A intertwines the two incoming legs with the physical and two outgoing legs. The tree11 representation contains two singlets and three triplets. The physical positions, in order, are bottom left, bottom right, top left, top right.

A checker need only use a nearby **exact** locally invariant and canonical tensor. Use exact real multiplicity coefficients and the usual normalized Clebsch–Gordan maps. Choose rational positive s of unit length, constant within multiplets. For instance use the rational parametrization of the sphere with the spin degeneracies in its quadratic form, based at the first singlet. For a small scalar a below one require

    R_e = r - a Tr_(all but e) |A><A| >= 0

for each leg e. Their traces are the same number τ = 1 − a ‖A‖². Use the mixed local tensor

    a |A><A| + τ (I_phys/16) ⊗ product_e (R_e/τ).

Omit the second term when τ is zero. This repairs all four marginals simultaneously and preserves spin invariance. Each tensor needs an exact interval check of the four residuals. A full-rank virtual r makes a strict check possible near the numerical proposals. This repair has not been run. It slightly changes the activities.

Multiply each ket and bra leg i by 1/√s_i. Join neighboring legs by a maximally entangled bra on the kets and its adjoint on the bras. On the edge of a finite square box contract the remaining leg by diag(s). This is a positive physical operator, as can be seen by purifying each local tensor and projecting its auxiliary pairs. Normalize by its trace. Below, the site-removal estimate must show that this trace is nonzero. The first-order calculation uses all three spin directions, or three times the z correlation with exact spin symmetry.

Let T denote the double tensor with the physical spin traced out. Each open double index has dimension p = d², where d is the virtual dimension. Write e for the unit vector obtained by vectorizing diag(s) and Q = I − eeᵀ. Closing all four legs of T by e gives 1. Leaving just one leg open gives e. Replacing the physical trace by an observable O defines T[O]. All numbers used below are per four physical spins.

## 2. Remove dangling branches at first order

Use a formal variable t with t² = 0. The coefficient of t records an unnormalized energy insertion. Subtract the tree expectation on each bond or cell. Let h be the expectation of the four internal g-weighted edges with four e boundaries. On each link in direction i let b_i be its expectation with the six other legs closed by e. A horizontal or vertical link contains two bonds of strength g and one diagonal of strength 1. The reference energy is h + b_east + b_north.

The following symbols are local. The reverse of direction i is i*. Let M_ij be T open on i,j, with the other indices closed by e. Let z_ia be T[S_a^z] open on i. Write J_i for the oriented coefficient matrix of the three link bonds. The tests use V[S^z] and 3J_i. The same formulas use all three axes separately. Define the incoming field on a missing edge i at a vertex by

    C_i = T contracted at i with u_(i*)
          + sum_ab 3 J_i(a,b) T[S_a^z] contracted at i with z_(i*,b)
          − b_i T contracted at i with e.

Choose the four vectors u_i perpendicular to e. To obtain u_i, leave leg i free, close the others by e and add the centered internal insertion and all C_j with j ≠ i. This is a linear system with blocks Q M_ij Q multiplying u_(j*). Its component along e vanishes by the definitions of h and b_i. See Cavity.responses in cycle.py. A checker can enclose the inverse by validating a proposed inverse residual. An approximate right-hand side alone does not suffice.

For an edge subset F of a box, keep the ordinary contraction on F and use e on both ends of every omitted link. Include the centered internal terms at every vertex, a centered link insertion on every retained link, and C_i on every missing incident side including the exterior. Call this dual-number contraction Z(F). It factors over components, its isolated vertex is 1, and a leaf can be deleted with its sole edge. Indeed the leaf emits e at order zero and u_i at order one before adding its link. The link and the leaf then produce exactly C_(i*) at the surviving vertex. This explains why a square insertion with a frozen exterior would miss some terms.

The exterior fields in the full open box are artificial, but they change the energy by at most a constant times the boundary length. Every one is a change of one boundary matrix, possibly accompanied by a bounded physical spin at that vertex. The original boundary matrix diag(s) is strictly positive. Conjugate each change by diag(s)^(−1/2) on both sides and take the operator norm, times the physical observable norm. This bounds its normalized expectation against any positive remaining state. The same estimate handles a finite translation class of every sign. Thus a strict negative limiting comparison gives a finite box of sufficient size. Tile with independent copies, allowing the bounded omitted physical links per boundary. A checker should supply an explicit size from the margins and these constants.

## 3. A site-removal inequality for the normalization and energy

Define w(F)+t d(F) by summing (−1)^(|F|−|B|) Z(B) over B contained in F. This is the coefficient of F after expanding retained links about independent tree boundaries. It vanishes for a graph with a leaf and factors over disjoint components. The full box contraction is the sum over collections of vertex-disjoint connected nonempty edge sets P with minimum degree two of the product of their activities w(P)+t d(P). These sets are called polymers here. Two intersecting loops cannot simply be multiplied as independent terms.

Fix 0 < q < 1 and a = 1/(1−q). Use n(P) for the number of vertices. A sufficient condition is

    sum_{P containing the origin} |w(P)| a^(n(P)−1) <= q.              (1)

For every finite region, divide its ordinary partition sum by that for the same region without a chosen vertex. The ratio equals 1 plus the sum over polymers through that vertex of their weights times the remaining partition sum divided by the denominator. Induction on the number of vertices bounds the absolute value of each remaining ratio by a^(n−1), by deleting the n−1 other vertices. Equation (1) puts every ratio in [1−q,1+q]. In particular the normalization is positive.

The derivative of the log of the full sum is exactly the sum of d(P) times the ordinary partition sum with P removed divided by the full one. That ratio differs from 1 by at most a^n−1. Count each translation class once per cell. For a finite set S of short translation classes, keep their signed d(P) and charge |d(P)|(a^n−1) as error. For every other class charge |d(P)| a^n. A finite box can only reduce each absolute count. For the signed short sum, account for missing translates at the boundary by the diameters of the finitely many shapes.

Therefore, a negative value of

    3/2 + h + b_east + b_north + sum_{P in S} d(P)
        + sum_{P in S} |d(P)| (a^n−1) + sum_{P outside S} |d(P)| a^n    (2)

is sufficient for the requested upper endpoint. The first sum in (1) counts a shape n times. The sums in (2) count it once. This avoids the need to approximate the complete infinite environment by a corner tensor.

## 4. A finite simple-cycle tail

Use entry side i and next entry side j to label a step. Its exit side is j*. The nonbacktracking condition excludes j=i*. Put X_ij = Q M_(i,j*) Q, setting forbidden steps to zero. The cycle norm activity is tr(product X) since M = eeᵀ + X. For an insertion at one vertex, take the two-leg coefficient with the centered internal term and the two missing-side fields. Project it on both ends by Q and call it A_ij. For a marked edge take the two-site contraction of the three spin-link insertions minus the tree link expectation times the unperturbed pair, with Q only on the two **outer** legs. Call this B_ijk. Its inner leg is complete. Closing the unmarked path kills the vacuum terms because each insertion has zero vacuum contraction. One can put

    D_ijk = A_ij X_jk + B_ijk

at a marked start and leave n−2 ordinary steps. The sum of these n traces is d(P). walk_tail.py and simple.py implement this formula. Both the raw and the spin-reduced version are compared with the direct cavity calculation. Twirling the z-pair insertion does not change its trace against an invariant remainder. Each spin k contributes its multiplicity-space trace times 2k+1. The three orders for tree11 are 13, 21 and 9.

For each spin block of order m, set P_0(c,b)=I if c=b and zero otherwise. Use

    P_(l+1)(c,b) = sum_j X_cj P_l(j,b) X_cjᵀ.

It sums YYᵀ for all l-step remainders from c to b. For given i,j,k let N count spatially closing n-step nonbacktracking walks with those first labels and no earlier return to the origin. Discarding this last restriction in the matrix sum is safe since every summand is positive semidefinite. Cauchy–Schwarz bounds the total absolute trace over simple paths in the group by

    sqrt(N m tr(D_ijk P_(n−2)(k,i) D_ijkᵀ)).

Use X_ij X_jk in place of D to bound the corresponding norm activities. Sum labels and spin weights. Divide by two for the two orientations. This gives the rooted norm sum in (1) because every marked vertex is counted. For (2), the sum over starts is already the sum over the n possible positions of the differentiated term, so this gives the per-cell derivative sum. Only the orientations must be divided out.

For the infinite remainder find positive matrices H_i=L_i L_iᵀ with

    sum_j X_ij H_j X_ijᵀ <= r H_i,     t0 = sqrt(3r) < 1/a.

Check the four inequalities exactly or by validated Cholesky. Replace X_ij by L_i^(-1) X_ij L_j. This preserves cycle traces. The sum of squared Frobenius norms of all l-step paths from a fixed start is at most p r^l. There are at most 4·3^n rooted walks. Cauchy–Schwarz gives 2p t0^n for the rooted absolute norm after dividing by two. For a fixed marked insertion Y spanning l=1 or 2 steps, summing the squared Frobenius norms of its products with all admissible remainders gives at most r^(n−l) ‖L_start^(-1) Y L_end‖_F². Thus the per-cell absolute derivative is bounded by the sum over l of

    sqrt(p 3^l sum_Y ‖L_start^(-1) Y L_end‖_F²) t0^(n−l).

The prototype pads these constants further. Multiply by the powers of a in (1) and (2), then sum the geometric series over even n. This calculation needs no matrix on a whole cylinder.
