# How the order-ten census works and why it is exact

**Question.** Over all symmetric 10 × 10 matrices with entries 0 or 1, any diagonal, and nonzero determinant, what is the largest sum of squares of the entries of the inverse, and how many labeled matrices attain it? This is the n = 10 case of Stefano Spezia's question on [OEIS A351984](https://oeis.org/A351984). Two matrices count separately when any entry differs.

Write A for the matrix, C for its adjugate and H for the sum of the 100 squared entries of C. The score is H / det(A)².

## Three methods

| Method | Goes over | Score arithmetic | Program |
|---|---|---|---|
| A | McKay's 12,005,168 ten-vertex graphs, 1,024 diagonals each | Principal minors, then finite differences of det(A + tI) | [primary.cpp](primary.cpp) |
| B | The same graphs and diagonals | Elimination modulo 1049, then integer updates of the adjugate, then a plain sum of 100 squares | [independent.cpp](independent.cpp) |
| C | The certified 274,668 nine-vertex graphs, 512 diagonals, 512 border vectors, 2 corner entries | Characteristic polynomial recursion and three quadratic forms | [border.cpp](border.cpp) |

A and B emit the same eight-byte record for each graph and diagonal, the signed determinant and then H. A singular matrix gets the marker (0, 0), because its adjugate can be nonzero even though it has no score. They hash the records in blocks of 4,096 graphs. The records total 98,346,336,256 bytes and are never stored. C shares no graph list, isomorphism test or orbit weight with A and B at order ten.

## Coverage for methods A and B

1. A labeled symmetric binary matrix is one labeled simple graph (its off-diagonal ones) and one 10-bit diagonal. There are 2^45 · 2^10 = 2^55 of them.
2. Moving rows and columns by the same permutation keeps the determinant and the score. If a permutation carries graph G to G′, it carries the 1,024 diagonals on G one to one onto those on G′. So a graph with orbit size w whose diagonals include t matrices with some relabeling-invariant property accounts for exactly w · t labeled matrices.
3. [orbits10.cpp](coverage/orbits10.cpp) computes a canonical key for each graph. Color refinement is unchanged by isomorphism, so isomorphic graphs get the same set of candidate encodings and the same least one. Equal keys give an explicit isomorphism. The number of vertex orders attaining the least encoding is the automorphism count, so the orbit size is 10! divided by it.
4. The 12,005,168 keys are distinct, so the orbits are disjoint. Their sizes sum to 2^45, so they fill the set of labeled graphs. Nothing is missing or counted twice.

This is the only symmetry reduction in A and B. The certificate does not rely on the source of the file.

## Coverage for method C

A labeled matrix of order ten is exactly one triple: its leading 9 × 9 block, the border vector v in {0,1}^9 and the last diagonal entry d. Relabeling the first nine indices carries the triples over a representative graph one to one onto the triples over any graph in its orbit. So the labeled total of any count or sum is the orbit-weighted sum over the 274,668 nine-vertex graphs, all 512 masks, all 512 vectors and both d. The nine-vertex orbit table is the one [certified for order nine](../../symmetric-binary-inverse-9/evidence/coverage/COVERAGE.md), and the program rechecks that its orbits sum to 2^36. C visits 144,005,136,384 triples.

## Exact arithmetic

**Size of the numbers.** Border a binary k × k matrix A with a first row and column of ones and put J − 2A in the remaining block. The result has entries ±1 and determinant ±2^k det(A). Hadamard's inequality gives |det A| ≤ (k+1)^((k+1)/2) / 2^k. This is below 522, 196 and 77 for k = 10, 9 and 8.

**Methods A and C.** For symmetric nonsingular A with eigenvalues λ, let g(t) = det(A + tI). Then g′(0)/g(0) is the sum of the 1/λ. Since (g′/g)′ at 0 is minus the sum of the 1/λ², the score is (g′(0)² − g(0) g″(0)) / g(0)², and H = g′(0)² − g(0) g″(0).

- |g′(0)| ≤ 10 · 195, since it is a sum of ten principal minors of order 9.
- |g″(0)| ≤ 90 · 76, since it is twice a sum of 45 principal minors of order 8.
- So H ≤ 1950² + 521 · 6840 < 2^23. All 32-bit steps are safe. Score comparisons multiply H by a squared determinant in 64 bits and stay below 2^42.

In A, the coefficient of a product of diagonal variables in det(B + diag x) is the complementary principal minor of the zero-diagonal matrix B. Summing coefficients over subsets gives the determinant at every mask. Each intermediate table entry is itself such a determinant or a principal minor. The polynomial has degree at most one in each variable, so finite differences give g′(0) and g″(0) exactly.

In C, the Faddeev–LeVerrier recursion gives integers c_k and integer matrices M_k with det(tI + A₉) = Σ c_k t^k and adj(tI + A₉) = Σ M_k t^k, for singular A₉ as well. Every division is checked, and so is the closing identity. Then g(t) = (d + t) det(tI + A₉) − vᵀ adj(tI + A₉) v. Its first three coefficients come from vᵀM_k v for k = 0, 1, 2.

**Method B.** 1049 is a prime above 2 · 521, so a determinant or cofactor is the only integer in [−524, 524] with its residue. Starting from a nonsingular A, let B = A + s e_k e_kᵀ with s = ±1 and v = C e_k. If d′ = det(A) + s C_kk is nonzero, then adj(B) = (d′C − s v vᵀ) / det(A). Every division is checked. A mask that no nonsingular neighbor reaches is eliminated directly, so every mask is decided.

The update numerator is at most 521 · 195 + 195² = 139,620 and H is at most 100 · 195² = 3,802,500. Products modulo 1049 stay below 1,100,000.

**Intermediate values in method C.** Each coefficient of det(tI + A₉) is a sum of at most 126 binary minors bounded by 195, so it is at most 24,570. Each entry of a coefficient of the adjugate is a signed sum of at most 70 minors bounded by 76, so it is at most 5,320. Then entries of the matrix products are at most 47,880, their traces at most 430,920, and any partial quadratic form at most 81 · 5,320 = 430,920. All fit in 32 bits.

**Weighted sums.** Weighted counts are at most 2^55 and fit in 64 bits. The determinant sums use 128 bits.

## Checks that use no scoring program

- A determinant is odd exactly when the matrix is invertible modulo 2. The number of invertible symmetric 10 × 10 matrices over the field with two elements is 2^55 · ∏ (1 − 2^(1−2i)) for i = 1 to 5, which is 15,121,129,224,011,776. The labeled count of odd determinants must equal it.
- [moments.cpp](moments.cpp) expands det(A) and det(A)² over permutations and sums over all matrices in closed form. It gives −33,249,231,623,946,240 and 5,937,338,600,734,588,928. The weighted census sums must equal both.

These three checks test the determinants, the orbit weights and the coverage together. They do not test H. The matching block digests for A and B check H for nonsingular matrices and the (0, 0) marker for singular matrices. C checks the maximum and winner count.

## Controls

The [control script](controls.py) runs A and B at orders 1 through 9 and C at orders 2 through 9. A and B give the known maxima at orders 1 through 9, and C agrees at orders 2 through 9. A and C give the known labeled counts over the same ranges. B takes no orbit weights, so it has no labeled count. A and B reproduce the [published order-nine](../../symmetric-binary-inverse-9/) record digest, and A also reproduces its published invertible count for each graph. A direct enumeration with integer cofactors covers every labeled matrix at orders 1 to 5. The controls detect seven damaged inputs. [Control output, at the top of the full replay log](full-replay.log)

## What the two commands check

The quick check verifies the evidence files against SHA256SUMS, compares the recorded block digests and summary totals, inverts the winner exactly and recounts its simultaneous relabelings. It reads the separate row and column classification from the saved file. Only the full replay regenerates the graph coverage and checks all scores or singularity decisions.

With `--full`, [verify.py](verify.py) rebuilds every program, runs the controls, certifies the graph list, reruns all three methods and compares every output with the recorded files. Three outputs are too large to publish here: the canonical keys, the orbit sizes and the invertible count for each graph. The full replay compares them with SHA-256 values stored in [verify.py](verify.py).
