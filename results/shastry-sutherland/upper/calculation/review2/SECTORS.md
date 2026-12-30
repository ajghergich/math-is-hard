# Five spin sectors for G20

The numbers 15 and 20 describe the dimension of a virtual leg. The spatial lattice stays two-dimensional. Use [the construction](../review/CONSTRUCTION.md) with the parameters in this directory. Spin symmetry gives no assumption that two lattice orientations have the same activity.

## Angular representation

G20 has spins $0,1,1,1,0,2,1,0$ in order, with offsets $0,1,4,7,10,11,16,19$. Count the ordered pairs of summands of spins i and j with $|i-j|\le k\le i+j$. For $k=0,1,2,3,4$ this gives 26, 49, 31, 9, 1. Including magnetic degeneracies the dimensions are 26, 147, 155, 63, 9. These angular sectors start at 0, 26, 173, 328 and 391 and stop at 400. Within spin one the middle magnetic copy occupies [75,124). Only a scalar or a vector can be the output of an ordinary or a single spin emission from the vacuum. The internal sums include all five sectors.

Use [g20base.py](../lead/g20base.py) and [g20more.py](../lead/g20more.py). They generate specializations in memory and record the original and generated digests. There are still three spatial paths in a theta graph. An axis running over displacements from −6 to 6 has length 13 independent of angular multiplicities. The [state check](../lead/g20verify.py) tests all five sectors, deleting each in turn as a negative control. It compares all 24 short branches to [the charged calculation](../methods/highrank/d20/PROOF.md). The one-copy marginal check includes spin two. See [grams.log](../allow/first-g20/grams.log).

Use the actual reference from [local.log](../allow/first-g20/local.log). The full response field has 1,600 entries on G20 and 900 on J15. Its zero-weight subsystem has 464 and 324 entries, respectively. These counts include all four legs. The simple-cycle calculation has maximum radial dimension 49. Its center products use an error allowance of $2^{-37}$ per step in [the modified trace check](../allow/memo.py), with trace factor 7. The explicit cycles, tail and bridge calculations use the same state and the same coupling.

## Three-leg contractions

The dense center of a three-leg array has $400^3$ coordinates. This exceeds the length allowed for a single squared-norm reduction. The [magnetic calculation](../lead/mag.py) retains that limit. It represents a center by disjoint coordinate blocks. Missing entries of the center are zero. The exact tensor belongs to the ball about the center with the full-space Frobenius norm, including possible entries outside the blocks. A block norm is rounded out by the [original norm routine](../../group6785/two/frobenius.py). Squared block bounds are summed as rationals. The proposed dyadic square root is increased until its square bounds that sum. A later dense expansion uses the same norm bound, since it only copies entries and inserts zeros.

For a virtual basis vector let m be its magnetic label. On a doubled leg use $m_i-m_j$. The nine groups have sizes 1, 10, 41, 90, 116, 90, 41, 10, 1. Flatten the ket over the three specified directions to form X, with physical and remaining virtual indices as columns. The other factor Y includes the appropriate physical or local operation. The row sign is positive on west and south, negative on east and north. Classify the rows by total signed magnetic weight. The program checks that each column of the center of X belongs to at most one class. It discards the entries of the center of Y outside the corresponding rectangles and charges their full Frobenius norm $f$. The remaining product is block diagonal. Its storage offsets use the two row numbers within that class, followed by the explicit permutation to three doubled legs. The index calculation uses fewer than $2^{24}$ entries and products of indices below the signed 32-bit limit.

Write $N_X$ for the norm bound on a center, $r_X$ for its radius and $c_X=N_X+r_X$. For the product of Y with the transpose of X the new radius is
$$
 c_Y r_X + (r_Y+f+\gamma_\ell N_Y)N_X+400^3\,\epsilon_{\rm tiny}.
$$
Here $\ell\le320$ is the original number of columns, $\gamma$ is the original dot-product allowance and the last term is the archive's underflow charge. The two input errors follow by adding and subtracting the product of exact Y with the center of X. On each retained block use the absolute matrix-product error. Summing the squared errors over disjoint blocks gives the same Frobenius product bound by Cauchy–Schwarz. Multiplication by a and the rank-one correction use the exact fractions and the original scalar and outer-product error rules.

For a matrix acting on an axis, keep one of the two signed magnetic matches or assign each output row its dominant input group. Let f be the norm of the rest of the matrix center. For an input tensor X and acting matrix B the radius is
$$
 c\,r_X+(r_B+f+\gamma_{400}N_B)N_X+400^3\,\epsilon_{\rm tiny}.
$$
Here c is a bound for the exact operator norm, supplied as 1 for an orthogonal change of coordinates or an orthogonal projection, and otherwise $c_B$. This follows by the same product decomposition. The sign choice and the dominant-coordinate choice require no exact symmetry of rounded entries. A missing repair or vacuum center outside zero weight must pass an exact zero test. The input radius remains unchanged. Addition uses both radii and the entrywise rounding allowance. Permutations are isometries.

The [driver](../lead/magnetic.py) uses these arrays until the angular partition. Within an angular block the compact step may choose proposed columns by a smaller singular-value problem. It can charge the entire norm of a skipped block. Otherwise it constructs the product back in the original coordinates and bounds the residual, including multiplication and subtraction errors. This argument does not require the eigensolver to return exact vectors or the projection to be orthogonal. Keep the residual check for every call.

## Controls and limits

[The control](../lead/magtest.py) uses fixed legs 0, 1, 3. On [J15](../lead/sector-j152.log) it compares the ordinary, spin and local terms, the rotated local tensor, a vacuum leg and the adjacent marked link with the dense calculation. Each comparison also rejects a perturbation of $10^{-4}$. The [F17](../lead/sector-f17.log) and [G20](../lead/sector-g20.log) checks use one full junction and six angular roles. The production code separately constructs all four junctions and requires 144 emissions. These controls test implementation and specialization. They do not establish a floating-point error model. Use the numerical assumptions of the accompanying report throughout.
