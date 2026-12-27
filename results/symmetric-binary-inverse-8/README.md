# The maximum inverse score of a symmetric binary matrix of order eight

The largest sum of the squares of the 64 entries of the inverse is **2,670**. Exactly **40,320** labeled matrices attain it. They form one class under simultaneous permutation of rows and columns. The computation covers every invertible real symmetric 8 × 8 matrix whose entries are 0 or 1.

Graham and Sloane gave a matrix with score 2,646 and marked this bound as believed exact. Siddhartha Mahajan exhibited a matrix scoring 2,670 in August 2026 and left optimality open. This supplement establishes the upper bound and identifies every maximizer by exhaustive computation. Sean A. Irvine had already implemented a general exact enumeration in jOEIS in 2019. The literature reviewed through December 4, 2026 leaves absolute priority of the upper bound and classification uncertain. [Graham and Sloane, Table 1, p. 117](https://www.neilsloane.com/doc/RLG/anti.pdf#page=5) · [Their matrix (8.2), p. 121](https://www.neilsloane.com/doc/RLG/anti.pdf#page=9) · [Mahajan's note](https://github.com/Siddhartha-Mahajan/oeis-sequences-audit/blob/1417faaafff62c81b9a2df184a211275cf54a47c/entries/bound_progress/A005312/MANUSCRIPT.md) · [Irvine's algorithm](https://github.com/archmageirvine/joeis/blob/dc1ef87d120b1baeb8d345ae7e3de8b3f38b707e/src/irvine/oeis/a005/A005312.java)

The four-page paper displays a maximizing matrix and its inverse. Figure 1 shows the permutation that exchanges the two maximizing diagonal masks. [Read the paper (PDF)](paper/symmetric-binary-matrices-order-eight.pdf) · [Editable manuscript and figure source](paper/README.md)

Fable 5.2 High in Claude Desktop independently generated the off-diagonal graph classes and recomputed all scores by an integer characteristic-polynomial recurrence. Its output matched all 14,931,327 uncompressed bytes of the archived score stream.

## Reproduce the computation

Run the following command from the directory containing this README. Use Python 3.9 or later and a C++17 compiler available as `c++` with GCC- or Clang-compatible options. The command uses the Python standard library and the included data. It runs the graph check and two scoring programs in sequence. It creates its working files in the system temporary directory and removes them at exit.

```sh
python3 -B evidence/replay.py
```

The final line is `PASS full census reproduction`. A successful run checks the file hashes, rebuilds every graph orbit, recomputes every score twice, compares the complete score streams after decompression, and checks the counts and permutations below. For a shorter audit of the archived results, run `python3 -B evidence/replay.py --saved-only`. That mode reads the supplied orbit and score tables and checks both inverse products for the three archived matrix and inverse pairs. [Replay program](evidence/replay.py) · [File hashes relative to evidence/](evidence/SHA256SUMS)

| Universe | Total | Invertible | Singular | Score 2,670 |
| --- | ---: | ---: | ---: | ---: |
| Graph representative and diagonal pairs | 3,160,576 | 2,007,914 | 1,152,662 | 2 |
| Labeled matrices | 68,719,476,736 | 49,970,930,912 | 18,748,545,824 | 40,320 |

## How to read the evidence

The input has one simple graph on eight vertices per line in graph6 format. Remove the diagonal from any symmetric binary matrix to obtain such a graph. Relabeling its vertices permutes the rows and columns together, which also permutes the entries of its inverse and preserves the score. For every input graph the programs set the diagonal to each mask from 0 to 255, with bit 0 in the top-left entry. [Graph input](evidence/data/graph8.g6) · [Graph6 specification](https://users.cecs.anu.edu.au/~bdm/data/formats.txt)

The coverage program orders vertices by degree and tries every permutation within groups of equal degree. Its key is the least upper triangle among these orders. Two graphs have the same key exactly when the orders give an isomorphism between them. Fix one order giving the least key. Every other order giving that key differs from it by an edge-preserving permutation. Counting all such orders therefore counts the automorphisms. The program verifies that all 12,346 keys are distinct, including those for the 1,229 disconnected types. For a graph with $a$ automorphisms there are $8!/a$ distinct labeled copies. These orbit sizes sum to $2^{28}$, the total number of labeled simple graphs on eight vertices. All 256 diagonals on each copy give $2^{36}$ labeled symmetric matrices. For a labeled count in the table, multiply each graph's count of qualifying masks by its orbit size and sum. [Coverage program](evidence/coverage/check_coverage.py) · [Coverage output](evidence/reference/coverage.txt) · [Orbit table](evidence/reference/orbits.tsv)

The primary program uses integer determinants. For fixed off-diagonal part $B$, the polynomial $F(x)=\det(B+\operatorname{diag}(x))$ is affine in each variable. The coefficient for a subset of variables is the determinant of the complementary principal submatrix. Summing the coefficients supported on each mask gives the 256 determinants. Differences between the two values of one diagonal entry give its exact partial derivative. Summing over the eight coordinates gives the derivative in direction $(1,\ldots,1)$. Applying the same operation twice gives the second derivative. For $g(t)=\det(A+tI)$ and invertible symmetric $A$, the sum of squared inverse entries is
$$\frac{g'(0)^2-g(0)g''(0)}{g(0)^2}.$$
Indeed, write $g(t)=\prod_i(\lambda_i+t)$ using the eigenvalues of $A$. The displayed quotient equals $\sum_i\lambda_i^{-2}$, the squared Frobenius norm of the inverse. [Primary program](evidence/primary/census.py) · [Summary with both maximizing matrices](evidence/reference/primary.json)

The independent program uses elimination modulo the prime 65,537. Hadamard's inequality gives $|\det A|\le 8^4=4096$ and bounds each cofactor by $\lfloor 7^{7/2}\rfloor=907$. Both bounds are below half the modulus, so centered residues recover the signed determinant and, in the invertible case, each signed entry of the adjugate. The program checks $A\operatorname{adj}(A)=\det(A)I$ in integer arithmetic for every invertible input. It computes $H$ as the sum of squared adjugate entries and compares scores $H/\det(A)^2$ by integer cross multiplication. The Python driver also computes the winning inverses and the inverse of (8.2) by cofactor expansion and checks both multiplication orders. The controls exercise singular matrices, altered inverses, missing and duplicate graph classes, and malformed inputs. [Independent scorer](evidence/scores/check.cpp) · [Driver and arithmetic controls](evidence/scores/replay.py) · [Coverage controls](evidence/coverage/test_controls.py)

The score archive contains one line per graph and mask, in graph-file order and then ascending mask order. A singular input gives `S`. Every other line contains the signed decimal determinant, a comma and the decimal integer $H$. The complete uncompressed stream has 14,931,327 bytes and SHA-256 `24aac76b1567d97c307009f00e7fe5d5ed4eee6a8d2c150cd274dc11265efb67`. The two independent decoders used by the coverage and modular programs also agree on the digest of the 25,284,608 matrix bytes. Each byte encodes one row with column $j$ in bit $j$, counting from zero. [Compressed scores](evidence/reference/scores.txt.gz) · [Input and output digests](evidence/reference/streams.json)

The [full Lean proof](formalization/) establishes the upper bound, the single class of maximizers and the exact count of 40,320. It checks the cases inside Lean without importing the census tables. The [original witness proof](evidence/lean/README.md) checks just the displayed example and its score.

## Which matrices attain the maximum?

Only graph6 record `GCRdrs`, file line 7,200, attains 2,670. It does so with masks 15 and 23. The matrix for mask 15 has determinant −1. Its inverse is shown on the right. [Both matrices, inverses and products](evidence/reference/winners.json) · [Graham and Sloane's matrix, inverse and products](evidence/reference/graham-sloane.json)

```text
A                      A inverse
1 0 0 1 0 1 1 0         6  -4  -2  -10    9  -2    7  -3
0 1 0 0 1 1 0 1        -4   3   1    7   -6   2   -5   2
0 0 1 0 0 1 1 1        -2   1   1    3   -3   1   -2   1
1 0 0 1 0 0 1 1       -10   7   3   18  -16   4  -12   5
0 1 0 0 0 0 1 1         9  -6  -3  -16   14  -4   11  -4
1 1 1 0 0 0 0 0        -2   2   1    4   -4   1   -3   1
1 0 1 1 1 0 0 1         7  -5  -2  -12   11  -3    8  -3
0 1 1 1 1 0 1 0        -3   2   1    5   -4   1   -3   1
```

On the zero-based vertices in Figure 1, the permutation $(0\;1)(3\;4)(6\;7)$ takes mask 15 to mask 23. Only the identity permutation fixes the matrix for mask 15, so its $8!=40{,}320$ relabelings are all distinct. Taking Mahajan's rows and columns in the one-based order $(1,7,8,5,2,6,4,3)$ gives the displayed matrix exactly.

The eight integers in our encoding give the rows of Mahajan's published matrix in their original order. Bit $j$ of each integer gives the entry in column $j$, counting from zero. The low bit gives the leftmost entry. The original certificate has SHA-256 `4916ed8c70eee5ce567ced7262d3c55ee13065f88c46036e8bccdf616e6a586f`. [Mahajan's original witness data](https://github.com/Siddhartha-Mahajan/oeis-sequences-audit/blob/1417faaafff62c81b9a2df184a211275cf54a47c/entries/bound_progress/A005312/certificates/n8_witness_2670.txt) · [Our row-mask encoding](evidence/data/mahajan-row-masks.json)

## Data credit

Brendan D. McKay supplied the collection of all simple graphs on eight vertices. The included `graph8.g6` preserves the original bytes. McKay licenses the data under Creative Commons Attribution 4.0 International. [McKay's graph collection](https://users.cecs.anu.edu.au/~bdm/data/graphs.html) · [Original data file](https://users.cecs.anu.edu.au/~bdm/data/graph8.g6) · [Source license notice](https://users.cecs.anu.edu.au/~bdm/data/) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
