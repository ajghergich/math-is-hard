# The maximum inverse score of a symmetric binary matrix of order nine

Exactly **362,880** labeled symmetric binary matrices of order nine attain the maximum inverse score of **16,843**. Every winner comes from the same matrix by permuting its rows and columns together. Only the identity permutation leaves that matrix fixed. The winners also form one class if rows and columns may be permuted independently. This exact finite computation gives the ninth term of OEIS A351984, $a(9)=9!$. [OEIS A351984](https://oeis.org/A351984)

The sequence counts symmetric binary matrices whose inverse has the largest sum of squared entries. For a symmetric matrix, that sum equals the sum of the inverse squares of the singular values, which is the wording of the OEIS entry. Stefano Spezia, the author of the sequence, asked on December 5, 2026 whether $a(n)=n!$ at every order. Orders one through nine now agree. The statement for every positive order remains open. [Spezia’s question in the OEIS history](https://oeis.org/history?seq=A351984)

| Order | Maximum score | Labeled matrices attaining it |
|---:|---:|---:|
| 1 | 1 | 1 |
| 2 | 3 | 2 |
| 3 | 7 | 6 |
| 4 | 16 | 24 |
| 5 | 46 | 120 |
| 6 | 138 | 720 |
| 7 | 624 | 5,040 |
| 8 | 2,670 | 40,320 |
| 9 | 16,843 | 362,880 |

The order-eight row is the published order-eight census. The enumeration program inside the sixth-term checks computes orders one through seven, although a passing run prints only its order-six line. The auditor’s own enumeration, described below, reproduced rows one through eight. Graham and Sloane’s Table 1 lists 16,162 as the best symmetric score they knew at order nine. [Order-eight census and paper](../symmetric-binary-inverse-8/) · [Sixth-term correction and both checks](../oeis-a351984-order-six/) · [Graham and Sloane, Table 1, p. 117](https://www.neilsloane.com/doc/RLG/anti.pdf#page=5)

## The winning matrix

The rows below give the first winning record in the input order. Its determinant is $-1$. Its inverse has integer entries whose squares sum to 16,843.

~~~text
100111001
010011111
001011110
100100111
111010100
111001011
011110001
011101000
110101100
~~~

Exactly two graph and diagonal combinations attain the maximum. Both use the simple graph on line 261,031 of McKay’s file, encoded as HCzbrjU in graph6. The diagonal masks are 63 and 207, with bit 0 in the first row. In zero-based indexing, reading the rows and columns of the displayed matrix in the order 3, 1, 2, 0, 7, 6, 5, 4, 8 gives the second winner. Each of the $9!$ simultaneous labelings of the first winner is distinct. As a separate count, this underlying graph has 181,440 distinct labelings, each with two winning diagonals. Both counts give 362,880. [Winning records](evidence/primary-summary.txt) · [Matrices, verified inverses and permutations](evidence/classification/classes.json)

Allowing rows and columns to move independently gives some nonsymmetric matrices. The checker counted only the symmetric results of those operations. For the representative, just one independent pair of permutations fixes it and just one row permutation with columns fixed gives a symmetric matrix. The resulting independent class contains exactly $9!$ distinct symmetric matrices. [Classification and counting argument](evidence/classification/CLASSIFICATION.md)

## Exhaustive coverage

The score is the sum of the squares of all entries of the real inverse. The census allows every symmetric zero-one matrix of size nine, including either diagonal value at each vertex. Singular matrices have no score. A simple graph records the off-diagonal ones. Its simultaneous vertex relabelings preserve the score. A separate checker established that all 274,668 graphs in the input are distinct up to relabeling and that their orbit sizes sum to $2^{36}$, exactly the number of labeled simple graphs on nine vertices. Every graph gets each of the 512 possible diagonals. [Coverage argument and controls](evidence/coverage/COVERAGE.md) · [McKay’s complete graph catalog](https://users.cecs.anu.edu.au/~bdm/data/graphs.html)

| Population | Total | Invertible | Singular | Attaining 16,843 |
|---|---:|---:|---:|---:|
| Representative graph and diagonal pairs | 140,630,016 | 100,872,476 | 39,757,540 | 2 pairs |
| Labeled symmetric matrices | 35,184,372,088,832 | 27,618,771,417,328 | 7,565,600,671,504 | 362,880 matrices |

The labeled totals weight each graph’s count by its number of distinct labelings. [Graph orbit weights](evidence/coverage/orbits.tsv) · [Invertible diagonal counts per graph, unsigned little-endian 16-bit](evidence/primary-invertible.u16le)

## Two independent exact score calculations

For the primary calculation, fix the zero-diagonal matrix $B$ for a graph. In the expansion of $\det(B+\operatorname{diag} x)$, the coefficient of $\prod_{i\in S} x_i$ is the determinant of the complementary principal submatrix of $B$. The program computes these coefficients by exact fraction-free elimination and sums them over each mask. It takes first and second directional derivatives by finite differences of this multiaffine polynomial. For an invertible symmetric matrix $A$ with $g(t)=\det(A+tI)$, the score is

$$
\sum_{i=1}^9 \lambda_i^{-2}
= \frac{g'(0)^2-g(0)g''(0)}{g(0)^2},
$$

where the $\lambda_i$ are the eigenvalues of $A$. Hadamard’s inequality bounds the absolute determinant by $9^{9/2}=19,683$ and every cofactor by $8^4=4,096$. Score comparisons use integer cross multiplication within signed 64-bit range. [Primary code](evidence/primary.cpp) · [Primary digest and results](evidence/primary-summary.txt)

The second program uses elimination over a prime field and integer rank-one updates of the adjugate when one diagonal bit changes. It compares the sum of squared adjugate entries divided by the squared determinant. For every graph and mask, the two programs independently output the signed determinant and the sum of squared adjugate entries, or a zero sentinel for a singular matrix. The two full streams have identical SHA-256 digests. The witness checker separately used rational elimination and verified both inverse products. [Independent scoring code](evidence/independent/census.cpp) · [Independent full run](evidence/independent/full.txt) · [Witness checker](evidence/classification/classify.py)

Both score streams comprise 1,125,040,128 bytes. Their common SHA-256 is

~~~text
8f867a4820183885d945b1787d17d19e3f87828d66094dce182c2dc58bd92366
~~~

## Reproduction and sources

Clone the repository and run the quick evidence check from this directory.

~~~sh
python3 -B evidence/verify.py
~~~

Add the flag --full to rebuild both scoring programs, rerun the graph coverage and classification checks, and compare the complete digests with the recorded result. The full replay needs macOS, Python 3.9 or later and Apple clang available as `c++`. One program uses Apple’s hashing library. It took about 15 seconds on an Apple M4 Pro with Apple clang 21. Its controls also read the graph list, orbit table and score table of the [order-eight census](../symmetric-binary-inverse-8/) in this repository. The order-nine result does not depend on them. The last line of a successful full replay is

~~~text
PASS complete score streams, graph coverage, labeled count and both winner classifications
~~~

[Recorded full replay](evidence/full-replay.log) · [SHA-256 of every evidence file](evidence/SHA256SUMS)

The input file matches the 2,197,344 bytes downloaded from Brendan McKay under CC BY 4.0. Its SHA-256 is 839f67ecc73b1f539128694badebe27adf4f0fb1ee6d0663b7ad9868100d5123. [Original graph9.g6](https://users.cecs.anu.edu.au/~bdm/data/graph9.g6) · [McKay’s license notice](https://users.cecs.anu.edu.au/~bdm/data/) · [Earlier order-eight paper and evidence](../symmetric-binary-inverse-8/)

## Independent audit

Claude Fable 5.2 audited the census twice, each time in a fresh session with programs of its own that are not part of this evidence. On December 5, 2026 it reviewed the files before release. On December 14 it reviewed this folder. Each time it reran the full replay and wrote a separate exact scorer that reproduced the SHA-256 above for all 140,630,016 records. The December 14 scorer certified every invertible record by multiplying the matrix by its computed adjugate and every singular record by an explicit kernel vector. Its separately computed graph orbit sizes agreed with every row of the coverage table. Its own enumeration of every labeled matrix of orders one through seven, and its own pass over the order-eight graph list, reproduced the first eight rows of the table above.

## What remains open

This is a finite computation at order nine. It does not prove $a(n)=n!$ for any larger order. At orders three and five the maximizers split into two classes under simultaneous relabeling, so a proof for all orders cannot rest on a single class.
