# The maximum inverse score of a symmetric binary matrix of order ten

Exactly **3,628,800** labeled symmetric binary matrices of order ten attain the maximum inverse score of **108,041**. Every winner comes from the same matrix by permuting its rows and columns together. Only the identity permutation leaves that matrix fixed, so there are $10!$ of them. This exact finite computation gives the tenth term of OEIS A351984, $a(10)=10!$. [OEIS A351984](https://oeis.org/A351984)

The score of an invertible matrix is the sum of the squares of all entries of its inverse. The sequence counts the symmetric matrices with entries 0 and 1 that have the largest score. Its author, Stefano Spezia, asked on December 5, 2026 whether $a(n)=n!$ at every order. Orders one through ten now agree. The question for every order remains open. [Spezia’s question in the OEIS history](https://oeis.org/history?seq=A351984)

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
| 10 | 108,041 | 3,628,800 |

The control run in this folder reproduces rows one through nine. In 1984 Graham and Sloane listed 93,531 as a lower bound for the maximum at order ten. [Order-nine census](../symmetric-binary-inverse-9/) · [Order-eight census and paper](../symmetric-binary-inverse-8/) · [Graham and Sloane, Table 1, p. 117](https://www.neilsloane.com/doc/RLG/anti.pdf#page=5)

## The winning matrix

The matrix is on the left and its inverse is on the right. The determinant is 1, and the squares of the inverse entries sum to 108,041.

~~~text
0001110101      14  -27    7   18   -9  -10  -20   35   21  -33
0100101110     -27   51  -14  -34   18   19   38  -66  -40   63
0010011111       7  -14    4    9   -5   -5  -10   18   11  -17
1001001011      18  -34    9   23  -12  -13  -25   44   27  -42
1100010111      -9   18   -5  -12    6    7   13  -23  -14   22
1010100011     -10   19   -5  -13    7    7   14  -25  -15   24
0111000101     -20   38  -10  -25   13   14   28  -49  -30   47
1110101100      35  -66   18   44  -23  -25  -49   86   52  -82
0111110010      21  -40   11   27  -14  -15  -30   52   32  -50
1011111000     -33   63  -17  -42   22   24   47  -82  -50   78
~~~

Among the graph representatives in McKay’s list, exactly one graph and diagonal pair attains the maximum. The graph is on line 11,580,244 of McKay’s file, encoded as `ICqjfT{n_` in graph6. The diagonal mask is 398, with bit 0 in the first row. If rows and columns may be permuted independently, the winners still form one class, and that class contains exactly $10!$ symmetric matrices. [Winner, inverse and class counts](evidence/recorded/classes.json)

Deleting a matching row and column from the winner never gives an order-nine winner. The best of the ten deletions scores 558.25, far below 16,843. A proof that builds each winner by adding a row and column to the previous one would therefore fail here.

## Exhaustive coverage

| Population | Total | Invertible | Singular | Attaining 108,041 |
|---|---:|---:|---:|---:|
| Representative graph and diagonal pairs | 12,293,292,032 | 9,722,908,108 | 2,570,383,924 | 1 pair |
| Labeled symmetric matrices | 36,028,797,018,963,968 | 30,088,644,932,329,872 | 5,940,152,086,634,096 | 3,628,800 matrices |

The labeled total is $2^{55}$, every symmetric binary matrix of order ten with either value allowed at each diagonal position. A simple graph on ten vertices records the off-diagonal ones. A separate program established that the 12,005,168 graphs in McKay’s list are distinct up to relabeling and that their labeled copies add up to $2^{45}$, the number of labeled graphs on ten vertices. Every graph gets all 1,024 diagonals. [Coverage argument](evidence/METHOD.md#coverage-for-methods-a-and-b) · [Coverage program](evidence/coverage/orbits10.cpp) · [McKay’s graph catalog](https://users.cecs.anu.edu.au/~bdm/data/graphs.html)

## Three exact calculations

- **Method A** gets each determinant from principal minors of the zero-diagonal matrix, then gets the score from the first two derivatives of $\det(A+tI)$ at zero. [Code](evidence/primary.cpp)
- **Method B** works through the same graphs and diagonals by elimination modulo a prime and integer updates of the adjugate. It sums the 100 squared adjugate entries directly. [Code](evidence/independent.cpp)
- **Method C** uses no list of ten-vertex graphs. It attaches a tenth row and column to the certified nine-vertex graphs in every possible way, 144,005,136,384 cases in all. [Code](evidence/border.cpp)

A and B record the signed determinant and the sum of squared adjugate entries for every pair, with a fixed marker for singular matrices. Their records have the same SHA-256 digest in each of 2,931 blocks. The records total 98,346,336,256 bytes and were hashed as they were produced. C gives the same maximum, the same number of winners and the same number of invertible labeled matrices.

Three labeled totals can also be found without a census. They are the number of matrices with odd determinant, the sum of all determinants and the sum of their squares. All three match exactly. The programs store each score as an integer numerator and denominator and compare scores by cross multiplication. The bounds in the method note show that the arithmetic fits the integer types used. [Methods, bounds and controls](evidence/METHOD.md)

## Reproduction and sources

Clone the repository and run the quick check from this directory. It needs only Python 3.9 or later and takes about a second. The quick check verifies the evidence files against SHA256SUMS, compares the recorded block digests and summary totals, inverts the winner exactly and recounts its simultaneous relabelings. It reads the separate row and column classification from the saved file. Only the full replay regenerates the graph coverage and checks all scores or singularity decisions.

~~~sh
python3 -B evidence/verify.py
~~~

The full replay rebuilds every program and reruns the whole census. It needs macOS, Apple clang available as `c++`, NumPy, about 2 GB of memory and half a gigabyte of free disk space. It also needs McKay’s graph list and the [order-nine folder](../symmetric-binary-inverse-9/) next to this one, as in this repository.

~~~sh
curl -O https://users.cecs.anu.edu.au/~bdm/data/graph10.g6.gz
python3 -B evidence/verify.py --full --graphs graph10.g6.gz --threads 6
~~~

It took 7 minutes 12 seconds with six threads on an Apple M4 Pro that was also running other work, using Apple clang 21. The last line of a successful full replay is

~~~text
PASS full replay matches every recorded output
~~~

The replay log reflects the files present when the run began. The final checksum list also includes the log itself.

[Recorded full replay](evidence/full-replay.log) · [SHA-256 of every evidence file](evidence/SHA256SUMS)

The compressed graph list is 31,112,164 bytes and comes from Brendan McKay under CC BY 4.0. It is not copied here. [McKay’s license notice](https://users.cecs.anu.edu.au/~bdm/data/)

| File | SHA-256 |
|---|---|
| graph10.g6.gz | `a16f47a95e3e174f4b08042fec95dce8b67712b0e465b5097ffd9334dde2faf8` |
| graph10.g6 | `923cabf28082cba3ee296251d23eee21b32056b36cf4952e42958d468357df36` |
| Root of the 2,931 block digests | `b92e726cf86e4abca3f63f0fc32b166ded4d20f13edd664be6b5fb3d0bd7bebc` |

## Independent review

GPT-6.3 Astra at Max reviewed the census on December 22, 2026. Before reading the methods, source code or results, it used the supplied graph list to run a complete census with its own determinant and graph-labeling programs. Its maximum, winner and labeled count match, and so does its count of invertible diagonals for every one of the 12,005,168 graphs. Its programs are not part of this evidence.

## Limits

This is a finite computation at order ten. It does not prove $a(n)=n!$ for any larger order. One AI model, Claude Opus 5.6, wrote all three methods in a single session. A and C share the score identity. The recorded computations used one Mac and one compiler.
