# The order-nine maximizing class

The two winning graph and diagonal records describe the same matrix up to a simultaneous permutation of rows and columns. Exactly 362,880 labeled matrices belong to this class. Each has determinant −1 and inverse score 16,843. This check reconstructs the records supplied by the score census. Global maximality and completeness of that list depend on the full census. [Primary summary](../primary-summary.txt) · [Independent summary](../independent/full.txt) · [Exact matrices, inverses and permutations](classes.json)

## A representative

The left block is a symmetric binary matrix. The right block is its inverse. Rational Gauss-Jordan elimination produced the inverse. Multiplication in both orders gives the identity. The sum of the 81 squared inverse entries is 16,843. A separate Laplace expansion gives the determinant.

```text
000001111       38 -34 -29  21  10 -18  15 -12  16
001010111      -34  30  26 -19  -9  16 -13  11 -14
010101101      -29  26  22 -16  -8  14 -11   9 -12
001111001       21 -19 -16  12   6 -10   8  -7   9
010110110       10  -9  -8   6   3  -5   4  -3   4
101101010      -18  16  14 -10  -5   9  -7   6  -8
111010100       15 -13 -11   8   4  -7   6  -5   6
110011011      -12  11   9  -7  -3   6  -5   4  -5
111100011       16 -14 -12   9   4  -8   6  -5   7
```

Both records use the graph6 string `HCzbrjU` on line 261031. Vertices are numbered 0 through 8. Reading the rows and columns of the mask-63 matrix in the order `3 1 2 0 7 6 5 4 8` gives the mask-207 matrix exactly.

## Three counts of the labeled winners

1. The checker computes two symmetries of the off-diagonal graph and reads the same number from the independently generated coverage table. Each mask contributes 9!/2 = 181,440 labeled matrices when counting the full set of winning masks over labeled graphs. The two masks together contribute 362,880. [Coverage calculation](../coverage/COVERAGE.md)
2. Sorting vertices first by their diagonal bit and row sum is invariant under simultaneous permutation. The checker tries all orders within each group and takes the least resulting matrix. Both records give the displayed representative. The checker enumerates the permutations preserving those two invariants in their original positions and tests which ones fix the full matrix. Only the identity fixes it. The representative therefore has 9! distinct simultaneous relabelings.
3. Independent row and column reorderings also preserve the inverse score. For the displayed matrix, exactly one pair of orders fixes the matrix. To see how the checker counts all such pairs, any preserving row order must respect row sums. For each possible row order, the distinct columns uniquely determine a column order if one works. The checker also finds exactly one row order that gives a symmetric matrix with the columns fixed. It constructs these orders one row position at a time, requiring the new row to agree across the diagonal with all earlier positions. Each independent pair that gives a symmetric matrix consists of a symmetric row reordering followed by a simultaneous reordering. Dividing the number of such pairs by the number of preserving pairs therefore gives 9! × 1/1 = 362,880 distinct symmetric matrices in the independent class.

## Replay

From this result's `evidence` directory, use a Python 3.9 or newer interpreter. The checker uses the Python standard library and the three saved input files. The order-nine verification took 0.36 seconds on the recorded arm64 Mac.

```sh
cd classification
python3 -B classify.py --self-test
python3 -B classify.py --score 16843
```

The control enumerates every labeled order-three symmetric binary matrix and reproduces the six winners. They have score 7 and form two simultaneous classes of size three. The identity control distinguishes six preserving pairs from four symmetric row orders. Corrupting an inverse, omitting a mask, omitting a class, changing a mask or changing the expected score causes the corresponding check to fail. [Control output](controls.log) · [Order-nine output](run.log) · [Runtime](timing.txt)
