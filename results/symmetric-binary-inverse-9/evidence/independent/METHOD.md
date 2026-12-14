# Independent order-nine score check

The 274,668 input graphs and 512 diagonal masks per graph give 140,630,016 records. The maximum inverse score is **16,843**. Graph line 261031, encoded as `HCzbrjU`, attains it with masks 63 and 207. Both matrices have determinant −1 and squared adjugate norm 16,843. The input contains 100,872,476 invertible records and 39,757,540 singular records. Graph isomorphism coverage and the number of labeled copies of each winner require separate checks.

## Input and output

The checker reads the supplied [graph9.g6](../data/graph9.g6) without changing it. It requires 274,668 eight-byte lines, including their LF endings. Each line starts with `H`. The next six graph6 digits store the 36 edge bits, most significant bit first, in upper-triangle column order. Vertices run from 0 to 8. Bit i of the mask gives diagonal entry i. The input SHA-256 is `839f67ecc73b1f539128694badebe27adf4f0fb1ee6d0663b7ad9868100d5123`.

The program visits graph lines in file order. For each graph it hashes the records in mask order from 0 through 511. Each nonsingular record contains the signed determinant as a little-endian 32-bit two's-complement integer, followed by the sum of the squares of all 81 adjugate entries as a little-endian unsigned 32-bit integer. A singular record contains eight zero bytes. The 1,125,040,128-byte stream has SHA-256 `8f867a4820183885d945b1787d17d19e3f87828d66094dce182c2dc58bd92366`. The program hashes one graph at a time.

## Exact arithmetic

For a binary matrix of order k, adjoin a first row and column of ones and use the block J − 2A for the remaining entries, where J is all ones. Subtract the first row from every other row. Expansion down the first column gives determinant (−2)ᵏ det(A). Before the subtraction all k+1 rows have Euclidean length √(k+1), so Hadamard's inequality gives

```text
|det(A)| ≤ (k + 1)^((k + 1)/2) / 2^k.
```

The order-nine determinant has absolute value at most 195. Each cofactor has absolute value at most 76 because its unsigned minor is again binary of order eight. In particular every determinant and signed cofactor is the unique integer in [−254,254] with its residue modulo the prime 509.

For a seed mask, the program performs Gauss-Jordan elimination on [A | I] modulo 509. A zero row, a repeated row, or a missing pivot establishes singularity. Otherwise the product of the original pivots, with a sign change for each row swap, gives the signed determinant modulo 509. The right block gives the inverse modulo 509. Multiplication by the determinant gives the adjugate modulo 509. Centering the determinant and each adjugate entry gives their exact integer values by the bounds above.

For every known nonsingular A, let d = det(A) and C = adj(A). Flipping bit k changes A to B = A + δ eₖeₖᵀ, with δ equal to 1 or −1. Expansion in the changed entry gives d′ = det(B) = d + δ Cₖₖ. If d′ is zero, the program emits the singular record. Otherwise write v = Ceₖ. The matrix C is symmetric. Direct multiplication, using AC = dI and Av = deₖ, gives

```text
B (d′C − δ vvᵀ) = dd′ I.
```

It follows that the exact adjugate of B is (d′C − δ vvᵀ)/d. The checker tests that each integer division has remainder zero. Each product and numerator fits in a signed 32-bit integer. In particular the numerator has magnitude at most 195·76 + 76² = 20,596. The sum of 81 squared adjugate entries is at most 467,856. The program compares scores H/d² by signed 64-bit cross multiplication. The largest possible product is at most 467,856·195².

Every mask receives a record. The program explores one-bit changes from each nonsingular seed and queues every newly reached nonsingular mask. An outer loop then tests each remaining unseen mask by elimination. It can therefore handle disconnected sets of nonsingular masks and singular masks with no nonsingular neighbor.

## Reproduction

From this directory on macOS, run `sh replay.sh`. It requires Apple Clang with C++20, CommonCrypto, Python 3.9 or later, the supplied order-nine graph file and the project's order-eight archive. The script builds a temporary binary, reruns the controls, repeats the 1,024-graph pilot and checks the complete census against its recorded output. The script removes its binary on exit. Each census uses one CPU thread at nice level 10.

| Saved evidence | Result |
| --- | --- |
| [Checker](census.cpp) and [test script](check_controls.py) | Integer modular elimination, exact rank-one updates, graph and byte encodings |
| [Control output](controls.txt) | Fresh direct elimination of 3,072 masks, plus identity, singular and known-winner cases |
| [Control output](controls.txt) | All 3,160,576 published order-eight records checked by identity padding, and their 3,160,576 singular zero-row counterparts |
| [Control output](controls.txt) | Integer minor expansion at 13 order-nine matrices, including both winners and two altered masks. A damaged source file and a malformed graph6 line each exited 1. |
| [Pilot](pilot.txt) | 524,288 records, 131,363 invertible and 392,925 singular. SHA-256 starts with `307ed916`. |
| [Full census](full.txt) and [resource report](timing.txt) | Exit 0. The timed full run took 5.90 s wall time on an Apple M4 Pro with Apple Clang 21.0.0. |
| [Clean replay](replay.txt) | Exact controls, pilot, full counts, scores, winners and digest agree. |

The order-eight test embeds each matrix as a diagonal block and adds one isolated vertex. A zero at that vertex makes the padded matrix singular. A one preserves its determinant and adds det(A)² to its squared adjugate norm when invertible. The test compares every resulting record directly with the pinned order-eight archive.
