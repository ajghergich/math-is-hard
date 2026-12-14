# Order-nine graph coverage run

The 274,668 input records have distinct canonical keys. Their graph orbits contain 68,719,476,736 labeled simple graphs in total, exactly 2^36. Each of the 512 diagonal masks is available on each representative, for 140,630,016 graph/mask pairs. Together they represent exactly 35,184,372,088,832 labeled symmetric binary matrices, or 2^45. The matrix score is outside the scope of this check.

## Reproduce the run

From this result's `evidence` directory, run the following command.

```sh
sh coverage/replay.sh
```

The script sets the working directory to its own directory. It builds the C++17 checker, runs the controls, checks the order-nine data, reads back the table with a separate Python script and prints SHA-256 values. Each process runs alone, and the compiler and checkers use nice priority 10. The CPU-time limit is 600 seconds per process. No random seed is needed. The order-nine C++ run took 0.51 seconds of elapsed time and 0.41 seconds of user CPU time on the recorded arm64 Mac. Apple clang 21.0.0 and Python 3.9.6 were used. The first execution and the replay gave the same table hash. Temporary compiler and fixture files are removed on exit. [Commands](replay.sh) · [Run output](run.log) · [Coverage argument](COVERAGE.md)

The positive controls include all 64 labeled four-vertex graphs. The Python oracle computed their vertex-permutation orbits directly. For two different choices of representatives the C++ program matched each orbit size, automorphism count and canonical key across relabelings. It rejected an isomorphic duplicate with a different graph6 string, a missing class, an invalid character and a nonzero padding bit. On eight vertices it reproduced each of the 12,346 previously checked orbit and automorphism counts in input order. The separate Python readback matched all 274,668 target rows to their source line, rechecked the total and distinct keys, and verified a one-to-one encoding of the 512 diagonals. [Control script](controls.py) · [Independent table and mask readback](readback.py)

## Inputs and output

| File | SHA-256 |
| --- | --- |
| Order-nine graph6 input | `839f67ecc73b1f539128694badebe27adf4f0fb1ee6d0663b7ad9868100d5123` |
| Order-eight calibration graph6 input | `546a249902101c97d3aa590f93e53366854bd0a6f405aa59bdb32d25c57f845a` |
| Prior order-eight calibration table | `c08dc7b26458d273d9addf28b1ca246535c349b403a2bb2974c8ee68d3ff8abf` |
| Order-nine orbit table | `d98d446978572a786a17a4dc481548cda481ff86d189d3a1c5d71bb9d21a7958` |

Input records are one-based in the output. A decimal canonical key encodes the upper triangle under the color order defined in the coverage argument. Both the empty graph on line 1 and the complete graph on line 274,668 have 362,880 automorphisms and labeled orbit size 1. [Checker](check_orbits.cpp) · [Order-nine orbit table](orbits.tsv)
