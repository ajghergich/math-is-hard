# A proposed correction to OEIS A351984 at order six

Exactly 720 labeled symmetric 6 × 6 matrices with entries 0 or 1 attain the maximum inverse score of 138. All 720 come from permuting the rows and columns of one matrix together. Revision 9 of A351984 lists 840 for the sixth term. The correction gives 720 and changes the two adjacent ratios to 6 and 7. It concerns the sixth term. The entry also asks a separate question about the ratios at every order. [OEIS revision 9](https://raw.githubusercontent.com/oeis/oeisdata/f2bf7df1b8db4aa91a1db6d8888f4c24ae095528/seq/A351/A351984.seq) · [Current entry](https://oeis.org/A351984)

- [Read the one-page correction (PDF)](a351984_correction.pdf)
- [Get both reproducible checks (plain text)](a351984_checks.txt)
- [Read the four-page paper on the order-eight census (PDF)](https://github.com/ajghergich/math-is-hard/releases/download/symmetric-binary-inverse-8-proof-v1/symmetric-binary-matrices-order-eight.pdf)

Claude Fable 5.2 counted all 2,097,152 symmetric binary matrices of order six. A separate program recovered the six-by-six scores from the published order-eight census by adjoining a two-by-two identity block. Both checks found 720 maximizers. The note explains why adding that block increases the score by exactly two.

From this directory, run the checks with Python 3.9 or later, Clang or GCC available as `cc`, and `curl` to retrieve the two public data files.

```sh
sh a351984_checks.txt
```

The final line is `PASS A351984(6) = 720`.
