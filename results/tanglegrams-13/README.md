# How many crossings can 13 leaves force?

**Exactly 27.** Draw two family trees with 13 tips each and two branches at every fork. Place the tips in facing columns. Match them one to one and draw a straight line for each match. Two lines cross when their tips appear in opposite orders. You may swap branches at any fork. How tangled can the drawing stay after you have made the best possible swaps?

[An example from woud420](https://github.com/woud420/left-to-solve-biology/blob/7bf5310250d78e4de184f5590b1ccf9fdd0edcdc/evidence/tanglegram-maximum-crossing-number/woud420-3/README.md) forces 27 crossings. Our calculation checks all 483,636 pairs of tree shapes to show that 27 always suffice. This answers the [Left to Solve Biology question](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) for 13 leaves.

The hard part is that a swap can help one group of lines and hurt another. We handled swaps of sibling leaves separately. Then we kept a table of how each group scored under every remaining choice of swaps on the left. When we combined two groups, we added their scores for the **same** choices. That let us check many matchings together.

[Read the proof and credits](proof/README.md) · [Download the checker](proof/run.py) · [See the exact interval](proof/claim.json)

To repeat the calculation, run `python3 -I proof/run.py` from this folder with Python 3.12. The program needs no extra packages, data files or network access. Its last line gives `{"interval": ["27", "27"]}`.

This calculation builds on our [18-leaf result](../tanglegrams-18/) and [woud420’s method for 20 leaves](https://github.com/woud420/left-to-solve-biology/blob/5c91239b5eb7deb06f29a03e4cbf91cfe348ac8f/evidence/tanglegram-maximum-crossing-number/woud420-10/README.md). [Woud420’s combined calculation for 13, 15 and 17 leaves](https://github.com/woud420/left-to-solve-biology/blob/04b3c5c767fd312c8a6f32c8429e7222b6a80d09/evidence/tanglegram-maximum-crossing-number/woud420-11/README.md) also reports this answer and describes an earlier enumeration at 13. Our separate proof checks the 13-leaf case with complete tables of scores. We make no claim of priority.
