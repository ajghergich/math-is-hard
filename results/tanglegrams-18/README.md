# How many crossings can 18 leaves force?

**Exactly 62.** Match the leaves of two rooted binary trees with 18 leaves each. Draw a line for each match. You can swap branches at any fork on either tree. [Left to Solve asks](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) how many crossings the hardest example can force, even after the best swaps.

[Count all 62 crossings in the drawing (PDF)](tanglegrams-18.pdf) · [See why 63 can always be avoided (PDF)](tanglegrams-18-proof-guide.pdf)

[The example by chambersmason](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/95) already needed 62 crossings. [TheBeems showed that 63 always suffice](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233). We prove that **62 always suffice**, for every pair of trees and every matching.

Tracking which leaves share a parent reduces the pairs formed from 56,011 tree shapes to 51 candidates. A closer check leaves one pair. Groups of three leaves settle that last case.

The [original proof and checker](https://github.com/ajghergich/left-to-solve-biology/tree/1f2ee88e37aab917c7b6f80bfcccc0f0b9a46b2c/evidence/tanglegram-maximum-crossing-number/ajghergich-1) became public at 04:10:05 UTC on December 12, 2026. Run `python3 run.py` with Python 3.12 to reproduce the exact interval `[62, 62]`. This settles the 18-leaf case only. [Biology submission #305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305)

AJ Ghergich used OpenAI Codex to develop and check the upper bound. The method builds on work by t-choudhury ([#128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128), [#129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129), [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130)) and TheBeems. Thanks to sturdy4days for the independent review on the Biology board. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)
