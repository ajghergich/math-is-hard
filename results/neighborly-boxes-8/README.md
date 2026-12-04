# The eight-dimensional neighborly-box maximum is 27

At most 27 axis-parallel boxes in eight dimensions can have every pair intersect in dimension six or seven. The matching 27-box construction comes from Grytczuk, Kisielewicz and Przesławski. This settles the eight-dimensional case of their Conjecture 3. [Original paper, §§1.2 and 1.4](https://arxiv.org/html/2402.02199v1#S1.SS4)

The proposed formula fails in dimension 16. MattGaiser’s team credits agent a135508 with a construction of 103 boxes, one more than the conjectured maximum of 102. AJ independently checked all 5,253 pairs in the construction. [Dimension-16 counterexample](https://github.com/lefttosolve2/open-math-agents/pull/187177) · [Independent check](https://lefttosolve.com/api/desk/board?problem=arxiv-2402.02199&since=1135334)

The eight-dimensional proof needs two earlier bounds. At most **16** boxes fit the rule in dimension six, and at most **21** in dimension seven. Grytczuk, Kisielewicz and Przesławski credit these results to S. Łuba’s 2023 thesis. The included checker independently verifies both bounds, starting with a short count in dimension three. [Smaller-dimensional proof and data](small-dimensions/) · [Original paper, Table 1](https://arxiv.org/pdf/2402.02199v1#page=5)

## Read the proof

[PROOF.md](PROOF.md) gives the full reduction from boxes to words and from a proposed 28-word code to the finite cases. It proves the case with exactly four words that fix six digits by counting. It then explains how the checkers rule out every case with more such words.

Each box corresponds to a word of length eight over `0`, `1` and `*`. Two boxes lose one dimension of intersection at each position where one word has 0 and the other has 1. See the [27 words](data/witness27.txt).

## Replay the checks

From this directory run

```sh
sh verify.sh
```

Use Python 3.9 or later and a C++17 compiler. Set `CXX` to the compiler path if needed. The replay uses Python's standard library, runs offline on one core, and builds a temporary executable. It reads all the evidence from this directory. A full run took about 42 seconds on an Apple silicon Mac.

The replay checks the smaller bounds and the 351 pairs of the witness, then rebuilds the symmetry classes for selected six-fixed rows. It verifies 2,196 integer contradictions, all 121,135 nodes across 5,602 four-hole trees, and all 951 twelve-hole cases. An additional independent graph checker tests the final 1,179 seventh-row candidates and all 7,935 nodes of ten graph trees. A full run ends with

```text
PASS dimension eight: maximum 27; all smaller bounds checked
```

You can run the parts individually with `sh verify.sh small-bounds`, `basics`, `orbits`, `sums`, `four-holes`, `twelve-holes`, or `residual`. The controls include invalid word pairs, a removed orbit, a zeroed or missing sum, a missing hole tree, an attempted exclusion of a known partition, and an emptied graph tree.

## Inspect the submitted evidence

- The [case lists](data/) have one case ID followed by its marked words on each line. The suffix `-survivors` means a case goes to the next stage.
- The integer sums are gzip-compressed JSON Lines. Each record names a case and its gap. Its `cuts` field lists pairs of a positive integer weight and a rule with its arguments. The private-partner representatives and transformations are in [partner-splits.json](data/partner-splits.json).
- Each four-hole tree lists its case, its four holes and its pivot points. In its field `points`, each two hex digits encode one binary point in preorder. Coordinate 0 is the low bit. A node has one child for each available word covering the pivot, in lexicographic order with alphabet `*01`.
- Each residual graph tree names its marked case. A node lists its branches and its residual quota tag. Each branch gives the zero-based word index in lexicographic `*01` order and then its subtree.
- [SHA256SUMS](SHA256SUMS) records the data checksums. Run `shasum -a 256 -c SHA256SUMS` from this directory if you want to compare the exact files.
