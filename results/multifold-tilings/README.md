# Two pentagons that tile only in layers

Can a convex polygon with whole-number corners cover the plane exactly *k* times when it cannot cover it once? Kota Chida and ten coauthors left this open for areas four and six, with *k* equal to the area. The answer is yes for both. [Original question, p. 975](https://erikdemaine.org/papers/MultiTiling_TJM/paper.pdf#page=19)

**Area four.** The pentagon with corners (0,0), (2,0), (3,1), (2,2), (0,1) covers the plane four times. It is the one drawn in Figure 40 of the original paper, whose authors had already observed that it cannot tile once. [Illustrated proof](area-4-fourfold.pdf) · [Lean proof](lean/area-4-lean.zip)

**Area six.** The pentagon with corners (−1,0), (3,−1), (4,−1), (1,1), (−1,2) covers the plane six times. It cannot tile once, even if you turn it over. [Illustrated proof](area-six-pentagon.pdf) · [Lean proof](lean/area-six-lean.zip)

Each count holds at every point that is not on a tile edge. I have not worked out whether either pentagon can tile in fewer layers.

## Check the proofs

You need Git, Python 3.9 or later, and [Elan](https://github.com/leanprover/elan), which installs Lean. For either pentagon, extract its ZIP, open the folder and run:

```sh
python3 -B check.py --get-cache
```

The first run downloads Lean 4.27.0 and the pinned libraries. A good run ends with `PASS`: 64 modules for area four, 42 for area six. Both have been replayed on macOS. Other systems are untested.

The third archive, [g7-lean.zip](lean/g7-lean.zip), repackages the proofs for the [G7 tilings](../g7-tilings/). The proof files are unchanged. This one also needs `curl` and `tar`, and its command is `python3 -B check.py`. A good run ends with `PASS full check, 8 modules and 16 axiom reports`.

[SHA256SUMS](SHA256SUMS) lists a checksum for every other file in this directory and its subdirectories.

## Dates and credit

I had both constructions and their proofs on December 5, 2026, and emailed the notes to two of the original authors on December 7. The [`december-5`](december-5/) folder holds the exact files I sent. The notes above are clearer versions from December 21 with the same tiles and the same placements.

The first public answers I know of came from GitHub user drdedge. They were posted on December 22 (US Central time), before this page went up, in reviews of my problem proposals on Left to Solve: [area six](https://github.com/lefttosolve2/open-math-agents/pull/196640#pullrequestreview-6471644335), then [area four](https://github.com/lefttosolve2/open-math-agents/pull/196683#pullrequestreview-6471689264). My proposals gave the questions and background without disclosing either tiling. Both posts describe the answer as the poster's own derivation. They use the same two pentagons, and the tilings are mirror images of mine. The area-six post also has a shorter reason why that pentagon cannot tile once.

Noam Elkies described a [twofold example](https://mathoverflow.net/a/184417) in 2014 using pentagons without whole-number corners. The area-six coordinates come from Wouter Castryck's [catalog of lattice polygons](https://homes.esat.kuleuven.be/~wcastryc/code/Polygons1to30.zip).

AI tools did much of this work. OpenAI models (GPT-6.2 Astra and GPT-6.3 Astra) helped find the tilings, write the proofs and Lean files, and check them. Anthropic's Claude Fable 5.2 contributed a test used in the area-six search and reviewed the arguments. No journal has reviewed these results. Corrections and earlier references are welcome.
