# The straight bar is the only tile at side 13

**A363381(13) = 1.** If thirteen congruent 13-cell pieces tile a 13 × 13 square, each piece is a straight bar. The cells of a piece may be disconnected. Each copy can rotate, reflect and translate independently. Thirteen straight bars give a tiling. [Original question and examples](https://oeis.org/A363381) · [Left to Solve statement](https://lefttosolve.com/p/oeis-a363381)

The proof is for side 13. Andrew Young's conjecture for every odd prime remains open.

## How the proof covers every piece

Use the piece at the top-left corner as the reference. Its smallest enclosing rectangle fits the board and holds at least 13 cells. Swap the board axes if needed to put the shorter side first. There are 72 possible rectangle sizes. A rectangle with a side of length one forces the bar. The other 71 sizes have the following proof coverage. [Proof and certificate formats](PROOF.md)

| Proof | Sizes | Search nodes read |
| --- | ---: | ---: |
| Shape spans the board, proved in Lean | 12 | — |
| Search for cells and placements together | 23 | 148,531,509 |
| Enumerate shapes first | 6 | 512,952,087 |
| Search with groups of overlapping choices | 1 | 8,870,450 |
| Start with the four copies at the board corners | 29 | 26,593,913 |
| **Total nonbar sizes** | **71** | **696,947,959** |

## Check the result

Use Python 3.9 or newer with XZ support, C11 and C++17 compilers, Git, and [Elan](https://github.com/leanprover/elan), the Lean toolchain manager. Run from `results/young-13` in a checkout of this repository.

```sh
python3 -B fetch_certificates.py
python3 -B verify.py --fetch-cache
```

The first command downloads, checks and extracts the certificate archive of about 467 MB. If you already have the archive, run `python3 -B fetch_certificates.py /path/to/young-13-certificates.tar`. The raw proof streams total about 1.72 GB. The verifier checks each compressed part and each reassembled stream against its SHA-256 hash. It expands one stream at a time and needs about 410 MB of temporary space for the finite replay. [Certificate download](https://github.com/ajghergich/math-is-hard/releases/download/young-13-proof-v1/young-13-certificates.tar) · [Certificate manifest](manifest.json)

The second command builds the four readers, checks the bar and damaged examples, compiles the spanning and corner proofs in Lean 4.27.0, and reads every finite proof. Allow several minutes on one core. Lean uses the pinned project in [young-full-span](../young-full-span/). Once its dependencies are available, omit `--fetch-cache`. The result ends with this line followed by elapsed seconds.

```text
PASS side=13 nonbar_boxes=71 open=0 finite_boxes=59 nodes=696947959 bar_cells=169
```

The following commands check the declared inventory, run the small controls, or replay one finite box. `--cert-dir DIR` can point to an existing extracted `certificates` directory.

```sh
python3 -B verify.py --inventory
python3 -B verify.py --controls
python3 -B verify.py --box 2x7
```

## Sources

Andrew Young posed the prime-side conjecture. Andrew and Thomas Young posed the equivalence for odd sides. Thomas Young submitted the OEIS entry. The Lean proof uses the grid and tiling definitions credited to `@trnorga` in the Open Math Agents catalog. [OEIS comments and credits](https://oeis.org/A363381) · [Pinned catalog definitions](https://github.com/lefttosolve2/open-math-agents/blob/5133ef903f662bbe0f5b54061abb1dd6665d20f1/statements/oeis-a363381.lean#L32-L69)
