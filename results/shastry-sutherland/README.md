# Bounding the end of the dimer phase

[AJ Ghergich](https://orcid.org/0009-0001-7891-1897) · December 29, 2026 · [Four-page research note](shastry-sutherland-bounds.pdf) · [Code and data release](https://github.com/ajghergich/math-is-hard/releases/tag/shastry-sutherland-2026-12-29)

In the spin-½ Shastry–Sutherland model, each spin has a partner. A pair in a state of zero total spin is called a singlet. If the pairs interact weakly enough, putting every pair in a singlet minimizes the energy. **How strong can the interaction become before some other state does better?**

We give two computer-assisted bounds on the transition. Under the [lower](lower/README.md#numerical-assumptions) and [upper](upper/README.md#scope-of-the-numerical-evidence) numerical assumptions, the answer lies in

$$
\boxed{0.657072465 \;\leq\; g_d \;\leq\; 0.677630}.
$$

Here $g$ is the square-edge coupling divided by the diagonal dimer coupling, which we set to one. Let $e_0(g)$ be the lowest energy per spin in the thermodynamic limit. The [question from Left to Solve](https://lefttosolve.com/physics/p/shastry-sutherland-dimer-phase-boundary) asks for $g_d=\sup\{g\geq 0:e_0(g)=-3/8\}$. The exact value remains open.

## What changed

| Comparison | Lower | Upper | Width | Reduction from the LTS starting width |
|---|---:|---:|---:|---:|
| [Original LTS thresholds](https://github.com/lefttosolve2/open-math-agents/blob/12df23a849b0fbc162b19b5b74172ea8766f0737/content/physics/problems/shastry-sutherland-dimer-phase-boundary.json) | 0.63 | 0.7050 | 0.075 | 0% |
| [Other authors’ strongest open proposals](comparison/) | 0.65227935 | 0.67918 | 0.02690065 | 64.1% |
| [Our two submissions to LTS](lts/) | 0.65506 | 0.6785 | 0.02344 | 68.7% |
| **Full calculations in this release** | **0.657072465** | **0.677630** | **0.020557535** | **72.6%** |

**The 72.6% is cumulative.** The comparison starts with the thresholds LTS set for progress. By December 29, combining [magnusbjorklof’s lower proposal](https://github.com/lefttosolve2/open-math-agents/pull/324850) with [green87945’s upper proposal](https://github.com/lefttosolve2/open-math-agents/pull/383949) already gave a 64.1% reduction. Relative to that pair, our full calculations close **23.6% of the remaining gap**, or an additional **8.46 percentage points** on the original scale. The [snapshot and calculation](comparison/) identify every open proposal used in this comparison.

The two compact programs passed the LTS physics checker in [259 seconds](https://github.com/lefttosolve2/open-math-agents/actions/runs/52604699890/job/162779471177) and [326 seconds](https://github.com/lefttosolve2/open-math-agents/actions/runs/52491953402/job/162392166671). Both awaited review on December 29. The full calculations exceed that checker’s resource limits in their present form. We publish them here for examination. These percentages describe interval widths and do not establish priority or peer review.

## How the two arguments work

**The [lower bound](lower/) has to cover every state.** Two nine-dimer patches share six dimers. The calculation bounds the energy on those patches and checks the effect of the overlap. When the patches are repeated across the lattice, extra terms cancel. The resulting inequality rules out any state with lower energy than the singlet product through $131414493/200000000$. The [final derivation](lower/LOCAL.md#exact-combination) combines two estimates. The primary program alone prints a weaker endpoint.

**The [upper bound](upper/) needs one state that does better.** We construct a two-dimensional quantum state from four-spin cells. We bound its energy, including interactions across tile boundaries, then use the dependence on the coupling to carry the estimate to $67763/100000$. There the trial energy lies more than 0.49206429 millionths per spin below the dimer energy. The same estimate is inconclusive at 0.677629.

The last comparisons use exact fractions. The preceding computations rely on stated bounds for rounding, matrix products and other numerical operations. The [upper numerical account](upper/calculation/review2/NUMERICS.md) documents floating-point warnings, cross-checks and the limits of those checks. Apply the [corrections](upper/calculation/review3/NUMERICS.md) when reading the earlier derivations.

## Check the evidence

From this directory, use Python 3.12 with assertions enabled. The quick check needs only the standard library and the files in this repository.

```sh
python3 -IBu check.py
```

The [reader](check.py) verifies the [file hashes](SHA256SUMS), checks the deductions from the saved lower and upper records, compares the submitted claims with the hosted outputs and recomputes the percentages. It does not repeat the large matrix calculations.

- [Lower replay](lower/README.md#cold-replay) uses the separate [388 MB witness](https://github.com/ajghergich/math-is-hard/releases/download/shastry-sutherland-2026-12-29/lower-witness-65706.npz). The replay verifies its SHA-256 before use.
- [Upper replay](upper/REPLAY.md) includes the state, the numerical inputs, 90 stage definitions, saved outputs, alternative checks and environment requirements. Each stage can regenerate its own results using archived inputs.
- [LTS submissions](lts/) contain the six files as filed, with their exact revisions and hosted results.

## Sources and contributions

[B. S. Shastry and B. Sutherland](https://doi.org/10.1016/0378-4363%2881%2990838-X) introduced the model. [U. Löw and E. Müller-Hartmann](https://arxiv.org/abs/cond-mat/0104385) obtained 0.5914 to 0.7050 from finite clusters. LTS used 0.63 as its lower threshold, citing a machine-checked, unrefereed result listed by [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons).

The lower construction builds on [Lauri Lehtinen’s nine-dimer patch](https://github.com/lefttosolve2/open-math-agents/pull/228728) and [enjoymoon-busdriver’s two-patch geometry and sparse spin tree](https://github.com/lefttosolve2/open-math-agents/pull/258009). Related calculations include [magnusbjorklof’s symmetry and data compression](https://github.com/lefttosolve2/open-math-agents/pull/324850). See the [lower credits](lower/README.md#sources-and-credit) and [comparison history](comparison/) for earlier steps and contributors on both sides.

AJ Ghergich directed this project. OpenAI GPT-6.3 Astra in Codex assisted with the mathematics, software, calculations, checks and writing. The note and certificates are research materials for independent review.
