# How much of the interval closed?

The [original LTS problem](https://github.com/lefttosolve2/open-math-agents/blob/12df23a849b0fbc162b19b5b74172ea8766f0737/content/physics/problems/shastry-sutherland-dimer-phase-boundary.json) set two thresholds for progress on December 7, 2026. They were 0.63 below and 0.7050 above. Their difference, 0.075, is the starting width used here. The earlier [finite-cluster paper](https://arxiv.org/abs/cond-mat/0104385) gave 0.5914 below. LTS cites a separate machine-checked, unrefereed result for 0.63.

For any two endpoints, subtract the lower from the upper. For a width $W$ measured against a reference width $W_0$, the percentage reduction is $100(1-W/W_0)$. A smaller width means less room for the unknown transition.

| Endpoints used | Width | Reduction from 0.075 |
|---|---:|---:|
| 0.63 to 0.7050, LTS thresholds | 0.075 | 0% |
| 0.65227935 to 0.67918, other authors | 0.02690065 | 64.132467% |
| 0.65227935 to 0.6785, all open proposals in the snapshot | 0.02622065 | 65.039133% |
| 0.65506 to 0.6785, our two compact submissions | 0.02344 | 68.746667% |
| 0.657072465 to 0.677630, our full research calculations | 0.020557535 | 72.589953% |

## The comparison with other authors

The [snapshot](proposals.json) lists the interval claims at the heads of 31 open proposals at **19:58:26 UTC on December 29, 2026**. It includes two drafts. Excluding both drafts gives the same endpoints. The snapshot predates the [new compact lower filing](https://github.com/lefttosolve2/open-math-agents/pull/405940) at 20:12:40 UTC. The [earlier compact upper filing](https://github.com/lefttosolve2/open-math-agents/pull/402548) was already open. That explains why the third and fourth rows differ.

To form the second row, exclude every proposal by `ajghergich`. Take the largest lower endpoint and the smallest upper endpoint across the remaining authors. These two numbers came from different proposals.

| End | Author and proposed value | Full result | Movement inward |
|---|---|---:|---:|
| Lower | [magnusbjorklof, 0.65227935](https://github.com/lefttosolve2/open-math-agents/blob/e07f381ad5a2f4912a786afd8d08108b3950fe7e/evidence/physics/shastry-sutherland-dimer-phase-boundary/magnusbjorklof-1/claim.json) | 0.657072465 | 0.004793115 |
| Upper | [green87945, 0.67918](https://github.com/lefttosolve2/open-math-agents/blob/3dcb15fea5074268d4426f504ec24fa1a9b36a80/evidence/physics/shastry-sutherland-dimer-phase-boundary/green87945-1/claim.json) | 0.677630 | 0.001550000 |

The total change is 0.006343115. Divide by 0.02690065 and the improvement is **23.579783%** of the remaining interval. Divide by 0.075 and the change is **8.457487 percentage points** of the original width. Both divisions count exactly the same change.

The **72.6%** headline compares the research interval to the original thresholds. It includes progress across the community. The calculation does not assign shares of mathematical credit. Multiple entries build on earlier work, and an open proposal can change or fail review. This is a dated comparison of public claims. It does not validate those claims or assert a world record.

## Earlier comparisons

[enjoymoon-busdriver’s proposal](https://github.com/lefttosolve2/open-math-agents/pull/258009) gave 0.65148 to 0.68347. [Our earlier proposal](https://github.com/lefttosolve2/open-math-agents/pull/262576) gave 0.65207 to 0.68063. The change from width 0.03199 to 0.02856 was **10.7%**. With the same 0.03199 as denominator, the full result in this release is **35.7%** narrower.

[The nine-dimer patch](https://github.com/lefttosolve2/open-math-agents/pull/228728) and [the two-patch construction](https://github.com/lefttosolve2/open-math-agents/pull/258009) were important for the lower argument. On the upper side, the strip proposals by [mrcoven94](https://github.com/lefttosolve2/open-math-agents/pull/278318) and [Ajaypal260](https://github.com/lefttosolve2/open-math-agents/pull/287699) preceded [our strip calculation](https://github.com/lefttosolve2/open-math-agents/pull/292544). The [two-dimensional construction](../upper/) uses a finite square of four-spin cells.

## Reproduce the table

From this directory run `python3 -IBu check.py`. Compare the output with [widths.txt](widths.txt). The program uses exact fractions until the final decimal display. It reads [the two filed intervals](../lts/) and the snapshot. The [release reader](../check.py) also checks the research endpoints against the detailed saved results.

To inspect any proposal, use its `pr` number in `https://github.com/lefttosolve2/open-math-agents/pull/NUMBER`. To inspect its exact claim at the time of comparison, substitute the recorded `head` and `path` into `https://github.com/lefttosolve2/open-math-agents/blob/HEAD/PATH`.
