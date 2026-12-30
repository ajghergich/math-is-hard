# Stronger G20 upper comparison

The conditional interval is $[1/2,67763/100000]$. The upper endpoint is **0.677630**, conditional on [the numerical assumptions and corrections](NUMERICS.md). This addresses the upper-bound clause of [shastry-sutherland-dimer-phase-boundary](https://lefttosolve.com/physics/p/shastry-sutherland-dimer-phase-boundary). The lower endpoint is the allowed triangle bound. This report concerns one variational state. It neither determines the actual transition nor gives a hosted submission.

## Fixed inputs

Use the [finite construction](../review/CONSTRUCTION.md), [higher-dimensional version](../review2/HIGHER.md), [five-sector argument](../review2/SECTORS.md) and [parent comparison](../review2/README.md). Use G20 and 42 direct cases. The state is the repaired 2D tensor made from [g20b.npy](../dressing/g20b.npy) with spin list 01110210 and [the rational chart](../allow/first-g20/state.json). Its exact identifier is

    25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780

The physical geometry remains a square lattice of four-spin cells. Each virtual leg has dimension 20. Close a finite square of side $L=10^{12}$ as in the construction, normalize it, then tile with copies. Use $g=3389/5000$, $b=500/499$, the original attenuation, repair, spin observables and Hamiltonian. Both positive and negative ordinary bounds remain exactly those in the [gross ledger](../g20/best6.json). Both are feasible. All ratios, including the smaller allowances and $h_j,H_j,\lambda,\eta$, are fixed by [the interior argument](../review2/INTERIOR.md) and [its exact ledger](../g20/ibest6.json). The starting [dimer comparison](../g20/dbest6.json) uses the independent $D\le7/625$ per spin from [the dimer calculation](../slope/DIMER.md).

## What changes

Only the upper estimate of the marked energy changes. The first row below is the complete interior room in the parent ledger rounded down. The subsequent values are **additional** savings after all applicable discounts or placement factors. Units are millionths per four-spin cell at $g=0.6778$. Each displayed contribution is rounded down to a multiple of $10^{-8}$ in those units. [score.py](score.py) and [pathscore.py](pathscore.py) work with rational prices.

| Source | Amount |
|---|---:|
| Original room after the interior calculation | 127.62247823 |
| Long bowties | 11.72606186 |
| Dumbbells with a nonsquare loop | 26.02364652 |
| Generic theta diagrams | 27.28115694 |
| Theta diagrams with short perimeter eight | 22.30594507 |
| Short sides through six | 28.42313704 |
| Short sides seven through fifteen | 52.79942417 |
| Band of physical widths 16 through 22 | 22.43588499 |
| Remaining widths from 23 | 11.86286281 |
| Finite and signed corrections | 14.10291744 |
| Chain improvement on sizes 8 through 11 | 7.55496964 |
| Chain improvement on sizes 12 through 17 | 37.38099452 |
| **Total room** | **389.51947923** |

## Disjointness and normalization

Let the base decomposition be indexed by graph and occurrence of the energy insertion, as in [the coverage rule](../review/CONSTRUCTION.md). Reserve the original ordinary proof, the original estimate on all noninterior placements, and the entire original boundary correction. Every replacement below changes an interior sum. An upper estimate on the whole plane applied only to intended interior terms can include extra nonnegative mass. Replacing that estimate by another bound on that same subset is valid. This does not presume that slack from mutually overlapping estimates can be spent twice.

1. **Rank two.** Replace the three whole charges in [the rank-two supplement](../tailgain/THREE.md), using [the two underlying estimates](../tailgain/TWO.md). In addition replace only theta8 by its price in [compact8.json](../allow/first-g20/extra8/compact8.json). These four distinct keys occur among the eleven absolute terms of the [old table](../allow/first-g20/rank2/compact6.json). The generic theta charge starts at short perimeter 10. The eight calculation changes the gross charge from 23.3107509814… to 0.2423631226… . The [prefix check](prefix8.log) reconstructs both the inherited charge and all 480 changes by exact summation. The [independent walk check](geo8.log) verifies every configuration and the count of 76 explicit continuations. Use the parent discount at size six on each gross difference, including eight. No change is made to the 24 directly signed rank-two classes by this part.
2. **Narrow and broad regions.** The graph rank is now at least three and the size is at least 18. For shorter side at most 15 use [the two physical ends](../polar/PROOF.md). This covers both orientations. Where the split in size changes, compare the two entire ranges after applying the discount for each term's actual size floor. All remaining boxes have height at least 16 and width at least 16. Split on physical width at 23. For those two classes replace the entire old interior charge by [the weighted bound](../geometric/PROOF.md). The weighted comparison already includes its own deletion factors. The code never discounts these two new prices again.
3. **Small terms.** Read [the finite cuts](../methods/highrank/d20/cfinal-proof.md) and [the short signed argument](../methods/highrank/d20/cfinal-short.md). Use only the last alternative in the latter with the finite cuts enabled. This covers the unit square, four particular short signed branches, the two six-cycles, and a revised price on sizes 8 through 17 at rank at least three. The short branches are outside the eleven remaining absolute classes. The improved upper estimates on the denominators of negative terms are applied only where the required neighboring squares fit. Negative prices and positive caps use the appropriate directions of the deletion inequalities. The finite-size counts in that calculation keep the extra boundary layers.
4. **Two-valent chains.** Start at precisely the preceding finite price. Use [the new path groups](../methods/highrank/d20/frontier/PROOF.md) **only on that finite portion**. A two-valent site has exactly two occupied edges. For each small graph compare both grouped prices against the same direct price and the same nonnegative clipped signed price first. Take the difference of the two minima. In particular an old zero clip gives zero refund. Leave the strictly negative placement credit unchanged. The short-path output replaces the small rows of the larger calculation once. Compute the other difference by common size on the 12 through 17 table. Use [the archived reader](paths.log) and [the recombination](combined.log). Neither the alternate port estimates nor any extra small signed covers enter this result.

Each allowed gain is a difference between a valid **old payment** and an upper estimate that can replace it. The ordinary bounds used to discount every term are still valid when part of the marked charge decreases. The original marked sums with their original majorants continue to bound the boundary terms. In particular the full first boundary reserve and the extra $1/L$ from the interior argument remain subtracted.

## Coupling conversion and fallback points

For the same state let $D$ be its dimer energy per spin and write its energy at coupling t as $E(t)=D+tA$. The [final ledger](paths.json) has $m=389.51947923$ millionths of room per cell, so that
$$
 E(g)\le -3/8-m/(4\cdot10^6).
$$
For $0<t\le g$, write $E(t)=(t/g)E(g)+(1-t/g)D$. The strict comparison with $-3/8$ follows at
$$
 t>g\,\frac{3/2+4(7/625)}{3/2+4(7/625)+m/10^6}
   =0.67762913662065\ldots .
$$
Thus the proposed rational $t=67763/100000$ has more than 0.49206429 millionths per spin of slack. The variational principle gives the upper endpoint. The next smaller millionth fails this sufficient test. It remains possible that the same state has a lower energy than our upper estimate.

Each of the following uses the same physical state. Use one row at a time.

| Retained changes relative to the parent | Endpoint |
|---|---:|
| [Only the two ends](pre6.json) | 0.677709 |
| [Only the two ends and two broad regions](pre6.json) | 0.677694 |
| [All except perimeter eight and the two chain gains](pre6.json) | 0.677659 |
| [All except the two chain gains](full8.json) | 0.677649 |
| [All except perimeter eight](paths.json) | 0.677639 |
| [All except the small chain gain](paths.json) | 0.677633 |
| [All with the universal dimer estimate only](paths.json) | 0.677669 |
| [All](paths.json) | **0.677630** |

For the universal comparison, one spin-half pair has upper eigenvalue $1/4$ and there is one dimer per two spins. Use $D\le1/8$. This changes the displayed numerator constant to 2. [compare.py](compare.py) also checks the final inequalities directly in per-spin units. [Replay instructions](../../REPLAY.md) give the commands. The machine-readable files contain additional partial combinations for auditing.
