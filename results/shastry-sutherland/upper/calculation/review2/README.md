# G20 before the additional interior estimates

Use the [numerical assumptions](NUMERICS.md) and [corrections](../review3/NUMERICS.md) throughout. The [final calculation](../review3/README.md) starts from the last column here.

## Conditional comparisons

For each entry below, the chosen tiled state has energy per physical spin strictly below $-3/8$ at the indicated coupling. This implies an upper bound on the critical coupling by the variational principle. Usual even periodic boxes tiled by copies of the finite state suffice in the thermodynamic limit. The state is fixed when changing the coupling. The lower endpoint is the usual triangle bound. No comparison in this table requires combining energy savings from different states.

| Charge set | Direct cases | Gross | Basic refinement | Interior | Interior and square slope | Interior and dimer estimate |
|---|---:|---:|---:|---:|---:|---:|
| [G20 stronger](../g20/best6.json) | 42 | 0.677783 | 0.677761 | 0.677757 | 0.677755 | **0.677745** |

All printed endpoints are exact terminating decimals. Each row uses the gross ledger at the link. In the same folder the r, i, t and d prefixes give the subsequent four columns. The last three columns substitute the [interior estimate](INTERIOR.md) for the [basic refinement](../review/DELETIONS.md). Do not add those two savings. The last two columns use the very same interior energy with alternative conversions to coupling. They do not add slope improvements.

## Construction and inputs

Read the [finite construction](../review/CONSTRUCTION.md) with [the changes for these states](HIGHER.md) and [the sector proof](SECTORS.md). Use the common definitions, admissible contraction orders, elementary inequalities and coverage proofs from the linked sources. Replace all state-specific quantities, including boundary, ordinary and marked prices, by those attached to the current row. For positivity check the exact residual blocks in the grams logs. The cryptographic digests identify the decoded states separately from the raw files.

* G20 uses [the vector](../dressing/g20b.npy), [ordinary chart](../ordinary/d20/g20/manifest.json) and [state](../allow/first-g20/state.json) at $g=3389/5000$ with $p=3/250,m=1/500,b=500/499$. Its identifier is 25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780.

## Stronger G20 arithmetic

Amounts here are millionths per four-spin cell, rounded for display. The [gross reader](../g20/best6.log) checks both ordinary rooted sums as well as the variation. Both ordinary columns pay the same higher-rank upper limits.

| Item | Positive | Negative | Energy |
|---|---:|---:|---:|
| Available after ranks one and two | 3214.646666 | 1682.431066 | 420.800926 |
| Sizes 8 through 11 | 35.187960 | 35.187960 | 69.929319 |
| Sizes 12 through 17 | 35.910651 | 35.910651 | 106.269336 |
| Larger, shorter side at most 15 | 30.763715 | 30.763715 | 146.036319 |
| Remaining widths 16 through 22 | 0.219918 | 0.219918 | 28.567647 |
| Remaining widths at least 23 | 0.364692 | 0.364692 | 16.921833 |
| Boundary and first reserve | 0 | 0 | 0.000048 |
| Balance | 3112.199730 | 1579.984130 | 53.076425 |

The [interior reader](../g20/ibest6.log) obtains $\hat p=0.00884572141$, $\hat m=0.00041802734$. After the second boundary reserve, the remaining energy room is $r=127.62247823633757\ldots$ millionths per cell. Thus $E(g)\le-3/8-r/(4\cdot10^6)$ per spin.

Write $E(t)=D+tA$ for the same state including intertile bonds. Three comparisons apply.

1. Each dimer bond is at most $1/4$, hence $D\le1/8$ per spin. For $0\le t\le g$, use $E(t)=(t/g)E(g)+(1-t/g)D$. This proves the first three columns from their respective cell margins.
2. The [four-by-four torus argument](../slope/TORUS.md) gives $A\ge-701781/10^6$. Apply $E(t)=E(g)-(g-t)A$. This gives the fourth comparison in [endpoint.py](endpoint.py).
3. For G20 alone use the [dimer observable](../slope/DIMER.md), with its own boundary and mark. The [unsigned audit](../slope/g20audit.log) suffices for $D\le7/625$. Substitute this constant for $1/8$ in the first comparison. The [exact computation](affine.py) requires
$$
       t > g\frac{3/2+4(7/625)}{3/2+4(7/625)+r/10^6}.
$$
For [the strongest row](../g20/dbest6.json) the right hand side is about 0.677744008694. At 0.677745 the model leaves more than 0.564877 millionths per spin. The value 0.677744 does not pass this test.
