# Scope and corrections for the G20 supplements

Use all [numerical conditions of the parent calculation](../review2/NUMERICS.md) for the actual runs, including their stated error bounds, with the additional estimates in each supplement. This is conditional numerical evidence. A strict rational inequality at the end does not by itself validate a floating-point input. The original 218 ordinary prices remain in force. Of those, 30 differed by at most $2^{-53}$ on the second execution. Neither ledger silently swaps in the other prices. The older NumPy environment emitted matrix multiplication warnings in the ordinary computation. Some large archived worker invocations suppress warnings, including [the perimeter-eight job](../lead/upper20.log). The stored, finite, accepted outputs and explicit error hypotheses are essential. No independent fresh evaluation of every tensor is claimed.

The following details amend the inherited explanations. They apply wherever those older arguments are used. All saved data are unchanged.

1. **Group counts.** In [the local discussion](../review2/HIGHER.md) the G20 group worker handles 488 cases and omits the four-leg singleton of mask 15. The pair worker provides that singleton. The final table has **489** group rows. They comprise 11 singletons, 92 squares, 56 extensions and 165 rectangles of each orientation. All have exterior ports. Add 98 pair rows, 1,088 port rows and eight center and coupling rows to get 1,683. See [groups.py](../methods/highrank/d20/groups.py), [reader.py](../methods/highrank/d20/reader.py) and [the physical rotation check](../polar/rotation_check.py).
2. **Finite joins.** Use the [corrected excess count](../review2/HIGHER.md) with values 0 through 4. There are at most $8\cdot4\cdot5=160$ height, hit and excess buckets per connectivity. Each lower bucket has at most $6\cdot877\cdot160$ partners. At up to seven splits with fewer than eight million lower buckets per split, batches of 10,000 give at most 4,714,752,007 accumulated additions. With $u=2^{-53}$, $\gamma_N=Nu/(1-Nu)<5.235\cdot10^{-7}$. The existing $10^{-6}$ reserve covers this and the end and local errors. The G20 switch method uses nonnegative sums for its source charges. Use [five occupied middle sites](../polar/PROOF.md) as the new maximum for the finite projected gap.
3. **Vertical singleton subtraction.** The old lower bound 0.09 for the difference of tilted prices in the row-trace explanation does not hold here. Denote the special price by s and the dyadic vertical singleton by v. For both older states and the new band, $v-s>0.08$ and $s/(v-s)<3/2$. The dyadic v is exact. The conversion of s and subsequent subtraction give a relative error at most $(1+3u/2)(1+u)-1<3u$, within the original $10u$ allowance. The [rational checks](compare.py) regenerate all three inputs.

   | Band | s | v |
   |---|---:|---:|
   | J15 original | 0.12153626 | 54105/262144 |
   | G20 original | 0.11933029 | 26979/131072 |
   | G20 weighted | 0.11835664 | 6637/32768 |

4. **Unlimited width.** When a lowest occupied row offers two distinguished targets, choose the west one first. This is the west mask convention of the existing transfer. The omitted prescribed targets remain pending. Apply the same convention in the [weighted comparison](../geometric/PROOF.md).

The first auxiliary range script lost the horizontal-axis argument after loading the price module. That test stopped before completing the third row. The [corrected run](ranges2.log) retained the argument through the call. The production data and the thresholds did not change.
