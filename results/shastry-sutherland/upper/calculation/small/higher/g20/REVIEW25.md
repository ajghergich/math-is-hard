# G20 unsigned support for 25 small graphs

Use this note with [the selected fee file](../atoms/g25.json) of SHA-256 `e32877431921292a32fb9155a66d8d93e9d118e929dead2b714cb94020d1c7e8`. The only numerical inputs for its graph payments are [the 24 binary graphs](g24.log) and [graph 39](../atoms/g16.log), the full 3 by 3 grid at ranks 16,10,4,2,1. Both runs took the square fixture only. No signed cancellation, modified error scale, opposite-charge pairing or new sweep schedule is used. The exact repaired state is `25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780` at coupling 3389/5000, ordinary deletion factor 500/499 and upper excess 3/250.

[The checker](check25.py) gives **12.196970619 millionths on either root sign and 16.158920586 millionths of energy per cell**, rounded up. The checker reconstructs the normalized keys from the pinned 513-graph source. It checks the graph counts, masks, state, square, worker and parent hashes, direct gridding guards and raw receipt digests. For each n-cell graph, with the four recorded dyadics w,r,d,h and b = 500/499, it recomputes exactly

    n bⁿ⁻¹ (|w| + r),   bⁿ (|d| + h).

It requires the canonical rational strings at exactly the selected IDs. Its damaged controls remove an ID, reduce one plausible fee by 10⁻¹⁵, change a raw scalar and put the factor guard at its forbidden limit. It uses no worker or other checker imports.
