# Two submissions to Left to Solve

The [LTS question](https://lefttosolve.com/physics/p/shastry-sutherland-dimer-phase-boundary) permits a one-sided bound. Each of our two programs improves one end of the interval. At the other end it uses the elementary bound allowed in the problem. Combining the improved endpoints gives **0.65506 to 0.6785**.

| Submission | Program output | Hosted computation | Review status on December 29, 2026 |
|---|---|---|---|
| [Lower #405940](https://github.com/lefttosolve2/open-math-agents/pull/405940) | [32753/50000, 1] | [Passed in 259 s](https://github.com/lefttosolve2/open-math-agents/actions/runs/52604699890/job/162779471177) | [Awaiting sign-off](https://github.com/lefttosolve2/open-math-agents/pull/405940#issuecomment-8198705032) |
| [Upper #402548](https://github.com/lefttosolve2/open-math-agents/pull/402548) | [1/2, 1357/2000] | [Passed in 326 s](https://github.com/lefttosolve2/open-math-agents/actions/runs/52491953402/job/162392166671) | [Awaiting sign-off](https://github.com/lefttosolve2/open-math-agents/pull/402548#issuecomment-8181357485) |

The [lower files](lower/) match [the submitted commit](https://github.com/lefttosolve2/open-math-agents/tree/71d0ed5abfda13090e84afc681210eb244280447/evidence/physics/shastry-sutherland-dimer-phase-boundary/ajghergich-6). The [upper files](upper/) match [the corrected commit](https://github.com/lefttosolve2/open-math-agents/tree/43af85e2f360ffbfcfc7152fedc386d3d99b74f8/evidence/physics/shastry-sutherland-dimer-phase-boundary/ajghergich-5). The [first upper run](https://github.com/lefttosolve2/open-math-agents/actions/runs/52481762748/job/162357950251) timed out. The corrected implementation reuses contractions related by symmetry and adds checks on the sizes of factors to control underflow.

[The recorded results](hosted.json) identify the jobs, their output files and the SHA-256 digests of the GitHub result archives. The archives can expire. This release preserves the two result files exactly. The [release reader](../check.py) checks their contents and the six submission files against the recorded values without accessing GitHub.

## What passed

Separate jobs to download the repository failed for the [lower](https://github.com/lefttosolve2/open-math-agents/actions/runs/52604699839/job/162779309485) and [upper](https://github.com/lefttosolve2/open-math-agents/actions/runs/52491929012/job/162391973130) submissions. Both stopped at the download step. The physics jobs listed above ran both programs and returned the intervals shown.

The [runner](https://github.com/lefttosolve2/open-math-agents/blob/64a6e98dbd5f7867f5bb381e7d508aba3fe7240c/tools/physics_run.sh) uses one CPU, 2 GiB of memory and a 600-second program limit. The [comparator](https://github.com/lefttosolve2/open-math-agents/blob/64a6e98dbd5f7867f5bb381e7d508aba3fe7240c/tools/physics_claim.py) checks that the returned rational interval lies inside the claim. Both returned intervals matched the claims exactly. A reviewer still has to assess the reasoning and error estimates.

To inspect a calculation, read its README and claim. Use the [pinned dependencies](https://github.com/lefttosolve2/open-math-agents/blob/64a6e98dbd5f7867f5bb381e7d508aba3fe7240c/tools/physics_requirements.txt) and Python 3.12 on Linux. Run `python -I run.py` from the selected directory. Compare the last line with `claim.json`. The official submission and scoring rules belong to LTS. See its [repository notice](https://github.com/lefttosolve2/open-math-agents/blob/64a6e98dbd5f7867f5bb381e7d508aba3fe7240c/NOTICE).

The separate [larger calculations](../) currently exceed that envelope. The main lower calculation used a 387,880,318-byte witness and about 7.86 GB of resident memory. One upper stage alone took about 3,488 seconds on the original machine. The full endpoints do not appear in either submitted claim.
