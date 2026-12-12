# How many crossings can 19 leaves force?

**Exactly 67.** One arrangement of the two trees and their matching forces 67 crossings even after the best branch swaps. We checked every tree shape and ruled out 68 for every matching. The example belongs to [t-choudhury](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130). Our contribution is the upper bound.

[Read the proof](PROOF.md) · [See the two trees](exact/witness-19.txt) · [Original question](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number)

## Reproduce the exact result

From this folder, run the following command on a POSIX system with Python 3 and a C++20 compiler.

```sh
python3 -I exact/replay.py
```

The [replay](exact/replay.py) builds both programs in temporary storage. Set `CXX` to a compiler path if the default `c++` lacks C++20 support. Keep assertions enabled. The first program identifies 12,100 possible pairs out of 8,180,803,828. The second checks every remaining pair and its possible leaf assignments. Only a successful exit after all 12,100 exclusions verifies 67.

This result concerns 19 leaves. It does not give a formula for all sizes. We used OpenAI Codex, GPT-6.3 Astra. [Sources and credit](PROOF.md#sources-and-credit) · [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
