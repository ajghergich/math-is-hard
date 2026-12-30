# Shastry–Sutherland lower certificate

**The lower bound is 0.657072465.** Under the [numerical assumptions](#numerical-assumptions), the dimer singlet product attains the thermodynamic ground energy for every coupling from zero through this endpoint. The one-sided enclosure is **[131414493/200000000, 1]**. The exact transition remains open.

In the [original question](https://github.com/lefttosolve2/open-math-agents/blob/12df23a849b0fbc162b19b5b74172ea8766f0737/content/physics/problems/shastry-sutherland-dimer-phase-boundary.json), each site of the square lattice carries spin 1/2. The orthogonal diagonal dimers have exchange 1 and all nearest-neighbor edges have exchange $g \ge 0$. Write $e_0(g)$ for the ground energy per spin of

$$
H(g)=\sum_{\text{dimers }ij}\mathbf S_i\cdot\mathbf S_j+
 g\sum_{\text{edges }ij}\mathbf S_i\cdot\mathbf S_j.
$$

The quantity to enclose is $g_d=\sup\{g\ge 0:e_0(g)=-3/8\}$. The proof allows degeneracy.

## How the two calculations fit together

1. The [primary program](packet/run.py) checks a pair of rotated nine-dimer patches with six shared dimers. Its [printed interval](packet/claim.json) is **[32853/50000, 1]**. The [primary proof](PROOF.md) explains why the finite comparison applies to every state and how the sum over the lattice gives a thermodynamic bound.
2. A [strict norm estimate](STRICT.md) from the [primary output](records/primary.stdout) increases the coefficient of the triplet count. This uses only the pair comparison.
3. A [second program](controls/tight_local.py) uses the same witness to check eight modified local inequalities. Its [output](records/local.stdout) reports the local charge and the direct arithmetic at the original pair coefficient. It stops before the pair test. The [supplementary proof](LOCAL.md) shows why the new terms cancel on the lattice and why this charge **replaces** the earlier local allowance.
4. The [joint reader](check.py) uses exact fractions to combine the strict pair coefficient and the new local charge. It rounds the [result](LOCAL.md#exact-combination) down to a billionth. Neither numerical program alone prints this final interval.

## Quick checks

Run the commands from this directory. The first two commands need no witness. The Python check uses only the standard library. Use CPython 3.12 with assertions enabled.

```sh
shasum -a 256 -c SHA256SUMS
python3 -IBu check.py
```

On systems with GNU coreutils, use `sha256sum -c SHA256SUMS` for the first command. The reader checks the published source and output digests, all 20 signed sectors, the two sets of eight local characters and all 74 cancellation classes on each placement. It rejects two bad weight lists and nine damaged trace pairs. The [recorded answer](records/check.stdout) ends with

```json
{"interval": ["131414493/200000000", "1"]}
```

These checks validate the saved outputs and the deduction from them. Only the cold replay below recomputes the full matrix inequalities.

## Cold replay

The original environment used CPython 3.12.16, NumPy 2.2.6 and one thread on macOS arm64. NumPy is the only external Python package. The commands below use a POSIX shell, symbolic links and a new working directory. For an offline run, install the dependency and obtain the witness in advance.

```sh
set -eu
work=$(mktemp -d)
python3.12 -m venv "$work/venv"
py="$work/venv/bin/python"
"$py" -m pip install numpy==2.2.6
"$py" -IBu controls/small.py

asset=lower-witness-65706.npz
url=https://github.com/ajghergich/math-is-hard/releases/download/shastry-sutherland-2026-12-29
curl -fL "$url/$asset" -o "$work/$asset"
"$py" -IBu replay.py "$work/$asset" "$work/run"
"$py" -IBu check.py "$work/run"
```

The [witness](https://github.com/ajghergich/math-is-hard/releases/download/shastry-sutherland-2026-12-29/lower-witness-65706.npz) is a separate release asset of 387,880,318 bytes. Its SHA-256 is

```text
56f193ef684d387248b37cfb33c36e4efa11d8659d7bec6e24f59ec7cf3da868
```

The [replay driver](replay.py) checks [all numerical inputs](INPUTS.sha256) before and after the computations. It copies the code into a fresh directory and links the asset there as `packet/witness.npz`. Keep the asset in place until the reader finishes. The driver sets the thread limits to one and runs the primary and supplementary programs in separate processes. It supplies the [exact local arguments](local-args.json) in their original order. No optimizer, training data, search cache or network access enters either computation.

Require successful exits and empty standard error files. The final command reads the **new** output files. It reports whether their digests match the published bytes and recomputes the bound from the new integer fields. Numerical libraries can give different residuals. A changed trace that fails a consistency check or yields a smaller bound does not reproduce this certificate. Keep the outputs for inspection if that happens.

The [small tests](controls/small.py) need NumPy but no witness. They test the spin exchanges against direct matrix actions, check signed rounding and compare small stored Gram matrices and factors with exact rational arithmetic. They also reject damaged inputs and factors. The [control note](LOCAL.md#controls) explains two distinct placement tests.

### Resources measured for the original calculations

| Calculation | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: |
| Primary | 1573.22 | 7,858,454,528 |
| Supplement | 27.39 | 2,654,011,392 |
| Supplement repeat | 28.76 | 2,633,482,240 |

The two original supplementary runs produced byte-identical standard output. Both used the same primary calculation. The recipe runs each program once. Allow for memory beyond the measured peak. Other machines and libraries can differ in time and memory use.

## Numerical assumptions

The proof assumes correct execution of the identified sources, ordinary array semantics, the checked integer ranges and conversions, binary64 round-to-nearest and the [stated dot-product error bound](PROOF.md#arithmetic-contract). It uses the documented cutoffs and grids, including ordinary products, additions or fused multiply-adds without hidden rescaling to a different grid. It requires stable binary32 storage with exact promotion for the panel tails. The program [measures the storage errors](PROOF.md#measured-storage-errors) and checks the residuals of the proposed factors. The small tests cannot establish these assumptions for every numerical kernel or matrix size. The certificate is a computer-assisted argument under this arithmetic model.

## Sources and credit

The [Left to Solve problem](https://lefttosolve.com/physics/p/shastry-sutherland-dimer-phase-boundary) gives the normalization and question. [Löw and Müller-Hartmann](https://arxiv.org/abs/cond-mat/0104385) give earlier finite-cluster bounds.

The patch follows Lauri Lehtinen’s [STAR_9 construction](https://github.com/lefttosolve2/open-math-agents/pull/228728). Earlier work by ajghergich supplied [additional directions](https://github.com/lefttosolve2/open-math-agents/pull/232306), the [whole overlap operator](https://github.com/lefttosolve2/open-math-agents/pull/240507) and a [pair calculation](https://github.com/lefttosolve2/open-math-agents/pull/262576). The two-copy geometry and sparse spin tree follow [enjoymoon-busdriver](https://github.com/lefttosolve2/open-math-agents/pull/258009). See also [magnusbjorklof’s related calculation](https://github.com/lefttosolve2/open-math-agents/pull/324850) for symmetry averaging and compressed integer data.

AJ Ghergich’s research project used GPT-6.3 Astra for the construction and checks. This research package makes no claim of acceptance by Left to Solve.
