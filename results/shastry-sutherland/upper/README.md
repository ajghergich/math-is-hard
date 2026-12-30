# A conditional upper bound for the Shastry-Sutherland dimer phase

The calculation gives **$g_d \leq 67763/100000 = 0.677630$**, subject to the [numerical hypotheses](calculation/review2/NUMERICS.md) and [corrections](calculation/review3/NUMERICS.md). One fixed, two-dimensional trial state has a computed energy upper bound strictly below the singlet energy at that coupling. The guaranteed deficit under these hypotheses exceeds **0.49206429 millionths per spin**.

This is research evidence for the upper-bound clause of [Left to Solve, *Exact extent of the dimer-singlet phase of the Shastry-Sutherland model*](https://lefttosolve.com/physics/p/shastry-sutherland-dimer-phase-boundary). It gives no new lower bound. With the Shastry-Sutherland triangle bound the conditional enclosure is $[1/2,67763/100000]$. The exact transition remains open. This package makes no claim of acceptance by the site or of an independently certified floating-point implementation.

## What is being compared

Put spin $1/2$ on each vertex of the square lattice. The diagonal bonds are orthogonal dimers covering each spin once. Each has coupling 1. The nearest-neighbor square bonds have coupling $g=J'/J$. The [cell coordinates and bond lists](sprint6785-20261229/candidate/README.md#lattice-and-trial-state) specify the orientation.

$$
H(g)=\sum_{ij\,\text{dimer}}\mathbf S_i\cdot\mathbf S_j
   +g\sum_{ij\,\text{square}}\mathbf S_i\cdot\mathbf S_j.
$$

Write $e_0(g)$ for the thermodynamic ground-state energy per spin. The dimer singlets have energy $-3/8$ per spin for all $g$. Concavity makes the set on which $e_0(g)=-3/8$ an interval starting at zero. Its right endpoint is $g_d$. A trial energy strictly below $-3/8$ rules out that coupling and every larger coupling.

The state uses a repaired tensor with virtual dimension 20, called G20. The calculation closes a square of $10^{12}$ by $10^{12}$ four-spin cells, normalizes it and takes products of such tiles. The estimates include the boundary and the intertile bonds. The [input vector](calculation/dressing/g20b.npy) and [rational chart](calculation/allow/first-g20/state.json) give the exact state identifier

    25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780

The ordinary graph sums bound the normalization. A marked graph has an energy insertion. Replacing the upper estimates for disjoint marked contributions improves the energy bound while retaining the ordinary and boundary estimates. The [final ledger](calculation/review3/paths.json) records $m=38951947923/10^8$ millionths per cell of room at $g=3389/5000$.

For this fixed state $E(t)=D+tA$ per spin. The dimer calculation gives $D\le d=7/625$, and $E(g)\le -3/8-m/(4\cdot10^6)$. For $0<t\le g$, the identity $E(t)=(t/g)E(g)+(1-t/g)D$ bounds the deficit in millionths per spin from below by

$$
\frac{tm-4\cdot 10^6(g-t)(d+3/8)}{4g}.
$$

This is positive for $t>104706544000000/154518951947923$. At $t=67763/100000$ it equals $13340847106249/27112000000000$. The preceding millionth, 0.677629, fails this sufficient test. That failure says nothing about the true energy at 0.677629.

## Read the derivation

1. Start with the [final account](calculation/review3/README.md). It lists the eleven improvements, their domains and the fallback comparisons. Apply the [corrections](calculation/review3/NUMERICS.md) to all inherited arguments.
2. Read the [finite construction](calculation/review/CONSTRUCTION.md), [five spin sectors](calculation/review2/SECTORS.md), [G20 replacements](calculation/review2/HIGHER.md) and [42-case comparison](calculation/review2/README.md). The earlier method notes supply definitions and arguments. Their state parameters and numerical margins do not enter the G20 estimate.
3. Check the [ordinary bounds](calculation/ordinary/d20/PROOF.md), [local marked terms](calculation/methods/highrank/d20/PROOF.md), [interior deletion argument](calculation/review2/INTERIOR.md) and [dimer observable](calculation/slope/DIMER.md).
4. Follow the [rank-two](calculation/tailgain/THREE.md), [narrow-box](calculation/polar/PROOF.md), [wide-box](calculation/geometric/PROOF.md), [finite](calculation/methods/highrank/d20/cfinal-proof.md), [signed](calculation/methods/highrank/d20/cfinal-short.md) and [chain](calculation/methods/highrank/d20/frontier/PROOF.md) calculations. The [perimeter-eight summands](calculation/lead/upper20.log) and [prefix reader](calculation/review2/prefix.py) cover the additional short theta term.

## Check the result

Run these commands from this directory. The first uses only Python's standard library. The second needs the numerical environments in [REPLAY.md](REPLAY.md).

```sh
python3 -B check.py --quick
python3.14 -B check.py --legacy python3.9
```

For fresh numerical calculations use the [resumable replay](REPLAY.md#recompute-the-numerical-stages). Its comparison is strict. Different floating-point libraries can give different results.

## Scope of the numerical evidence

The enclosure depends on the implementations evaluating the stated objects and on the specified binary64 error models, residual checks, underflow and finiteness conditions. The original ordinary calculation reported 245 warnings each for division by zero, overflow and invalid values in matrix multiplication. Some large jobs suppressed warnings, including perimeter eight. A second evaluation on the same Accelerate backend changed 30 of the 218 ordinary prices by at most $2^{-53}$ in absolute value. Thirteen were higher. Only the original prices enter the bound. Read the [warning controls and residual tests](calculation/review2/NUMERICS.md) before interpreting any successful check. Reproducing a numerical result does not establish its error model.

This work was developed with AI assistance under AJ Ghergich's direction. GPT-6.3 Astra carried out calculations and separate checks of the mathematical argument and selected numerical evidence. The checks did not independently regenerate every large contraction or establish every floating-point enclosure. This is not a report of human peer review.
