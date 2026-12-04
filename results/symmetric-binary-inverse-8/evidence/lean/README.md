# Check the order-eight witness in Lean

The theorem `GrahamSloane.exists_score_2670` proves that a real, invertible, symmetric binary matrix of order eight has squared inverse Frobenius norm 2,670. The statement sums over all 64 inverse entries. The controls check the identity matrix and the zero matrix. The exhaustive census supplies the upper bound and the classification. [Statement](WitnessStatement.lean) · [Exact matrices](WitnessData.lean) · [Controls](WitnessControls.lean) · [Proof](WitnessProof.lean)

From the release root, use the following commands with Elan and the pinned compiled mathlib imports available.

```sh
cd evidence/lean
lake env sh check.sh
```

For a fresh setup, install Elan and run the following command from `evidence/lean` before the check. This setup requires network access to fetch the pinned Lean toolchain, package sources and compiled dependencies. The package uses Lean 4.27.0 and mathlib commit `a3a10db0e9d66acbebf76c5e6a135066525ac900`.

```sh
lake exe cache get Mathlib.Data.Real.Basic Mathlib.LinearAlgebra.Matrix.NonsingularInverse Mathlib.LinearAlgebra.Matrix.Notation
```

The check compiles the four proof files into a temporary directory. The final axiom report is

```text
'GrahamSloane.exists_score_2670' depends on axioms: [propext, Classical.choice, Quot.sound]
```
