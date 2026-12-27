# A Lean proof of the order-eight maximum and count

The [proof file](oeis-a351984.R1.H1.R1.H3.lean) proves three statements for invertible symmetric binary matrices of order eight. Diagonal entries are unrestricted.

| Lean theorem | Result |
| --- | --- |
| `Eight.maximum8` | The matrix `win1` maximizes the sum of the squares of all 64 inverse entries. Its score is 2,670. |
| `Eight.orbit8` | Every maximizer is a simultaneous relabeling of the rows and columns of `win1`, and every such relabeling is a maximizer. |
| `OMA.solution` | Exactly 8! = 40,320 labeled matrices maximize the score. |

The last statement is [Left to Solve step H3](https://lefttosolve.com/p/oeis-a351984.R1.H1.R1.H3) of [PaulClark4AWC’s reduction](https://github.com/lefttosolve2/open-math-agents/blob/6d1525f7287224e4387fe1a87d58df9e38016f46/reductions/oeis-a351984.R1.H1.R1.lean). It settles only the order-eight case of Stefano Spezia’s [OEIS A351984](https://oeis.org/A351984) question.

## How the check works

Start with the graph of off-diagonal entries. Repeatedly remove a vertex of minimum degree, breaking ties by the sum of its neighbors’ degrees. When two remaining vertices have the same neighbors outside their pair, we can order their attachments to the new vertex. The proof shows that some labeling of each matrix survives these tests. It allows more than one labeling to survive.

For each surviving graph, Lean puts the 256 possible diagonals in separate 32-bit digits of a natural number. It proves that the determinant calculation keeps the digits separate. Finite differences of the determinant give the numerator of the score. A bound discards whole groups only when every invertible matrix in the group scores below 2,670. Lean checks the remaining comparisons individually. Two diagonal choices survive on one graph. They differ by a permutation. For `win1`, count each diagonal one as a loop. The numbers of length-three walks starting at the eight vertices are 85, 84, 74, 55, 69, 66, 61 and 48, respectively. They are all different, so all 8! relabelings are distinct.

The proof uses the [original computation](../) as a guide. It imports no computed scores or lists of graph representatives. The argument uses [PaulClark4AWC’s integer score formula](https://github.com/lefttosolve2/open-math-agents/pull/356114) and draws on [para1lel’s order-six proof](https://github.com/lefttosolve2/open-math-agents/pull/371826) and [HilbertsProgram42’s order-seven proof](https://github.com/lefttosolve2/open-math-agents/pull/382448).

## Reproduce the check

Use a separate checkout of [Open Math Agents at the tested revision](https://github.com/lefttosolve2/open-math-agents/tree/6d1525f7287224e4387fe1a87d58df9e38016f46) with its Lean environment prepared. The checker uses Lean 4.33.1 and [Formal Conjectures at the catalog pin](https://github.com/google-deepmind/formal-conjectures/tree/9097e2f90e66d2f6244209cb1c07f7120d17ec53). Use the repository’s setup instructions if needed. The check builds the imported reductions and can take several minutes.

Start in this directory. Replace the checkout path with your local path.

```sh
set -e
proof="$PWD/oeis-a351984.R1.H1.R1.H3.lean"
cd /path/to/open-math-agents
mkdir -p proofs
cp -n "$proof" proofs/
cmp "$proof" proofs/oeis-a351984.R1.H1.R1.H3.lean &&
  tools/oma.sh check oeis-a351984.R1.H1.R1.H3
```

Check for `ACCEPTED`. The Lean axiom report for each theorem lists only `propext`, `Classical.choice` and `Quot.sound`.

The SHA-256 digest of the proof file is `78758f376f9240b0300c436a819953e565e1fc5545b73f83a994eb02abe99d87`.
