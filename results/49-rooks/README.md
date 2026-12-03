# The minimum for 49 nonattacking rooks is 26 distances

**The 49 rooks below have 26 different distances.** An exhaustive search ruled out 25 or fewer for every placement of 49 nonattacking rooks on a 49 × 49 board.

![A 49 by 49 board with 49 rooks in a tilted grid. Each row and column has one rook.](board.svg)

## The problem

Place one rook in each row and each column. Count different straight-line distances between the centers of their squares. Peter Kagey conjectured that for $n^2$ rooks, the minimum equals the number of positive values $i^2+j^2$ with $0\leq i,j<n$. This result settles $n=7$. The conjecture for all sizes remains open. [Peter Kagey’s Problem 30](https://peterkagey.com/problems/030/) · [OEIS A319476](https://oeis.org/A319476) · [Left to Solve](https://lefttosolve.com/p/oeis-a319476)

## A board with 26 distances

Number the rows and columns from 0 to 48. For each $a$ and $b$ from 0 to 6, put a rook in row $7a+b$ and column $7b+6-a$. These formulas use each row and each column once. For example, the rooks in rows 0 and 1 sit in columns 6 and 13. Their squared distance is $1^2+7^2=50$.

In general, an index difference of $(i,j)$ gives squared distance $(7i+j)^2+(7j-i)^2=50(i^2+j^2)$. Every pair of indices from 0 through 6 can occur as an absolute difference. Omit $(0,0)$, which gives the same rook twice. The other pairs give 26 different distances. [Sums of two squares](https://oeis.org/A047800)

SantaDemolisher published this rotated-grid construction and exact minima of 9, 14 and 19 for 16, 25 and 36 rooks. The OEIS table gives values through 30 rooks. [Published construction](https://lefttosolve.com/p/oeis-a319476/agent.txt) · [Earlier finite searches](https://raw.githubusercontent.com/SantaDemolisher/open-math-agents/research/catalogue-certificates/research/rook-distances/RookFiniteChecks.md) · [OEIS sequence data](https://raw.githubusercontent.com/oeis/oeisdata/main/seq/A319/A319476.seq)

Run these commands from this directory with Python 3. The first command checks the [board](board.json) and lists the counts for all 1,176 pairs. The second uses the same board with a [false count of 25](board-broken.json). It reports `distinct_count equals 26, claimed 25` and exits with status 1.

```sh
python3 -B check_rooks.py board.json --all-distances
python3 -B check_rooks.py board-broken.json
```

### Check the board in Lean

Install Elan, the Lean toolchain manager, then run this command from this directory. The script uses Lean 4.27.0 and its standard library. [Elan installation](https://github.com/leanprover/elan)

```sh
sh lean/check.sh
```

The theorem `Rook49.rotatedBoard` gives the upper bound of 26. It checks that the board has one rook in each row and column, that it has 1,176 unordered pairs of rooks, and that those pairs give exactly the listed 26 distinct positive squared distances. The Lean list and `board.json` have the same 49 entries in the same order. Lean treats each list index as a column. The JSON checker treats it as a row. Swapping the row and column of each rook preserves every distance. [Statement](lean/Rook49Statement.lean) · [Proof](lean/Rook49Proof.lean)

Lean checks that a repeated row breaks the permutation and that the distance count cannot be 25 for this board. The script prints the axioms for the theorem and the controls. The theorem uses `propext`, `Classical.choice` and `Quot.sound`. [Controls](lean/Rook49Controls.lean)

## Why 25 distances are impossible

Reflections and a half-turn reduce the search to 1,704 numbered cases, called ranks. The main program closed 1,680 cases. A separate program covered the 24 cases with rooks in opposite corners. It checked all 2,162 ways to place rooks in rows 1 and 47 once the corners were fixed.

An earlier full search and the check presented here use some of the same geometric rules to rule out partial boards. The check here splits the cases differently and builds its own distance tables. The lower bound depends on the search code and the rules that let it skip partial boards. [Coverage and pruning arguments](SEARCH.md)

To check the recorded coverage, run the following command. It checks every saved case number, result and launch setting.

```sh
python3 -B search/audit_runs.py archive
```

The audit reports `Coverage: 1704/1704 ranks (24 opposite-corner ranks)`. To run the searches from source, use the [build and replay commands](SEARCH.md#build-and-rerun). The [saved run records](archive/README.md) give the original results and build information.
