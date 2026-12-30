# A universal bound on the square-bond slope

[Question](https://lefttosolve.com/physics/p/shastry-sutherland-dimer-phase-boundary) · [Geometry](../../sprint6785-20261229/candidate/README.md#lattice-and-trial-state) · [Interpolation](../review/CONSTRUCTION.md#boundaries-and-passage-to-the-full-lattice)

Let A be the expectation per spin of the sum of all nearest-neighbor square-lattice interactions, with coupling one, on any even-by-even periodic torus of side lengths at least four. The argument below gives

$$
 A \ge -c, \qquad c=701781/10^6,
$$

subject to the final integer test in [torus.py](torus.py). This is an implied rule for every state. It also applies to a periodic product of the construction's tiles, since sufficiently many copies on a torus have exactly the same bond energy density. If the room at g is r per four-spin cell, the same state at $0\le t\le g$ has energy per spin at most $-3/8-r/4+c(g-t)$. Thus $t>g-r/(4c)$ suffices. The equivalent bound on the dimer energy is $D\le cg-3/8-r/4$.

## Reduction to a periodic square of side four

Write L for the number of columns, M for their height and h for the vertical chain Hamiltonian in one column. In the standard product basis h is real. Rotate all odd columns by π about y. Each spin component $S^a$ in an odd column goes to $-\overline{S^a}$. Consequently the rotated square-bond Hamiltonian is
$$
 H=\sum_j h_j-\sum_{e}\sum_{r,a}S^a_{r,\mathrm{even}(e)}
          \overline{S^a}_{r,\mathrm{odd}(e)}.
$$
Here e runs over seams between adjacent columns, r over rows and a over the three axes.

For fixed $\beta>0$, put $\delta=\beta/N$. Use a slice consisting of $\bigotimes_j\exp(-\delta h_j)$ times the sum over all matchings of the column cycle. Each chosen seam in a matching contributes $\delta$ times its inner sum in the last display. Include the empty product. For fixed L and M the slice is $I-\delta H+O(\delta^2)$ in matrix norm. The trace of its Nth power therefore converges to $Z(L,M)=\operatorname{tr}\exp(-\beta H)$ as N tends to infinity.

A seam history lists either zero or one pair $(r,a)$ at each of the N times. Define a matrix T indexed by two histories. For an even column, its entry is zero if the two histories are both active at any time. Otherwise take the trace of the ordered product of N factors $\exp(-\delta h)B$. At each time B is I if neither side is active, or $\sqrt\delta S^a_r$ for the unique active history. Thus T is symmetric and independent of L. The odd-column matrix is its complex conjugate, which equals $T^*$. The compatibility test is exactly the matching condition. Summing all seam histories therefore gives the trace of the Nth slice power as
$$
 Z_N(L,M)=\operatorname{tr}\big[(TT^*)^{L/2}\big].
$$
For the nonnegative eigenvalues of $TT^*$, monotonicity of their $\ell^p$ norms gives $Z_N(L,M)^{1/L}\le Z_N(4,M)^{1/4}$. Pass first to the limit in N and then apply $-\log/(\beta M)$ and take $\beta\to\infty$. This proves that the ground energy per spin on $L\times M$ is at least that on $4\times M$. Interchange axes and repeat.

## Integer comparison

Run `python3.9 -B slope/torus.py` from the run directory. The periodic $4\times4$ graph is the four-dimensional cube since each 4-cycle has the Gray labels 00, 01, 11, 10. There are 32 edges. Spin-rotation invariance allows restriction to total z-spin zero. Indeed each energy eigenspace is a sum of integer-spin representations for an even number of spin-1/2 sites. Each of those representations has a weight-zero vector.

In the basis of subsets of eight up-spins, multiply each vector by $(-1)^m$, where m counts up-spins on one bipartition class. A swap on an unlike edge changes this sign. Each edge contributes $I/4$, less $1/2$ times one diagonal entry and one swap entry on unlike endpoints. The transformed Hamiltonian is $8I-B/2$ with B nonnegative. The program groups subsets to propose a vector constant on groups. It verifies the grouped row sums of B on all 12,870 subsets. It starts with ones, applies B 256 times, and requires the resulting vector v to be strictly positive with
$$
 Bv\le(16+32c)v.
$$
The largest row sum of $\operatorname{diag}(v)^{-1}B\operatorname{diag}(v)$ then bounds the spectral radius by $16+32c$. Division by 16 gives the claimed slope. A uniform vector at c and the final vector at $7/10$ must both fail. These failures test the checker and alone give no bound on the spectrum.
