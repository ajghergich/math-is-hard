> **Method reference.** Use the formulas and arguments cited by the [G20 calculation](../../README.md). Earlier dimensions, trial prices and diagnostic examples on this page supply no G20 charges. Use the G20 inputs, arithmetic bounds and corrections listed there.

# Rank-two LP3 calculation

The exact repaired LP3 state has identifier $\texttt{c7fc82fedf3f683b06f5d7fa8f2c1ed5adddb299f7aba2a92d55aad59e54e174}$. Use $g=1357/2000$, the frozen rational chart, $\alpha=1-2^{-24}$, $q_-=1/250$, $q_+=1/200$, and $a=(1-q_-)^{-1}=250/249$. The [reviewed base method](../../test6785/repair/lp3-review-delta/REVIEW-DELTA.md) defines this state and its centered first variation.

## Graphs and prices

A connected graph of cycle rank two and minimum degree two satisfies
$$
 \sum_v (\deg(v)-2)=2.
$$
Suppress its maximal degree-two paths. With two trivalent vertices, the result has three parallel arms or two disjoint lobes and a bridge. With one degree-four vertex, the result has two lobes meeting only there. These are theta graphs, dumbbells and bowties. A bowtie lobe uses adjacent ports at its shared vertex. Opposite ports would alternate around the vertex with the other lobe's ports. The first lobe would then separate the two initial sides of the second, forcing another intersection.

The base covers the 14 theta, two bowties and eight square–square dumbbells through nine edges. It also covers all square–square dumbbells with longer bridges. The new statement covers every other rank-two graph. Each translated graph with $n$ vertices covers a specified cell in exactly $n$ placements on the full grid. Price its ordinary activity by $na^{n-1}|w|$ and its centered derivative per four-spin cell by $a^n|d|$. A finite box can only decrease either absolute sum.

## Marked contraction

Let $e$ be the unit vacuum and $Q=I-ee^\top$. Contract $Q$ on all occupied ordinary links. A marked link uses the full physical interaction, with the centered baseline and both omitted-half-edge terms subtracted. If one endpoint has degree two, the absent-side term with its ordinary tensor vanishes on the other projected leg. Keep the other term. On a marked site include all missing-cavity fields and the same centered site term as the base.

The ordinary environment is invariant. In a scalar first variation, averaging the three spin axes is therefore exact. This permits the $3S^zS^z$ link expression and the spin-preserving magnetic average of an internally marked path. When a mark sits on a link between two blocks, carry the individual spin insertions up to the joined contraction.

## Error bounds

All computations use the binary64 arithmetic model of the reviewed base. The interval library includes an outward dot-product bound and a fixed underflow allowance. For larger arrays, carry the dyadic center and an upper bound on the Frobenius error. If $r_A,r_B$ bound the errors of the two factors, the matrix product adds the error
$$
 (\|\widehat A\|_F+r_A)\,r_B+r_A\|\widehat B\|_F+
 \gamma_k\|\widehat A\|_F\|\widehat B\|_F
$$
plus the underflow allowance. An exact operator cap may replace the first factor. Batched products obey the same enclosure by Cauchy–Schwarz. Norm upper endpoints and positive spatial tables are rounded outward. Exact fractions sum those endpoints. Numerical eigensystems propose compressions. The checker measures their Frobenius reconstruction errors. Numerical singular values propose factors for the spectral and nuclear bounds, whose errors are checked separately.

The two choices of directional magnetic basis give the same spin sectors. Simultaneously reversing both magnetic labels in the Clebsch–Gordan coefficient reverses the coupled label, up to the coefficient's phase. In the two double-leg bases the remaining orientation-dependent sign depends only on the coupled magnetic label. Sector Frobenius norms therefore have no directional-basis ambiguity.

## Paths and theta graphs

The [path lemma](../../test6785/theta/PROOF-NOTES.md#spatial-path-majorants) bounds blocks of six transfers by displacement and both direction labels. A block avoids all its own vertices and its predecessor. For closed loops of four and six edges, enumerate the return words separately because a loop can return to the predecessor of its first transfer within one block. The table uses ordinary, marked, and crossing-mark primitives with a separately checked geometric remainder. This packet rebuilds the primitives for the frozen chart. The understated spin-one rate fails the validation.

In a theta graph choose the lexicographically earlier junction as root. Order the arms by length and then direction word. The two shorter arms form a simple polygon with two distinguished vertices. Their perimeter is even. For shorter-pair perimeters four, six and eight, fuse both arms and both junctions before bounding the remaining matrix. Include all marks in that core before taking its nuclear norm. A mark at an end of the long arm fuses in its degree-two neighbor first. Contract true third paths directly through fourteen total edges. For the larger long paths, use the actual outer directions and spatial endpoint difference in the positive table before the geometric remainder.

The compact fusion represents the center of a junction independently in each spin sector by angular factors $C,W$, and measures the full error of $CW^\top$. It includes any discarded sector. The radial arm matrices act on the radial coordinates only. The angular contraction uses $W_L^\top W_R$. Contracting the magnetic identity increases a Frobenius error in spin $s$ by at most $\sqrt{2s+1}$. Charge each endpoint's error against the other endpoint's size and the two path operators, followed by the numerical contraction radius.

For shorter-pair perimeter ten, use each actual pair of shorter paths and its ports. Use exact geometry for the third path through sixteen total edges and a positive spatial estimate thereafter. For the remaining perimeters, keep matching displacements and disjoint ports through the finite table. The first geometric remainder keeps both matched shorter arms when the second length is at most 22. The third arm then has at most two starting directions. Beyond that second-arm length allow all three paths to vary independently with 24 distinct ordered starting port choices. The finite total-edge cutoff for this remainder is 34. Relaxing intersection and endpoint requirements can only increase its nonnegative sum.

## Bowties and dumbbells

For bowties order the two lobes by perimeter. Orient each through its smaller port at the shared vertex. Directly enumerate the valid ten- and twelve-edge cases. Thereafter fuse the shorter lobe first through perimeter eight. For two longer lobes use the two adjacent-port partitions, the checked ordinary, marked and adjacent tensor constants, and the Frobenius dimension factors for both paths. In that last bound, using the sum of lobe lengths in the rooted moment overpays one vertex.

For a lobe in a dumbbell, remove the disconnected cycle factor times a bare-leaf emission. If $w$ is the projected loop activity, the connector outputs with the projected loop are $U=QN$, $D_0=Q(D-wu)$ on spin zero, and $W=Z-wz$. A missing scalar derivative proportional to $e$ is killed by $Q$. This is the same inclusion-exclusion verified for the all-length square–square bridge. The independent square and rectangle controls compare to the unprojected disconnected factor $1+w$.

The lobe calculation uses actual grouped emissions for perimeters four, six and eight. Later loops use a linear-emission cap, checked from a reduced Gram matrix, times the radial Frobenius dimension factor and the loop path estimate. Each marked end is merged before applying that cap. The bridge uses its spin-zero ordinary transfer, its site and internal link derivatives, its two marked attachments when there is an interior vertex, and the direct physical link otherwise. The geometric sum uses $k$ internal sites, $\max(k-1,0)$ internal links and at most $3^k$ words for fixed starting direction. There are four directions and two orientations per realized bridge. The two-square family is excluded.

The [direct short-dumbbell supplement](DUMBBELL-EXTRA.md) describes replacing the coarse terms at eleven and twelve edges. This refinement and the longer-lobe replay use the same cutoff-independent state and graph definitions.
