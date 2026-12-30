> **Method reference.** Use the formulas and arguments cited by the [G20 calculation](../../../../README.md). Earlier dimensions, trial prices and diagnostic examples on this page supply no G20 charges. Use the G20 inputs, arithmetic bounds and corrections listed there.

## Why these particular weights matter

Take the finite open box and the exactly repaired local state proposed in SIMPLE.md, sections 1 and 2. The single-edge density must be exact and strictly positive. A physical bond carries one dimer and two square interactions when it joins neighboring cells. Each cell has four internal square interactions. A first-order formal variable records one Hamiltonian insertion. Subtract the tree energy h + b_E + b_N and supply a first-order message on each omitted half-edge. Choose the messages so that deleting a leaf preserves both coefficients. The proposed solver in cycle.py is numerical. Certify the linear system and the local identities after repairing the marginals. Recompute the full graph estimate for those same repaired tensors.

By inclusion-exclusion over edge subsets, the difference at an isolated leaf vanishes. Disconnected components factor. The resulting partition function Z(S) is a sum of products of activities w(P) over vertex-disjoint connected graphs P in S, each with minimum degree two. Distinct edge sets on the same vertices are distinct summands. Write d(P) for the first-order coefficient of an activity, before taking a logarithm. No factorial enters the count. The constant term of the empty graph is one. The formal derivative divided by Z gives the centered energy.

Let q, h₊ be the allowed downward and upward changes in a one-vertex deletion ratio and put a = 1/(1−q). Require

    Σ_{P containing v} max( w(P),0) a^(n(P)−1) ≤ h₊
    Σ_{P containing v} max(−w(P),0) a^(n(P)−1) ≤ q.

Choose 0 < q < 1. Partition the terms according to which graph covers v. This gives

    Z(S) = Z(S\v) + Σ_{P containing v} w(P) Z(S\P).

Induction starting at the empty set puts Z(S)/Z(S\v) in [1−q,1+h₊]. To see it, delete the other n(P)−1 vertices one at a time from S\v. Each inverse ratio is positive and at most a. This proves positivity as well as both inequalities. The exact contribution of one graph to the centered energy is d(P) Z(S\P)/Z(S). Positive d needs an upper bound on the last ratio. Negative d needs a lower bound. A translate of an n-site graph can cover a chosen vertex in n ways. Its energy per cell counts that translation class once.

### Keep track of lost squares

Use a fixed lexicographic deletion order for each explicit graph. When deleting one of its vertices let k be the number of incident unit squares still present, including that vertex. In the bulk the first deletion has k=4. For each subsequent one the square to the positive x and y side is still present. Let w₄ > 0 be the activity of a single square. At this step the deletion ratio belongs to

    [1−q + k w₄/(1+h₊)^3,   1+h₊ − (4−k) w₄ a^3].

For the left endpoint retain the k known positive terms and delete the other three vertices in each. For the right endpoint subtract the allowance for the incident squares already made impossible. This subtraction requires that the initial positive allowance budget includes all four copies. Multiply the reciprocals of the left endpoints for positive d and the right endpoints for negative d. Use the uniform a^n for unsigned tails. The code records the number of deletions with k = 1, 2, 3 or 4 in that order. The extra square accounting saves about 0.00005722 per cell at g=0.678.

The tighter rule is for the finitely many explicit shapes in the bulk. For these shapes the number of missing or boundary-affected translates grows only with the perimeter of a square box. Use the uniform ratio bounds there. The remaining absolute estimates work in every finite volume. The added boundary insertions have bounded cost per exposed edge if the repaired boundary density is positive definite. In a proof, budget that cost and the bonds across tiles. A strict margin then permits finite tiles with lower energy than the dimer product.
