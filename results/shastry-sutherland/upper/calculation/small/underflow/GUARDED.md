> **Method reference.** Use the formulas and arguments cited by the [G20 calculation](../../../README.md). Earlier dimensions, trial prices and diagnostic examples on this page supply no G20 charges. Use the G20 inputs, arithmetic bounds and corrections listed there.

# Guarded grid supplement for the absolute 125 and 225 calculations

The original compression estimate lacked a bound on finite proposal magnitudes. The review example has U=2⁻⁵³⁸ and V=2⁵⁰⁹. The computed square of U vanishes although UV=2⁻²⁹. Use only the new K12 and A12 grid measurements. All four pairs of interval endpoints agree exactly with the previous measurements. Both new jobs exited 0. This is a conditional numerical check under the [local interval assumptions](../METHOD.md), chart checks, grouped prices and graph census.

## Scope and geometry

Use the 011100 states identified in the logs. K12 has coupling 13563/20000 and b=625/624. A12 has coupling 339/500 and b=2500/2497. In each diagram order the occupied sites by row then column, starting at zero. Both grids have center 4. The north, east, south and west groups are (6,7,8), (5), (0,1,2), (3) for ID 39. For ID 3 replace the north group by (6,7,8,9,10). The four spokes meet sites 7,5,1,3. The remaining four seams join sites (3,6), (5,8), (2,5), (0,3). Each outer group has a binary plan and these three open legs. Pair north with east and south with west. Charge all five internal derivatives and each of the eight linking terms once by the [contact identity](../GRID39.md). No lattice symmetry is used.

[guard.py](guard.py) changes only the grid branch and adds the guard import. The binary groups use no compression. Their common cache holds only open maps computed before compression. The grid concatenates copies into matrices and never caches a compressed result there. Use the frozen 123 binary results and, for A12's 225 option, the 100 additional binary results.

## Error calculation

Assume finite binary64, round to nearest, gradual underflow, no overflow and dot error ρ(l)=(l+4)2⁻⁵¹ times absolute-product mass, with 10⁻³⁰⁰ additive error per scalar operation. This includes the library products and norms.

In each of five charges stack the two neighboring groups into P,R with the common wire as columns. The external charges specify this sector uniquely, so squared block norms add. Use all charges once. The rank limits by absolute charge are (7,4,2) for ID 3 and (12,8,3) for ID 39. The numerical proposals W,T need no eigenvector accuracy. Use the stored U=fl(PW), V=fl(RT), D=fl(P−UTᵀ). Exactly at these stored matrices,

    PRᵀ−UVᵀ = DRᵀ + (P−UTᵀ−D)Rᵀ + U((RT)ᵀ−Vᵀ).

Let x,y be the inflated input norms and r,h their radii. Check x+y+r+h<100, ‖W‖+‖T‖<10⁶ and each measured factor norm of P,R,U,V,W,T below 2³⁰. The four runs gave maxima below 0.941, 9.94 and 4.97, respectively. Each grid checked 48 half inputs and 224 proposals. Each norm has relative allowance 10⁻⁸ plus absolute 10⁻¹⁴⁰, using 4(l+1)10⁻³⁰⁰ per dot through length 2²⁴ and the square-root inequality. Thus the true stored input norms are below 101 and proposal norms below 1.01 × 10⁶. Products of inner length at most 54 give U,V below 2 × 10⁸ and D below 3 × 10¹⁴.

The blocks have at most 54 columns and 54²+2·36²+2·9²=5670 rows, both checked. For squared norm s<10²⁹ the column Gram error is at most ρ(5670)s+10⁻²⁸⁵ in Frobenius norm by Cauchy–Schwarz. Its trace error is below 10⁻¹¹s+10⁻²⁸⁵. The inner product of two Grams uses at most 54² terms and has total error below 10⁻¹¹s₁s₂+10⁻²⁵⁰. Clamp it below at zero, then add 3 × 10⁻¹⁰ times the computed trace product and 10⁻¹⁸⁰. These reserves cover rounding and vanishing traces.

Apply this to PRᵀ, DRᵀ and UVᵀ. Let a,d,k be the square roots of the three sums. With e=xh+ry+rh+10⁻¹⁰⁰ the full, discrepancy and retained bounds are

    1.00001 ( a+e, d+e+5·10⁻¹¹(xy+Σ‖U‖‖T‖‖R‖), k ).

The last two linear errors use the displayed matrix identity and products of length at most 54. There is no copying across charge sectors. Additive norm errors meet at most two factors below 10⁹ each. Together with the preceding 2⁻⁴⁰⁰ input reserves, they cost below 10⁻¹¹⁴. Each half bound and mass M=Σ‖U‖‖V‖ is below 3 × 10¹⁷. For two triples (Aᵢ,Dᵢ,Kᵢ) telescope in either order. Multiply min(D₀A₁+K₀D₁,D₁A₀+K₁D₀) by 1.00001 and the corresponding center cap from the actual log.

Retained arithmetic costs 10⁻⁷ M₀M₁+10⁻¹⁷. The [retained contraction](../GRID39.md) has center absolute-product cap below 48 from the ket norm below 4 and operator bound 3. The final dot costs at most 48ρ(12²·54²)<10⁻⁸. Shorter products, projections and sums fit the remaining relative allowance. Each seam norm is below 10²⁰. Even allowing propagation by 10⁶⁰ through both seams, ket factors, physical operator, 1250 terms and coefficient sums, fewer than 2⁶⁰ scalar operations give additive underflow below 10⁻²⁰⁰. Including prior reserves and mass errors still costs below 10⁻⁵⁰.
