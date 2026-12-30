> **Method reference.** Use the formulas and arguments cited by the [G20 calculation](../../../../README.md). Earlier dimensions, trial prices and diagnostic examples on this page supply no G20 charges. Use the G20 inputs, arithmetic bounds and corrections listed there.

# Optional grid refinement by magnetic charge

This branch changes only the cost assigned to compressing the two halves of a grid. It uses the same retained numerical calculation as the [streamed worker](../g20/run20.py). See the [main numerical argument](../ERROR.md) and the [guarded half decomposition](../../underflow/GUARDED.md) for the reused assumptions.

## Why refine the error

In the old price each residual pays the full Frobenius norm of the four-leg center. A residual on one magnetic sector can meet only matching sectors on two external edges. The four spokes then fix a single block of the center. A joint bound can use the actual Frobenius norms of these smaller blocks.

## The two halves

Write the ring groups in the same order as the [grid diagram](../../GRID39.md). One half contains groups zero and one, and the opposite half contains groups two and three. The external edges of the first half are E₀ and E₂. The opposite half sees them in order E₂ and E₀.

In each internal charge sector use P,R for the two uncompressed sides. Their stored-value product is X = PRᵀ. Store U,V,T and D = fl(P−UTᵀ) as in the guarded code. Write X̂=UVᵀ and W=DRᵀ. The guarded calculation gives

    X − X̂ = W + L,    ‖L‖ ≤ ℓ,
    ℓ = 1.00001 × 5 × 10⁻¹¹ (xy+Σ‖U‖‖T‖‖R‖),

where x,y are the input norms of this half only. The separately guarded input error e bounds the difference of the target half from X. The absolute floor in e also covers additive underflow.

Each row block of P fixes its outer edge charge e₀ and spoke charge a. Each row block of R fixes its outer edge charge e₂ and spoke charge b. The two row blocks determine the internal charge uniquely. The [additional Gram calculation](charged.py) therefore treats each tuple (e₀,a,b,e₂) exactly once. It computes bounds for the block norms of X,W,X̂ from the three Gram inner products restricted to those row sets. Row subsets satisfy the same size and norm guards as their parent factors. The clamp, relative trace reserve, absolute 10⁻¹⁸⁰ reserve and 1.00001 square-root inflation are unchanged.

The matching tuple on the opposite half is (−e₂,c,d,−e₀). Its two central charges c,d can vary. The four central axes in ring order have charges (−a,−b,−c,−d). Let B(A,B) denote contraction of the two halves with the center. For each matching pair of tuples its absolute contribution is at most the product of the two restricted norms and the corresponding center-block norm. This follows by summing over the two outer indices as a matrix product, then taking the Frobenius inner product with the center block. Thus unmatched tuples can be dropped, and the matched bounds are summed. Write S(A,B) for this nonnegative sum of bounds.

## The center

For signed magnetic labels on each of the four ket legs, let Gᵢ be the physical Gram from just the ket columns with label tuple i. For real symmetric physical operator O and difference tuple q the raw block has exact squared norm

    α² Σ_{i−j=q} tr(O Gᵢ O Gⱼ).

To index the sums, shift each signed level into [0,2J] and use base 4J+1. Here J is the maximum virtual spin. The difference of two such numbers plus the same base expansion of (2J,2J,2J,2J) gives every difference tuple with no carry. There are at most 625 pairs for a given difference.

The neutral projection on each double wire preserves these blocks. Subtract the corresponding projected pair and triple squared norms whenever the absent legs have charge zero. Subtract the scalar square in the all-neutral ordinary block as well. All other omitted pieces are nonnegative. This is the same orthogonal subtraction used in the full norm. For a spin insertion use its raw block bound plus the norm of its one-leg trace times the ordinary triple bound when the exposed leg is neutral. A vacuum insertion has only that neutral support and uses the projected triple norm. The response likewise has only neutral exposed support and costs at most half the ordinary block bound. Each such cap is also bounded by the old full-center cap.

Use this branch only with a measured open ket norm below 3.99. Every masked ket then has norm below 4. Reserve 0.0002 on each squared raw or subtracted block. In one subtracted term there are at most 116³ entries, the unrounded norm is at most 48, and the absolute product or projection error is below 4 × 10⁻⁸. Ten such squared subtractions consume less than 6 × 10⁻⁵. For each physical Gram the dot length is at most 20⁴. Sum each error over the contributing pairs using Σᵢ‖Kᵢ‖² ≤ 16. The two physical Grams, length-16 physical products, length-256 inner product and 625-term sum cost less than 10⁻⁵ in the squared norm. The scalar subtraction and repair errors fit the remainder. A projected triple cap uses an additional 10⁻⁵ in norm. The one-leg spin cap uses an additional 10⁻⁷.

## Combining the errors

Let Y be the opposite half, and use x,y for the full stored and target norm bounds of the halves X,Y, respectively. Use kₓ,kᵧ for the retained norm bounds. The global input error costs at most f(eₓy+eᵧx), with f the old full-center norm. On the stored halves use either telescoping order. The two additional bounds are

    S(Wₓ,Y) + S(X̂,Wᵧ) + f(ℓₓy + ℓᵧkₓ),
    S(Wᵧ,X) + S(Ŷ,Wₓ) + f(ℓᵧx + ℓₓkᵧ).

For the second line, pair the opposite and original halves using the same axes and reverse only the order of the telescoping argument. Add the smaller line to the global input cost. There are at most 9⁵ matched tuples since the two outer charges and one spoke on each side already determine the other two spokes. Inflation 1.0001 and the absolute 10⁻⁵⁵ floor cover the final accumulation. Take the smaller of this bound and the original coarse bound. Pay the original retained arithmetic cost in full.

## Additional orientations

The [grid partition checker](gridcuts.py) takes the first feasible ordered ring, following the same subset order as the worker. Feasibility of a subset depends on a nonempty list of choices, independent of its dimension-specific cost. For every admitted key the checker also computes each cut directly by symmetric difference of its incident-edge sets. It verifies that each of the four groups has exactly its two adjacent seam edges and its one central spoke. It checks all eight edges are distinct and opposite spokes meet opposite legs of the unique selected center. The table uses zero-based row-major vertex numbers and lists all four groups in ring order after the grid ID and center. The use of one procedure for 17 oriented keys does not identify any two intervals.

The [extended worker](allgrids.py) changes the set of accepted IDs. It retains the same contraction, guard checks and corrected sectors. The [reader](readall.py) repeats the cut verification before accepting any of the 17 grids.

## Omitting a pair of trailing column groups

[fast.py](fast.py) adds a second, optional approximation to the retained center calculation. It does not change any of the earlier charges for approximating the halves. For each half and each internal charge, split the stored columns of U and V at exactly the same position. If the last j columns are kept in the leading set, the first k columns form the trailing set. The stored product is the sum of the two paired products without cross terms. Write these products as Lₓ and Tₓ on the first half and Lᵧ and Tᵧ on the second half.

For each k compute the squared norm of that trailing product from the inner product of the two leading k by k principal submatrices of UᵀU and VᵀV. These are Gram matrices of the first k columns, regardless of any eigenvalue errors or degeneracies. Their entries already obey the same full-column factor and inner-dimension guards. Apply the same clamp, 3 × 10⁻¹⁰ trace product and 10⁻¹⁸⁰ additive reserve. The zero-column case is exactly zero. Different internal charges have disjoint outer and spoke charge support. Sum the squared bounds over charges and take 1.00001 times the square root.

A dynamic program suggests a split for each half. The solver permits any split with the verified upper price below. It checks all selected counts and recomputes each total trailing norm bound from the selected principal submatrices. Only these checks affect validity. The column order and dynamic program affect speed.

Evaluate B(Lₓ,Lᵧ+Tᵧ) and B(Tₓ,Lᵧ) with the old retained kernel. The only missing term is B(Tₓ,Tᵧ). Its price is 1.0001 f ‖Tₓ‖ ‖Tᵧ‖, using the full center cap and the two recomputed norm bounds. The code checks this against 20 percent of the otherwise applicable compression cost per call. If the proposed saving is small, evaluate all products. The final error includes this extra price in addition to the previous compression cost and the full retained arithmetic allowance. The printed counts summarize work across calls. The reported cost diagnostic there is unweighted, so use the final dyadic interval for the actual price.

The retained pairs occupy two disjoint rectangles. Each is partitioned into at most nine tiles with both dimensions at most eight. Within a pair of charges the total product of tile norm masses is at most the previous product bound. To see this, apply Cauchy–Schwarz to the inner column partitions for each rectangle and then to the two disjoint row partitions. The refined sum still fits the original retained allowance. [testfast.py](testfast.py) checks 1225 rectangle cases, exact omission on an integer input, malformed counts and the enlarged accumulation count. The count bound is 18 × 9² groups across all charge pairs. It still fits the 2⁶⁰ operation ceiling.
