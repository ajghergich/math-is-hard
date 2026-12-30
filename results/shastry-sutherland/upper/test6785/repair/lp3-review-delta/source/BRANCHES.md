> **Method reference.** Use the formulas and arguments cited by the [G20 calculation](../../../../README.md). Earlier dimensions, trial prices and diagnostic examples on this page supply no G20 charges. Use the G20 inputs, arithmetic bounds and corrections listed there.

## Which short graphs occur

Let r=E−V+1 be the number of bounded faces of the connected plane graph. If r≥3, these faces have total perimeter at least twelve. The outside face has length at least eight, since its enclosing rectangle has integer sides with product at least three and the outside walk covers both extents twice. Thus 2E≥20. With at most nine edges and minimum degree two, every nonsimple case has r=2. The sum of the excess degrees over two is two.

One degree-four vertex gives two cycles meeting at a point. Two degree-three vertices give either three internally disjoint paths between them, called a theta graph, or two disjoint cycles joined by a path, called a dumbbell. Suppressing degree-two vertices gives this classification immediately. The disjoint cycles must both be unit squares and the path has one edge at this cutoff. The other cases are unions of two distinct cycles of lengths at most eight sharing a vertex. Two different length-eight cycles cannot have union size nine or less, because their nonempty symmetric difference is even at each vertex and has at least four edges.

branch_shapes.py generates the unions, adds the one-edge connections and removes translations. Output gives 24 classes in eight rotation orbits. There are 14 theta graphs, two pairs meeting at one vertex, and eight dumbbells. branches.py contracts the complete shape first. Remove its vacuum and each simple cycle activity. For a dumbbell also remove the product of the two cycle activities. Equivalently subtract the product of the two full single-square contractions in dual numbers. These exhaust the proper nonempty subsets that can survive leaf deletion, including the disconnected one. Include the fields for every absent side.

The code contracts the arms as matrices. For the two cycles meeting at one vertex it contracts the two pairings directly with the local ket and bra. control.py takes exactly one entry per translation class from the four rotation logs, ignoring each log's provisional symmetry average. The two-square graph with one vertex in common matters most. One orientation has w about +.0000784102 and d about −.0000440354. A shared-edge pair instead gives w about −.00000222823 and d about +.00000314657.

## All lengths for a pair of separated unit squares

This extension avoids paying a generic three-leg norm at either end. Fix an oriented exit j on a marked square. Let N be its full emission vector, D the derivative before adding the joining link, and Z the four open spin-z vectors at the marked site. Supply all missing fields except on j. The ordinary and differentiated single-square contraction with no joining link is c + t h. The bare marked site with that link still open emits e, u_j and z_j in the same conventions. Use

    U = N − c e
    V = D − c u_j − h e
    W = Z − c z_j.

To see why this works, insert a bare site in place of either end. Repeated leaf deletion then leaves the other square, even at first order. In the bilinear contraction with both ends replaced by differences, the two negative cross terms and the positive bare-bare term therefore subtract one product of full square contractions. Any proper subset retaining both squares but missing a joining edge has the same two disconnected cores after leaf deletion. The resulting difference is exactly the desired activity for an otherwise undecorated path. It does not apply to paths carrying extra cycles.

U is orthogonal to e and is spin zero by invariance. Every unmarked transfer preserves this subspace. At first order only one insertion occurs, so its exterior inputs come from this scalar subspace. The open z index at a marked bond uses the spin-one block. For the tree11 tensor these blocks have orders 13 and 21 before removing e. bridge_short.py uses the scalar and vector blocks and rejects intersections of the path with itself or either lobe. The two orientations are divided out. Its 8 placements at length one are already in the 24 classes above.

Let k be the number of interior vertices, so the path has k+1 edges and n=k+8. Let u,v be the maximum projected norms of U,V. Let m,A,B bound the projected operator norms of an ordinary transfer, an internal vertex insertion including the missing fields, and a marked interior edge including its two vertices, respectively. Use F for the largest norm after combining W with the first interior vertex across a marked end link and subtracting the centered link expectation times U propagated one step. For k≥1, multiplying the norms and counting the possible insertions gives

    |w| ≤ u² m^k
    |d| ≤ 2uv m^k + (2uF + k u² A) m^(k−1) + (k−1) u² B m^(k−2).

Omit the last summand for k=1. There are at most 8 × 3^k placements up to translation. Take four first directions, two initial lobe choices, three choices for each subsequent step, two terminal lobe choices and divide by two for reversal. Removing the intersection checks increases this positive sum. The geometric ratio for the weighted tail is 3am. The zero and first moments from k=K are r^K/(1−r) and that quantity times K+r/(1−r), with r=3am.
