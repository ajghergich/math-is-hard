> **Method reference.** Use the formulas and arguments cited by the [G20 calculation](../../README.md). Earlier dimensions, trial prices and diagnostic examples on this page supply no G20 charges. Use the G20 inputs, arithmetic bounds and corrections listed there.

# One-grid verification scope
## All nine sites and twelve edges

Index sites in row-major order starting at the southwest corner. The three rows from north to south are (6,7,8), (3,4,5), (0,1,2). The directional masks in site order are 12, 13, 9, 14, 15, 11, 6, 7, 3. Neighbor directions use west, south, east and north as bits 0, 1, 2 and 3.

In the expanded source at lines 598 to 622, the sole four-leg site is 4. The two singleton neighbors must occupy opposite positions in the ring. Adjacent choices fail the adjacency test on the other two spokes. The first eligible ordered choices are 5 then 3. Removing them and 4 leaves the north and south rows as the two connected groups. The descending submask order puts the north row first. Thus the four groups in order are the north row, east site 5, south row and west site 3. The two rows account for the four horizontal perimeter edges.

| Group | Link to preceding group | Link to center | Direction on group for center link |
|---|---|---|---|
| North | 3 to 6 | 4 to 7 | South |
| East | 5 to 8 | 4 to 5 | West |
| South | 2 to 5 | 1 to 4 | North |
| West | 0 to 3 | 3 to 4 | East |

Both three-site groups use only binary joins of leaves. A proper row subgroup has no four-leg site. The general four-leg attachment, triangle contraction and rotation cache play no role for this ID. The two half matrices pair north with east and south with west. Their inside edges are 5 to 8 and 0 to 3. The other two perimeter links form the two seams. The center acts across the north and west pair to the east and south pair, with physical axis order 4, 1, 3, 2 counting physical index 0 first. The two ordinary joins and every marked term use this same geometry.

The internal derivative of a row includes its two internal edges and three sites by the binary rule at lines 564 to 597. At lines 757 to 775 the derivative is the sum of the four group derivatives and the center insertion. For the eight remaining edges the loop subtracts the contact mean, subtracts each vacuum-response crossing once and adds three spin products with their physical coefficients. The two exterior terms in each spin product use the corrected spin tensor. This is the internal contact identity. It uses the singlet identity on a complete scalar term. The numerical low-rank factors need not have spin symmetry.
