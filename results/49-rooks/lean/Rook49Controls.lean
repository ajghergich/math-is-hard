import Rook49Statement

namespace Rook49

set_option maxRecDepth 12000
set_option maxHeartbeats 3000000

-- Replace row 6 in column 0 by row 13, already present in column 1.
def damagedRows : List Nat := 13 :: rows.drop 1

theorem damagedStillHas49Entries : damagedRows.length = 49 := by decide +kernel

theorem rejectsDamagedRows : ¬ damagedRows.Perm (List.range 49) := by decide +kernel

theorem rejectsWrongCount : spectrum.length ≠ 25 := by decide +kernel

#print axioms damagedStillHas49Entries
#print axioms rejectsDamagedRows
#print axioms rejectsWrongCount

end Rook49
