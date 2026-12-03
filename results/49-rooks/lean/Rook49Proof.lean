import Rook49Statement

namespace Rook49

set_option maxRecDepth 12000
set_option maxHeartbeats 3000000

theorem rotatedBoard : RotatedBoardClaim := by
  unfold RotatedBoardClaim
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> decide +kernel

#print axioms rotatedBoard

end Rook49
