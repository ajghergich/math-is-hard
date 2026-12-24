/-
Negative controls: the same checking functions return `false` on broken
inputs.  Each line is a kernel computation (`decide +kernel`).
-/
import Czedli.Quo4
import Czedli.Equ7

namespace Czedli

/-! ### Quo(4) -/

/-- `R₁` without the arrow `2 -> 1` is not transitive (2 -> 4 -> 1). -/
theorem ctl_q_nontrans : quoB 4 (ofArrows 4 [(2, 4), (3, 1), (4, 1), (4, 2)]) = false := by
  decide +kernel
/-- A relation with a bit outside the 4 × 4 square is rejected. -/
theorem ctl_q_range : quoB 4 (top4 + 1) = false := by decide +kernel
/-- The main certificate is not a derivation from `R₁, R₂, R₃` alone. -/
theorem ctl_q_cert_wrong_gens :
    allRange (fun k => stepOK meet joinQ G4_drop4 D4 k) 0 355 = false := by decide +kernel
/-- Turning the first join step (step 10) into a meet breaks the certificate there. -/
theorem ctl_q_cert_flip :
    stepOK meet joinQ G4 (D4.set 10 ⟨65535, 1, 0, 1⟩) 10 = false := by decide +kernel
/-- Remove one quasiorder (42277) from the list: the completeness check fails in
the piece that contains it. -/
theorem ctl_q_complete_missing :
    allRange (quoCompleteL (Lat4.erase 42277)) (10 * 4096) 4096 = false := by decide +kernel
/-- Remove the bottom from the 22-element drop-4 closure: the closedness check fails. -/
theorem ctl_q_closed_missing :
    allRange (closedAt meet joinQ (S4_drop4.erase 33825)) 0 21 = false := by decide +kernel
/-- The join is not the plain union here, and it agrees with Warshall's closure. -/
theorem ctl_q_join : Nat.beq (joinQ R1 R2) (Nat.lor R1 R2) = false ∧
    Nat.beq (joinQ R1 R2) (joinTC4 R1 R2) = true := by decide +kernel

/-! ### Equ(7) -/

/-- Overlapping "blocks" {1,2}, {2,3} give a relation that is not transitive. -/
theorem ctl_e_nontrans : equB 7 (ofBlocks 7 [[1, 2], [2, 3]]) = false := by decide +kernel
/-- A one-way arrow is not symmetric. -/
theorem ctl_e_nonsymm : equB 7 (Nat.lor (loops 7) (bitAt 7 0 1)) = false := by
  decide +kernel
/-- Block lists that miss a point, repeat a point, or have an empty block are rejected. -/
theorem ctl_e_partition :
    isPartitionB 7 [[1, 3, 7], [2, 6], [4]] = false ∧
    isPartitionB 7 [[1, 3, 7], [2, 6], [4, 5], [5]] = false ∧
    isPartitionB 7 [[1, 3, 7], [2, 6], [4, 5], []] = false := by decide +kernel
/-- The block counter is not constant: μ₁ does not have 4 blocks. -/
theorem ctl_e_blocks : Nat.beq (blockCount 7 mu1) 4 = false := by decide +kernel
/-- The main certificate is not a derivation from `μ₁, μ₂, μ₃` alone. -/
theorem ctl_e_cert_wrong_gens :
    allRange (fun k => stepOK meet joinE G7_drop4 D7 k) 0 877 = false := by decide +kernel
/-- Turning the first join step (step 5) into a meet breaks the certificate there. -/
theorem ctl_e_cert_flip :
    stepOK meet joinE G7 (D7.set 5 ⟨562949953421311, 1, 0, 1⟩) 5 = false := by decide +kernel
/-- Remove one equivalence from the list: the labelling check fails in the piece
holding its code (labels 0,1,2,3,0,2,3, code 2423). -/
theorem ctl_e_complete_missing :
    allRange (codeOKL (Lat7.erase 317901014368529)) (9 * 252) 252 = false := by decide +kernel
/-- Remove the bottom from the 25-element drop-4 closure: the closedness check fails. -/
theorem ctl_e_closed_missing :
    allRange (closedAt meet joinE (S7_drop4.erase 282578800148737)) 0 24 = false := by
  decide +kernel
/-- The join is not the plain union here, and it agrees with Warshall's closure. -/
theorem ctl_e_join : Nat.beq (joinE mu1 mu2) (Nat.lor mu1 mu2) = false ∧
    Nat.beq (joinE mu1 mu2) (joinTC7 mu1 mu2) = true := by decide +kernel

end Czedli
