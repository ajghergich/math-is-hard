import Witness383Statement

namespace VPentomino44

set_option maxRecDepth 15000 in
private theorem witness383_bounds :
    witness383.all (fun t => decide t.inBounds) = true := by
  decide +kernel

-- Mark one bit for each cell already seen.
private def scanCells : Nat → List Nat → Bool
  | _, [] => true
  | seen, cell :: rest =>
    cond (Nat.testBit seen cell) false
      (scanCells (Nat.lor seen (Nat.shiftLeft 1 cell)) rest)

private theorem scanCells_sound {seen : Nat} {cells : List Nat}
    (accepted : scanCells seen cells = true) :
    cells.Nodup ∧ ∀ i ∈ cells, seen.testBit i = false := by
  induction cells generalizing seen with
  | nil => simp
  | cons cell rest ih =>
    cases present : seen.testBit cell with
    | true => simp [scanCells, present] at accepted
    | false =>
      have acceptedRest : scanCells (seen ||| (1 <<< cell)) rest = true := by
        simpa [scanCells, present] using accepted
      obtain ⟨distinct, fresh⟩ := ih acceptedRest
      have freshBits (i : Nat) (hi : i ∈ rest) :
          seen.testBit i = false ∧ (1 <<< cell : Nat).testBit i = false := by
        simpa only [Nat.testBit_or, Bool.or_eq_false_iff] using fresh i hi
      refine ⟨List.nodup_cons.mpr ⟨?_, distinct⟩, ?_⟩
      · intro repeated
        have clear := (freshBits cell repeated).2
        rw [Nat.one_shiftLeft, Nat.testBit_two_pow_self] at clear
        exact Bool.noConfusion clear
      · intro i hi
        rcases List.mem_cons.mp hi with rfl | hi
        · exact present
        · exact (freshBits i hi).1

set_option maxRecDepth 15000 in
set_option maxHeartbeats 8000000 in
private theorem witness383_cells : scanCells 0 (occupied witness383) = true := by
  decide +kernel

theorem witness383_legal : Legal witness383 :=
  ⟨fun t ht => of_decide_eq_true (List.all_eq_true.mp witness383_bounds t ht),
    (scanCells_sound witness383_cells).1⟩

theorem witness383_length : witness383.length = 383 := by
  decide +kernel

theorem attains383 : Attains383 :=
  ⟨witness383, witness383_legal, witness383_length⟩

theorem crossing_legal : Legal [⟨21, 21, false, false⟩] := by
  rw [← checkLegal_correct]
  decide +kernel

theorem duplicate_illegal : ¬ Legal [⟨21, 21, false, false⟩, ⟨21, 21, false, false⟩] := by
  rw [← checkLegal_correct]
  decide +kernel

theorem outside_illegal : ¬ Legal [⟨42, 0, false, false⟩] := by
  rw [← checkLegal_correct]
  decide +kernel

#check witness383_legal
#check witness383_length
#print Attains383
#check attains383
#check crossing_legal
#check duplicate_illegal
#check outside_illegal
#print axioms witness383_legal
#print axioms witness383_length
#print axioms attains383

end VPentomino44
