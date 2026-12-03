import YoungSpanStatement
import YoungProof

namespace OMA.S_oeis_a363381

theorem unitSpanControl : IsPattern 1 (horizontalBar 1) ∧
    TouchesOppositeSides 1 (horizontalBar 1) ∧ (∃ k : ℕ, 1 = 2*k + 1) :=
  ⟨barAllSizes 1, Or.inl ⟨⟨(0, 0), by decide, rfl⟩, ⟨(0, 0), by decide, rfl⟩⟩, 0, rfl⟩

theorem elevenSpanControl : IsPattern 11 (horizontalBar 11) ∧
    TouchesOppositeSides 11 (horizontalBar 11) ∧ (∃ k : ℕ, 11 = 2*k + 1) :=
  ⟨barAllSizes 11, Or.inl ⟨⟨(0, 0), by decide, rfl⟩, ⟨(10, 0), by decide, rfl⟩⟩, 5, rfl⟩

private def diag : Finset Cell := {(0,0),(1,1)}

theorem evenDiagonalControl : IsPattern 2 diag ∧ TouchesOppositeSides 2 diag ∧
    ¬ ∃ k : ℕ, 2 = 2*k + 1 := by
  refine ⟨?_, Or.inl ⟨⟨(0,0), by decide, rfl⟩, ⟨(1,1), by decide, rfl⟩⟩, by omega⟩
  exact ⟨by decide, by decide, fun j => ⟨false, false, j != 0⟩,
    fun j => (0, (j.val : ℤ)), by decide, by decide, by decide⟩

set_option maxRecDepth 5000 in
set_option maxHeartbeats 1000000 in
theorem nonspanningNineControl : IsPattern 9 (board 3) ∧
    ¬ TouchesOppositeSides 9 (board 3) := by
  constructor
  · refine ⟨by decide, by decide, fun _ => ⟨false, false, false⟩,
      fun j => (3 * ((j.val / 3 : ℕ) : ℤ), 3 * ((j.val % 3 : ℕ) : ℤ)),
      by decide, by decide, by decide⟩
  · intro h
    have hx : ¬ ∃ c ∈ board 3, c.1 = (9 : ℤ) - 1 := by decide
    have hy : ¬ ∃ c ∈ board 3, c.2 = (9 : ℤ) - 1 := by decide
    exact h.elim (fun a => hx a.2) (fun a => hy a.2)

#print axioms unitSpanControl
#print axioms elevenSpanControl
#print axioms evenDiagonalControl
#print axioms nonspanningNineControl

end OMA.S_oeis_a363381
