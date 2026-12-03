import YoungCornerStatement

namespace OMA.S_oeis_a363381

private def splitExtremes : Finset Cell := {(0, 0), (2, 0), (0, 1)}

theorem separateExtremesWork : HasCornerBox splitExtremes 3 2 := by
  exact ⟨by decide, by decide, ⟨(2, 0), by decide, rfl⟩, ⟨(0, 1), by decide, rfl⟩⟩

theorem missingLastColumnFails : ¬ HasCornerBox splitExtremes 3 3 := by
  intro h
  have hmiss : ¬ ∃ c ∈ splitExtremes, c.2 = (3 : ℤ) - 1 := by decide
  exact hmiss h.2.2.2

theorem diagonalFixedAtCorner : FixedCornerJoint 2 ({(0, 0), (1, 1)} : Finset Cell) := by
  refine ⟨by decide, by decide, by decide, fun j => ⟨false, false, j != 0⟩,
    fun j => (0, (j.val : ℤ)), 0, ?_, ?_, ?_⟩
  · exact ⟨rfl, rfl⟩
  · decide
  · decide

theorem missingOriginFails : ¬ FixedCornerJoint 2 ({(0, 1), (1, 0)} : Finset Cell) := by
  intro h
  have hmiss : (0, 0) ∉ ({(0, 1), (1, 0)} : Finset Cell) := by decide
  exact hmiss h.1

#print axioms separateExtremesWork
#print axioms missingLastColumnFails
#print axioms diagonalFixedAtCorner
#print axioms missingOriginFails

end OMA.S_oeis_a363381
