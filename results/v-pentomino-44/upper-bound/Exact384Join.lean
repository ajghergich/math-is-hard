import Exact384Statement

namespace VPentomino44

private theorem legal_take (p : List VTile) (h : Legal p) (n : Nat) :
    Legal (p.take n) := by
  constructor
  · intro t ht
    exact h.1 t (List.take_subset n p ht)
  · have cells := h.2
    change (p.flatMap VTile.cells).Nodup at cells
    rw [← List.take_append_drop n p, List.flatMap_append] at cells
    exact (List.nodup_append.mp cells).1

theorem composition_from_physical_premises : CompositionClaim := by
  intro cases
  have no384 : NoPacking384 := by
    rintro ⟨p, legal, size⟩
    obtain ⟨b, inSix, inOrbit⟩ := packing384_six_cases p legal size
      (cases.cornerFloor p legal size) (cases.twoHole p legal size)
      (cases.case3337 p legal size) (cases.case3346 p legal size)
    simp only [six, List.mem_cons, List.not_mem_nil, or_false] at inSix
    rcases inSix with rfl | rfl | rfl | rfl | rfl | rfl
    · exact cases.case3355 p legal size inOrbit
    · exact cases.case3436 p legal size inOrbit
    · exact cases.case3445 p legal size inOrbit
    · exact cases.case3454 p legal size inOrbit
    · exact cases.case3535 p legal size inOrbit
    · exact cases.balanced p legal size inOrbit
  refine ⟨no384, ?_⟩
  intro p legal
  apply Nat.le_of_not_gt
  intro above
  have size : 384 ≤ p.length := by omega
  exact no384 ⟨p.take 384, legal_take p legal 384, by simp [List.length_take, Nat.min_eq_left size]⟩

#check composition_from_physical_premises
#print axioms composition_from_physical_premises

end VPentomino44
