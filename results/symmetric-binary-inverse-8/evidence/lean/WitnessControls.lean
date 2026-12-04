import WitnessStatement

namespace GrahamSloane

theorem identity_admissible : Admissible (1 : M8) := by
  refine ⟨Matrix.isSymm_one, ?_, by simp⟩
  intro i j
  by_cases h : i = j <;> simp [Matrix.one_apply, h]

theorem identity_score : inverseScore (1 : M8) = 8 := by
  simp [inverseScore, Matrix.one_apply, apply_ite (fun x : ℝ => x ^ 2)]

theorem zero_rejected : ¬ Admissible (0 : M8) := by
  intro h
  exact h.2.2 (Matrix.det_zero (n := Fin 8) inferInstance)

#print axioms GrahamSloane.identity_admissible
#print axioms GrahamSloane.identity_score
#print axioms GrahamSloane.zero_rejected

end GrahamSloane
