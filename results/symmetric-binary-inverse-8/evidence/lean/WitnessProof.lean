import WitnessStatement
import WitnessData

namespace GrahamSloane

private theorem integer_symmetric : entries.IsSymm :=
  Matrix.IsSymm.ext (by decide)

private theorem integer_binary : ∀ i j, entries i j = 0 ∨ entries i j = 1 := by
  decide

private theorem integer_product : entries * inverseEntries = 1 :=
  Matrix.ext (by decide)

private theorem integer_score :
    (∑ i : Fin 8, ∑ j : Fin 8, inverseEntries i j ^ 2) = 2670 := by
  decide

noncomputable def realEntries : M8 := entries.map (Int.castRingHom ℝ)

private noncomputable def realInverseEntries : M8 := inverseEntries.map (Int.castRingHom ℝ)

private theorem real_product : realEntries * realInverseEntries = 1 := by
  let f : IntM8 →+* M8 := (Int.castRingHom ℝ).mapMatrix
  change f entries * f inverseEntries = 1
  rw [← f.map_mul, integer_product, f.map_one]

theorem witness_admissible : Admissible realEntries := by
  refine ⟨integer_symmetric.map _, ?_, Matrix.det_ne_zero_of_right_inverse real_product⟩
  intro i j
  change (entries i j : ℝ) = 0 ∨ (entries i j : ℝ) = 1
  rcases integer_binary i j with h | h <;> simp [h]

theorem witness_score : inverseScore realEntries = 2670 := by
  unfold inverseScore
  rw [Matrix.inv_eq_right_inv real_product]
  change (∑ i : Fin 8, ∑ j : Fin 8, (inverseEntries i j : ℝ) ^ 2) = 2670
  exact_mod_cast integer_score

theorem exists_score_2670 : WitnessClaim :=
  ⟨realEntries, witness_admissible, witness_score⟩

#print axioms GrahamSloane.exists_score_2670

end GrahamSloane
