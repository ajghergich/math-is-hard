import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

namespace GrahamSloane

abbrev M8 := Matrix (Fin 8) (Fin 8) ℝ

def Admissible (A : M8) : Prop :=
  A.IsSymm ∧ (∀ i j, A i j = 0 ∨ A i j = 1) ∧ A.det ≠ 0

noncomputable def inverseScore (A : M8) : ℝ :=
  ∑ i : Fin 8, ∑ j : Fin 8, (A⁻¹ i j) ^ 2

def WitnessClaim : Prop :=
  ∃ A : M8, Admissible A ∧ inverseScore A = 2670

end GrahamSloane
