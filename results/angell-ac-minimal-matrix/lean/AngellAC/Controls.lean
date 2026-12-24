/-
# Controls: the statements are not vacuous

* `fde_not_characterizes`: FDE (4 values) does NOT characterize AC under (S).
  Witness: `p₀ ⊨ p₀ | p₁` holds in FDE but fails in NC at `p₀ = tf`, `p₁ = uf`
  (`tf ∨ uf = uf`, undesignated).  So `CharacterizesSingle` is not trivially true.
* `N7_not_characterizes_consequence`: N7 does NOT characterize AC under (M),
  from the adjunction separation.  So the two readings really differ on N7.
-/
import AngellAC.Separation

namespace AngellAC
open Matrix

theorem FDE_des_join_closed :
    ∀ x y : Fin FDE.size, FDE.des x = true → FDE.des (FDE.join x y) = true := by
  decide

/-- NC counter-valuation: `p₀ ↦ tf` (index 6), every other variable `↦ uf` (index 3). -/
def orCounter : Nat → Fin AngNC.size := fun n => if n = 0 then ⟨6, by decide⟩ else ⟨3, by decide⟩

theorem orCounter_facts :
    AngNC.des (orCounter 0) = true ∧
    AngNC.des (AngNC.join (orCounter 0) (orCounter 1)) = false := by
  decide

theorem fde_not_characterizes : ¬ CharacterizesSingle FDE := by
  intro hc
  have hF : FDE.Entails1 (Fml.var 0) (Fml.or (Fml.var 0) (Fml.var 1)) :=
    fun v hv => FDE_des_join_closed (v 0) (v 1) hv
  have hN := (hc _ _).mp hF orCounter orCounter_facts.1
  simp only [Matrix.eval] at hN
  rw [orCounter_facts.2] at hN
  exact Bool.false_ne_true hN

theorem N7_not_characterizes_consequence : ¬ CharacterizesConsequence N7 :=
  fun hc => n7_not_adjunctive ((hc _ _).mpr nc_adjunctive)

end AngellAC
