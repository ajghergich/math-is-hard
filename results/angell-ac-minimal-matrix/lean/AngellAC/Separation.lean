/-
# The two readings come apart in N7

Route taken.  `Entails` quantifies over all valuations `Nat → Fin n`, which is
not a finite type, so `decide` cannot be applied to it directly.

* `N7_not_adjunctive` is proved by exhibiting the valuation
  `p₀ ↦ Bb`, `p₁ ↦ Nf`; then `Bb ∧ Nf = Fb`, which is undesignated.
* `NC_adjunctive` is proved by reducing by hand to the values `v 0` and `v 1`
  (the formula only mentions `p₀` and `p₁`) and then checking by `decide` over the
  9 × 9 table that designated values are closed under `meet`.
-/
import AngellAC.Statements

namespace AngellAC
open Matrix

/-- In NC, the meet of two designated values is designated (checked over 9 × 9). -/
theorem NC_des_meet_closed :
    ∀ x y : Fin AngNC.size, AngNC.des x = true → AngNC.des y = true →
      AngNC.des (AngNC.meet x y) = true := by
  decide

theorem nc_adjunctive : NC_adjunctive := by
  intro v hΓ
  exact NC_des_meet_closed (v 0) (v 1)
    (hΓ (Fml.var 0) (List.Mem.head _))
    (hΓ (Fml.var 1) (List.Mem.tail _ (List.Mem.head _)))

/-- The counter-valuation: `p₀ ↦ Bb` (index 2), every other variable `↦ Nf` (index 6). -/
def adjCounter : Nat → Fin N7.size := fun n => if n = 0 then ⟨2, by decide⟩ else ⟨6, by decide⟩

/-- `Bb` and `Nf` are designated and their meet `Fb` is not (three table lookups). -/
theorem adjCounter_facts :
    N7.des (adjCounter 0) = true ∧ N7.des (adjCounter 1) = true ∧
    N7.des (N7.meet (adjCounter 0) (adjCounter 1)) = false := by
  decide

theorem n7_not_adjunctive : N7_not_adjunctive := by
  intro h
  have hd := h adjCounter (by
    intro A hA
    cases hA with
    | head => exact adjCounter_facts.1
    | tail _ hA =>
      cases hA with
      | head => exact adjCounter_facts.2.1
      | tail _ hA => cases hA)
  have hf := adjCounter_facts.2.2
  simp only [Matrix.eval] at hd
  rw [hf] at hd
  exact Bool.false_ne_true hd

end AngellAC
