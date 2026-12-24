/-
# Angell's AC: the claims, stated without proof

Every claim of the project is a named `Prop` here, so a reader can check what is
asserted by reading this file and `Defs.lean` alone.  Proofs live in
`Upper.lean` and `Separation.lean`; the two lower bounds in `Lower.lean` are
NOT proved in Lean (they are `sorry`).
-/
import AngellAC.Defs

namespace AngellAC
open Matrix

/-- Reading (S): `M` has exactly the single-premise entailments of Ferguson's
NC, that is, Angell's first-degree entailments. -/
def CharacterizesSingle (M : Matrix) : Prop :=
  ∀ A B : Fml, M.Entails1 A B ↔ AngNC.Entails1 A B

/-- Reading (M), finitary form: `M` has the consequence relation of NC for every
finite list of premises. -/
def CharacterizesConsequence (M : Matrix) : Prop :=
  ∀ (Γ : List Fml) (B : Fml), M.Entails Γ B ↔ AngNC.Entails Γ B

/-- Reading (M), set form: `M` has the consequence relation of NC for every
premise set, finite or infinite. -/
def CharacterizesConsequenceP (M : Matrix) : Prop :=
  ∀ (Γ : Fml → Prop) (B : Fml), M.EntailsP Γ B ↔ AngNC.EntailsP Γ B

/-- Claim S, upper bound: the 7-valued N7 characterizes Angell's AC under (S). -/
def ClaimS_upper : Prop := CharacterizesSingle N7

/-- Claim S, lower bound: no matrix with 6 or fewer values does. -/
def ClaimS_lower : Prop := ∀ M : Matrix, CharacterizesSingle M → 7 ≤ M.size

/-- Claim M, lower bound (finitary form): every matrix with NC's consequence
relation on finite premise lists has at least 9 values. -/
def ClaimM_lower : Prop := ∀ M : Matrix, CharacterizesConsequence M → 9 ≤ M.size

/-- Claim M, lower bound (set form).  This is implied by `ClaimM_lower`
(see `Lower.lean`), because the set form of the hypothesis is stronger. -/
def ClaimM_lowerP : Prop := ∀ M : Matrix, CharacterizesConsequenceP M → 9 ≤ M.size

/-- Claim M, upper bound: nine is attained (by NC itself). -/
def ClaimM_upper : Prop := CharacterizesConsequence AngNC

/-- Claim M, upper bound, set form. -/
def ClaimM_upperP : Prop := CharacterizesConsequenceP AngNC

/-- The two readings come apart in N7: adjunction `p₀, p₁ ⊨ p₀ & p₁` fails. -/
def N7_not_adjunctive : Prop :=
  ¬ N7.Entails [Fml.var 0, Fml.var 1] (Fml.and (Fml.var 0) (Fml.var 1))

/-- ... while it holds in NC. -/
def NC_adjunctive : Prop :=
  AngNC.Entails [Fml.var 0, Fml.var 1] (Fml.and (Fml.var 0) (Fml.var 1))

end AngellAC
