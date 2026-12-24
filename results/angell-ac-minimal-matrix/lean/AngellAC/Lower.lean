/-
# The two lower bounds: stated, NOT proved in Lean

Both theorems below are `sorry`.  `#print axioms` reports `sorryAx` for them.
Neither `Upper.lean` nor `Separation.lean` imports this file or depends on these
lower bounds.
-/
import AngellAC.Statements

namespace AngellAC
open Matrix

/-
## Claim S, lower bound: every matrix characterizing AC under (S) has ≥ 7 values

(a) UNPROVED in Lean.  This theorem is `sorry`.

(b) Proved by hand in the accompanying paper (Section 5, minimum of seven):
    pass to the reduced quotient, sort values by the unary maps
    `r_a(z) = z ∧ (z ∨ a)`, show one group has at least four values, and find
    three further groups, for at least 4 + 1 + 1 + 1 = 7 values.

(c) To formalize it one would need: (1) the Leibniz congruence of a matrix
    (values indistinguishable by designation in every formula context with
    parameters) and the quotient matrix, with the lemma that the quotient has the
    same entailments; (2) the transfer of NC identities to the reduced candidate
    (each NC identity gives mutually entailing formulas, and reducedness forces
    equality); (3) the order and group bookkeeping for `r_a`; (4) the concrete NC
    countermodels used (`s ⊭ t` at `p = tt, q = ff`; `x ⊭ x ∨ ¬x` at
    `p = tu, q = tt`), which are `decide`-able.  Parts (1) and (2) need
    quotients of finite algebras and a "formula context" type, none of which is
    in core Lean.
-/
theorem claimS_lower : ClaimS_lower := sorry

/-
## Claim M, lower bound: every matrix characterizing AC under (M) has ≥ 9 values

(a) UNPROVED in Lean.  This theorem is `sorry`.

(b) Proved by hand in the accompanying paper (Section 6, minimum of nine):
    the argument for Claim S plus adjunction (designated values closed under ∧),
    which gives two groups with at least two values each, for at least
    4 + 2 + 2 + 1 = 9 values.  The hand proof uses only entailments with finitely
    many premises, so it proves this finitary form.

(c) Everything listed for `claimS_lower`, plus the derivation of meet-closure
    of the designated set from `p₀, p₁ ⊨ p₀ & p₁` in the reduced candidate.
-/
theorem claimM_lower : ClaimM_lower := sorry

/-- The set form of the hypothesis implies the finitary form (take `Γ` to be
membership in a list), so the set form of the lower bound follows from the
finitary one.  This step is proved; the result inherits `sorryAx` only through
`claimM_lower`. -/
theorem characterizes_of_P {M : Matrix} (hM : CharacterizesConsequenceP M) :
    CharacterizesConsequence M :=
  fun Γ B => hM (fun A => A ∈ Γ) B

theorem claimM_lower_of_finitary (h : ClaimM_lower) : ClaimM_lowerP :=
  fun M hM => h M (characterizes_of_P hM)

theorem claimM_lowerP : ClaimM_lowerP := claimM_lower_of_finitary claimM_lower

end AngellAC
