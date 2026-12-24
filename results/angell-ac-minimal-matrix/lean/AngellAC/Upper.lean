/-
# Proof of Claim S, upper bound: N7 characterizes Angell's AC under reading (S)

The chain is

  ⊨_N7 = ⊨_FDE ∩ ⊨_AC2 = ⊨_FC = ⊨_NC      (single premise)

and, for finite premise lists,

  ⊨_FC = ⊨_FDE ∩ ⊨_AC2 = ⊨_NC.

Part 1 proves four general lemmas about homomorphisms.  Part 2 lists every finite
fact about the concrete tables, each as its own `decide` lemma.  Part 3 combines
them.  Nothing here depends on `Lower.lean`.
-/
import AngellAC.Statements

namespace AngellAC
open Matrix

/-! ## Part 1. General lemmas -/

section General
variable {A B C : Matrix}

/-- Homomorphisms commute with evaluation. -/
theorem eval_hom {φ : Fin A.size → Fin B.size} (h : Hom A B φ)
    (v : Nat → Fin A.size) :
    ∀ X : Fml, φ (A.eval v X) = B.eval (fun n => φ (v n)) X := by
  intro X
  induction X with
  | var n => rfl
  | neg X ih => simp only [Matrix.eval]; rw [h.neg, ih]
  | and X Y ihX ihY => simp only [Matrix.eval]; rw [h.meet, ihX, ihY]
  | or X Y ihX ihY => simp only [Matrix.eval]; rw [h.join, ihX, ihY]

/-- Designation of a formula transported along a strict homomorphism. -/
theorem des_eval_strict {φ : Fin A.size → Fin B.size} (h : Hom A B φ)
    (s : Strict A B φ) (v : Nat → Fin A.size) (X : Fml) :
    A.des (A.eval v X) = B.des (B.eval (fun n => φ (v n)) X) := by
  rw [s, eval_hom h]

/-- If `φ : A → B` is a strict homomorphism then every `B`-consequence is an
`A`-consequence (push an `A`-valuation forward along `φ`). -/
theorem entails1_of_strict {φ : Fin A.size → Fin B.size} (h : Hom A B φ)
    (s : Strict A B φ) {X Y : Fml} (hB : B.Entails1 X Y) : A.Entails1 X Y := by
  intro v hX
  rw [des_eval_strict h s] at hX ⊢
  exact hB _ hX

theorem entails_of_strict {φ : Fin A.size → Fin B.size} (h : Hom A B φ)
    (s : Strict A B φ) {Γ : List Fml} {Y : Fml} (hB : B.Entails Γ Y) :
    A.Entails Γ Y := by
  intro v hΓ
  rw [des_eval_strict h s]
  exact hB _ fun X hX => by rw [← des_eval_strict h s]; exact hΓ X hX

/-- If moreover `φ` has a section `σ` (so `φ` is onto), every `A`-consequence is
a `B`-consequence (pull a `B`-valuation `w` back to `σ ∘ w`). -/
theorem pull_val {φ : Fin A.size → Fin B.size} {σ : Fin B.size → Fin A.size}
    (hsec : ∀ y, φ (σ y) = y) (w : Nat → Fin B.size) :
    (fun n => φ (σ (w n))) = w :=
  funext fun n => hsec (w n)

theorem entails1_of_section {φ : Fin A.size → Fin B.size} {σ : Fin B.size → Fin A.size}
    (h : Hom A B φ) (s : Strict A B φ) (hsec : ∀ y, φ (σ y) = y)
    {X Y : Fml} (hA : A.Entails1 X Y) : B.Entails1 X Y := by
  intro w hX
  have e := des_eval_strict h s (fun n => σ (w n))
  rw [pull_val hsec] at e
  rw [← e] at hX ⊢
  exact hA _ hX

theorem entails_of_section {φ : Fin A.size → Fin B.size} {σ : Fin B.size → Fin A.size}
    (h : Hom A B φ) (s : Strict A B φ) (hsec : ∀ y, φ (σ y) = y)
    {Γ : List Fml} {Y : Fml} (hA : A.Entails Γ Y) : B.Entails Γ Y := by
  intro w hΓ
  have e := des_eval_strict h s (fun n => σ (w n))
  rw [pull_val hsec] at e
  rw [← e]
  exact hA _ fun X hX => by rw [e]; exact hΓ X hX

/-- Soundness for a matrix whose designated set is the UNION of the preimages
of two factors' designated sets (single premise only). -/
theorem entails1_of_or_split {φ : Fin C.size → Fin A.size} {ψ : Fin C.size → Fin B.size}
    (hφ : Hom C A φ) (hψ : Hom C B ψ)
    (hdes : ∀ x, C.des x = (A.des (φ x) || B.des (ψ x)))
    {X Y : Fml} (hA : A.Entails1 X Y) (hB : B.Entails1 X Y) : C.Entails1 X Y := by
  intro v hX
  rw [hdes, eval_hom hφ, eval_hom hψ, Bool.or_eq_true] at hX ⊢
  cases hX with
  | inl h => exact Or.inl (hA _ h)
  | inr h => exact Or.inr (hB _ h)

/-- Soundness for a matrix whose designated set is the INTERSECTION of the
preimages of two factors' designated sets. -/
theorem entails_of_and_split {φ : Fin C.size → Fin A.size} {ψ : Fin C.size → Fin B.size}
    (hφ : Hom C A φ) (hψ : Hom C B ψ)
    (hdes : ∀ x, C.des x = (A.des (φ x) && B.des (ψ x)))
    {Γ : List Fml} {Y : Fml} (hA : A.Entails Γ Y) (hB : B.Entails Γ Y) :
    C.Entails Γ Y := by
  intro v hΓ
  have hΓ' : ∀ X, X ∈ Γ →
      A.des (A.eval (fun n => φ (v n)) X) = true ∧
      B.des (B.eval (fun n => ψ (v n)) X) = true := by
    intro X hX
    have := hΓ X hX
    rw [hdes, eval_hom hφ, eval_hom hψ, Bool.and_eq_true] at this
    exact this
  rw [hdes, eval_hom hφ, eval_hom hψ, Bool.and_eq_true]
  exact ⟨hA _ fun X hX => (hΓ' X hX).1, hB _ fun X hX => (hΓ' X hX).2⟩

/-- Single-premise entailment is entailment from a one-element list. -/
theorem entails1_iff_entails {M : Matrix} {X Y : Fml} :
    M.Entails1 X Y ↔ M.Entails [X] Y := by
  constructor
  · intro h v hΓ; exact h v (hΓ X (List.Mem.head _))
  · intro h v hX
    exact h v fun Z hZ => by
      cases hZ with
      | head => exact hX
      | tail _ hZ => cases hZ

end General

/-! ## Part 2. Finite facts, each checked by `decide` -/

-- Maps, as index lists over the orders fixed in `Defs.lean`.
def pi1   : Fin N7.size → Fin FDE.size := mapOf N7 FDE (by decide) [2, 3, 0, 1, 3, 3, 3]
def pi2   : Fin N7.size → Fin AC2.size := mapOf N7 AC2 (by decide) [1, 1, 1, 1, 2, 0, 3]
def iota1 : Fin FDE.size → Fin N7.size := mapOf FDE N7 (by decide) [2, 3, 0, 1]  -- x ↦ xb
def iota2 : Fin AC2.size → Fin N7.size := mapOf AC2 N7 (by decide) [5, 1, 4, 6]  -- y ↦ Ny
def j1    : Fin FDE.size → Fin AngFC.size := mapOf FDE AngFC (by decide) [2, 6, 10, 14]  -- x ↦ (x, n)
def j2    : Fin AC2.size → Fin AngFC.size := mapOf AC2 AngFC (by decide) [0, 1, 2, 3]    -- y ↦ (B, y)
def p1    : Fin AngFC.size → Fin FDE.size := Matrix.fst FDE AC2
def p2    : Fin AngFC.size → Fin AC2.size := Matrix.snd FDE AC2
/-- Zach's epimorphism FC → NC. -/
def h     : Fin AngFC.size → Fin AngNC.size :=
  mapOf AngFC AngNC (by decide) [5, 4, 8, 7, 3, 4, 6, 7, 5, 4, 2, 1, 3, 4, 0, 1]
/-- A section of `h`. -/
def s     : Fin AngNC.size → Fin AngFC.size :=
  mapOf AngNC AngFC (by decide) [14, 11, 10, 4, 1, 0, 6, 3, 2]

theorem maps_wf :
    Table.WF1 7 4 [2, 3, 0, 1, 3, 3, 3] && Table.WF1 7 4 [1, 1, 1, 1, 2, 0, 3] &&
    Table.WF1 4 7 [2, 3, 0, 1] && Table.WF1 4 7 [5, 1, 4, 6] &&
    Table.WF1 4 16 [2, 6, 10, 14] && Table.WF1 4 16 [0, 1, 2, 3] &&
    Table.WF1 16 9 [5, 4, 8, 7, 3, 4, 6, 7, 5, 4, 2, 1, 3, 4, 0, 1] &&
    Table.WF1 9 16 [14, 11, 10, 4, 1, 0, 6, 3, 2] = true := by decide

/-- Cross-check of the product construction against the spec's FC tables:
`neg` and the designated set `{Bn, Bf, Tn, Tf} = {2, 3, 6, 7}`. -/
theorem AngFC_matches_spec :
    (List.range 16).all (fun i => if hi : i < 16 then
      (AngFC.neg ⟨i, hi⟩).val ==
        [3, 1, 2, 0, 11, 9, 10, 8, 7, 5, 6, 4, 15, 13, 14, 12].getD i 0 &&
      AngFC.des ⟨i, hi⟩ == [2, 3, 6, 7].contains i else false) = true := by decide

theorem pi1_hom   : Hom N7 FDE pi1     := ⟨by decide, by decide, by decide⟩
theorem pi2_hom   : Hom N7 AC2 pi2     := ⟨by decide, by decide, by decide⟩
theorem iota1_hom : Hom FDE N7 iota1   := ⟨by decide, by decide, by decide⟩
theorem iota2_hom : Hom AC2 N7 iota2   := ⟨by decide, by decide, by decide⟩
theorem j1_hom    : Hom FDE AngFC j1   := ⟨by decide, by decide, by decide⟩
theorem j2_hom    : Hom AC2 AngFC j2   := ⟨by decide, by decide, by decide⟩
theorem p1_hom    : Hom AngFC FDE p1   := ⟨by decide, by decide, by decide⟩
theorem p2_hom    : Hom AngFC AC2 p2   := ⟨by decide, by decide, by decide⟩
theorem h_hom     : Hom AngFC AngNC h  := ⟨by decide, by decide, by decide⟩

theorem iota1_strict : Strict FDE N7 iota1   := by unfold Strict; decide
theorem iota2_strict : Strict AC2 N7 iota2   := by unfold Strict; decide
theorem j1_strict    : Strict FDE AngFC j1   := by unfold Strict; decide
theorem j2_strict    : Strict AC2 AngFC j2   := by unfold Strict; decide
theorem h_strict     : Strict AngFC AngNC h  := by unfold Strict; decide

/-- `s` is a section of `h`, so `h` is onto. -/
theorem h_s : ∀ y, h (s y) = y := by decide

/-- N7 designates `x` iff `pi1 x` is designated in FDE or `pi2 x` in AC2. -/
theorem N7_des_split : ∀ x, N7.des x = (FDE.des (pi1 x) || AC2.des (pi2 x)) := by decide

/-- FC designates `x` iff both coordinates are designated. -/
theorem AngFC_des_split : ∀ x, AngFC.des x = (FDE.des (p1 x) && AC2.des (p2 x)) := by decide

/-! ## Part 3. The chain -/

theorem N7_iff_inter (X Y : Fml) :
    N7.Entails1 X Y ↔ FDE.Entails1 X Y ∧ AC2.Entails1 X Y :=
  ⟨fun hN => ⟨entails1_of_strict iota1_hom iota1_strict hN,
              entails1_of_strict iota2_hom iota2_strict hN⟩,
   fun ⟨hF, hA⟩ => entails1_of_or_split pi1_hom pi2_hom N7_des_split hF hA⟩

theorem FC_iff_inter (Γ : List Fml) (Y : Fml) :
    AngFC.Entails Γ Y ↔ FDE.Entails Γ Y ∧ AC2.Entails Γ Y :=
  ⟨fun hC => ⟨entails_of_strict j1_hom j1_strict hC,
              entails_of_strict j2_hom j2_strict hC⟩,
   fun ⟨hF, hA⟩ => entails_of_and_split p1_hom p2_hom AngFC_des_split hF hA⟩

theorem FC_iff_NC (Γ : List Fml) (Y : Fml) : AngFC.Entails Γ Y ↔ AngNC.Entails Γ Y :=
  ⟨entails_of_section h_hom h_strict h_s, entails_of_strict h_hom h_strict⟩

theorem FC_iff_NC1 (X Y : Fml) : AngFC.Entails1 X Y ↔ AngNC.Entails1 X Y :=
  ⟨entails1_of_section h_hom h_strict h_s, entails1_of_strict h_hom h_strict⟩

/-- Bonus: NC's consequence relation (finite premise lists) is the intersection
of those of FDE and AC2. -/
theorem NC_iff_inter (Γ : List Fml) (Y : Fml) :
    AngNC.Entails Γ Y ↔ FDE.Entails Γ Y ∧ AC2.Entails Γ Y :=
  (FC_iff_NC Γ Y).symm.trans (FC_iff_inter Γ Y)

/-- **Claim S, upper bound.** -/
theorem claimS_upper : ClaimS_upper := by
  intro X Y
  rw [N7_iff_inter, ← FC_iff_NC1, entails1_iff_entails, entails1_iff_entails,
    entails1_iff_entails, FC_iff_inter]

/-- **Claim M, upper bound** (trivial: NC characterizes itself). -/
theorem claimM_upper : ClaimM_upper := fun _ _ => Iff.rfl

theorem claimM_upperP : ClaimM_upperP := fun _ _ => Iff.rfl

end AngellAC
