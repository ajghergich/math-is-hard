/-
Lower bounds by distinguishing values directly. The first pair of tests
records which of two probes pass. The second pair tests the value itself
and its negation. Only NC needs to obey the coordinate identities below.
-/
import AngellAC.Upper
import AngellAC.Separation

namespace AngellAC
namespace Lower
open Matrix

private def p := Fml.var 0
private def q := Fml.var 1
private def c := q.and q.neg
private def x := p.and c
private def bad := x.or x.neg
private def g := x.and x.neg
private def probe (a : Fml) := x.and (x.or a)

private def i := Fml.var 2
private def j := Fml.var 3
private def s := i.and i.neg
private def t := j.or j.neg
private def d := s.and (s.or t)
private def e := t.and (t.or s)
private def lo := d.and e
private def hi := d.or e
private def y := x.and d
private def u := x.and e

private def D (M : Matrix) (v : Nat → Fin M.size) (a : Fml) : Prop :=
  M.des (M.eval v a) = true

-- Definedness of the first and second coordinates of NC.
private def fstOK (a : Fin AngNC.size) := a.val / 3 ≠ 1
private def sndOK (a : Fin AngNC.size) := a.val % 3 ≠ 1

private theorem fstNeg : ∀ a, fstOK (AngNC.neg a) ↔ sndOK a := by
  unfold fstOK sndOK
  decide
private theorem sndNeg : ∀ a, sndOK (AngNC.neg a) ↔ fstOK a := by
  unfold fstOK sndOK
  decide
private theorem fstAnd : ∀ a b, fstOK (AngNC.meet a b) ↔ fstOK a ∧ fstOK b := by
  unfold fstOK
  decide
private theorem sndAnd : ∀ a b, sndOK (AngNC.meet a b) ↔ sndOK a ∧ sndOK b := by
  unfold sndOK
  decide
private theorem fstOr : ∀ a b, fstOK (AngNC.join a b) ↔ fstOK a ∧ fstOK b := by
  unfold fstOK
  decide
private theorem sndOr : ∀ a b, sndOK (AngNC.join a b) ↔ sndOK a ∧ sndOK b := by
  unfold sndOK
  decide

private theorem probeNC : ∀ a b,
    AngNC.des (AngNC.meet a (AngNC.join a b)) = true ↔
      AngNC.des a = true ∧ fstOK b := by
  unfold fstOK
  decide

private theorem meetNC : ∀ a b,
    AngNC.des (AngNC.meet a b) = true ↔
      AngNC.des a = true ∧ AngNC.des b = true := by decide

private theorem desOK : ∀ a, AngNC.des a = true → fstOK a := by
  unfold fstOK
  decide

private theorem badNC : ∀ a,
    AngNC.des a = true → sndOK a → AngNC.des (AngNC.join a (AngNC.neg a)) = true := by
  unfold sndOK
  decide

variable {M : Matrix}

-- Transfer one valid implication at a time. Combining two premises in
-- the candidate is permitted only in the nine-value argument.
private theorem transfer (h : CharacterizesSingle M) (v : Nat → Fin M.size)
    (a b : Fml) (r : ∀ w, D AngNC w a → D AngNC w b) :
    D M v a → D M v b := (h a b).mpr r v

private theorem witness (h : CharacterizesSingle M) (a b : Fml)
    (w : Nat → Fin AngNC.size) (ha : D AngNC w a) (hb : ¬ D AngNC w b) :
    ∃ v, D M v a ∧ ¬ D M v b := by
  apply Classical.byContradiction
  intro hn
  apply hb
  apply (h a b).mp _ w ha
  intro v hv
  exact Classical.byContradiction fun hy => hn ⟨v, hv, hy⟩

-- The two failed implications involve disjoint variables.
private theorem start (h : CharacterizesSingle M) :
    ∃ v, D M v x ∧ ¬ D M v bad ∧ D M v d ∧ ¬ D M v e := by
  obtain ⟨v, hx, hb⟩ := witness h x bad
    (fun n => if n = 0 then ⟨7, by decide⟩ else ⟨8, by decide⟩)
    (by unfold D; decide) (by unfold D; decide)
  obtain ⟨w, hd, he⟩ := witness h d e
    (fun n => if n = 2 then ⟨8, by decide⟩ else ⟨0, by decide⟩)
    (by unfold D; decide) (by unfold D; decide)
  exact ⟨fun n => if n < 2 then v n else w n, hx, hb, hd, he⟩

-- Compare the two probes on each value. These tests use a fixed x.
private def tag (M : Matrix) (v : Nat → Fin M.size) (a : Fml) : Prop × Prop :=
  (D M v (probe a), D M v (probe a.neg))

private def bits (M : Matrix) (v : Nat → Fin M.size) (a : Fml) : Prop × Prop :=
  (D M v a, D M v a.neg)

private theorem testNC (w : Nat → Fin AngNC.size) (a : Fml) :
    D AngNC w (probe a) ↔ D AngNC w x ∧ fstOK (AngNC.eval w a) :=
  probeNC _ _

private theorem same (h : CharacterizesSingle M) (v : Nat → Fin M.size) (a b : Fml)
    (r : ∀ w, D AngNC w a ↔ D AngNC w b) : D M v a = D M v b :=
  propext ⟨transfer h v a b fun w => (r w).mp, transfer h v b a fun w => (r w).mpr⟩

-- These implications use just two variables. Check all 81 pairs in NC.
local macro "checkPair" : tactic => `(tactic| (
  intro w
  simp only [D, lo, hi, d, e, s, t, i, j, Matrix.eval]
  generalize w 2 = a
  generalize w 3 = b
  revert a b
  decide))

private theorem quad (h : CharacterizesSingle M) (v : Nat → Fin M.size)
    (hd : D M v d) (he : ¬ D M v e) :
    bits M v d = (True, True) ∧ bits M v e = (False, False) ∧
    bits M v lo = (False, True) ∧ bits M v hi = (True, False) := by
  have hn := transfer h v d d.neg (by checkPair) hd
  have hn' := mt (transfer h v e.neg e (by checkPair)) he
  have hl := mt (transfer h v lo e (by
    intro w
    exact fun hv => ((meetNC _ _).mp hv).2)) he
  have hln := transfer h v d lo.neg (by checkPair) hd
  have hh := transfer h v d hi (by checkPair) hd
  have hhn := mt (transfer h v hi.neg e (by checkPair)) he
  simp only [bits, hd, he, hn, hn', hl, hln, hh, hhn, and_self]

-- In NC, a probe only needs the first coordinate of its argument to
-- be defined. Push this condition through the operations on NC.
local macro "masks" : tactic => `(tactic| (
  intro w
  simp only [testNC, lo, hi, d, e, s, t, y, u, g, Matrix.eval,
    fstAnd, sndAnd, fstOr, sndOr, fstNeg, sndNeg] <;>
    grind))

private theorem quadTags (h : CharacterizesSingle M) (v : Nat → Fin M.size) :
    let b := D M v (probe d)
    tag M v d = (b,b) ∧ tag M v e = (b,b) ∧
    tag M v lo = (b,b) ∧ tag M v hi = (b,b) := by
  dsimp only [tag]
  refine ⟨Prod.ext rfl ?_, Prod.ext ?_ ?_, Prod.ext ?_ ?_, Prod.ext ?_ ?_⟩
  all_goals
    apply same h v
    masks

private theorem negativeProbe (h : CharacterizesSingle M) (v : Nat → Fin M.size)
    (hb : ¬ D M v bad) : ¬ D M v (probe x.neg) :=
  mt (transfer h v (probe x.neg) bad (by
    intro w a
    obtain ⟨aa, ab⟩ := (testNC w _).mp a
    exact badNC _ aa ((fstNeg _).mp ab))) hb

private theorem specialTags (h : CharacterizesSingle M) (v : Nat → Fin M.size)
    (hx : D M v x) (hb : ¬ D M v bad) :
    tag M v c = (True,True) ∧ tag M v x = (True,False) ∧
    tag M v x.neg = (False,True) ∧ tag M v g = (False,False) := by
  have ax := transfer h v x (probe x) (fun w a =>
    (testNC w x).mpr ⟨a, desOK _ a⟩) hx
  have ac := transfer h v x (probe c) (fun w a =>
    (testNC w c).mpr ⟨a, desOK _ ((meetNC _ _).mp a).2⟩) hx
  have anc : D M v (probe c.neg) = D M v (probe c) := by
    apply same h v
    intro w
    simp only [testNC, c, Matrix.eval, fstNeg, sndNeg, fstAnd, sndAnd]
    grind
  have nx := negativeProbe h v hb
  have nn : D M v (probe x.neg.neg) = D M v (probe x) := by
    apply same h v
    masks
  have ag := mt (transfer h v (probe g) (probe x.neg) (by masks)) nx
  have ng := mt (transfer h v (probe g.neg) (probe x.neg) (by masks)) nx
  simp only [tag, anc, nn, ax, ac, nx, ag, ng, and_self]

private theorem moreTags (h : CharacterizesSingle M) (v : Nat → Fin M.size)
    (hy : D M v y) (he : ¬ D M v e) (hb : ¬ D M v bad) :
    D M v (probe d) ∧ ¬ D M v u ∧
    tag M v y = (True,False) ∧ tag M v u = (True,False) ∧
    tag M v y.neg = (False,True) ∧ tag M v u.neg = (False,True) := by
  have pp := transfer h v y (probe d) (by
    intro w a
    obtain ⟨ax, ad⟩ := (meetNC _ _).mp a
    exact (testNC w _).mpr ⟨ax, desOK _ ad⟩) hy
  have nu := mt (transfer h v u e (fun _ a => ((meetNC _ _).mp a).2)) he
  have pn := negativeProbe h v hb
  have py := transfer h v y (probe y) (by
    intro w a
    exact (testNC w _).mpr ⟨((meetNC _ _).mp a).1, desOK _ a⟩) hy
  have pu := transfer h v (probe y) (probe u) (by masks) py
  have ny := mt (transfer h v (probe y.neg) (probe x.neg) (by masks)) pn
  have nu' := mt (transfer h v (probe u.neg) (probe x.neg) (by masks)) pn
  have dy := transfer h v (probe y) (probe y.neg.neg) (by masks) py
  have du := transfer h v (probe u) (probe u.neg.neg) (by masks) pu
  simp only [tag, pp, nu, py, pu, ny, nu', dy, du, not_false_eq_true, and_self]

private def key (M : Matrix) (v : Nat → Fin M.size) (a : Fml) :=
  (tag M v a, bits M v a)

-- Distinct observed keys imply distinct actual matrix values.
private theorem count (v : Nat → Fin M.size) (l : List Fml)
    (nd : (l.map (key M v)).Nodup) : l.length ≤ M.size := by
  have hv : (l.map (M.eval v)).Nodup := by
    unfold List.Nodup at nd ⊢
    rw [List.pairwise_map] at nd ⊢
    apply nd.imp
    intro a b hne heq
    apply hne
    simp only [key, tag, bits, D, probe, Matrix.eval, heq]
  have sub : l.map (M.eval v) ⊆ List.finRange M.size :=
    fun a _ => List.mem_finRange a
  simpa using hv.length_le_of_subset sub

-- Four formulas share one diagonal tag and realize all four bit pairs.
-- Choose a fifth with the opposite diagonal tag, plus both off-diagonal tags.
theorem seven (h : CharacterizesSingle M) : 7 ≤ M.size := by
  obtain ⟨v, hx, hb, hd, he⟩ := start h
  obtain ⟨bd, be, bl, bh⟩ := quad h v hd he
  obtain ⟨td, te, tl, th⟩ := quadTags h v
  obtain ⟨tc, tx, tn, tg⟩ := specialTags h v hx hb
  by_cases b : D M v (probe d)
  · apply count v [d, e, lo, hi, g, x, x.neg]
    simp [key, td, te, tl, th, bd, be, bl, bh, tx, tn, tg, b]
  · apply count v [d, e, lo, hi, c, x, x.neg]
    simp [key, td, te, tl, th, bd, be, bl, bh, tx, tn, tc, b]

private theorem dn (h : CharacterizesSingle M) (v : Nat → Fin M.size) (a : Fml) :
    D M v a.neg.neg = D M v a := by
  have inv : ∀ z, AngNC.neg (AngNC.neg z) = z := by decide
  apply same h v
  intro w
  simp only [D, Matrix.eval, inv]

-- Adjunction forces the y and u values apart within one tag.
-- Double negation separates their negations within the other tag.
theorem nine (h : CharacterizesSingle M)
    (adj : ∀ a b, M.des a = true → M.des b = true → M.des (M.meet a b) = true) :
    9 ≤ M.size := by
  obtain ⟨v, hx, hb, hd, he⟩ := start h
  obtain ⟨bd, be, bl, bh⟩ := quad h v hd he
  obtain ⟨td, te, tl, th⟩ := quadTags h v
  have tg := (specialTags h v hx hb).2.2.2
  have hy : D M v y := adj _ _ hx hd
  obtain ⟨b, hu, ty, tu, tny, tnu⟩ := moreTags h v hy he hb
  have byu : bits M v y ≠ bits M v u :=
    fun eq => hu (Eq.mp (congrArg Prod.fst eq) hy)
  have bneg : bits M v y.neg ≠ bits M v u.neg := by
    intro eq
    have neq : D M v y.neg.neg = D M v u.neg.neg := congrArg Prod.snd eq
    rw [dn h, dn h] at neq
    exact hu (Eq.mp neq hy)
  apply count v [d, e, lo, hi, g, y, u, y.neg, u.neg]
  simp [key, td, te, tl, th, bd, be, bl, bh, tg, b, ty, tu, tny, tnu, byu, bneg]

end Lower

theorem claimS_lower : ClaimS_lower := fun _ h => Lower.seven h

theorem claimM_lower : ClaimM_lower := by
  intro M hm
  have h : CharacterizesSingle M := by
    intro a b
    rw [entails1_iff_entails, entails1_iff_entails, hm]
  apply Lower.nine h
  intro a b ha hb
  have adj := (hm _ _).mpr nc_adjunctive
  apply adj (fun n => if n = 0 then a else b)
  intro f hf
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hf
  rcases hf with rfl | rfl
  · exact ha
  · exact hb

/-- Each finite premise list determines a predicate by membership. -/
theorem characterizes_of_P {M : Matrix} (hM : CharacterizesConsequenceP M) :
    CharacterizesConsequence M :=
  fun Γ B => hM (fun A => A ∈ Γ) B

theorem claimM_lower_of_finitary (h : ClaimM_lower) : ClaimM_lowerP :=
  fun M hM => h M (characterizes_of_P hM)

theorem claimM_lowerP : ClaimM_lowerP := claimM_lower_of_finitary claimM_lower

end AngellAC
