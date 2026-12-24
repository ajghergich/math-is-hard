/-
Result A of NOTE.md: the four partitions μ₁..μ₄ (block counts 3, 4, 5, 6)
generate Equ(7) under binary meet and join.  All theorems here are proved from
the kernel-checked pieces in `Czedli.Equ7Checks1..3` and the lemmas in `Czedli.Core`.
-/
import Czedli.Equ7Checks1
import Czedli.Equ7Checks2
import Czedli.Equ7Checks3

namespace Czedli

/-! ### Small kernel facts -/

theorem lat7_len : Lat7.length = 877 := by decide +kernel
theorem d7_len : D7.length = 877 := by decide +kernel
theorem lat7_sorted : sortedB Lat7 = true := by decide +kernel
theorem top7_equ : equB 7 top7 = true := by decide +kernel
theorem gens7_equ : G7.all (equB 7) = true := by decide +kernel
theorem pow49 : (2 : Nat) ^ (7 * 7) = 2 ^ 49 := rfl

/-! ### The generators: partitions with 3, 4, 5, 6 blocks -/

/-- Each listed block system is a partition of `{1, ..., 7}` (nonempty blocks,
every point in exactly one block), with 3, 4, 5 and 6 blocks. -/
theorem blocks_partition :
    isPartitionB 7 blocks1 = true ∧ blocks1.length = 3 ∧
    isPartitionB 7 blocks2 = true ∧ blocks2.length = 4 ∧
    isPartitionB 7 blocks3 = true ∧ blocks3.length = 5 ∧
    isPartitionB 7 blocks4 = true ∧ blocks4.length = 6 := by decide +kernel

theorem mu1_equ : IsEquivalence 7 mu1 := (equB_iff 7 mu1).1 (by decide +kernel)
theorem mu2_equ : IsEquivalence 7 mu2 := (equB_iff 7 mu2).1 (by decide +kernel)
theorem mu3_equ : IsEquivalence 7 mu3 := (equB_iff 7 mu3).1 (by decide +kernel)
theorem mu4_equ : IsEquivalence 7 mu4 := (equB_iff 7 mu4).1 (by decide +kernel)

/-- Counted on the relations themselves (points that are least in their block):
3, 4, 5 and 6 blocks, consecutive. -/
theorem mu_blockCounts :
    blockCount 7 mu1 = 3 ∧ blockCount 7 mu2 = 4 ∧ blockCount 7 mu3 = 5 ∧
    blockCount 7 mu4 = 6 := by decide +kernel

/-! ### Equ(7) itself: exactly 877 equivalences, independent of any closure -/

theorem lat7_sub (x : Nat) (hx : x ∈ Lat7) : IsEquivalence 7 x := by
  obtain ⟨k, hk, rfl⟩ := mem_nth Lat7 x hx
  rw [lat7_len] at hk
  have h := equ7_lat_equ k hk
  unfold latEquP at h
  rw [lat7_len] at h
  exact (equB_iff 7 _).1 (guard_elim h hk)

/-- Completeness: every equivalence on 7 points is listed.  Proof: its least-element labelling is canonical, so its code
passed the kernel check `equ7_complete`, and the mask built there equals `x`
bit by bit. -/
theorem equ7_complete_mem (x : Nat) (hx : IsEquivalence 7 x) : memB x Lat7 = true := by
  have hl : ∀ i, i < 7 → lab 7 x i ≤ i := fun i hi => (lab_spec hx i hi).1
  have h0 := hl 0 (by omega)
  have h1 := hl 1 (by omega)
  have h2 := hl 2 (by omega)
  have h3 := hl 3 (by omega)
  have h4 := hl 4 (by omega)
  have h5 := hl 5 (by omega)
  have h6 := hl 6 (by omega)
  obtain ⟨t, ht⟩ : ∃ t, t = lab 7 x 0 + lab 7 x 1 * 1 + lab 7 x 2 * 2 + lab 7 x 3 * 6 +
      lab 7 x 4 * 24 + lab 7 x 5 * 120 + lab 7 x 6 * 720 := ⟨_, rfl⟩
  have ht_lt : t < 5040 := by omega
  have hdec : decode t = [lab 7 x 0, lab 7 x 1, lab 7 x 2, lab 7 x 3, lab 7 x 4, lab 7 x 5,
      lab 7 x 6] := by
    unfold decode
    have e0 : t % 1 = lab 7 x 0 := by omega
    have e1 : t / 1 % 2 = lab 7 x 1 := by omega
    have e2 : t / 2 % 3 = lab 7 x 2 := by omega
    have e3 : t / 6 % 4 = lab 7 x 3 := by omega
    have e4 : t / 24 % 5 = lab 7 x 4 := by omega
    have e5 : t / 120 % 6 = lab 7 x 5 := by omega
    have e6 : t / 720 % 7 = lab 7 x 6 := by omega
    rw [e0, e1, e2, e3, e4, e5, e6]
  have hf : ∀ i, i < 7 → labOfCode t i = lab 7 x i := by
    intro i hi
    unfold labOfCode
    rw [hdec]
    have : i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 ∨ i = 4 ∨ i = 5 ∨ i = 6 := by omega
    rcases this with rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> rfl
  have hcanon : canonB (labOfCode t) = true := by
    unfold canonB
    rw [allRange0_iff]
    intro i hi
    have hli : lab 7 x i < 7 := by have := hl i hi; omega
    rw [hf i hi, hf _ hli]
    have hr := (lab_spec hx i hi).2
    rw [rel_iff_lab hx i _ hi hli, Nat.beq_eq] at hr
    rw [← hr]
    exact Nat.beq_refl _
  have hok := equ7_complete t ht_lt
  unfold codeOK codeOKL at hok
  rw [hcanon] at hok
  simp only [Bool.not_true, Bool.false_or, Bool.and_eq_true, Nat.blt_eq] at hok
  obtain ⟨⟨hlt, hbits⟩, hmem⟩ := hok
  have hxm : x = maskOfLab (labOfCode t) := by
    apply Nat.eq_of_testBit_eq
    intro b
    by_cases hb : b < 49
    · have hbit := (allRange0_iff _ 49).1 hbits b hb
      have hi : b / 7 < 7 := by omega
      have hj : b % 7 < 7 := by omega
      have hxb : x.testBit b = rel 7 x (b / 7) (b % 7) := by
        unfold rel
        have : 7 * (b / 7) + b % 7 = b := Nat.div_add_mod b 7
        rw [this]
      rw [hxb, rel_iff_lab hx _ _ hi hj, ← hf _ hi, ← hf _ hj]
      cases hm : (maskOfLab (labOfCode t)).testBit b
      · rw [hm] at hbit
        simp only [cond_false, Bool.not_eq_true'] at hbit
        exact hbit
      · rw [hm] at hbit
        simp only [cond_true] at hbit
        exact hbit
    · have hx49 : x < 2 ^ 49 := hx.1
      rw [testBit_high hx49 (by omega), testBit_high hlt (by omega)]
  rw [hxm]
  exact hmem

theorem lat7_iff (x : Nat) : x ∈ Lat7 ↔ IsEquivalence 7 x :=
  ⟨lat7_sub x, fun hx => (memB_iff x Lat7).1 (equ7_complete_mem x hx)⟩

/-- Every equivalence is named by the certificate. -/
theorem equ7_inCert (x : Nat) (hx : IsEquivalence 7 x) : inCert D7 x = true := by
  obtain ⟨k, hk, rfl⟩ := mem_nth Lat7 x ((lat7_iff x).2 hx)
  rw [lat7_len] at hk
  have h := equ7_covered k hk
  unfold covP7 at h
  rw [lat7_len] at h
  exact guard_elim h hk

/-- **The lattice `Equ(7)`.** The equivalences on 7 points (as masks) are exactly
the members of a repetition-free list of length 877. -/
theorem equ7_card : Lat7.Nodup ∧ Lat7.length = 877 ∧ ∀ x, x ∈ Lat7 ↔ IsEquivalence 7 x :=
  ⟨sortedB_nodup Lat7 lat7_sorted, lat7_len, lat7_iff⟩

/-! ### The join is the least upper bound among equivalences -/

theorem joinE_lub (a b : Nat) (ha : IsEquivalence 7 a) (hb : IsEquivalence 7 b) :
    IsEquivalence 7 (joinE a b) ∧ Incl a (joinE a b) ∧ Incl b (joinE a b) ∧
    ∀ c, IsEquivalence 7 c → Incl a c → Incl b c → Incl (joinE a b) c := by
  have hu : Nat.lor a b < 2 ^ 49 := Nat.or_lt_two_pow ha.1 hb.1
  have htop : Incl (Nat.lor a b) top7 := sub_top hu
  refine ⟨?_, ?_, ?_, ?_⟩
  · exact lubOver_pres (IsEquivalence 7) (fun x y hx hy => equ_land hx hy) _ top7
      ((equB_iff 7 top7).1 top7_equ) Lat7 (fun c hc => lat7_sub c hc)
  · exact fun i hi => lubOver_above _ top7 htop Lat7 i (sub_lor_left a b i hi)
  · exact fun i hi => lubOver_above _ top7 htop Lat7 i (sub_lor_right a b i hi)
  · intro c hc hac hbc
    exact lubOver_below _ top7 Lat7 c ((lat7_iff c).2 hc) (lor_sub a b c hac hbc)

/-- Meet is intersection, and intersection of two equivalences is an equivalence. -/
theorem meet_equ (a b : Nat) (ha : IsEquivalence 7 a) (hb : IsEquivalence 7 b) :
    IsEquivalence 7 (meet a b) := equ_land ha hb

/-- Meet is the **greatest lower bound** among all equivalences on 7 points, not
only among the listed ones.  Companion of `joinE_lub`. -/
theorem meet_equ_glb (a b : Nat) (ha : IsEquivalence 7 a) (hb : IsEquivalence 7 b) :
    IsEquivalence 7 (meet a b) ∧ Incl (meet a b) a ∧ Incl (meet a b) b ∧
    ∀ c, IsEquivalence 7 c → Incl c a → Incl c b → Incl c (meet a b) :=
  ⟨equ_land ha hb, land_sub_left a b, land_sub_right a b,
   fun c _ hca hcb => sub_land c a b hca hcb⟩

/-! ### Theorem A -/

theorem cert7_ok : ∀ k, k < D7.length → stepOK meet joinE G7 D7 k = true := by
  intro k hk; rw [d7_len] at hk; exact equ7_cert k hk

/-- **Theorem A (NOTE.md §2.2).** Closing `{μ₁, μ₂, μ₃, μ₄}` under binary meet and
binary join gives exactly the equivalences on 7 points. -/
theorem equ7_generated (x : Nat) : Gen meet joinE G7 x ↔ IsEquivalence 7 x := by
  constructor
  · intro h
    refine gen_pres (IsEquivalence 7) ?_ (fun a b ha hb => equ_land ha hb)
      (fun a b ha hb => (joinE_lub a b ha hb).1) h
    intro g hg
    exact (equB_iff 7 g).1 (List.all_eq_true.1 gens7_equ g hg)
  · intro hx
    exact inCert_gen meet joinE G7 D7 cert7_ok x (equ7_inCert x hx)

/-- The closure has exactly 877 elements. -/
theorem equ7_closure_card : ∃ l : List Nat, l.Nodup ∧ l.length = 877 ∧
    ∀ x, Gen meet joinE G7 x ↔ x ∈ l :=
  ⟨Lat7, equ7_card.1, lat7_len, fun x => (equ7_generated x).trans (lat7_iff x).symm⟩

/-- Cross-check: the same certificate is valid with join replaced by the
transitive closure of the union (Warshall), so every equivalence is also reached
with that join. -/
theorem equ7_reached_TC (x : Nat) (hx : IsEquivalence 7 x) : Gen meet joinTC7 G7 x :=
  inCert_gen meet joinTC7 G7 D7 (fun k hk => by rw [d7_len] at hk; exact equ7_certTC k hk)
    x (equ7_inCert x hx)

/-! ### Controls: each three of the four generate a proper sublattice

Drop generator `d` and the closure has exactly 8, 10, 9, 25 elements for
`d = 1, 2, 3, 4`.  (NOTE.md §4 lists the same sizes in the order of the triples
{μ₁,μ₂,μ₃}, {μ₁,μ₂,μ₄}, {μ₁,μ₃,μ₄}, {μ₂,μ₃,μ₄}: 25, 9, 10, 8.) -/

theorem equ7_drop1 : (∃ l : List Nat, l.Nodup ∧ l.length = 8 ∧
    ∀ x, Gen meet joinE G7_drop1 x ↔ x ∈ l) ∧ ¬ ∀ x, IsEquivalence 7 x → Gen meet joinE G7_drop1 x :=
  control joinE (IsEquivalence 7) (equB 7) (equB_iff 7) G7_drop1 S7_drop1 D7_drop1 8 8 W7_drop1
    (by decide +kernel) (by decide +kernel) (by decide +kernel) equ7_drop1_closed
    (by decide +kernel) equ7_drop1_cert (by decide +kernel) (by decide +kernel) (by decide +kernel)

theorem equ7_drop2 : (∃ l : List Nat, l.Nodup ∧ l.length = 10 ∧
    ∀ x, Gen meet joinE G7_drop2 x ↔ x ∈ l) ∧ ¬ ∀ x, IsEquivalence 7 x → Gen meet joinE G7_drop2 x :=
  control joinE (IsEquivalence 7) (equB 7) (equB_iff 7) G7_drop2 S7_drop2 D7_drop2 10 10 W7_drop2
    (by decide +kernel) (by decide +kernel) (by decide +kernel) equ7_drop2_closed
    (by decide +kernel) equ7_drop2_cert (by decide +kernel) (by decide +kernel) (by decide +kernel)

theorem equ7_drop3 : (∃ l : List Nat, l.Nodup ∧ l.length = 9 ∧
    ∀ x, Gen meet joinE G7_drop3 x ↔ x ∈ l) ∧ ¬ ∀ x, IsEquivalence 7 x → Gen meet joinE G7_drop3 x :=
  control joinE (IsEquivalence 7) (equB 7) (equB_iff 7) G7_drop3 S7_drop3 D7_drop3 9 9 W7_drop3
    (by decide +kernel) (by decide +kernel) (by decide +kernel) equ7_drop3_closed
    (by decide +kernel) equ7_drop3_cert (by decide +kernel) (by decide +kernel) (by decide +kernel)

theorem equ7_drop4 : (∃ l : List Nat, l.Nodup ∧ l.length = 25 ∧
    ∀ x, Gen meet joinE G7_drop4 x ↔ x ∈ l) ∧ ¬ ∀ x, IsEquivalence 7 x → Gen meet joinE G7_drop4 x :=
  control joinE (IsEquivalence 7) (equB 7) (equB_iff 7) G7_drop4 S7_drop4 D7_drop4 25 25 W7_drop4
    (by decide +kernel) (by decide +kernel) (by decide +kernel) equ7_drop4_closed
    (by decide +kernel) equ7_drop4_cert (by decide +kernel) (by decide +kernel) (by decide +kernel)

end Czedli
