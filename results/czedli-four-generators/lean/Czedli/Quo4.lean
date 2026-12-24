/-
Result B of NOTE.md: the four quasiorders R₁..R₄ generate Quo(4) under binary
meet and join.  All theorems here are proved from the kernel-checked pieces in
`Czedli.Quo4Checks` and the generic lemmas in `Czedli.Core`.
-/
import Czedli.Quo4Checks

namespace Czedli

/-! ### Small kernel facts -/

theorem lat4_len : Lat4.length = 355 := by decide +kernel
theorem d4_len : D4.length = 355 := by decide +kernel
theorem lat4_sorted : sortedB Lat4 = true := by decide +kernel
theorem top4_quo : quoB 4 top4 = true := by decide +kernel
theorem gens4_quo : G4.all (quoB 4) = true := by decide +kernel
theorem pow16 : (2 : Nat) ^ (4 * 4) = 65536 := by decide

/-! ### The generators really are quasiorders -/

theorem R1_quo : IsQuasiorder 4 R1 := (quoB_iff 4 R1).1 (by decide +kernel)
theorem R2_quo : IsQuasiorder 4 R2 := (quoB_iff 4 R2).1 (by decide +kernel)
theorem R3_quo : IsQuasiorder 4 R3 := (quoB_iff 4 R3).1 (by decide +kernel)
theorem R4_quo : IsQuasiorder 4 R4 := (quoB_iff 4 R4).1 (by decide +kernel)
/-- They are four different relations. -/
theorem gens4_distinct : [R1, R2, R3, R4].Nodup := by
  rw [List.nodup_cons, List.nodup_cons, List.nodup_cons]
  refine ⟨?_, ?_, ?_, ?_⟩
  · simp only [List.mem_cons, List.not_mem_nil, or_false]; decide +kernel
  · simp only [List.mem_cons, List.not_mem_nil, or_false]; decide +kernel
  · simp only [List.mem_cons, List.not_mem_nil, or_false]; decide +kernel
  · exact List.nodup_cons.2 ⟨List.not_mem_nil, List.nodup_nil⟩

/-! ### Quo(4) itself: exactly 355 quasiorders, independent of any closure -/

theorem lat4_iff (x : Nat) : x ∈ Lat4 ↔ IsQuasiorder 4 x := by
  constructor
  · intro hx
    obtain ⟨k, hk, rfl⟩ := mem_nth Lat4 x hx
    rw [lat4_len] at hk
    have h := quo4_lat_quo k hk
    unfold latQuoP at h
    rw [lat4_len] at h
    exact (quoB_iff 4 _).1 (guard_elim h hk)
  · intro hx
    have hlt : x < 65536 := by have := hx.1; rwa [pow16] at this
    have h := quo4_complete x hlt
    unfold quoCompleteP quoCompleteL at h
    rw [(quoB_iff 4 x).2 hx] at h
    simp only [Bool.not_true, Bool.false_or] at h
    exact (memB_iff x Lat4).1 h

/-- **The lattice `Quo(4)`.** The quasiorders on 4 points (as masks) are exactly
the members of a repetition-free list of length 355. -/
theorem quo4_card : Lat4.Nodup ∧ Lat4.length = 355 ∧ ∀ x, x ∈ Lat4 ↔ IsQuasiorder 4 x :=
  ⟨sortedB_nodup Lat4 lat4_sorted, lat4_len, lat4_iff⟩

/-- Every quasiorder is named by the certificate. -/
theorem quo4_inCert (x : Nat) (hx : IsQuasiorder 4 x) : inCert D4 x = true := by
  obtain ⟨k, hk, rfl⟩ := mem_nth Lat4 x ((lat4_iff x).2 hx)
  rw [lat4_len] at hk
  have h := quo4_covered k hk
  unfold covP4 at h
  rw [lat4_len] at h
  exact guard_elim h hk

/-! ### The join is the least upper bound among quasiorders -/

theorem joinQ_lub (a b : Nat) (ha : IsQuasiorder 4 a) (hb : IsQuasiorder 4 b) :
    IsQuasiorder 4 (joinQ a b) ∧ Incl a (joinQ a b) ∧ Incl b (joinQ a b) ∧
    ∀ c, IsQuasiorder 4 c → Incl a c → Incl b c → Incl (joinQ a b) c := by
  have hu : Nat.lor a b < 2 ^ 16 := Nat.or_lt_two_pow ha.1 hb.1
  have htop : Incl (Nat.lor a b) top4 := sub_top hu
  refine ⟨?_, ?_, ?_, ?_⟩
  · exact lubOver_pres (IsQuasiorder 4) (fun x y hx hy => quo_land hx hy) _ top4
      ((quoB_iff 4 top4).1 top4_quo) Lat4 (fun c hc => (lat4_iff c).1 hc)
  · exact fun i hi => lubOver_above _ top4 htop Lat4 i (sub_lor_left a b i hi)
  · exact fun i hi => lubOver_above _ top4 htop Lat4 i (sub_lor_right a b i hi)
  · intro c hc hac hbc
    exact lubOver_below _ top4 Lat4 c ((lat4_iff c).2 hc) (lor_sub a b c hac hbc)

/-- Meet is intersection, and intersection of two quasiorders is a quasiorder. -/
theorem meet_quo (a b : Nat) (ha : IsQuasiorder 4 a) (hb : IsQuasiorder 4 b) :
    IsQuasiorder 4 (meet a b) := quo_land ha hb

/-- Meet is the **greatest lower bound** among all quasiorders on 4 points, not
only among the listed ones.  This is the companion of `joinQ_lub`; together they
say that `meet` and `joinQ` are the lattice operations of `Quo(4)`. -/
theorem meet_quo_glb (a b : Nat) (ha : IsQuasiorder 4 a) (hb : IsQuasiorder 4 b) :
    IsQuasiorder 4 (meet a b) ∧ Incl (meet a b) a ∧ Incl (meet a b) b ∧
    ∀ c, IsQuasiorder 4 c → Incl c a → Incl c b → Incl c (meet a b) :=
  ⟨quo_land ha hb, land_sub_left a b, land_sub_right a b,
   fun c _ hca hcb => sub_land c a b hca hcb⟩

/-! ### Theorem B -/

theorem cert4_ok : ∀ k, k < D4.length → stepOK meet joinQ G4 D4 k = true := by
  intro k hk; rw [d4_len] at hk; exact quo4_cert k hk

/-- **Theorem B (NOTE.md §3.2).** Closing `{R₁, R₂, R₃, R₄}` under binary meet and
binary join gives exactly the quasiorders on 4 points. -/
theorem quo4_generated (x : Nat) : Gen meet joinQ G4 x ↔ IsQuasiorder 4 x := by
  constructor
  · intro h
    refine gen_pres (IsQuasiorder 4) ?_ (fun a b ha hb => quo_land ha hb)
      (fun a b ha hb => (joinQ_lub a b ha hb).1) h
    intro g hg
    have := List.all_eq_true.1 gens4_quo g hg
    exact (quoB_iff 4 g).1 this
  · intro hx
    exact inCert_gen meet joinQ G4 D4 cert4_ok x (quo4_inCert x hx)

/-- The closure has exactly 355 elements. -/
theorem quo4_closure_card : ∃ l : List Nat, l.Nodup ∧ l.length = 355 ∧
    ∀ x, Gen meet joinQ G4 x ↔ x ∈ l :=
  ⟨Lat4, quo4_card.1, lat4_len, fun x => (quo4_generated x).trans (lat4_iff x).symm⟩

/-- Cross-check: the same certificate is valid with join replaced by the
transitive closure of the union (Warshall), so every quasiorder is also reached
with that join. -/
theorem quo4_reached_TC (x : Nat) (hx : IsQuasiorder 4 x) : Gen meet joinTC4 G4 x :=
  inCert_gen meet joinTC4 G4 D4 (fun k hk => by rw [d4_len] at hk; exact quo4_certTC k hk)
    x (quo4_inCert x hx)

/-! ### Controls: each three of the four generate a proper sublattice

Drop generator `d` and the closure has exactly 17, 10, 13, 22 elements for
`d = 1, 2, 3, 4`, so a quasiorder is missed each time.  (NOTE.md §4 lists the
same four sizes in the order of the triples {R₁,R₂,R₃}, {R₁,R₂,R₄}, {R₁,R₃,R₄},
{R₂,R₃,R₄}: 22, 13, 10, 17.) -/

theorem quo4_drop1 : (∃ l : List Nat, l.Nodup ∧ l.length = 17 ∧
    ∀ x, Gen meet joinQ G4_drop1 x ↔ x ∈ l) ∧ ¬ ∀ x, IsQuasiorder 4 x → Gen meet joinQ G4_drop1 x :=
  control joinQ (IsQuasiorder 4) (quoB 4) (quoB_iff 4) G4_drop1 S4_drop1 D4_drop1 17 17 W4_drop1
    (by decide +kernel) (by decide +kernel) (by decide +kernel) quo4_drop1_closed
    (by decide +kernel) quo4_drop1_cert (by decide +kernel) (by decide +kernel) (by decide +kernel)

theorem quo4_drop2 : (∃ l : List Nat, l.Nodup ∧ l.length = 10 ∧
    ∀ x, Gen meet joinQ G4_drop2 x ↔ x ∈ l) ∧ ¬ ∀ x, IsQuasiorder 4 x → Gen meet joinQ G4_drop2 x :=
  control joinQ (IsQuasiorder 4) (quoB 4) (quoB_iff 4) G4_drop2 S4_drop2 D4_drop2 10 10 W4_drop2
    (by decide +kernel) (by decide +kernel) (by decide +kernel) quo4_drop2_closed
    (by decide +kernel) quo4_drop2_cert (by decide +kernel) (by decide +kernel) (by decide +kernel)

theorem quo4_drop3 : (∃ l : List Nat, l.Nodup ∧ l.length = 13 ∧
    ∀ x, Gen meet joinQ G4_drop3 x ↔ x ∈ l) ∧ ¬ ∀ x, IsQuasiorder 4 x → Gen meet joinQ G4_drop3 x :=
  control joinQ (IsQuasiorder 4) (quoB 4) (quoB_iff 4) G4_drop3 S4_drop3 D4_drop3 13 13 W4_drop3
    (by decide +kernel) (by decide +kernel) (by decide +kernel) quo4_drop3_closed
    (by decide +kernel) quo4_drop3_cert (by decide +kernel) (by decide +kernel) (by decide +kernel)

theorem quo4_drop4 : (∃ l : List Nat, l.Nodup ∧ l.length = 22 ∧
    ∀ x, Gen meet joinQ G4_drop4 x ↔ x ∈ l) ∧ ¬ ∀ x, IsQuasiorder 4 x → Gen meet joinQ G4_drop4 x :=
  control joinQ (IsQuasiorder 4) (quoB 4) (quoB_iff 4) G4_drop4 S4_drop4 D4_drop4 22 22 W4_drop4
    (by decide +kernel) (by decide +kernel) (by decide +kernel) quo4_drop4_closed
    (by decide +kernel) quo4_drop4_cert (by decide +kernel) (by decide +kernel) (by decide +kernel)

end Czedli
