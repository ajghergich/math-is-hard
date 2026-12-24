/-
Czedli four-generator checks, core definitions and generic lemmas.

Core Lean 4 only: this file imports nothing (not even Std or Mathlib).

Encoding.  A binary relation on the points `0, ..., n-1` is a natural number
`x < 2^(n*n)`: bit `n*i + j` of `x` is set exactly when `i -> j` is an arrow.
The note numbers points from 1; point `p` of the note is point `p - 1` here.
Meet is bitwise AND (intersection).  Join is the least upper bound in the
lattice, computed as the intersection of all lattice elements above the union
(`lubOver` below), and `Czedli.Quo4`/`Czedli.Equ7` prove that this is the least
upper bound among all quasiorders / equivalences.
-/
namespace Czedli

/-! ## Loops over ranges, and a lemma for checking them in pieces -/

/-- `allRange p lo n` is true when `p i` holds for every `i` with `lo ≤ i < lo + n`. -/
def allRange (p : Nat → Bool) : Nat → Nat → Bool
  | _, 0 => true
  | lo, n + 1 => p lo && allRange p (lo + 1) n

theorem allRange_iff (p : Nat → Bool) : ∀ (n lo : Nat),
    allRange p lo n = true ↔ ∀ i, lo ≤ i → i < lo + n → p i = true := by
  intro n
  induction n with
  | zero =>
    intro lo
    constructor
    · intro _ i h1 h2; omega
    · intro _; rfl
  | succ n ih =>
    intro lo
    simp only [allRange, Bool.and_eq_true, ih]
    constructor
    · intro h i hi1 hi2
      by_cases e : i = lo
      · subst e; exact h.1
      · exact h.2 i (by omega) (by omega)
    · intro h
      exact ⟨h lo (Nat.le_refl _) (by omega), fun i hi1 hi2 => h i (by omega) (by omega)⟩

theorem allRange0_iff (p : Nat → Bool) (n : Nat) :
    allRange p 0 n = true ↔ ∀ i, i < n → p i = true := by
  rw [allRange_iff]
  constructor
  · intro h i hi; exact h i (Nat.zero_le _) (by omega)
  · intro h i _ hi; exact h i (by omega)

/-- A check of `p` on `[0, m*s)` done as `m` pieces of size `s`. -/
theorem of_pieces (p : Nat → Bool) (s m : Nat)
    (h : ∀ k, k < m → allRange p (k * s) s = true) : ∀ i, i < m * s → p i = true := by
  intro i hi
  have hs : 0 < s := by
    cases s with
    | zero => simp at hi
    | succ s => exact Nat.succ_pos s
  have hk : i / s < m := by
    have h1 : i / s * s ≤ i := Nat.div_mul_le_self i s
    have h2 : i < i / s * s + s := Nat.lt_div_mul_add hs
    exact Nat.lt_of_mul_lt_mul_right (a := s) (Nat.lt_of_le_of_lt h1 hi)
  exact (allRange_iff p s (i / s * s)).1 (h (i / s) hk) i (Nat.div_mul_le_self i s)
    (Nat.lt_div_mul_add hs)

/-! ## Lists of naturals: membership, indexing, sortedness -/

def memB (x : Nat) : List Nat → Bool
  | [] => false
  | y :: ys => Nat.beq x y || memB x ys

theorem memB_iff (x : Nat) : ∀ l : List Nat, memB x l = true ↔ x ∈ l := by
  intro l
  induction l with
  | nil => simp [memB]
  | cons y ys ih =>
    simp only [memB, Bool.or_eq_true, Nat.beq_eq, ih, List.mem_cons]

/-- `nth l k` is the `k`-th entry of `l` (from 0), or 0 past the end. -/
def nth : List Nat → Nat → Nat
  | [], _ => 0
  | y :: _, 0 => y
  | _ :: ys, k + 1 => nth ys k

theorem nth_mem : ∀ (l : List Nat) (k : Nat), k < l.length → nth l k ∈ l
  | [], _, h => by simp at h
  | y :: _, 0, _ => by simp [nth]
  | _ :: ys, k + 1, h => by
    simp only [nth, List.mem_cons]
    exact Or.inr (nth_mem ys k (by simp at h; omega))

theorem mem_nth : ∀ (l : List Nat) (x : Nat), x ∈ l → ∃ k, k < l.length ∧ nth l k = x
  | [], _, h => by simp at h
  | y :: ys, x, h => by
    simp only [List.mem_cons] at h
    cases h with
    | inl e => exact ⟨0, by simp, by simp [nth, e]⟩
    | inr h =>
      obtain ⟨k, hk, e⟩ := mem_nth ys x h
      exact ⟨k + 1, by simp; omega, by simp [nth, e]⟩

/-- Strictly increasing (so in particular without repeats). -/
def sortedB : List Nat → Bool
  | [] => true
  | [_] => true
  | x :: y :: rest => Nat.blt x y && sortedB (y :: rest)

theorem sortedB_lt : ∀ (x : Nat) (l : List Nat), sortedB (x :: l) = true → ∀ z ∈ l, x < z
  | _, [], _, z, hz => by simp at hz
  | x, y :: rest, h, z, hz => by
    simp only [sortedB, Bool.and_eq_true, Nat.blt_eq] at h
    simp only [List.mem_cons] at hz
    cases hz with
    | inl e => subst e; exact h.1
    | inr hz => exact Nat.lt_trans h.1 (sortedB_lt y rest h.2 z hz)

theorem sortedB_tail : ∀ (x : Nat) (l : List Nat), sortedB (x :: l) = true → sortedB l = true
  | _, [], _ => rfl
  | _, _ :: _, h => by
    simp only [sortedB, Bool.and_eq_true] at h
    exact h.2

theorem sortedB_nodup : ∀ (l : List Nat), sortedB l = true → l.Nodup
  | [], _ => List.nodup_nil
  | x :: l, h => by
    rw [List.nodup_cons]
    exact ⟨fun hx => Nat.lt_irrefl x (sortedB_lt x l h x hx),
      sortedB_nodup l (sortedB_tail x l h)⟩

/-! ## Relations as bit masks -/

/-- `rel n x i j`: is `i -> j` an arrow of the relation `x` on `n` points? -/
def rel (n x i j : Nat) : Bool := x.testBit (n * i + j)

theorem rel_land (n a b i j : Nat) : rel n (Nat.land a b) i j = (rel n a i j && rel n b i j) :=
  Nat.testBit_and a b (n * i + j)

/-- Reflexive and transitive, with no bits outside the `n × n` square. -/
def IsQuasiorder (n x : Nat) : Prop :=
  x < 2 ^ (n * n) ∧
  (∀ i, i < n → rel n x i i = true) ∧
  (∀ i j k, i < n → j < n → k < n →
    rel n x i j = true → rel n x j k = true → rel n x i k = true)

/-- Reflexive, symmetric and transitive, with no bits outside the `n × n` square. -/
def IsEquivalence (n x : Nat) : Prop :=
  x < 2 ^ (n * n) ∧
  (∀ i, i < n → rel n x i i = true) ∧
  (∀ i j, i < n → j < n → rel n x i j = true → rel n x j i = true) ∧
  (∀ i j k, i < n → j < n → k < n →
    rel n x i j = true → rel n x j k = true → rel n x i k = true)

def reflB (n x : Nat) : Bool := allRange (fun i => rel n x i i) 0 n
def symmB (n x : Nat) : Bool :=
  allRange (fun i => allRange (fun j => !rel n x i j || rel n x j i) 0 n) 0 n
def transB (n x : Nat) : Bool :=
  allRange (fun i => allRange (fun j => !rel n x i j ||
    allRange (fun k => !rel n x j k || rel n x i k) 0 n) 0 n) 0 n
def quoB (n x : Nat) : Bool := Nat.blt x (2 ^ (n * n)) && reflB n x && transB n x
def equB (n x : Nat) : Bool :=
  Nat.blt x (2 ^ (n * n)) && reflB n x && symmB n x && transB n x

theorem imp_bool (a b : Bool) : (!a || b) = true ↔ (a = true → b = true) := by
  cases a <;> cases b <;> simp

theorem reflB_iff (n x : Nat) : reflB n x = true ↔ ∀ i, i < n → rel n x i i = true :=
  allRange0_iff _ n

theorem symmB_iff (n x : Nat) : symmB n x = true ↔
    ∀ i j, i < n → j < n → rel n x i j = true → rel n x j i = true := by
  unfold symmB
  rw [allRange0_iff]
  constructor
  · intro h i j hi hj hij
    exact (imp_bool _ _).1 ((allRange0_iff _ n).1 (h i hi) j hj) hij
  · intro h i hi
    exact (allRange0_iff _ n).2 fun j hj => (imp_bool _ _).2 (h i j hi hj)

theorem transB_iff (n x : Nat) : transB n x = true ↔
    ∀ i j k, i < n → j < n → k < n →
      rel n x i j = true → rel n x j k = true → rel n x i k = true := by
  unfold transB
  rw [allRange0_iff]
  constructor
  · intro h i j k hi hj hk hij hjk
    have h1 := (imp_bool _ _).1 ((allRange0_iff _ n).1 (h i hi) j hj) hij
    exact (imp_bool _ _).1 ((allRange0_iff _ n).1 h1 k hk) hjk
  · intro h i hi
    refine (allRange0_iff _ n).2 fun j hj => (imp_bool _ _).2 fun hij => ?_
    exact (allRange0_iff _ n).2 fun k hk => (imp_bool _ _).2 fun hjk => h i j k hi hj hk hij hjk

theorem quoB_iff (n x : Nat) : quoB n x = true ↔ IsQuasiorder n x := by
  simp only [quoB, Bool.and_eq_true, Nat.blt_eq, reflB_iff, transB_iff, IsQuasiorder]
  constructor
  · intro h; exact ⟨h.1.1, h.1.2, h.2⟩
  · intro h; exact ⟨⟨h.1, h.2.1⟩, h.2.2⟩

theorem equB_iff (n x : Nat) : equB n x = true ↔ IsEquivalence n x := by
  simp only [equB, Bool.and_eq_true, Nat.blt_eq, reflB_iff, symmB_iff, transB_iff, IsEquivalence]
  constructor
  · intro h; exact ⟨h.1.1.1, h.1.1.2, h.1.2, h.2⟩
  · intro h; exact ⟨⟨⟨h.1, h.2.1⟩, h.2.2.1⟩, h.2.2.2⟩

/-- Intersection of two quasiorders is a quasiorder. -/
theorem quo_land {n a b : Nat} (ha : IsQuasiorder n a) (hb : IsQuasiorder n b) :
    IsQuasiorder n (Nat.land a b) := by
  refine ⟨Nat.and_lt_two_pow a hb.1, ?_, ?_⟩
  · intro i hi
    rw [rel_land, ha.2.1 i hi, hb.2.1 i hi]; rfl
  · intro i j k hi hj hk hij hjk
    rw [rel_land, Bool.and_eq_true] at hij hjk ⊢
    exact ⟨ha.2.2 i j k hi hj hk hij.1 hjk.1, hb.2.2 i j k hi hj hk hij.2 hjk.2⟩

/-- Intersection of two equivalences is an equivalence. -/
theorem equ_land {n a b : Nat} (ha : IsEquivalence n a) (hb : IsEquivalence n b) :
    IsEquivalence n (Nat.land a b) := by
  refine ⟨Nat.and_lt_two_pow a hb.1, ?_, ?_, ?_⟩
  · intro i hi
    rw [rel_land, ha.2.1 i hi, hb.2.1 i hi]; rfl
  · intro i j hi hj hij
    rw [rel_land, Bool.and_eq_true] at hij ⊢
    exact ⟨ha.2.2.1 i j hi hj hij.1, hb.2.2.1 i j hi hj hij.2⟩
  · intro i j k hi hj hk hij hjk
    rw [rel_land, Bool.and_eq_true] at hij hjk ⊢
    exact ⟨ha.2.2.2 i j k hi hj hk hij.1 hjk.1, hb.2.2.2 i j k hi hj hk hij.2 hjk.2⟩

/-! ## Join as an intersection of upper bounds -/

/-- Intersection of `top` with every `c ∈ L` that contains `u` (bitwise). -/
def lubOver (u top : Nat) : List Nat → Nat
  | [] => top
  | c :: cs => cond (Nat.beq (Nat.land u c) u) (Nat.land c (lubOver u top cs)) (lubOver u top cs)

/-- The join used throughout: intersect all members of `L` above `a ∪ b`. -/
def joinIn (L : List Nat) (top a b : Nat) : Nat := lubOver (Nat.lor a b) top L

theorem lubOver_pres (P : Nat → Prop) (hland : ∀ x y, P x → P y → P (Nat.land x y))
    (u top : Nat) (htop : P top) : ∀ L : List Nat, (∀ c ∈ L, P c) → P (lubOver u top L)
  | [], _ => htop
  | c :: cs, h => by
    have ih := lubOver_pres P hland u top htop cs (fun d hd => h d (List.mem_cons_of_mem c hd))
    unfold lubOver
    cases Nat.beq (Nat.land u c) u
    · exact ih
    · exact hland c _ (h c List.mem_cons_self) ih

/-- Bitwise inclusion of relations. -/
def Incl (x y : Nat) : Prop := ∀ b, x.testBit b = true → y.testBit b = true

theorem beq_land_iff (u c : Nat) : Nat.beq (Nat.land u c) u = true ↔ Incl u c := by
  rw [Nat.beq_eq]
  constructor
  · intro h b hb
    have : (Nat.land u c).testBit b = u.testBit b := by rw [h]
    rw [show Nat.land u c = (u &&& c) from rfl, Nat.testBit_and, hb] at this
    simpa using this
  · intro h
    apply Nat.eq_of_testBit_eq
    intro b
    rw [show Nat.land u c = (u &&& c) from rfl, Nat.testBit_and]
    cases hu : u.testBit b
    · rfl
    · rw [h b hu]; rfl

theorem sub_land (x y z : Nat) (hy : Incl x y) (hz : Incl x z) : Incl x (Nat.land y z) := by
  intro b hb
  rw [show Nat.land y z = (y &&& z) from rfl, Nat.testBit_and, hy b hb, hz b hb]; rfl

theorem land_sub_left (y z : Nat) : Incl (Nat.land y z) y := by
  intro b hb
  rw [show Nat.land y z = (y &&& z) from rfl, Nat.testBit_and, Bool.and_eq_true] at hb
  exact hb.1

theorem land_sub_right (y z : Nat) : Incl (Nat.land y z) z := by
  intro b hb
  rw [show Nat.land y z = (y &&& z) from rfl, Nat.testBit_and, Bool.and_eq_true] at hb
  exact hb.2

/-- `u` is below the result if it is below `top`. -/
theorem lubOver_above (u top : Nat) (htop : Incl u top) : ∀ L : List Nat, Incl u (lubOver u top L)
  | [] => htop
  | c :: cs => by
    have ih := lubOver_above u top htop cs
    unfold lubOver
    cases h : Nat.beq (Nat.land u c) u
    · exact ih
    · exact sub_land u c _ ((beq_land_iff u c).1 h) ih

/-- The result is below every member of `L` that is above `u`. -/
theorem lubOver_below (u top : Nat) : ∀ (L : List Nat) (c : Nat), c ∈ L → Incl u c →
    Incl (lubOver u top L) c
  | [], _, hc, _ => by simp at hc
  | d :: ds, c, hc, huc => by
    unfold lubOver
    cases h : Nat.beq (Nat.land u d) u
    · simp only [cond_false]
      cases List.mem_cons.1 hc with
      | inl e => subst e; rw [(beq_land_iff u c).2 huc] at h; cases h
      | inr hc => exact lubOver_below u top ds c hc huc
    · simp only [cond_true]
      cases List.mem_cons.1 hc with
      | inl e => subst e; exact land_sub_left _ _
      | inr hc => exact fun b hb => lubOver_below u top ds c hc huc b (land_sub_right _ _ b hb)

theorem sub_lor_left (a b : Nat) : Incl a (Nat.lor a b) := by
  intro i hi
  rw [show Nat.lor a b = (a ||| b) from rfl, Nat.testBit_or, hi]; rfl

theorem sub_lor_right (a b : Nat) : Incl b (Nat.lor a b) := by
  intro i hi
  rw [show Nat.lor a b = (a ||| b) from rfl, Nat.testBit_or, hi, Bool.or_true]

theorem lor_sub (a b c : Nat) (ha : Incl a c) (hb : Incl b c) : Incl (Nat.lor a b) c := by
  intro i hi
  rw [show Nat.lor a b = (a ||| b) from rfl, Nat.testBit_or, Bool.or_eq_true] at hi
  cases hi with
  | inl h => exact ha i h
  | inr h => exact hb i h

/-! ## The sublattice generated by a list, under binary meet and join -/

/-- `Gen meet join G x`: `x` is obtained from the members of `G` by finitely many
binary meets and joins.  No top or bottom element is added. -/
inductive Gen (meet join : Nat → Nat → Nat) (G : List Nat) : Nat → Prop
  | base {x : Nat} : x ∈ G → Gen meet join G x
  | byMeet {x y : Nat} : Gen meet join G x → Gen meet join G y → Gen meet join G (meet x y)
  | byJoin {x y : Nat} : Gen meet join G x → Gen meet join G y → Gen meet join G (join x y)

theorem gen_pres {meet join : Nat → Nat → Nat} {G : List Nat} (P : Nat → Prop)
    (hG : ∀ g ∈ G, P g) (hm : ∀ x y, P x → P y → P (meet x y))
    (hj : ∀ x y, P x → P y → P (join x y)) {x : Nat} (h : Gen meet join G x) : P x := by
  induction h with
  | base hx => exact hG _ hx
  | byMeet _ _ ihx ihy => exact hm _ _ ihx ihy
  | byJoin _ _ ihx ihy => exact hj _ _ ihx ihy

/-! ## Derivation certificates

A certificate is a list of steps.  Step `k` names an element `y` and says how it
is obtained: `op = 0` means `y` is generator number `i`; `op = 1` means
`y = meet (step i).y (step j).y` and `op = 2` means `y = join (step i).y (step j).y`,
where in both cases `i < k` and `j < k`. -/

structure Step where
  y : Nat
  op : Nat
  i : Nat
  j : Nat

def dflt : Step := ⟨0, 0, 0, 0⟩

def nthS : List Step → Nat → Step
  | [], _ => dflt
  | s :: _, 0 => s
  | _ :: ss, k + 1 => nthS ss k

theorem nthS_mem : ∀ (l : List Step) (k : Nat), k < l.length → nthS l k ∈ l
  | [], _, h => by simp at h
  | s :: _, 0, _ => by simp [nthS]
  | _ :: ss, k + 1, h => by
    simp only [nthS, List.mem_cons]
    exact Or.inr (nthS_mem ss k (by simp at h; omega))

theorem mem_nthS : ∀ (l : List Step) (s : Step), s ∈ l → ∃ k, k < l.length ∧ nthS l k = s
  | [], _, h => by simp at h
  | t :: ts, s, h => by
    simp only [List.mem_cons] at h
    cases h with
    | inl e => exact ⟨0, by simp, by simp [nthS, e]⟩
    | inr h =>
      obtain ⟨k, hk, e⟩ := mem_nthS ts s h
      exact ⟨k + 1, by simp; omega, by simp [nthS, e]⟩

/-- Check of step `k` (true past the end of the list, so checks can be done in
fixed-size pieces). -/
def stepOK (meet join : Nat → Nat → Nat) (G : List Nat) (D : List Step) (k : Nat) : Bool :=
  !(Nat.blt k D.length) ||
  (cond (Nat.beq (nthS D k).op 0)
    (Nat.blt (nthS D k).i G.length && Nat.beq (nthS D k).y (nth G (nthS D k).i))
    (Nat.blt (nthS D k).i k && Nat.blt (nthS D k).j k &&
      cond (Nat.beq (nthS D k).op 1)
        (Nat.beq (nthS D k).y (meet (nthS D (nthS D k).i).y (nthS D (nthS D k).j).y))
        (Nat.beq (nthS D k).y (join (nthS D (nthS D k).i).y (nthS D (nthS D k).j).y))))

theorem cert_sound (meet join : Nat → Nat → Nat) (G : List Nat) (D : List Step)
    (h : ∀ k, k < D.length → stepOK meet join G D k = true) :
    ∀ k, k < D.length → Gen meet join G (nthS D k).y := by
  have main : ∀ n k, k < n → k < D.length → Gen meet join G (nthS D k).y := by
    intro n
    induction n with
    | zero => intro k hk; omega
    | succ n ih =>
      intro k hk hkD
      have hs := h k hkD
      have hlt : Nat.blt k D.length = true := by rw [Nat.blt_eq]; exact hkD
      simp only [stepOK, hlt, Bool.not_true, Bool.false_or] at hs
      cases hop : Nat.beq (nthS D k).op 0
      · rw [hop] at hs
        simp only [cond_false, Bool.and_eq_true, Nat.blt_eq] at hs
        obtain ⟨⟨hi, hj⟩, hs⟩ := hs
        have gi := ih _ (by omega) (by omega : (nthS D k).i < D.length)
        have gj := ih _ (by omega) (by omega : (nthS D k).j < D.length)
        cases hop1 : Nat.beq (nthS D k).op 1
        · rw [hop1] at hs
          simp only [cond_false, Nat.beq_eq] at hs
          rw [hs]; exact Gen.byJoin gi gj
        · rw [hop1] at hs
          simp only [cond_true, Nat.beq_eq] at hs
          rw [hs]; exact Gen.byMeet gi gj
      · rw [hop] at hs
        simp only [cond_true, Bool.and_eq_true, Nat.blt_eq, Nat.beq_eq] at hs
        rw [hs.2]
        exact Gen.base (nth_mem G _ hs.1)
  intro k hk
  exact main (k + 1) k (Nat.lt_succ_self k) hk

/-- Does some step of `D` name `x`? -/
def inCert (D : List Step) (x : Nat) : Bool := D.any (fun s => Nat.beq s.y x)

theorem inCert_gen (meet join : Nat → Nat → Nat) (G : List Nat) (D : List Step)
    (h : ∀ k, k < D.length → stepOK meet join G D k = true) (x : Nat)
    (hx : inCert D x = true) : Gen meet join G x := by
  unfold inCert at hx
  rw [List.any_eq_true] at hx
  obtain ⟨s, hs, e⟩ := hx
  rw [Nat.beq_eq] at e
  obtain ⟨k, hk, rfl⟩ := mem_nthS D s hs
  rw [← e]
  exact cert_sound meet join G D h k hk

/-! ## Closure equal to a given list, by a closedness check (used for the controls) -/

/-- Row `k` of the closedness check of `S` (true past the end of the list). -/
def closedAt (meet join : Nat → Nat → Nat) (S : List Nat) (k : Nat) : Bool :=
  !(Nat.blt k S.length) ||
  S.all (fun t => memB (meet (nth S k) t) S && memB (join (nth S k) t) S)

theorem closed_sub (meet join : Nat → Nat → Nat) (G S : List Nat)
    (hG : ∀ g ∈ G, g ∈ S) (hc : ∀ k, k < S.length → closedAt meet join S k = true) (x : Nat)
    (hx : Gen meet join G x) : x ∈ S := by
  have key : ∀ a b, a ∈ S → b ∈ S → meet a b ∈ S ∧ join a b ∈ S := by
    intro a b ha hb
    obtain ⟨k, hk, rfl⟩ := mem_nth S a ha
    have h := hc k hk
    have hlt : Nat.blt k S.length = true := by rw [Nat.blt_eq]; exact hk
    simp only [closedAt, hlt, Bool.not_true, Bool.false_or, List.all_eq_true,
      Bool.and_eq_true, memB_iff] at h
    exact h b hb
  exact gen_pres (fun x => x ∈ S) hG (fun a b ha hb => (key a b ha hb).1)
    (fun a b ha hb => (key a b ha hb).2) hx

/-- Generic statement: the closure of `G` is exactly the list `S`. -/
theorem gen_iff_of_closed (meet join : Nat → Nat → Nat) (G S : List Nat) (D : List Step)
    (hG : ∀ g ∈ G, g ∈ S) (hc : ∀ k, k < S.length → closedAt meet join S k = true)
    (hD : ∀ k, k < D.length → stepOK meet join G D k = true)
    (hS : ∀ k, k < S.length → inCert D (nth S k) = true) (x : Nat) :
    Gen meet join G x ↔ x ∈ S := by
  constructor
  · exact closed_sub meet join G S hG hc x
  · intro hx
    obtain ⟨k, hk, rfl⟩ := mem_nth S x hx
    exact inCert_gen meet join G D hD _ (hS k hk)

/-! ## Building the generators from the note's notation (points numbered from 1) -/

def bitAt (n i j : Nat) : Nat := 2 ^ (n * i + j)

/-- All loops `i -> i`. -/
def loops (n : Nat) : Nat := (List.range n).foldl (fun acc i => Nat.lor acc (bitAt n i i)) 0

/-- Loops plus the listed arrows `(p, q)`, meaning `p -> q`, points numbered from 1. -/
def ofArrows (n : Nat) (arrows : List (Nat × Nat)) : Nat :=
  arrows.foldl (fun acc pq => Nat.lor acc (bitAt n (pq.1 - 1) (pq.2 - 1))) (loops n)

/-- The equivalence whose blocks are the listed blocks (points numbered from 1). -/
def ofBlocks (n : Nat) (blocks : List (List Nat)) : Nat :=
  blocks.foldl (fun acc B =>
    B.foldl (fun acc p => B.foldl (fun acc q => Nat.lor acc (bitAt n (p - 1) (q - 1))) acc) acc) 0

def countB (x : Nat) : List Nat → Nat
  | [] => 0
  | y :: ys => cond (Nat.beq x y) (countB x ys + 1) (countB x ys)

/-- The listed blocks are nonempty and every point `1..n` occurs in exactly one
block, and no other value occurs. -/
def isPartitionB (n : Nat) (blocks : List (List Nat)) : Bool :=
  blocks.all (fun B => !B.isEmpty) &&
  Nat.beq (blocks.flatten.length) n &&
  allRange (fun p => Nat.beq (countB p blocks.flatten) 1) 1 n

/-- First `j` in `[start, start + fuel)` with `p j`, or `start + fuel` if none. -/
def findFrom (p : Nat → Bool) (start : Nat) : Nat → Nat
  | 0 => start
  | f + 1 => cond (p start) start (findFrom p (start + 1) f)

theorem findFrom_spec (p : Nat → Bool) : ∀ (f start k : Nat), start ≤ k → k < start + f →
    p k = true → findFrom p start f ≤ k ∧ p (findFrom p start f) = true := by
  intro f
  induction f with
  | zero => intro start k h1 h2; omega
  | succ f ih =>
    intro start k h1 h2 hk
    unfold findFrom
    cases hs : p start
    · have hne : start ≠ k := by intro e; subst e; rw [hs] at hk; cases hk
      exact ih (start + 1) k (by omega) (by omega) hk
    · exact ⟨h1, hs⟩

theorem findFrom_congr (p q : Nat → Bool) : ∀ (f start : Nat),
    (∀ k, start ≤ k → k < start + f → p k = q k) → findFrom p start f = findFrom q start f := by
  intro f
  induction f with
  | zero => intro _ _; rfl
  | succ f ih =>
    intro start h
    unfold findFrom
    rw [h start (Nat.le_refl _) (by omega)]
    rw [ih (start + 1) (fun k h1 h2 => h k (by omega) (by omega))]

/-- The least point related to `i`: the label of `i`'s block by its least element. -/
def lab (n x i : Nat) : Nat := findFrom (fun j => rel n x i j) 0 n

/-- Number of blocks of an equivalence: points that are the least of their block. -/
def blockCount (n x : Nat) : Nat :=
  (List.range n).foldl (fun c i => cond (Nat.beq (lab n x i) i) (c + 1) c) 0

theorem lab_spec {n x : Nat} (hx : IsEquivalence n x) (i : Nat) (hi : i < n) :
    lab n x i ≤ i ∧ rel n x i (lab n x i) = true :=
  findFrom_spec _ n 0 i (Nat.zero_le _) (by omega) (hx.2.1 i hi)

theorem rel_iff_lab {n x : Nat} (hx : IsEquivalence n x) (i j : Nat) (hi : i < n) (hj : j < n) :
    rel n x i j = Nat.beq (lab n x i) (lab n x j) := by
  have refl := hx.2.1
  have symm := hx.2.2.1
  have trans := hx.2.2.2
  cases hij : rel n x i j
  · -- labels differ
    cases e : Nat.beq (lab n x i) (lab n x j)
    · rfl
    · rw [Nat.beq_eq] at e
      have ⟨hli, hri⟩ := lab_spec hx i hi
      have ⟨hlj, hrj⟩ := lab_spec hx j hj
      have h1 : rel n x (lab n x j) j = true := symm j _ hj (by omega) hrj
      rw [e] at hri
      have := trans i (lab n x j) j hi (by omega) hj hri h1
      rw [hij] at this; cases this
  · -- same block: same row, so same label
    have hrow : ∀ k, 0 ≤ k → k < 0 + n → rel n x i k = rel n x j k := by
      intro k _ hk
      have hk' : k < n := by omega
      cases a : rel n x i k <;> cases b : rel n x j k
      · rfl
      · have := trans i j k hi hj hk' hij b; rw [a] at this; cases this
      · have := trans j i k hj hi hk' (symm i j hi hj hij) a; rw [b] at this; cases this
      · rfl
    have : lab n x i = lab n x j := findFrom_congr _ _ n 0 hrow
    rw [this]; exact (Nat.beq_refl _).symm


/-! ## Small helpers used by the two instances -/

theorem guard_elim {k n : Nat} {p : Bool} (h : (!(Nat.blt k n) || p) = true) (hk : k < n) :
    p = true := by
  have : Nat.blt k n = true := by rw [Nat.blt_eq]; exact hk
  rw [this] at h
  simpa using h

/-- Above `2^m`, every bit of a smaller number is clear. -/
theorem testBit_high {x m b : Nat} (hx : x < 2 ^ m) (hb : m ≤ b) : x.testBit b = false :=
  Nat.testBit_lt_two_pow (Nat.lt_of_lt_of_le hx (Nat.pow_le_pow_right (by decide) hb))

theorem sub_top {x m : Nat} (hx : x < 2 ^ m) : Incl x (2 ^ m - 1) := by
  intro b hb
  rw [Nat.testBit_two_pow_sub_one]
  by_cases h : b < m
  · simp [h]
  · rw [testBit_high hx (by omega)] at hb; cases hb

/-- The meet used throughout: intersection. -/
def meet (a b : Nat) : Nat := Nat.land a b


/-- Every member of `S` is named by the certificate `D`. -/
def coveredB (S : List Nat) (D : List Step) : Bool := S.all (fun s => inCert D s)

/-- Generic control: the closure of `G` is exactly the sorted list `S` of length `n`,
and some element `w` of the lattice (predicate `P`) lies outside it. -/
theorem control (join : Nat → Nat → Nat) (P : Nat → Prop) (Pb : Nat → Bool)
    (hPb : ∀ x, Pb x = true ↔ P x) (G S : List Nat) (D : List Step) (n m w : Nat)
    (hlen : S.length = n) (hsorted : sortedB S = true)
    (hG : G.all (fun g => memB g S) = true)
    (hc : ∀ k, k < n → closedAt meet join S k = true)
    (hDlen : D.length = m) (hD : ∀ k, k < m → stepOK meet join G D k = true)
    (hS : coveredB S D = true) (hw : Pb w = true) (hn : memB w S = false) :
    (∃ l : List Nat, l.Nodup ∧ l.length = n ∧ ∀ x, Gen meet join G x ↔ x ∈ l) ∧
    ¬ ∀ x, P x → Gen meet join G x := by
  have hG' : ∀ g ∈ G, g ∈ S := fun g hg => (memB_iff g S).1 (List.all_eq_true.1 hG g hg)
  have hc' : ∀ k, k < S.length → closedAt meet join S k = true := fun k hk => hc k (hlen ▸ hk)
  have hD' : ∀ k, k < D.length → stepOK meet join G D k = true := fun k hk => hD k (hDlen ▸ hk)
  have hiff := gen_iff_of_closed meet join G S D hG' hc' hD'
    (fun k hk => List.all_eq_true.1 hS _ (nth_mem S k hk))
  refine ⟨⟨S, sortedB_nodup S hsorted, hlen, hiff⟩, ?_⟩
  intro hall
  have hm := (hiff w).1 (hall w ((hPb w).1 hw))
  rw [← memB_iff, hn] at hm
  cases hm

end Czedli
