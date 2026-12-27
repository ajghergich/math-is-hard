import OMAReductions.R_oeis_a351984_R1_H1_R1

/-!
# The symmetric binary inverse problem at order eight

The largest sum of squares of inverse entries is 2670. The maximizers
form a single orbit of size 8 factorial under simultaneous relabeling.

This formalizes the order-eight enumeration at
https://github.com/ajghergich/math-is-hard/tree/main/results/symmetric-binary-inverse-8
using a different covering argument. See that supplement for the witness
of S. Mahajan and the earlier work of Graham and Sloane and of S. Irvine.
The reduction and the integer score formula come from open-math-agents
PRs 356114 and 368429. The order-six and order-seven Lean arguments
in PRs 371826 and 382448 informed the orbit proof and expansion by minors.

We relabel by deleting a vertex of least degree at each stage, breaking
ties by the sum of its neighbors' degrees. We may sort attachments
inside each class of twins. No uniqueness of that labeling is needed.
For each surviving graph we pack its 256 choices of diagonal into the
digits of one natural number. Two sets of finite differences of the
determinant give the squared adjugate norm by a polynomial identity.
The fast bound discards a graph only when every nonsingular choice is
strictly below 2670. Otherwise we check all 256 integer comparisons.
Two choices survive. They are related by a relabeling, and counts of
walks of length three distinguish all eight vertices of the witness.

All enumeration blocks are checked by kernel reduction. The proof tree
partitions Boolean assignments. The choice of block sizes has no logical
role in the argument.
-/

namespace Eight

def B : ℕ := 4294967296

def dig (x k : ℕ) : ℕ := x / 2 ^ (32 * k) % B

def ones : ℕ := (2 ^ (32 * 256) - 1) / (B - 1)

lemma dig_lt (x k : ℕ) : dig x k < B := Nat.mod_lt _ (by decide : 0 < B)

lemma dig_zero (k : ℕ) : dig 0 k = 0 := by simp [dig]

lemma dig_pow (x k : ℕ) : dig x k = x / B ^ k % B := by
  rw [dig, pow_mul]
  rfl

lemma dig_head (x : ℕ) : dig x 0 = x % B := by simp [dig]

lemma dig_succ (x k : ℕ) : dig x (k + 1) = dig (x / B) k := by
  rw [dig_pow, dig_pow, pow_succ', Nat.div_div_eq_div_mul]

lemma dig_add (x y : ℕ) (h : ∀ i : ℕ, dig x i + dig y i < B) (k : ℕ) :
    dig (Nat.add x y) k = dig x k + dig y k := by
  change dig (x + y) k = _
  induction k generalizing x y with
  | zero =>
    have h0 := h 0
    simp only [dig_head] at h0 ⊢
    exact (Nat.add_mod x y B).trans (Nat.mod_eq_of_lt h0)
  | succ k ih =>
    have h0 := h 0
    rw [dig_head, dig_head] at h0
    have he : (x + y) / B = x / B + y / B := by
      unfold B at h0 ⊢
      omega
    rw [dig_succ, dig_succ x, dig_succ y, he]
    apply ih
    intro i
    rw [← dig_succ, ← dig_succ]
    exact h _

lemma le_of_dig_le (x y : ℕ) (h : ∀ i : ℕ, dig y i ≤ dig x i) : y ≤ x := by
  induction y using Nat.strong_induction_on generalizing x with
  | h y ih =>
    by_cases hy : y = 0
    · simp [hy]
    have hq : y / B ≤ x / B := by
      apply ih _ (Nat.div_lt_self (Nat.pos_of_ne_zero hy) (by decide : 1 < B))
      intro i
      rw [← dig_succ, ← dig_succ]
      exact h _
    have h0 := h 0
    rw [dig_head, dig_head] at h0
    unfold B at hq h0
    omega

lemma eq_of_dig_eq (x y : ℕ) (h : ∀ i : ℕ, dig x i = dig y i) : x = y :=
  le_antisymm (le_of_dig_le y x fun i => (h i).le) (le_of_dig_le x y fun i => (h i).ge)

lemma dig_sub (x y : ℕ) (h : ∀ i : ℕ, dig y i ≤ dig x i) (k : ℕ) :
    dig (Nat.sub x y) k = dig x k - dig y k := by
  change dig (x - y) k = _
  induction k generalizing x y with
  | zero =>
    have hxy := le_of_dig_le x y h
    have h0 := h 0
    simp only [dig_head, B] at h0 ⊢
    omega
  | succ k ih =>
    have h0 := h 0
    rw [dig_head, dig_head] at h0
    have he : (x - y) / B = x / B - y / B := by
      unfold B at h0 ⊢
      omega
    rw [dig_succ, dig_succ x, dig_succ y, he]
    apply ih
    intro i
    rw [← dig_succ, ← dig_succ]
    exact h _

lemma dig_mul (x y : ℕ) (h : ∀ i : ℕ, dig x i * y < B) (k : ℕ) :
    dig (Nat.mul x y) k = dig x k * y := by
  change dig (x * y) k = _
  induction k generalizing x with
  | zero =>
    have h0 := h 0
    simp only [dig_head] at h0 ⊢
    rw [← Nat.mod_mul_mod, Nat.mod_eq_of_lt h0]
  | succ k ih =>
    have h0 := h 0
    rw [dig_head] at h0
    have he : (x * y) / B = x / B * y := by
      have he' : x * y = x % B * y + B * (x / B * y) := by
        rw [← mul_assoc, ← add_mul, Nat.mod_add_div]
      rw [he', Nat.add_mul_div_left _ _ (by decide : 0 < B), Nat.div_eq_of_lt h0, zero_add]
    rw [dig_succ, dig_succ x, he]
    apply ih
    intro i
    rw [← dig_succ]
    exact h _

lemma dig_and (x y k : ℕ) :
    dig (Nat.land x y) k = Nat.land (dig x k) (dig y k) := by
  change (x &&& y) / 2 ^ (32 * k) % 2 ^ 32 = _
  rw [Nat.and_div_two_pow, Nat.and_mod_two_pow]
  rfl

lemma dig_or (x y k : ℕ) :
    dig (Nat.lor x y) k = Nat.lor (dig x k) (dig y k) := by
  change (x ||| y) / 2 ^ (32 * k) % 2 ^ 32 = _
  rw [Nat.or_div_two_pow, Nat.or_mod_two_pow]
  rfl

lemma dig_shr (x d k : ℕ) : dig (Nat.shiftRight x (32 * d)) k = dig x (k + d) := by
  rw [Nat.shiftRight_eq', Nat.shiftRight_eq_div_pow, dig, dig, Nat.div_div_eq_div_mul,
    ← pow_add, Nat.mul_add, add_comm (32 * d)]

lemma dig_shl (x d k : ℕ) :
    dig (Nat.shiftLeft x (32 * d)) k = if d ≤ k then dig x (k - d) else 0 := by
  rw [Nat.shiftLeft_eq', Nat.shiftLeft_eq, pow_mul, show (2 : ℕ)^32 = B by rfl, dig_pow]
  split
  · next h =>
      rw [show B ^ k = B ^ d * B ^ (k - d) by rw [← pow_add, Nat.add_sub_of_le h],
        ← Nat.div_div_eq_div_mul, Nat.mul_div_cancel _ (pow_pos (by decide : 0 < B) _),
        dig_pow]
  · next h =>
      obtain ⟨n, hn⟩ := Nat.exists_eq_add_of_le (show k + 1 ≤ d by omega)
      have he : x * B ^ d = x * B ^ n * B * B ^ k := by
        rw [hn, pow_add, pow_succ]
        ac_rfl
      rw [he, Nat.mul_div_cancel _ (pow_pos (by decide : 0 < B) _), Nat.mul_mod_left]

lemma dig_geom (n k : ℕ) :
    dig (∑ i ∈ Finset.range n, B ^ i) k = if k < n then 1 else 0 := by
  induction n generalizing k with
  | zero => simp [dig_zero]
  | succ n ih =>
    rw [geom_sum_succ, add_comm]
    cases k with
    | zero => rw [dig_head, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt (by decide : 1 < B),
        if_pos (Nat.zero_lt_succ n)]
    | succ k =>
      rw [dig_succ, Nat.add_mul_div_left _ _ (by decide : 0 < B),
        Nat.div_eq_of_lt (by decide : 1 < B), zero_add, ih]
      simp only [Nat.succ_lt_succ_iff]

lemma dig_ones (k : ℕ) : dig ones k = if k < 256 then 1 else 0 := by
  rw [ones, pow_mul, show (2 : ℕ)^32 = B by rfl, ← Nat.geomSum_eq (by decide : 2 ≤ B),
    dig_geom]

end Eight

namespace Eight

def Fits (m x : ℕ) : Prop := (∀ k : ℕ, dig x k ≤ 2*m) ∧ (∀ k : ℕ, 256 ≤ k → dig x k = 0)

def valAt (m x k : ℕ) : ℤ := (dig x k : ℤ) - m

def rep (m : ℕ) : ℕ := Nat.mul ones m

def full : ℕ := rep 4294967295

def hiMask (i : Fin 8) : ℕ :=
  Nat.mul (Nat.div full (Nat.add (Nat.shiftLeft 1 (32*2^i.val)) 1)) (Nat.shiftLeft 1 (32*2^i.val))

def loMask (i : Fin 8) : ℕ := Nat.sub full (hiMask i)

def dmat (A : Matrix (Fin 8) (Fin 8) Bool) (k : ℕ) : Matrix (Fin 8) (Fin 8) ℤ :=
  fun i j => if i = j then (Nat.testBit k i.val).toInt else (A i j).toInt

lemma dig_rep (m : ℕ) (h : m < B) (k : ℕ) :
    dig (rep m) k = if k < 256 then m else 0 := by
  have hm : ∀ i, dig ones i * m < B := by
    intro i
    rw [dig_ones]
    split <;> simp [h, show 0 < B by decide]
  rw [rep, dig_mul _ _ hm, dig_ones]
  split <;> simp

set_option maxHeartbeats 4000000 in
private theorem masks_ok : ∀ i : Fin 8, ∀ k : Fin 256,
    dig (hiMask i) k.val = (if k.val.testBit i.val then 4294967295 else 0) ∧
    dig (loMask i) k.val = (if k.val.testBit i.val then 0 else 4294967295) := by
  decide +kernel

lemma dig_hi (i : Fin 8) (k : ℕ) (h : k < 256) :
    dig (hiMask i) k = if k.testBit i.val then 4294967295 else 0 :=
  (masks_ok i ⟨k,h⟩).1

lemma dig_lo (i : Fin 8) (k : ℕ) (h : k < 256) :
    dig (loMask i) k = if k.testBit i.val then 0 else 4294967295 :=
  (masks_ok i ⟨k,h⟩).2

end Eight

namespace Eight

def pickP (m a v : ℕ) : ℕ :=
  cond (Nat.beq a 0) (rep m)
    (cond (Nat.beq a full) v
      (Nat.sub (Nat.add (Nat.land a v) (rep m)) (Nat.land a (rep m))))

def pickN (m a v : ℕ) : ℕ :=
  Nat.sub (rep (Nat.mul 2 m)) (pickP m a v)

def enBit (x : Bool) : ℕ := cond x full 0

def pd1 (a : ℕ) : ℕ := Nat.add ones (Nat.land a ones)

def BC (m v : ℕ) (f : ℕ → ℤ) : Prop :=
  Fits m v ∧ ∀ k : ℕ, k < 256 → valAt m v k = f k

def BitC (a : ℕ) (f : ℕ → ℤ) : Prop :=
  ∀ k : ℕ, k < 256 → (dig a k = 0 ∧ f k = 0) ∨ (dig a k = 4294967295 ∧ f k = 1)

def cell (A : Matrix (Fin 8) (Fin 8) Bool) (i j : Fin 8) : ℕ :=
  if i = j then hiMask i else enBit (A i j)

variable {m n a v w : ℕ} {f g : ℕ → ℤ}

lemma cell_spec (A : Matrix (Fin 8) (Fin 8) Bool) (i j : Fin 8) :
    BitC (cell A i j) (fun k => dmat A k i j) := by
  intro k hk
  by_cases he : i = j
  · simp only [cell, dmat, if_pos he, dig_hi _ _ hk]
    cases k.testBit i.val <;> simp
  · simp only [cell, dmat, if_neg he]
    cases A i j <;> simp [enBit, full, dig_rep _ (by decide : 4294967295 < B), hk, dig_zero]

lemma bc_intro (h : ∀ k, k < 256 → dig v k ≤ 2*m ∧ valAt m v k = f k)
    (hz : ∀ k, 256 ≤ k → dig v k = 0) : BC m v f := by
  refine ⟨⟨?_, hz⟩, fun k hk => (h k hk).2⟩
  intro k
  rcases lt_or_ge k 256 with hk | hk
  · exact (h k hk).1
  · rw [hz k hk]
    exact Nat.zero_le _

lemma cAdd (hv : BC m v f) (hw : BC n w g) (hm : m + n ≤ 40320) :
    BC (m+n) (Nat.add v w) (fun k => f k + g k) := by
  have hadd : ∀ i, dig v i + dig w i < B := by
    intro i
    have hv' := hv.1.1 i
    have hw' := hw.1.1 i
    unfold B
    omega
  apply bc_intro
  · intro k hk
    have hv' := hv.1.1 k
    have hw' := hw.1.1 k
    rw [← hv.2 k hk, ← hw.2 k hk]
    unfold valAt
    rw [dig_add _ _ hadd]
    omega
  · intro k hk
    rw [dig_add _ _ hadd, hv.1.2 k hk, hw.1.2 k hk, add_zero]

lemma mask_dig (v k : ℕ) : 4294967295 &&& dig v k = dig v k := by
  rw [Nat.and_comm]
  exact Nat.and_two_pow_sub_one_of_lt_two_pow (n := 32) (dig_lt v k)

lemma pickP_dig (a : ℕ) (hv : Fits m v) (hm : m ≤ 40320) (k : ℕ) :
    dig (pickP m a v) k =
      (dig a k &&& dig v k) + dig (rep m) k - (dig a k &&& dig (rep m) k) := by
  have hb : m < B := by unfold B; omega
  unfold pickP
  cases hz : Nat.beq a 0 with
  | true =>
    rw [Nat.eq_of_beq_eq_true hz, dig_zero]
    simp
  | false =>
    cases hf : Nat.beq a full with
    | true =>
      change dig v k = _
      rw [Nat.eq_of_beq_eq_true hf, full, dig_rep _ (by decide)]
      split
      · rw [mask_dig, mask_dig, Nat.add_sub_cancel]
      · next hk =>
        rw [hv.2 k (by omega), dig_rep _ hb, if_neg hk]
        simp
    | false =>
      have hadd : ∀ i, dig (Nat.land a v) i + dig (rep m) i < B := by
        intro i
        rw [dig_and, Nat.land_eq, dig_rep _ hb]
        have hi := Nat.and_le_right (n := dig a i) (m := dig v i)
        have hv' := hv.1 i
        unfold B
        split <;> omega
      have hsub : ∀ i, dig (Nat.land a (rep m)) i ≤ dig (Nat.add (Nat.land a v) (rep m)) i := by
        intro i
        rw [dig_add _ _ hadd, dig_and, Nat.land_eq]
        exact Nat.and_le_right.trans (Nat.le_add_left _ _)
      change dig (Nat.sub (Nat.add (Nat.land a v) (rep m)) (Nat.land a (rep m))) k = _
      rw [dig_sub _ _ hsub, dig_add _ _ hadd, dig_and, dig_and, Nat.land_eq, Nat.land_eq]

lemma cPos (ha : BitC a f) (hv : BC m v g) (hm : m ≤ 40320) :
    BC m (pickP m a v) (fun k => f k * g k) := by
  have hb : m < B := by unfold B; omega
  apply bc_intro
  · intro k hk
    rw [← hv.2 k hk]
    unfold valAt
    rw [pickP_dig _ hv.1 hm]
    rcases ha k hk with ⟨hd,hf⟩ | ⟨hd,hf⟩
    · rw [hd, hf, Nat.zero_and, Nat.zero_and, dig_rep _ hb, if_pos hk, zero_mul]
      omega
    · rw [hd, hf, mask_dig, mask_dig, Nat.add_sub_cancel, one_mul]
      exact ⟨hv.1.1 k, rfl⟩
  · intro k hk
    rw [pickP_dig _ hv.1 hm, hv.1.2 k hk, dig_rep _ hb, if_neg (not_lt.mpr hk)]
    simp

lemma cNeg (ha : BitC a f) (hv : BC m v g) (hm : m ≤ 40320) :
    BC m (pickN m a v) (fun k => -(f k * g k)) := by
  have hp := cPos ha hv hm
  have hb : 2*m < B := by unfold B; omega
  have hs : ∀ i, dig (pickP m a v) i ≤ dig (rep (2*m)) i := by
    intro i
    rw [dig_rep _ hb]
    split
    · exact hp.1.1 i
    · next h => exact (hp.1.2 i (by omega)).le
  rw [pickN, show Nat.mul 2 m = 2*m by rfl]
  apply bc_intro
  · intro k hk
    have he : valAt m (pickP m a v) k = f k * g k := hp.2 k hk
    rw [← he]
    unfold valAt
    rw [dig_sub _ _ hs, dig_rep _ hb, if_pos hk]
    have hi := hp.1.1 k
    omega
  · intro k hk
    rw [dig_sub _ _ hs, dig_rep _ hb, if_neg (not_lt.mpr hk), Nat.zero_sub]

lemma pd1_spec (ha : BitC a f) : BC 1 (pd1 a) f := by
  have hadd : ∀ i, dig ones i + dig (Nat.land a ones) i < B := by
    intro i
    rw [dig_and, Nat.land_eq]
    have hi := Nat.and_le_right (n := dig a i) (m := dig ones i)
    have ho : dig ones i ≤ 1 := by
      rw [dig_ones]
      split <;> decide
    unfold B
    omega
  unfold pd1
  apply bc_intro
  · intro k hk
    unfold valAt
    rw [dig_add _ _ hadd, dig_and, Nat.land_eq]
    rcases ha k hk with ⟨hd,hf⟩ | ⟨hd,hf⟩
    · rw [hd, hf, Nat.zero_and, dig_ones, if_pos hk]
      decide
    · rw [hd, hf, mask_dig, dig_ones, if_pos hk]
      decide
  · intro k hk
    rw [dig_add _ _ hadd, dig_and, Nat.land_eq, dig_ones, if_neg (not_lt.mpr hk), Nat.and_zero,
      add_zero]

end Eight

namespace Eight
/- Laplace expansion. The alternating sums follow the finite-minor
   proof strategy in open-math-agents PR 382448.
   Here one natural number carries the answers for all 256 diagonals.
   Each entry selects a full mask or a zero mask in each lane.
   A minor of order n uses an unsigned offset of n factorial. -/
def pd2 (a00 a01 a10 a11 : ℕ) : ℕ :=
  (Nat.add (pickP 1 a00 (pd1 a11)) (pickN 1 a01 (pd1 a10)))

def pd3 (a00 a01 a02 a10 a11 a12 a20 a21 a22 : ℕ) : ℕ :=
  (Nat.add (Nat.add (pickP 2 a00 (pd2 a11 a12 a21 a22)) (pickN 2 a01 (pd2 a10 a12 a20 a22))) (pickP 2 a02 (pd2 a10 a11 a20 a21)))

def pd4 (a00 a01 a02 a03 a10 a11 a12 a13 a20 a21 a22 a23 a30 a31 a32 a33 : ℕ) : ℕ :=
  (Nat.add (Nat.add (Nat.add (pickP 6 a00 (pd3 a11 a12 a13 a21 a22 a23 a31 a32 a33)) (pickN 6 a01 (pd3 a10 a12 a13 a20 a22 a23 a30 a32 a33))) (pickP 6 a02 (pd3 a10 a11 a13 a20 a21 a23 a30 a31 a33))) (pickN 6 a03 (pd3 a10 a11 a12 a20 a21 a22 a30 a31 a32)))

def pd5 (a00 a01 a02 a03 a04 a10 a11 a12 a13 a14 a20 a21 a22 a23 a24 a30 a31 a32 a33 a34 a40 a41 a42 a43 a44 : ℕ) : ℕ :=
  (Nat.add (Nat.add (Nat.add (Nat.add (pickP 24 a00 (pd4 a11 a12 a13 a14 a21 a22 a23 a24 a31 a32 a33 a34 a41 a42 a43 a44)) (pickN 24 a01 (pd4 a10 a12 a13 a14 a20 a22 a23 a24 a30 a32 a33 a34 a40 a42 a43 a44))) (pickP 24 a02 (pd4 a10 a11 a13 a14 a20 a21 a23 a24 a30 a31 a33 a34 a40 a41 a43 a44))) (pickN 24 a03 (pd4 a10 a11 a12 a14 a20 a21 a22 a24 a30 a31 a32 a34 a40 a41 a42 a44))) (pickP 24 a04 (pd4 a10 a11 a12 a13 a20 a21 a22 a23 a30 a31 a32 a33 a40 a41 a42 a43)))

def pd6 (a00 a01 a02 a03 a04 a05 a10 a11 a12 a13 a14 a15 a20 a21 a22 a23 a24 a25 a30 a31 a32 a33 a34 a35 a40 a41 a42 a43 a44 a45 a50 a51 a52 a53 a54 a55 : ℕ) : ℕ :=
  (Nat.add (Nat.add (Nat.add (Nat.add (Nat.add (pickP 120 a00 (pd5 a11 a12 a13 a14 a15 a21 a22 a23 a24 a25 a31 a32 a33 a34 a35 a41 a42 a43 a44 a45 a51 a52 a53 a54 a55)) (pickN 120 a01 (pd5 a10 a12 a13 a14 a15 a20 a22 a23 a24 a25 a30 a32 a33 a34 a35 a40 a42 a43 a44 a45 a50 a52 a53 a54 a55))) (pickP 120 a02 (pd5 a10 a11 a13 a14 a15 a20 a21 a23 a24 a25 a30 a31 a33 a34 a35 a40 a41 a43 a44 a45 a50 a51 a53 a54 a55))) (pickN 120 a03 (pd5 a10 a11 a12 a14 a15 a20 a21 a22 a24 a25 a30 a31 a32 a34 a35 a40 a41 a42 a44 a45 a50 a51 a52 a54 a55))) (pickP 120 a04 (pd5 a10 a11 a12 a13 a15 a20 a21 a22 a23 a25 a30 a31 a32 a33 a35 a40 a41 a42 a43 a45 a50 a51 a52 a53 a55))) (pickN 120 a05 (pd5 a10 a11 a12 a13 a14 a20 a21 a22 a23 a24 a30 a31 a32 a33 a34 a40 a41 a42 a43 a44 a50 a51 a52 a53 a54)))

def pd7 (a00 a01 a02 a03 a04 a05 a06 a10 a11 a12 a13 a14 a15 a16 a20 a21 a22 a23 a24 a25 a26 a30 a31 a32 a33 a34 a35 a36 a40 a41 a42 a43 a44 a45 a46 a50 a51 a52 a53 a54 a55 a56 a60 a61 a62 a63 a64 a65 a66 : ℕ) : ℕ :=
  (Nat.add (Nat.add (Nat.add (Nat.add (Nat.add (Nat.add (pickP 720 a00 (pd6 a11 a12 a13 a14 a15 a16 a21 a22 a23 a24 a25 a26 a31 a32 a33 a34 a35 a36 a41 a42 a43 a44 a45 a46 a51 a52 a53 a54 a55 a56 a61 a62 a63 a64 a65 a66)) (pickN 720 a01 (pd6 a10 a12 a13 a14 a15 a16 a20 a22 a23 a24 a25 a26 a30 a32 a33 a34 a35 a36 a40 a42 a43 a44 a45 a46 a50 a52 a53 a54 a55 a56 a60 a62 a63 a64 a65 a66))) (pickP 720 a02 (pd6 a10 a11 a13 a14 a15 a16 a20 a21 a23 a24 a25 a26 a30 a31 a33 a34 a35 a36 a40 a41 a43 a44 a45 a46 a50 a51 a53 a54 a55 a56 a60 a61 a63 a64 a65 a66))) (pickN 720 a03 (pd6 a10 a11 a12 a14 a15 a16 a20 a21 a22 a24 a25 a26 a30 a31 a32 a34 a35 a36 a40 a41 a42 a44 a45 a46 a50 a51 a52 a54 a55 a56 a60 a61 a62 a64 a65 a66))) (pickP 720 a04 (pd6 a10 a11 a12 a13 a15 a16 a20 a21 a22 a23 a25 a26 a30 a31 a32 a33 a35 a36 a40 a41 a42 a43 a45 a46 a50 a51 a52 a53 a55 a56 a60 a61 a62 a63 a65 a66))) (pickN 720 a05 (pd6 a10 a11 a12 a13 a14 a16 a20 a21 a22 a23 a24 a26 a30 a31 a32 a33 a34 a36 a40 a41 a42 a43 a44 a46 a50 a51 a52 a53 a54 a56 a60 a61 a62 a63 a64 a66))) (pickP 720 a06 (pd6 a10 a11 a12 a13 a14 a15 a20 a21 a22 a23 a24 a25 a30 a31 a32 a33 a34 a35 a40 a41 a42 a43 a44 a45 a50 a51 a52 a53 a54 a55 a60 a61 a62 a63 a64 a65)))

def pd8 (a00 a01 a02 a03 a04 a05 a06 a07 a10 a11 a12 a13 a14 a15 a16 a17 a20 a21 a22 a23 a24 a25 a26 a27 a30 a31 a32 a33 a34 a35 a36 a37 a40 a41 a42 a43 a44 a45 a46 a47 a50 a51 a52 a53 a54 a55 a56 a57 a60 a61 a62 a63 a64 a65 a66 a67 a70 a71 a72 a73 a74 a75 a76 a77 : ℕ) : ℕ :=
  (Nat.add (Nat.add (Nat.add (Nat.add (Nat.add (Nat.add (Nat.add (pickP 5040 a00 (pd7 a11 a12 a13 a14 a15 a16 a17 a21 a22 a23 a24 a25 a26 a27 a31 a32 a33 a34 a35 a36 a37 a41 a42 a43 a44 a45 a46 a47 a51 a52 a53 a54 a55 a56 a57 a61 a62 a63 a64 a65 a66 a67 a71 a72 a73 a74 a75 a76 a77)) (pickN 5040 a01 (pd7 a10 a12 a13 a14 a15 a16 a17 a20 a22 a23 a24 a25 a26 a27 a30 a32 a33 a34 a35 a36 a37 a40 a42 a43 a44 a45 a46 a47 a50 a52 a53 a54 a55 a56 a57 a60 a62 a63 a64 a65 a66 a67 a70 a72 a73 a74 a75 a76 a77))) (pickP 5040 a02 (pd7 a10 a11 a13 a14 a15 a16 a17 a20 a21 a23 a24 a25 a26 a27 a30 a31 a33 a34 a35 a36 a37 a40 a41 a43 a44 a45 a46 a47 a50 a51 a53 a54 a55 a56 a57 a60 a61 a63 a64 a65 a66 a67 a70 a71 a73 a74 a75 a76 a77))) (pickN 5040 a03 (pd7 a10 a11 a12 a14 a15 a16 a17 a20 a21 a22 a24 a25 a26 a27 a30 a31 a32 a34 a35 a36 a37 a40 a41 a42 a44 a45 a46 a47 a50 a51 a52 a54 a55 a56 a57 a60 a61 a62 a64 a65 a66 a67 a70 a71 a72 a74 a75 a76 a77))) (pickP 5040 a04 (pd7 a10 a11 a12 a13 a15 a16 a17 a20 a21 a22 a23 a25 a26 a27 a30 a31 a32 a33 a35 a36 a37 a40 a41 a42 a43 a45 a46 a47 a50 a51 a52 a53 a55 a56 a57 a60 a61 a62 a63 a65 a66 a67 a70 a71 a72 a73 a75 a76 a77))) (pickN 5040 a05 (pd7 a10 a11 a12 a13 a14 a16 a17 a20 a21 a22 a23 a24 a26 a27 a30 a31 a32 a33 a34 a36 a37 a40 a41 a42 a43 a44 a46 a47 a50 a51 a52 a53 a54 a56 a57 a60 a61 a62 a63 a64 a66 a67 a70 a71 a72 a73 a74 a76 a77))) (pickP 5040 a06 (pd7 a10 a11 a12 a13 a14 a15 a17 a20 a21 a22 a23 a24 a25 a27 a30 a31 a32 a33 a34 a35 a37 a40 a41 a42 a43 a44 a45 a47 a50 a51 a52 a53 a54 a55 a57 a60 a61 a62 a63 a64 a65 a67 a70 a71 a72 a73 a74 a75 a77))) (pickN 5040 a07 (pd7 a10 a11 a12 a13 a14 a15 a16 a20 a21 a22 a23 a24 a25 a26 a30 a31 a32 a33 a34 a35 a36 a40 a41 a42 a43 a44 a45 a46 a50 a51 a52 a53 a54 a55 a56 a60 a61 a62 a63 a64 a65 a66 a70 a71 a72 a73 a74 a75 a76)))

def packedD (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 x21 x22 x23 x24 x25 x26 x27 : Bool) : ℕ :=
  pd8 (hiMask 0) (enBit x0) (enBit x1) (enBit x3) (enBit x6) (enBit x10) (enBit x15) (enBit x21) (enBit x0) (hiMask 1) (enBit x2) (enBit x4) (enBit x7) (enBit x11) (enBit x16) (enBit x22) (enBit x1) (enBit x2) (hiMask 2) (enBit x5) (enBit x8) (enBit x12) (enBit x17) (enBit x23) (enBit x3) (enBit x4) (enBit x5) (hiMask 3) (enBit x9) (enBit x13) (enBit x18) (enBit x24) (enBit x6) (enBit x7) (enBit x8) (enBit x9) (hiMask 4) (enBit x14) (enBit x19) (enBit x25) (enBit x10) (enBit x11) (enBit x12) (enBit x13) (enBit x14) (hiMask 5) (enBit x20) (enBit x26) (enBit x15) (enBit x16) (enBit x17) (enBit x18) (enBit x19) (enBit x20) (hiMask 6) (enBit x27) (enBit x21) (enBit x22) (enBit x23) (enBit x24) (enBit x25) (enBit x26) (enBit x27) (hiMask 7)

private lemma bc_change {m v : ℕ} {f g : ℕ → ℤ} (h : BC m v f) (he : ∀ k, f k = g k) :
    BC m v g := by rw [← funext he]; exact h

private lemma mat1 (A : Matrix (Fin 8) (Fin 8) Bool) (r c : Fin 1 → Fin 8) :
    BC 1 (pd1 (cell A (r 0) (c 0))) (fun k => ((dmat A k).submatrix r c).det) := by
  refine bc_change (pd1_spec (cell_spec A (r 0) (c 0))) ?_
  intro k
  rw [Matrix.det_fin_one]
  rfl

private lemma addUp2 (f : Fin 2 → ℤ) :
    (∑ i, f i) = f 0 + f 1 := by
  simp [Fin.sum_univ_succ]

set_option maxHeartbeats 2800000 in
private lemma mat2 (A : Matrix (Fin 8) (Fin 8) Bool) (r c : Fin 2 → Fin 8) :
    BC 2 (pd2 (cell A (r 0) (c 0)) (cell A (r 0) (c 1))
        (cell A (r 1) (c 0)) (cell A (r 1) (c 1)))
      (fun k => ((dmat A k).submatrix r c).det) := by
  have h0 := cPos (cell_spec A (r 0) (c 0)) (mat1 A (r ∘ Fin.succ) (c ∘ (0 : Fin 2).succAbove)) (by decide)
  have h1 := cNeg (cell_spec A (r 0) (c 1)) (mat1 A (r ∘ Fin.succ) (c ∘ (1 : Fin 2).succAbove)) (by decide)
  refine bc_change (cAdd h0 h1 (by decide)) ?_
  intro k
  conv_rhs => rw [Matrix.det_succ_row_zero, addUp2]
  have hsub : ∀ j : Fin 2,
      (((dmat A k).submatrix r c).submatrix Fin.succ j.succAbove) =
        (dmat A k).submatrix (r ∘ Fin.succ) (c ∘ j.succAbove) := by
    intro j
    rfl
  simp only [hsub, Matrix.submatrix_apply]
  norm_num

private lemma addUp3 (f : Fin 3 → ℤ) :
    (∑ i, f i) = f 0 + f 1 + f 2 := by
  simp [Fin.sum_univ_succ, add_assoc]

set_option maxHeartbeats 2800000 in
private lemma mat3 (A : Matrix (Fin 8) (Fin 8) Bool) (r c : Fin 3 → Fin 8) :
    BC 6 (pd3 (cell A (r 0) (c 0)) (cell A (r 0) (c 1)) (cell A (r 0) (c 2))
        (cell A (r 1) (c 0)) (cell A (r 1) (c 1)) (cell A (r 1) (c 2))
        (cell A (r 2) (c 0)) (cell A (r 2) (c 1)) (cell A (r 2) (c 2)))
      (fun k => ((dmat A k).submatrix r c).det) := by
  have h0 := cPos (cell_spec A (r 0) (c 0)) (mat2 A (r ∘ Fin.succ) (c ∘ (0 : Fin 3).succAbove)) (by decide)
  have h1 := cNeg (cell_spec A (r 0) (c 1)) (mat2 A (r ∘ Fin.succ) (c ∘ (1 : Fin 3).succAbove)) (by decide)
  have h2 := cPos (cell_spec A (r 0) (c 2)) (mat2 A (r ∘ Fin.succ) (c ∘ (2 : Fin 3).succAbove)) (by decide)
  refine bc_change (cAdd (cAdd h0 h1 (by decide)) h2 (by decide)) ?_
  intro k
  conv_rhs => rw [Matrix.det_succ_row_zero, addUp3]
  have hsub : ∀ j : Fin 3,
      (((dmat A k).submatrix r c).submatrix Fin.succ j.succAbove) =
        (dmat A k).submatrix (r ∘ Fin.succ) (c ∘ j.succAbove) := by
    intro j
    rfl
  simp only [hsub, Matrix.submatrix_apply]
  norm_num

private lemma addUp4 (f : Fin 4 → ℤ) :
    (∑ i, f i) = f 0 + f 1 + f 2 + f 3 := by
  simp [Fin.sum_univ_succ, add_assoc]

set_option maxHeartbeats 2800000 in
private lemma mat4 (A : Matrix (Fin 8) (Fin 8) Bool) (r c : Fin 4 → Fin 8) :
    BC 24 (pd4 (cell A (r 0) (c 0)) (cell A (r 0) (c 1)) (cell A (r 0) (c 2)) (cell A (r 0) (c 3))
        (cell A (r 1) (c 0)) (cell A (r 1) (c 1)) (cell A (r 1) (c 2)) (cell A (r 1) (c 3))
        (cell A (r 2) (c 0)) (cell A (r 2) (c 1)) (cell A (r 2) (c 2)) (cell A (r 2) (c 3))
        (cell A (r 3) (c 0)) (cell A (r 3) (c 1)) (cell A (r 3) (c 2)) (cell A (r 3) (c 3)))
      (fun k => ((dmat A k).submatrix r c).det) := by
  have h0 := cPos (cell_spec A (r 0) (c 0)) (mat3 A (r ∘ Fin.succ) (c ∘ (0 : Fin 4).succAbove)) (by decide)
  have h1 := cNeg (cell_spec A (r 0) (c 1)) (mat3 A (r ∘ Fin.succ) (c ∘ (1 : Fin 4).succAbove)) (by decide)
  have h2 := cPos (cell_spec A (r 0) (c 2)) (mat3 A (r ∘ Fin.succ) (c ∘ (2 : Fin 4).succAbove)) (by decide)
  have h3 := cNeg (cell_spec A (r 0) (c 3)) (mat3 A (r ∘ Fin.succ) (c ∘ (3 : Fin 4).succAbove)) (by decide)
  refine bc_change (cAdd (cAdd (cAdd h0 h1 (by decide)) h2 (by decide)) h3 (by decide)) ?_
  intro k
  conv_rhs => rw [Matrix.det_succ_row_zero, addUp4]
  have hsub : ∀ j : Fin 4,
      (((dmat A k).submatrix r c).submatrix Fin.succ j.succAbove) =
        (dmat A k).submatrix (r ∘ Fin.succ) (c ∘ j.succAbove) := by
    intro j
    rfl
  simp only [hsub, Matrix.submatrix_apply]
  norm_num

private lemma addUp5 (f : Fin 5 → ℤ) :
    (∑ i, f i) = f 0 + f 1 + f 2 + f 3 + f 4 := by
  simp [Fin.sum_univ_succ, add_assoc]

set_option maxHeartbeats 2800000 in
private lemma mat5 (A : Matrix (Fin 8) (Fin 8) Bool) (r c : Fin 5 → Fin 8) :
    BC 120 (pd5 (cell A (r 0) (c 0)) (cell A (r 0) (c 1)) (cell A (r 0) (c 2)) (cell A (r 0) (c 3)) (cell A (r 0) (c 4))
        (cell A (r 1) (c 0)) (cell A (r 1) (c 1)) (cell A (r 1) (c 2)) (cell A (r 1) (c 3)) (cell A (r 1) (c 4))
        (cell A (r 2) (c 0)) (cell A (r 2) (c 1)) (cell A (r 2) (c 2)) (cell A (r 2) (c 3)) (cell A (r 2) (c 4))
        (cell A (r 3) (c 0)) (cell A (r 3) (c 1)) (cell A (r 3) (c 2)) (cell A (r 3) (c 3)) (cell A (r 3) (c 4))
        (cell A (r 4) (c 0)) (cell A (r 4) (c 1)) (cell A (r 4) (c 2)) (cell A (r 4) (c 3)) (cell A (r 4) (c 4)))
      (fun k => ((dmat A k).submatrix r c).det) := by
  have h0 := cPos (cell_spec A (r 0) (c 0)) (mat4 A (r ∘ Fin.succ) (c ∘ (0 : Fin 5).succAbove)) (by decide)
  have h1 := cNeg (cell_spec A (r 0) (c 1)) (mat4 A (r ∘ Fin.succ) (c ∘ (1 : Fin 5).succAbove)) (by decide)
  have h2 := cPos (cell_spec A (r 0) (c 2)) (mat4 A (r ∘ Fin.succ) (c ∘ (2 : Fin 5).succAbove)) (by decide)
  have h3 := cNeg (cell_spec A (r 0) (c 3)) (mat4 A (r ∘ Fin.succ) (c ∘ (3 : Fin 5).succAbove)) (by decide)
  have h4 := cPos (cell_spec A (r 0) (c 4)) (mat4 A (r ∘ Fin.succ) (c ∘ (4 : Fin 5).succAbove)) (by decide)
  refine bc_change (cAdd (cAdd (cAdd (cAdd h0 h1 (by decide)) h2 (by decide)) h3 (by decide)) h4 (by decide)) ?_
  intro k
  conv_rhs => rw [Matrix.det_succ_row_zero, addUp5]
  have hsub : ∀ j : Fin 5,
      (((dmat A k).submatrix r c).submatrix Fin.succ j.succAbove) =
        (dmat A k).submatrix (r ∘ Fin.succ) (c ∘ j.succAbove) := by
    intro j
    rfl
  simp only [hsub, Matrix.submatrix_apply]
  norm_num

private lemma addUp6 (f : Fin 6 → ℤ) :
    (∑ i, f i) = f 0 + f 1 + f 2 + f 3 + f 4 + f 5 := by
  simp [Fin.sum_univ_succ, add_assoc]

set_option maxHeartbeats 2800000 in
private lemma mat6 (A : Matrix (Fin 8) (Fin 8) Bool) (r c : Fin 6 → Fin 8) :
    BC 720 (pd6 (cell A (r 0) (c 0)) (cell A (r 0) (c 1)) (cell A (r 0) (c 2)) (cell A (r 0) (c 3)) (cell A (r 0) (c 4)) (cell A (r 0) (c 5))
        (cell A (r 1) (c 0)) (cell A (r 1) (c 1)) (cell A (r 1) (c 2)) (cell A (r 1) (c 3)) (cell A (r 1) (c 4)) (cell A (r 1) (c 5))
        (cell A (r 2) (c 0)) (cell A (r 2) (c 1)) (cell A (r 2) (c 2)) (cell A (r 2) (c 3)) (cell A (r 2) (c 4)) (cell A (r 2) (c 5))
        (cell A (r 3) (c 0)) (cell A (r 3) (c 1)) (cell A (r 3) (c 2)) (cell A (r 3) (c 3)) (cell A (r 3) (c 4)) (cell A (r 3) (c 5))
        (cell A (r 4) (c 0)) (cell A (r 4) (c 1)) (cell A (r 4) (c 2)) (cell A (r 4) (c 3)) (cell A (r 4) (c 4)) (cell A (r 4) (c 5))
        (cell A (r 5) (c 0)) (cell A (r 5) (c 1)) (cell A (r 5) (c 2)) (cell A (r 5) (c 3)) (cell A (r 5) (c 4)) (cell A (r 5) (c 5)))
      (fun k => ((dmat A k).submatrix r c).det) := by
  have h0 := cPos (cell_spec A (r 0) (c 0)) (mat5 A (r ∘ Fin.succ) (c ∘ (0 : Fin 6).succAbove)) (by decide)
  have h1 := cNeg (cell_spec A (r 0) (c 1)) (mat5 A (r ∘ Fin.succ) (c ∘ (1 : Fin 6).succAbove)) (by decide)
  have h2 := cPos (cell_spec A (r 0) (c 2)) (mat5 A (r ∘ Fin.succ) (c ∘ (2 : Fin 6).succAbove)) (by decide)
  have h3 := cNeg (cell_spec A (r 0) (c 3)) (mat5 A (r ∘ Fin.succ) (c ∘ (3 : Fin 6).succAbove)) (by decide)
  have h4 := cPos (cell_spec A (r 0) (c 4)) (mat5 A (r ∘ Fin.succ) (c ∘ (4 : Fin 6).succAbove)) (by decide)
  have h5 := cNeg (cell_spec A (r 0) (c 5)) (mat5 A (r ∘ Fin.succ) (c ∘ (5 : Fin 6).succAbove)) (by decide)
  refine bc_change (cAdd (cAdd (cAdd (cAdd (cAdd h0 h1 (by decide)) h2 (by decide)) h3 (by decide)) h4 (by decide)) h5 (by decide)) ?_
  intro k
  conv_rhs => rw [Matrix.det_succ_row_zero, addUp6]
  have hsub : ∀ j : Fin 6,
      (((dmat A k).submatrix r c).submatrix Fin.succ j.succAbove) =
        (dmat A k).submatrix (r ∘ Fin.succ) (c ∘ j.succAbove) := by
    intro j
    rfl
  simp only [hsub, Matrix.submatrix_apply]
  norm_num

private lemma addUp7 (f : Fin 7 → ℤ) :
    (∑ i, f i) = f 0 + f 1 + f 2 + f 3 + f 4 + f 5 + f 6 := by
  simp [Fin.sum_univ_succ, add_assoc]

set_option maxHeartbeats 2800000 in
private lemma mat7 (A : Matrix (Fin 8) (Fin 8) Bool) (r c : Fin 7 → Fin 8) :
    BC 5040 (pd7 (cell A (r 0) (c 0)) (cell A (r 0) (c 1)) (cell A (r 0) (c 2)) (cell A (r 0) (c 3)) (cell A (r 0) (c 4)) (cell A (r 0) (c 5)) (cell A (r 0) (c 6))
        (cell A (r 1) (c 0)) (cell A (r 1) (c 1)) (cell A (r 1) (c 2)) (cell A (r 1) (c 3)) (cell A (r 1) (c 4)) (cell A (r 1) (c 5)) (cell A (r 1) (c 6))
        (cell A (r 2) (c 0)) (cell A (r 2) (c 1)) (cell A (r 2) (c 2)) (cell A (r 2) (c 3)) (cell A (r 2) (c 4)) (cell A (r 2) (c 5)) (cell A (r 2) (c 6))
        (cell A (r 3) (c 0)) (cell A (r 3) (c 1)) (cell A (r 3) (c 2)) (cell A (r 3) (c 3)) (cell A (r 3) (c 4)) (cell A (r 3) (c 5)) (cell A (r 3) (c 6))
        (cell A (r 4) (c 0)) (cell A (r 4) (c 1)) (cell A (r 4) (c 2)) (cell A (r 4) (c 3)) (cell A (r 4) (c 4)) (cell A (r 4) (c 5)) (cell A (r 4) (c 6))
        (cell A (r 5) (c 0)) (cell A (r 5) (c 1)) (cell A (r 5) (c 2)) (cell A (r 5) (c 3)) (cell A (r 5) (c 4)) (cell A (r 5) (c 5)) (cell A (r 5) (c 6))
        (cell A (r 6) (c 0)) (cell A (r 6) (c 1)) (cell A (r 6) (c 2)) (cell A (r 6) (c 3)) (cell A (r 6) (c 4)) (cell A (r 6) (c 5)) (cell A (r 6) (c 6)))
      (fun k => ((dmat A k).submatrix r c).det) := by
  have h0 := cPos (cell_spec A (r 0) (c 0)) (mat6 A (r ∘ Fin.succ) (c ∘ (0 : Fin 7).succAbove)) (by decide)
  have h1 := cNeg (cell_spec A (r 0) (c 1)) (mat6 A (r ∘ Fin.succ) (c ∘ (1 : Fin 7).succAbove)) (by decide)
  have h2 := cPos (cell_spec A (r 0) (c 2)) (mat6 A (r ∘ Fin.succ) (c ∘ (2 : Fin 7).succAbove)) (by decide)
  have h3 := cNeg (cell_spec A (r 0) (c 3)) (mat6 A (r ∘ Fin.succ) (c ∘ (3 : Fin 7).succAbove)) (by decide)
  have h4 := cPos (cell_spec A (r 0) (c 4)) (mat6 A (r ∘ Fin.succ) (c ∘ (4 : Fin 7).succAbove)) (by decide)
  have h5 := cNeg (cell_spec A (r 0) (c 5)) (mat6 A (r ∘ Fin.succ) (c ∘ (5 : Fin 7).succAbove)) (by decide)
  have h6 := cPos (cell_spec A (r 0) (c 6)) (mat6 A (r ∘ Fin.succ) (c ∘ (6 : Fin 7).succAbove)) (by decide)
  refine bc_change (cAdd (cAdd (cAdd (cAdd (cAdd (cAdd h0 h1 (by decide)) h2 (by decide)) h3 (by decide)) h4 (by decide)) h5 (by decide)) h6 (by decide)) ?_
  intro k
  conv_rhs => rw [Matrix.det_succ_row_zero, addUp7]
  have hsub : ∀ j : Fin 7,
      (((dmat A k).submatrix r c).submatrix Fin.succ j.succAbove) =
        (dmat A k).submatrix (r ∘ Fin.succ) (c ∘ j.succAbove) := by
    intro j
    rfl
  simp only [hsub, Matrix.submatrix_apply]
  norm_num

private lemma addUp8 (f : Fin 8 → ℤ) :
    (∑ i, f i) = f 0 + f 1 + f 2 + f 3 + f 4 + f 5 + f 6 + f 7 := by
  simp [Fin.sum_univ_succ, add_assoc]

set_option maxHeartbeats 2800000 in
private lemma mat8 (A : Matrix (Fin 8) (Fin 8) Bool) (r c : Fin 8 → Fin 8) :
    BC 40320 (pd8 (cell A (r 0) (c 0)) (cell A (r 0) (c 1)) (cell A (r 0) (c 2)) (cell A (r 0) (c 3)) (cell A (r 0) (c 4)) (cell A (r 0) (c 5)) (cell A (r 0) (c 6)) (cell A (r 0) (c 7))
        (cell A (r 1) (c 0)) (cell A (r 1) (c 1)) (cell A (r 1) (c 2)) (cell A (r 1) (c 3)) (cell A (r 1) (c 4)) (cell A (r 1) (c 5)) (cell A (r 1) (c 6)) (cell A (r 1) (c 7))
        (cell A (r 2) (c 0)) (cell A (r 2) (c 1)) (cell A (r 2) (c 2)) (cell A (r 2) (c 3)) (cell A (r 2) (c 4)) (cell A (r 2) (c 5)) (cell A (r 2) (c 6)) (cell A (r 2) (c 7))
        (cell A (r 3) (c 0)) (cell A (r 3) (c 1)) (cell A (r 3) (c 2)) (cell A (r 3) (c 3)) (cell A (r 3) (c 4)) (cell A (r 3) (c 5)) (cell A (r 3) (c 6)) (cell A (r 3) (c 7))
        (cell A (r 4) (c 0)) (cell A (r 4) (c 1)) (cell A (r 4) (c 2)) (cell A (r 4) (c 3)) (cell A (r 4) (c 4)) (cell A (r 4) (c 5)) (cell A (r 4) (c 6)) (cell A (r 4) (c 7))
        (cell A (r 5) (c 0)) (cell A (r 5) (c 1)) (cell A (r 5) (c 2)) (cell A (r 5) (c 3)) (cell A (r 5) (c 4)) (cell A (r 5) (c 5)) (cell A (r 5) (c 6)) (cell A (r 5) (c 7))
        (cell A (r 6) (c 0)) (cell A (r 6) (c 1)) (cell A (r 6) (c 2)) (cell A (r 6) (c 3)) (cell A (r 6) (c 4)) (cell A (r 6) (c 5)) (cell A (r 6) (c 6)) (cell A (r 6) (c 7))
        (cell A (r 7) (c 0)) (cell A (r 7) (c 1)) (cell A (r 7) (c 2)) (cell A (r 7) (c 3)) (cell A (r 7) (c 4)) (cell A (r 7) (c 5)) (cell A (r 7) (c 6)) (cell A (r 7) (c 7)))
      (fun k => ((dmat A k).submatrix r c).det) := by
  have h0 := cPos (cell_spec A (r 0) (c 0)) (mat7 A (r ∘ Fin.succ) (c ∘ (0 : Fin 8).succAbove)) (by decide)
  have h1 := cNeg (cell_spec A (r 0) (c 1)) (mat7 A (r ∘ Fin.succ) (c ∘ (1 : Fin 8).succAbove)) (by decide)
  have h2 := cPos (cell_spec A (r 0) (c 2)) (mat7 A (r ∘ Fin.succ) (c ∘ (2 : Fin 8).succAbove)) (by decide)
  have h3 := cNeg (cell_spec A (r 0) (c 3)) (mat7 A (r ∘ Fin.succ) (c ∘ (3 : Fin 8).succAbove)) (by decide)
  have h4 := cPos (cell_spec A (r 0) (c 4)) (mat7 A (r ∘ Fin.succ) (c ∘ (4 : Fin 8).succAbove)) (by decide)
  have h5 := cNeg (cell_spec A (r 0) (c 5)) (mat7 A (r ∘ Fin.succ) (c ∘ (5 : Fin 8).succAbove)) (by decide)
  have h6 := cPos (cell_spec A (r 0) (c 6)) (mat7 A (r ∘ Fin.succ) (c ∘ (6 : Fin 8).succAbove)) (by decide)
  have h7 := cNeg (cell_spec A (r 0) (c 7)) (mat7 A (r ∘ Fin.succ) (c ∘ (7 : Fin 8).succAbove)) (by decide)
  refine bc_change (cAdd (cAdd (cAdd (cAdd (cAdd (cAdd (cAdd h0 h1 (by decide)) h2 (by decide)) h3 (by decide)) h4 (by decide)) h5 (by decide)) h6 (by decide)) h7 (by decide)) ?_
  intro k
  conv_rhs => rw [Matrix.det_succ_row_zero, addUp8]
  have hsub : ∀ j : Fin 8,
      (((dmat A k).submatrix r c).submatrix Fin.succ j.succAbove) =
        (dmat A k).submatrix (r ∘ Fin.succ) (c ∘ j.succAbove) := by
    intro j
    rfl
  simp only [hsub, Matrix.submatrix_apply]
  norm_num

set_option maxHeartbeats 3500000 in
theorem determinant_spec (A : Matrix (Fin 8) (Fin 8) Bool) (hs : ∀ i j, A i j = A j i) :
    BC 40320 (packedD (A 0 1) (A 0 2) (A 1 2) (A 0 3) (A 1 3) (A 2 3) (A 0 4) (A 1 4) (A 2 4) (A 3 4) (A 0 5) (A 1 5) (A 2 5) (A 3 5) (A 4 5) (A 0 6) (A 1 6) (A 2 6) (A 3 6) (A 4 6) (A 5 6) (A 0 7) (A 1 7) (A 2 7) (A 3 7) (A 4 7) (A 5 7) (A 6 7)) (fun k => (dmat A k).det) := by
  have h := mat8 A id id
  simp only [id_eq, cell, ↓reduceIte, show (0 : Fin 8) ≠ 1 by decide, show (0 : Fin 8) ≠ 2 by decide, show (0 : Fin 8) ≠ 3 by decide, show (0 : Fin 8) ≠ 4 by decide, show (0 : Fin 8) ≠ 5 by decide, show (0 : Fin 8) ≠ 6 by decide, show (0 : Fin 8) ≠ 7 by decide, show (1 : Fin 8) ≠ 0 by decide, show (1 : Fin 8) ≠ 2 by decide, show (1 : Fin 8) ≠ 3 by decide, show (1 : Fin 8) ≠ 4 by decide, show (1 : Fin 8) ≠ 5 by decide, show (1 : Fin 8) ≠ 6 by decide, show (1 : Fin 8) ≠ 7 by decide, show (2 : Fin 8) ≠ 0 by decide, show (2 : Fin 8) ≠ 1 by decide, show (2 : Fin 8) ≠ 3 by decide, show (2 : Fin 8) ≠ 4 by decide, show (2 : Fin 8) ≠ 5 by decide, show (2 : Fin 8) ≠ 6 by decide, show (2 : Fin 8) ≠ 7 by decide, show (3 : Fin 8) ≠ 0 by decide, show (3 : Fin 8) ≠ 1 by decide, show (3 : Fin 8) ≠ 2 by decide, show (3 : Fin 8) ≠ 4 by decide, show (3 : Fin 8) ≠ 5 by decide, show (3 : Fin 8) ≠ 6 by decide, show (3 : Fin 8) ≠ 7 by decide, show (4 : Fin 8) ≠ 0 by decide, show (4 : Fin 8) ≠ 1 by decide, show (4 : Fin 8) ≠ 2 by decide, show (4 : Fin 8) ≠ 3 by decide, show (4 : Fin 8) ≠ 5 by decide, show (4 : Fin 8) ≠ 6 by decide, show (4 : Fin 8) ≠ 7 by decide, show (5 : Fin 8) ≠ 0 by decide, show (5 : Fin 8) ≠ 1 by decide, show (5 : Fin 8) ≠ 2 by decide, show (5 : Fin 8) ≠ 3 by decide, show (5 : Fin 8) ≠ 4 by decide, show (5 : Fin 8) ≠ 6 by decide, show (5 : Fin 8) ≠ 7 by decide, show (6 : Fin 8) ≠ 0 by decide, show (6 : Fin 8) ≠ 1 by decide, show (6 : Fin 8) ≠ 2 by decide, show (6 : Fin 8) ≠ 3 by decide, show (6 : Fin 8) ≠ 4 by decide, show (6 : Fin 8) ≠ 5 by decide, show (6 : Fin 8) ≠ 7 by decide, show (7 : Fin 8) ≠ 0 by decide, show (7 : Fin 8) ≠ 1 by decide, show (7 : Fin 8) ≠ 2 by decide, show (7 : Fin 8) ≠ 3 by decide, show (7 : Fin 8) ≠ 4 by decide, show (7 : Fin 8) ≠ 5 by decide, show (7 : Fin 8) ≠ 6 by decide] at h
  rw [hs 1 0, hs 2 0, hs 2 1, hs 3 0, hs 3 1, hs 3 2, hs 4 0, hs 4 1, hs 4 2, hs 4 3, hs 5 0, hs 5 1, hs 5 2, hs 5 3, hs 5 4, hs 6 0, hs 6 1, hs 6 2, hs 6 3, hs 6 4, hs 6 5, hs 7 0, hs 7 1, hs 7 2, hs 7 3, hs 7 4, hs 7 5, hs 7 6] at h
  exact h

end Eight

namespace Eight

def put (A : Matrix (Fin 8) (Fin 8) ℤ) (i : Fin 8) (b : ℤ) : Matrix (Fin 8) (Fin 8) ℤ :=
  fun r c => if r = i ∧ c = i then b else A r c

def tr1 (A : Matrix (Fin 8) (Fin 8) ℤ) : ℤ :=
  ∑ i, ((put A i 1).det - (put A i 0).det)

def tr2 (A : Matrix (Fin 8) (Fin 8) ℤ) : ℤ :=
  ∑ i, (tr1 (put A i 1) - tr1 (put A i 0))

theorem det_put_sub (A : Matrix (Fin 8) (Fin 8) ℤ) (i : Fin 8) :
    (put A i 1).det - (put A i 0).det = A.adjugate i i := by
  have h1 : put A i 1 = A.updateRow i (Pi.single i 1 + put A i 0 i) := by
    ext r c
    by_cases hr : r = i <;> by_cases hc : c = i <;>
      simp [put, Matrix.updateRow_apply, hr, hc]
  have h0 : A.updateRow i (put A i 0 i) = put A i 0 := by
    ext r c
    by_cases hr : r = i <;> simp [put, Matrix.updateRow_apply, hr]
  rw [h1, Matrix.det_updateRow_add, h0, add_sub_cancel_right, Matrix.adjugate_apply]

theorem adjugate_put_col (A : Matrix (Fin 8) (Fin 8) ℤ) (i j : Fin 8) (b : ℤ) :
    (put A i b).adjugate j i = A.adjugate j i := by
  rw [Matrix.adjugate_apply, Matrix.adjugate_apply]
  congr 1
  ext r c
  by_cases hr : r = i <;> simp [put, Matrix.updateRow_apply, hr]

theorem adjugate_put_identity (A : Matrix (Fin 8) (Fin 8) ℤ) (i j : Fin 8) (b : ℤ) :
    (put A i b).det * A.adjugate j j - A.det * (put A i b).adjugate j j =
      A.adjugate j i * (b - A i i) * A.adjugate i j := by
  have hput : put A i b - A = Matrix.single i i (b - A i i) := by
    ext r c
    by_cases hr : r = i <;> by_cases hc : c = i <;>
      simp [put, Matrix.single, hr, hc, Ne.symm]
  calc
    _ = ((put A i b).adjugate * (put A i b - A) * A.adjugate) j j := by
      rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.adjugate_mul,
        Matrix.mul_assoc (put A i b).adjugate A, Matrix.mul_adjugate,
        Matrix.smul_mul, Matrix.mul_smul, Matrix.one_mul, Matrix.mul_one,
        Matrix.sub_apply, Matrix.smul_apply, Matrix.smul_apply, smul_eq_mul, smul_eq_mul]
    _ = _ := by
      rw [hput, Matrix.mul_apply, Finset.sum_eq_single i]
      · rw [Matrix.mul_single_apply_same, adjugate_put_col]
      · intro k _ hk
        rw [Matrix.mul_single_apply_of_ne _ _ _ _ _ hk, zero_mul]
      · simp

theorem adjugate_sq_entry (A : Matrix (Fin 8) (Fin 8) ℤ) (hA : A.IsSymm) (i j : Fin 8) :
    A.adjugate i j ^ 2 = A.adjugate i i * A.adjugate j j -
      A.det * ((put A i 1).adjugate j j - (put A i 0).adjugate j j) := by
  have h1 := adjugate_put_identity A i j 1
  have h0 := adjugate_put_identity A i j 0
  rw [hA.adjugate.apply i j] at h1 h0
  rw [← det_put_sub A i]
  linear_combination h0 - h1

theorem adjugate_sum_sq (A : Matrix (Fin 8) (Fin 8) ℤ) (hA : A.IsSymm) :
    (∑ i, ∑ j, A.adjugate i j ^ 2) = tr1 A ^ 2 - A.det * tr2 A := by
  unfold tr2 tr1
  simp_rw [det_put_sub]
  rw [sq, Finset.sum_mul, Finset.mul_sum, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib, Finset.mul_sum, ← Finset.sum_sub_distrib]
  exact Finset.sum_congr rfl fun j _ => adjugate_sq_entry A hA i j

end Eight

namespace Eight

def hiCopy (x : ℕ) (i : Fin 8) : ℕ :=
  let high := Nat.land x (hiMask i)
  Nat.lor high (Nat.shiftRight high (Nat.mul 32 (2 ^ i.val)))

def loCopy (x : ℕ) (i : Fin 8) : ℕ :=
  let low := Nat.land x (loMask i)
  Nat.lor low (Nat.shiftLeft low (Nat.mul 32 (2 ^ i.val)))

def diffBit (m x : ℕ) (i : Fin 8) : ℕ :=
  Nat.sub (Nat.add (rep (Nat.mul 2 m)) (hiCopy x i)) (loCopy x i)

def diff (m x : ℕ) : ℕ :=
  Nat.add
    (Nat.add (Nat.add (diffBit m x 0) (diffBit m x 1))
      (Nat.add (diffBit m x 2) (diffBit m x 3)))
    (Nat.add (Nat.add (diffBit m x 4) (diffBit m x 5))
      (Nat.add (diffBit m x 6) (diffBit m x 7)))

-- Setting a zero bit changes only that bit. The quotient above it stays fixed.
lemma diff_testBit_add {k i : ℕ} (h : k.testBit i = false) {j : ℕ} (hne : j ≠ i) :
    (k + 2^i).testBit j = k.testBit j := by
  rcases lt_or_gt_of_ne hne with hlt | hgt
  · rw [add_comm, Nat.testBit_two_pow_add_gt hlt]
  have hq : (k + 2^i) / 2^(i+1) = k / 2^(i+1) := by
    rw [pow_succ, ← Nat.div_div_eq_div_mul, ← Nat.div_div_eq_div_mul,
      Nat.add_div_right _ (Nat.two_pow_pos _)]
    simp only [Nat.testBit_eq_decide_div_mod_eq, decide_eq_false_iff_not] at h
    omega
  obtain ⟨t, ht⟩ := Nat.exists_eq_add_of_le (show i + 1 ≤ j by omega)
  rw [ht, add_comm (i + 1), Nat.testBit_add, Nat.testBit_add k, hq]

lemma diff_add_lt (i : Fin 8) {k : ℕ} (hk : k < 256) (h : k.testBit i.val = false) :
    k + 2^i.val < 256 := by
  apply Nat.lt_pow_two_of_testBit (n := 8)
  intro j hj
  rw [diff_testBit_add h (show j ≠ i.val by omega)]
  apply Nat.testBit_lt_two_pow
  exact lt_of_lt_of_le (show k < 2^8 from hk) (Nat.pow_le_pow_of_le (by decide) hj)

lemma diff_sub_toggle {k i : ℕ} (hle : 2^i ≤ k) :
    (k - 2^i).testBit i = !(k.testBit i) := by
  have hh := Nat.testBit_two_pow_add_eq (k - 2^i) i
  rw [Nat.add_sub_of_le hle] at hh
  simpa only [Bool.not_not] using (congrArg Bool.not hh).symm

lemma diff_and_full (x k : ℕ) : Nat.land (dig x k) 4294967295 = dig x k :=
  Nat.and_two_pow_sub_one_of_lt_two_pow (n := 32) (dig_lt x k)

lemma diff_high {m x : ℕ} (hx : Fits m x) (i : Fin 8) (k : ℕ) :
    dig (Nat.land x (hiMask i)) k = if k.testBit i.val then dig x k else 0 := by
  rw [dig_and]
  by_cases hk : k < 256
  · rw [dig_hi i k hk]
    split
    · exact diff_and_full x k
    · exact Nat.and_zero _
  · rw [hx.2 k (by omega), ite_self]
    exact Nat.zero_and _

lemma diff_low {m x : ℕ} (hx : Fits m x) (i : Fin 8) (k : ℕ) :
    dig (Nat.land x (loMask i)) k = if k.testBit i.val then 0 else dig x k := by
  rw [dig_and]
  by_cases hk : k < 256
  · rw [dig_lo i k hk]
    split
    · exact Nat.and_zero _
    · exact diff_and_full x k
  · rw [hx.2 k (by omega), ite_self]
    exact Nat.zero_and _

lemma dig_hiCopy {m x : ℕ} (hx : Fits m x) (i : Fin 8) (k : ℕ) :
    dig (hiCopy x i) k = dig x (if k.testBit i.val then k else k + 2^i.val) := by
  change dig (Nat.lor _ (Nat.shiftRight _ (32 * 2^i.val))) k = _
  rw [dig_or, dig_shr, diff_high hx, diff_high hx,
    add_comm k (2^i.val), Nat.testBit_two_pow_add_eq]
  cases k.testBit i.val
  · exact Nat.zero_or _
  · exact Nat.or_zero _

lemma dig_loCopy {m x : ℕ} (hx : Fits m x) (i : Fin 8) (k : ℕ) :
    dig (loCopy x i) k = dig x (if k.testBit i.val then k - 2^i.val else k) := by
  change dig (Nat.lor _ (Nat.shiftLeft _ (32 * 2^i.val))) k = _
  rw [dig_or, dig_shl, diff_low hx]
  split
  · next h =>
      have hle := Nat.ge_two_pow_of_testBit h
      rw [if_pos hle, diff_low hx, diff_sub_toggle hle, h]
      exact Nat.zero_or _
  · next h =>
      rw [Bool.not_eq_true] at h
      by_cases hle : 2^i.val ≤ k
      · rw [if_pos hle, diff_low hx, diff_sub_toggle hle, h]
        exact Nat.or_zero _
      · rw [if_neg hle]
        exact Nat.or_zero _

lemma fits_hiCopy {m x : ℕ} (hx : Fits m x) (i : Fin 8) : Fits m (hiCopy x i) := by
  constructor
  · intro k
    rw [dig_hiCopy hx]
    exact hx.1 _
  · intro k hk
    rw [dig_hiCopy hx]
    apply hx.2
    split
    · exact hk
    · exact hk.trans (Nat.le_add_right _ _)

-- A left shift cannot copy a low entry past the last of the 256 lanes.
lemma fits_loCopy {m x : ℕ} (hx : Fits m x) (i : Fin 8) : Fits m (loCopy x i) := by
  constructor
  · intro k
    rw [dig_loCopy hx]
    exact hx.1 _
  · intro k hk
    rw [dig_loCopy hx]
    apply hx.2
    split
    · next h =>
        have hle := Nat.ge_two_pow_of_testBit h
        have ht : (k - 2^i.val).testBit i.val = false := by
          rw [diff_sub_toggle hle, h]
          rfl
        by_contra! hl
        have hh := diff_add_lt i hl ht
        omega
    · exact hk

lemma diff_dmat_eq (A : Matrix (Fin 8) (Fin 8) Bool) (i : Fin 8) (k l : ℕ) (b : ℤ)
    (h : (l.testBit i.val).toInt = b)
    (hr : ∀ j : Fin 8, j ≠ i → l.testBit j.val = k.testBit j.val) :
    dmat A l = put (dmat A k) i b := by
  ext r c
  by_cases he : r = c
  · subst c
    by_cases hh : r = i
    · simp [put, dmat, hh, h]
    · simp [put, dmat, hh, hr r hh]
  · have hn : ¬ (r = i ∧ c = i) := by grind
    simp [put, dmat, hn, he]

lemma diff_dmat_hi (A : Matrix (Fin 8) (Fin 8) Bool) (i : Fin 8) (k : ℕ) :
    dmat A (if k.testBit i.val then k else k + 2^i.val) = put (dmat A k) i 1 := by
  cases h : k.testBit i.val <;> simp only [Bool.false_eq_true, ↓reduceIte]
  · apply diff_dmat_eq
    · rw [add_comm, Nat.testBit_two_pow_add_eq, h]
      rfl
    · intro j hne
      exact diff_testBit_add h (Fin.val_ne_of_ne hne)
  · apply diff_dmat_eq
    · rw [h]
      rfl
    · intro _ _
      rfl

lemma diff_dmat_lo (A : Matrix (Fin 8) (Fin 8) Bool) (i : Fin 8) (k : ℕ) :
    dmat A (if k.testBit i.val then k - 2^i.val else k) = put (dmat A k) i 0 := by
  cases h : k.testBit i.val <;> simp only [Bool.false_eq_true, ↓reduceIte]
  · apply diff_dmat_eq
    · rw [h]
      rfl
    · intro _ _
      rfl
  · have hle := Nat.ge_two_pow_of_testBit h
    have ht : (k - 2^i.val).testBit i.val = false := by
      rw [diff_sub_toggle hle, h]
      rfl
    apply diff_dmat_eq
    · rw [ht]
      rfl
    · intro j hne
      have he := diff_testBit_add ht (Fin.val_ne_of_ne hne)
      rw [Nat.sub_add_cancel hle] at he
      exact he.symm

-- The offset 2*m prevents a borrow. The upper bound on m prevents a carry.
lemma dig_diffBit {m x : ℕ} (hm : m ≤ 645120) (hx : Fits m x) (i : Fin 8) (k : ℕ) :
    dig (diffBit m x i) k =
    (if k < 256 then 2*m else 0) + dig (hiCopy x i) k - dig (loCopy x i) k := by
  have hmB : 2*m < B := by unfold B; omega
  have hu := fits_hiCopy hx i
  have hv := fits_loCopy hx i
  have ha (j : ℕ) : dig (Nat.add (rep (2*m)) (hiCopy x i)) j =
      (if j < 256 then 2*m else 0) + dig (hiCopy x i) j := by
    rw [dig_add, dig_rep _ hmB]
    intro t
    rw [dig_rep _ hmB]
    have ht := hu.1 t
    unfold B
    split <;> omega
  have hs (j : ℕ) : dig (loCopy x i) j ≤ dig (Nat.add (rep (2*m)) (hiCopy x i)) j := by
    rw [ha]
    split
    · exact (hv.1 j).trans (Nat.le_add_right _ _)
    · rw [hv.2 j (by omega)]
      exact Nat.zero_le _
  exact (dig_sub _ _ hs k).trans (congrArg (· - dig (loCopy x i) k) (ha k))

lemma fits_diffBit {m x : ℕ} (hm : m ≤ 645120) (hx : Fits m x) (i : Fin 8) :
    Fits (2*m) (diffBit m x i) := by
  have hu := fits_hiCopy hx i
  have hv := fits_loCopy hx i
  constructor
  · intro k
    rw [dig_diffBit hm hx]
    have ht := hu.1 k
    split <;> omega
  · intro k hk
    rw [dig_diffBit hm hx, if_neg (by omega), hu.2 k hk, hv.2 k hk]

lemma valAt_diffBit {m x : ℕ} (hm : m ≤ 645120) (hx : Fits m x)
    (A : Matrix (Fin 8) (Fin 8) Bool) (f : Matrix (Fin 8) (Fin 8) ℤ → ℤ)
    (h : ∀ k : ℕ, k < 256 → valAt m x k = f (dmat A k))
    (i : Fin 8) (k : ℕ) (hk : k < 256) :
    valAt (2*m) (diffBit m x i) k =
      f (put (dmat A k) i 1) - f (put (dmat A k) i 0) := by
  have hu : (if k.testBit i.val then k else k + 2^i.val) < 256 := by
    split
    · exact hk
    · next ht => exact diff_add_lt i hk (by simpa using ht)
  have hv : (if k.testBit i.val then k - 2^i.val else k) < 256 := by
    split
    · exact lt_of_le_of_lt (Nat.sub_le _ _) hk
    · exact hk
  have hh := (fits_loCopy hx i).1 k
  rw [← diff_dmat_hi A i k, ← diff_dmat_lo A i k, ← h _ hu, ← h _ hv]
  unfold valAt
  rw [dig_diffBit hm hx, if_pos hk, ← dig_hiCopy hx i k, ← dig_loCopy hx i k]
  omega

-- A bound on the full sum also bounds the sum over each subset of the eight terms.
lemma diff_dig_sum (s : Finset (Fin 8)) (g : Fin 8 → ℕ)
    (h : ∀ j, (∑ i ∈ s, dig (g i) j) < B) (k : ℕ) :
    dig (∑ i ∈ s, g i) k = ∑ i ∈ s, dig (g i) k := by
  induction s using Finset.induction_on generalizing k with
  | empty => simp [dig_zero]
  | @insert a s hs ih =>
    simp only [Finset.sum_insert hs] at h ⊢
    have ht (j : ℕ) : (∑ i ∈ s, dig (g i) j) < B :=
      lt_of_le_of_lt (Nat.le_add_left _ _) (h j)
    have ha (j : ℕ) : dig (g a) j + dig (∑ i ∈ s, g i) j < B := by
      rw [ih ht j]
      exact h j
    exact (dig_add _ _ ha k).trans (congrArg (dig (g a) k + ·) (ih ht k))

lemma diff_eq_sum (m x : ℕ) : diff m x = ∑ i : Fin 8, diffBit m x i := by
  have he (g : Fin 8 → ℕ) :
      ((g 0 + g 1) + (g 2 + g 3)) + ((g 4 + g 5) + (g 6 + g 7)) = ∑ i, g i := by
    simp [Fin.sum_univ_succ, add_assoc]
  exact he (diffBit m x)

theorem diff_spec (m x : ℕ) (hm : m ≤ 645120) (hx : Fits m x)
    (A : Matrix (Fin 8) (Fin 8) Bool) (f : Matrix (Fin 8) (Fin 8) ℤ → ℤ)
    (h : ∀ k : ℕ, k < 256 → valAt m x k = f (dmat A k)) :
    Fits (16*m) (diff m x) ∧
      ∀ k : ℕ, k < 256 → valAt (16*m) (diff m x) k =
        ∑ i : Fin 8, (f (put (dmat A k) i 1) - f (put (dmat A k) i 0)) := by
  have hbound (k : ℕ) : (∑ i : Fin 8, dig (diffBit m x i) k) ≤ 2*(16*m) := by
    calc
      _ ≤ ∑ _ : Fin 8, 2*(2*m) := Finset.sum_le_sum fun i _ => (fits_diffBit hm hx i).1 k
      _ = _ := by simp; ring
  have hsmall (k : ℕ) : (∑ i : Fin 8, dig (diffBit m x i) k) < B := by
    apply lt_of_le_of_lt (hbound k)
    unfold B
    omega
  have hd (k : ℕ) : dig (diff m x) k = ∑ i : Fin 8, dig (diffBit m x i) k := by
    rw [diff_eq_sum]
    exact diff_dig_sum _ _ hsmall k
  refine ⟨⟨fun k => (hd k).le.trans (hbound k), ?_⟩, ?_⟩
  · intro k hk
    rw [hd]
    exact Finset.sum_eq_zero fun i _ => (fits_diffBit hm hx i).2 k hk
  · intro k hk
    calc
      _ = ∑ i : Fin 8, valAt (2*m) (diffBit m x i) k := by
        unfold valAt
        rw [hd, Nat.cast_sum, Finset.sum_sub_distrib]
        simp
        ring
      _ = _ := Finset.sum_congr rfl fun i _ => valAt_diffBit hm hx A f h i k hk

end Eight

namespace Eight

-- Bit 31 of each result records the comparison. Ignore all other bits.
def fastAbove (x c : ℕ) : ℕ :=
  Nat.add x (rep (Nat.sub 2147483648 c))

def fastBelow (x c : ℕ) : ℕ :=
  Nat.sub (rep (Nat.add 2147483648 c)) x

def fastOut (x m r : ℕ) : ℕ :=
  Nat.lor (fastAbove x (Nat.add m (Nat.add r 1))) (fastBelow x (Nat.sub m (Nat.add r 1)))

def fastUnit (d : ℕ) : ℕ :=
  Nat.land (fastOut d 40320 0) (Nat.land (fastAbove d 40319) (fastBelow d 40321))

def fast (d t u : ℕ) : Bool :=
  Nat.beq (Nat.land (rep 2147483648) (Nat.lor (fastOut u 10321920 440)
    (Nat.lor (fastOut t 645120 92) (Nat.land (fastUnit d) (fastOut t 645120 47))))) 0

def fastFlag (x k : ℕ) : Prop := (dig x k).testBit 31 = true

lemma fastFlag_iff (x k : ℕ) : fastFlag x k ↔ 2147483648 ≤ dig x k :=
  ⟨fun h => Nat.ge_two_pow_of_testBit h,
   fun h => Nat.testBit_of_two_pow_le_and_two_pow_add_one_gt h (dig_lt x k)⟩

lemma fastFlag_and (x y k : ℕ) :
    fastFlag (Nat.land x y) k ↔ fastFlag x k ∧ fastFlag y k := by
  unfold fastFlag
  rw [dig_and, Nat.land_eq, Nat.testBit_and, Bool.and_eq_true]

lemma fastFlag_or (x y k : ℕ) :
    fastFlag (Nat.lor x y) k ↔ fastFlag x k ∨ fastFlag y k := by
  unfold fastFlag
  rw [dig_or, Nat.lor_eq, Nat.testBit_or, Bool.or_eq_true]

lemma fastAbove_iff (x m c : ℕ) (hx : Fits m x) (hm : 2*m < 2147483648)
    (hc : c < 2147483648) (k : ℕ) (hk : k < 256) :
    fastFlag (fastAbove x c) k ↔ c ≤ dig x k := by
  have hb : 2147483648 - c < B := by unfold B; omega
  have ha : ∀ i, dig x i + dig (rep (2147483648 - c)) i < B := by
    intro i
    have hi := hx.1 i
    rw [dig_rep _ hb]
    unfold B
    split <;> omega
  rw [fastAbove, show Nat.sub 2147483648 c = 2147483648 - c by rfl]
  rw [fastFlag_iff, dig_add _ _ ha, dig_rep _ hb, if_pos hk]
  omega

lemma fastBelow_iff (x m c : ℕ) (hx : Fits m x) (hm : 2*m < 2147483648)
    (hc : c < 2147483648) (k : ℕ) (hk : k < 256) :
    fastFlag (fastBelow x c) k ↔ dig x k ≤ c := by
  have hb : 2147483648 + c < B := by unfold B; omega
  have hs : ∀ i, dig x i ≤ dig (rep (2147483648 + c)) i := by
    intro i
    rw [dig_rep _ hb]
    split
    · have hi := hx.1 i
      omega
    · next hi => exact (hx.2 i (by omega)).le
  rw [fastBelow, show Nat.add 2147483648 c = 2147483648 + c by rfl]
  rw [fastFlag_iff, dig_sub _ _ hs, dig_rep _ hb, if_pos hk]
  omega

lemma fastOut_iff (x m r : ℕ) (hx : Fits m x) (hm : 2*m < 2147483648)
    (hr : r < m) (k : ℕ) (hk : k < 256) :
    fastFlag (fastOut x m r) k ↔ (r : ℤ) < |valAt m x k| := by
  rw [fastOut, show Nat.add m (Nat.add r 1) = m + (r + 1) by rfl,
    show Nat.sub m (Nat.add r 1) = m - (r + 1) by rfl]
  rw [fastFlag_or, fastAbove_iff _ _ _ hx hm (by omega) _ hk,
    fastBelow_iff _ _ _ hx hm (by omega) _ hk, valAt, lt_abs]
  omega

lemma fastUnit_iff (d : ℕ) (hd : Fits 40320 d) (k : ℕ) (hk : k < 256) :
    fastFlag (fastUnit d) k ↔ |valAt 40320 d k| = 1 := by
  rw [fastUnit, fastFlag_and, fastFlag_and,
    fastOut_iff _ _ _ hd (by decide) (by decide) _ hk,
    fastAbove_iff _ _ _ hd (by decide) (by decide) _ hk,
    fastBelow_iff _ _ _ hd (by decide) (by decide) _ hk, valAt]
  rw [abs_eq_max_neg]
  omega

lemma fast_noFlag (x k : ℕ) (hk : k < 256)
    (hf : Nat.beq (Nat.land (rep 2147483648) x) 0 = true) : ¬fastFlag x k := by
  have hm : fastFlag (rep 2147483648) k := by
    rw [fastFlag_iff, dig_rep _ (by decide) k, if_pos hk]
  intro hx
  have h := (fastFlag_and _ _ k).mpr ⟨hm, hx⟩
  rw [Nat.eq_of_beq_eq_true hf, fastFlag_iff, dig_zero] at h
  omega

lemma fast_arith (d t u : ℤ) (hne : d ≠ 0) (hu : |u| ≤ 440) (ht : |t| ≤ 92)
    (hs : |d| = 1 → |t| ≤ 47) : t ^ 2 - d * u < 2670 * d ^ 2 := by
  have hb : -(d * u) ≤ |d| * 440 := by
    calc
      _ ≤ |d * u| := neg_le_abs _
      _ = |d| * |u| := abs_mul _ _
      _ ≤ _ := mul_le_mul_of_nonneg_left hu (abs_nonneg d)
  by_cases h : |d| = 1
  · have h2 := pow_le_pow_left₀ (abs_nonneg t) (hs h) 2
    rw [sq_abs] at h2
    have hd2 : d ^ 2 = 1 := by rw [← sq_abs, h, one_pow]
    rw [h] at hb
    omega
  · have hd : 2 ≤ |d| := by
      have hp := abs_pos.mpr hne
      omega
    have h2 := pow_le_pow_left₀ (abs_nonneg t) ht 2
    rw [sq_abs] at h2
    have h3 := mul_le_mul_of_nonneg_left hd (abs_nonneg d)
    rw [← sq, sq_abs] at h3
    omega

theorem fast_sound (d t u : ℕ) (hd : Fits 40320 d) (ht : Fits 645120 t)
    (hu : Fits 10321920 u) (hf : fast d t u = true) (k : ℕ) (hk : k < 256)
    (hne : valAt 40320 d k ≠ 0) :
    valAt 645120 t k ^ 2 - valAt 40320 d k * valAt 10321920 u k <
      2670 * valAt 40320 d k ^ 2 := by
  unfold fast at hf
  have h := fast_noFlag _ _ hk hf
  rw [fastFlag_or, fastFlag_or, fastFlag_and, fastUnit_iff _ hd _ hk,
    fastOut_iff _ _ _ hu (by decide) (by decide) _ hk,
    fastOut_iff _ _ _ ht (by decide) (by decide) _ hk,
    fastOut_iff _ _ _ ht (by decide) (by decide) _ hk] at h
  apply fast_arith _ _ _ hne
  · exact le_of_not_gt fun h' => h (.inl h')
  · exact le_of_not_gt fun h' => h (.inr (.inl h'))
  · exact fun hd' => le_of_not_gt fun h' => h (.inr (.inr ⟨hd', h'⟩))

end Eight

namespace Eight

def prefixDeg (A : Matrix (Fin 8) (Fin 8) Bool) (t i : Fin 8) : ℕ :=
  ∑ j : Fin 8, if j ≤ t ∧ i ≠ j then (A i j).toNat else 0

def prefixKey (A : Matrix (Fin 8) (Fin 8) Bool) (t i : Fin 8) : ℕ :=
  100 * prefixDeg A t i +
    ∑ j : Fin 8, if j ≤ t ∧ i ≠ j then (A i j).toNat * prefixDeg A t j else 0

def PrefixOK (A : Matrix (Fin 8) (Fin 8) Bool) : Prop :=
  (∀ t i : Fin 8, i ≤ t → prefixKey A t t ≤ prefixKey A t i) ∧
  (∀ t i j : Fin 8, i < j → j < t →
    (∀ k : Fin 8, k < t → k ≠ i → k ≠ j → A i k = A j k) →
    A i t = true ∨ A j t = false)

private theorem prefixKey_transport (A B : Matrix (Fin 8) (Fin 8) Bool) (t : Fin 8)
    (σ : Equiv.Perm (Fin 8)) (hp : ∀ k, σ k ≤ t ↔ k ≤ t)
    (h : ∀ i j, i ≤ t → j ≤ t → i ≠ j → B i j = A (σ i) (σ j)) :
    prefixKey B t t = prefixKey A t (σ t) := by
  have hd (i : Fin 8) (hi : i ≤ t) : prefixDeg B t i = prefixDeg A t (σ i) := by
    unfold prefixDeg
    refine Fintype.sum_equiv σ _ _ ?_
    intro j
    simp only [hp, ne_eq, σ.injective.eq_iff]
    split
    · next hj => rw [h i j hi hj.1 hj.2]
    · rfl
  unfold prefixKey
  rw [hd t le_rfl]
  congr 1
  refine Fintype.sum_equiv σ _ _ ?_
  intro j
  simp only [hp, ne_eq, σ.injective.eq_iff]
  split
  · next hj => rw [h t j le_rfl hj.1 hj.2, hd j hj.1]
  · rfl

private theorem prefixKey_swap (A : Matrix (Fin 8) (Fin 8) Bool) {i j s : Fin 8}
    (hi : i ≤ s) (hj : j ≤ s) :
    prefixKey (A.submatrix (Equiv.swap i j) (Equiv.swap i j)) s s =
      prefixKey A s (Equiv.swap i j s) := by
  refine prefixKey_transport A _ s (Equiv.swap i j) ?_ (fun _ _ _ _ _ => rfl)
  intro k
  by_cases hki : k = i
  · simp [hki, hi, hj]
  by_cases hkj : k = j
  · simp [hkj, hi, hj]
  rw [Equiv.swap_apply_of_ne_of_ne hki hkj]

private theorem prefixTwin_swap (A : Matrix (Fin 8) (Fin 8) Bool)
    (hA : ∀ i j, A i j = A j i) {t i j : Fin 8}
    (htwin : ∀ k, k < t → k ≠ i → k ≠ j → A i k = A j k)
    (x y : Fin 8) (hx : x < t) (hy : y < t) (hxy : x ≠ y) :
    A (Equiv.swap i j x) (Equiv.swap i j y) = A x y := by
  by_cases hxi : x = i
  · subst x
    by_cases hyj : y = j
    · subst y
      rw [Equiv.swap_apply_left, Equiv.swap_apply_right, hA]
    rw [Equiv.swap_apply_left, Equiv.swap_apply_of_ne_of_ne hxy.symm hyj]
    exact (htwin y hy hxy.symm hyj).symm
  by_cases hxj : x = j
  · subst x
    by_cases hyi : y = i
    · subst y
      rw [Equiv.swap_apply_left, Equiv.swap_apply_right, hA]
    rw [Equiv.swap_apply_right, Equiv.swap_apply_of_ne_of_ne hyi hxy.symm]
    exact htwin y hy hyi hxy.symm
  rw [Equiv.swap_apply_of_ne_of_ne hxi hxj]
  by_cases hyi : y = i
  · subst y
    rw [Equiv.swap_apply_left, hA x j, hA x i, htwin x hx hxi hxj]
  by_cases hyj : y = j
  · subst y
    rw [Equiv.swap_apply_right, hA x i, hA x j, htwin x hx hxi hxj]
  rw [Equiv.swap_apply_of_ne_of_ne hyi hyj]

-- Compare the vertex keys from the largest prefix down.
-- Break ties by comparing the upper triangle one column at a time, with true first.
private def prefixRank (A : Matrix (Fin 8) (Fin 8) Bool) :
    Lex (Colex (Fin 8 → ℕ) × Lex (Fin 8 → Lex (Fin 8 → ℕ))) :=
  toLex (toColex (fun t => prefixKey A t t),
    toLex fun t => toLex fun i => if i < t ∧ A i t = true then 0 else 1)

private theorem prefixOK_of_min (A : Matrix (Fin 8) (Fin 8) Bool)
    (hA : ∀ i j, A i j = A j i)
    (hm : ∀ σ : Equiv.Perm (Fin 8), prefixRank A ≤ prefixRank (A.submatrix σ σ)) :
    PrefixOK A := by
  constructor
  · intro t i hit
    by_contra! hlt
    apply (hm (Equiv.swap i t)).not_gt
    apply Prod.Lex.toLex_lt_toLex.mpr
    refine Or.inl ⟨t, ?_, ?_⟩
    · intro s hs
      change t < s at hs
      change prefixKey _ s s = prefixKey A s s
      rw [prefixKey_swap A (hit.trans hs.le) hs.le,
        Equiv.swap_apply_of_ne_of_ne (hit.trans_lt hs).ne' hs.ne']
    · change prefixKey _ t t < prefixKey A t t
      rw [prefixKey_swap A hit le_rfl, Equiv.swap_apply_right]
      exact hlt
  · intro t i j hij hjt htwin
    have hit := hij.trans hjt
    by_contra h
    obtain ⟨hi, hj⟩ := not_or.mp h
    have hif := Bool.eq_false_of_not_eq_true hi
    have hjt' := Bool.eq_true_of_not_eq_false hj
    apply (hm (Equiv.swap i j)).not_gt
    apply Prod.Lex.toLex_lt_toLex.mpr
    refine Or.inr ⟨?_, t, ?_, i, ?_, ?_⟩
    · apply congrArg toColex
      funext s
      rcases lt_or_ge s t with hs | hs
      · refine prefixKey_transport A _ s (Equiv.refl _) (fun _ => Iff.rfl) ?_
        intro x y hx hy hxy
        exact prefixTwin_swap A hA htwin x y (hx.trans_lt hs) (hy.trans_lt hs) hxy
      · rw [prefixKey_swap A (hit.le.trans hs) (hjt.le.trans hs),
          Equiv.swap_apply_of_ne_of_ne (hit.trans_le hs).ne' (hjt.trans_le hs).ne']
    · intro s hs
      apply congrArg toLex
      funext k
      by_cases hks : k < s
      · simp only [Pi.toLex_apply, Matrix.submatrix_apply, prefixTwin_swap A hA htwin k s
          (hks.trans hs) hs hks.ne]
      · simp [hks]
    · intro k hk
      change k < i at hk
      simp only [Pi.toLex_apply, Matrix.submatrix_apply, Equiv.swap_apply_of_ne_of_ne hk.ne (hk.trans hij).ne,
        Equiv.swap_apply_of_ne_of_ne hit.ne' hjt.ne']
    · simp [Matrix.submatrix_apply, Equiv.swap_apply_of_ne_of_ne hit.ne' hjt.ne',
        hit, hif, hjt']

theorem exists_prefixOK (A : Matrix (Fin 8) (Fin 8) Bool) (hA : ∀ i j, A i j = A j i) :
    ∃ σ : Equiv.Perm (Fin 8), PrefixOK (A.submatrix σ σ) := by
  obtain ⟨σ, _, hm⟩ := Finset.exists_min_image Finset.univ
    (fun σ : Equiv.Perm (Fin 8) => prefixRank (A.submatrix σ σ)) Finset.univ_nonempty
  exact ⟨σ, prefixOK_of_min _ (fun i j => hA (σ i) (σ j))
    (fun τ => hm (τ.trans σ) (Finset.mem_univ _))⟩

end Eight

namespace Eight

def growBoth (f : Bool → Bool) : Bool := f false && f true

def growValid1 (x0 : Bool) : Bool :=
  let d0 := x0.toNat
  let d1 := x0.toNat
  let k0 := Nat.add (Nat.mul 100 d0) (cond x0 d1 0)
  let k1 := Nat.add (Nat.mul 100 d1) (cond x0 d0 0)
  Nat.ble k1 k0

def growValid2 (x0 x1 x2 : Bool) : Bool :=
  let d0 := (Nat.add x0.toNat x1.toNat)
  let d1 := (Nat.add x0.toNat x2.toNat)
  let d2 := (Nat.add x1.toNat x2.toNat)
  let k0 := Nat.add (Nat.mul 100 d0) (Nat.add (cond x0 d1 0) (cond x1 d2 0))
  let k1 := Nat.add (Nat.mul 100 d1) (Nat.add (cond x0 d0 0) (cond x2 d2 0))
  let k2 := Nat.add (Nat.mul 100 d2) (Nat.add (cond x1 d0 0) (cond x2 d1 0))
  Nat.ble k2 k0 &&
  Nat.ble k2 k1 &&
  (x1 || !x2)

def growValid3 (x0 x1 x2 x3 x4 x5 : Bool) : Bool :=
  let d0 := (Nat.add x0.toNat (Nat.add x1.toNat x3.toNat))
  let d1 := (Nat.add x0.toNat (Nat.add x2.toNat x4.toNat))
  let d2 := (Nat.add x1.toNat (Nat.add x2.toNat x5.toNat))
  let d3 := (Nat.add x3.toNat (Nat.add x4.toNat x5.toNat))
  let k0 := Nat.add (Nat.mul 100 d0) (Nat.add (cond x0 d1 0) (Nat.add (cond x1 d2 0) (cond x3 d3 0)))
  let k1 := Nat.add (Nat.mul 100 d1) (Nat.add (cond x0 d0 0) (Nat.add (cond x2 d2 0) (cond x4 d3 0)))
  let k2 := Nat.add (Nat.mul 100 d2) (Nat.add (cond x1 d0 0) (Nat.add (cond x2 d1 0) (cond x5 d3 0)))
  let k3 := Nat.add (Nat.mul 100 d3) (Nat.add (cond x3 d0 0) (Nat.add (cond x4 d1 0) (cond x5 d2 0)))
  Nat.ble k3 k0 &&
  Nat.ble k3 k1 &&
  Nat.ble k3 k2 &&
  (x3 || !x4 || (x1 != x2)) &&
  (x3 || !x5 || (x0 != x2)) &&
  (x4 || !x5 || (x0 != x1))

def growValid4 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 : Bool) : Bool :=
  let d0 := (Nat.add x0.toNat (Nat.add x1.toNat (Nat.add x3.toNat x6.toNat)))
  let d1 := (Nat.add x0.toNat (Nat.add x2.toNat (Nat.add x4.toNat x7.toNat)))
  let d2 := (Nat.add x1.toNat (Nat.add x2.toNat (Nat.add x5.toNat x8.toNat)))
  let d3 := (Nat.add x3.toNat (Nat.add x4.toNat (Nat.add x5.toNat x9.toNat)))
  let d4 := (Nat.add x6.toNat (Nat.add x7.toNat (Nat.add x8.toNat x9.toNat)))
  let k0 := Nat.add (Nat.mul 100 d0) (Nat.add (cond x0 d1 0) (Nat.add (cond x1 d2 0) (Nat.add (cond x3 d3 0) (cond x6 d4 0))))
  let k1 := Nat.add (Nat.mul 100 d1) (Nat.add (cond x0 d0 0) (Nat.add (cond x2 d2 0) (Nat.add (cond x4 d3 0) (cond x7 d4 0))))
  let k2 := Nat.add (Nat.mul 100 d2) (Nat.add (cond x1 d0 0) (Nat.add (cond x2 d1 0) (Nat.add (cond x5 d3 0) (cond x8 d4 0))))
  let k3 := Nat.add (Nat.mul 100 d3) (Nat.add (cond x3 d0 0) (Nat.add (cond x4 d1 0) (Nat.add (cond x5 d2 0) (cond x9 d4 0))))
  let k4 := Nat.add (Nat.mul 100 d4) (Nat.add (cond x6 d0 0) (Nat.add (cond x7 d1 0) (Nat.add (cond x8 d2 0) (cond x9 d3 0))))
  Nat.ble k4 k0 &&
  Nat.ble k4 k1 &&
  Nat.ble k4 k2 &&
  Nat.ble k4 k3 &&
  (x6 || !x7 || (x1 != x2) || (x3 != x4)) &&
  (x6 || !x8 || (x0 != x2) || (x3 != x5)) &&
  (x6 || !x9 || (x0 != x4) || (x1 != x5)) &&
  (x7 || !x8 || (x0 != x1) || (x4 != x5)) &&
  (x7 || !x9 || (x0 != x3) || (x2 != x5)) &&
  (x8 || !x9 || (x1 != x3) || (x2 != x4))

def growValid5 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 : Bool) : Bool :=
  let d0 := (Nat.add x0.toNat (Nat.add x1.toNat (Nat.add x3.toNat (Nat.add x6.toNat x10.toNat))))
  let d1 := (Nat.add x0.toNat (Nat.add x2.toNat (Nat.add x4.toNat (Nat.add x7.toNat x11.toNat))))
  let d2 := (Nat.add x1.toNat (Nat.add x2.toNat (Nat.add x5.toNat (Nat.add x8.toNat x12.toNat))))
  let d3 := (Nat.add x3.toNat (Nat.add x4.toNat (Nat.add x5.toNat (Nat.add x9.toNat x13.toNat))))
  let d4 := (Nat.add x6.toNat (Nat.add x7.toNat (Nat.add x8.toNat (Nat.add x9.toNat x14.toNat))))
  let d5 := (Nat.add x10.toNat (Nat.add x11.toNat (Nat.add x12.toNat (Nat.add x13.toNat x14.toNat))))
  let k0 := Nat.add (Nat.mul 100 d0) (Nat.add (cond x0 d1 0) (Nat.add (cond x1 d2 0) (Nat.add (cond x3 d3 0) (Nat.add (cond x6 d4 0) (cond x10 d5 0)))))
  let k1 := Nat.add (Nat.mul 100 d1) (Nat.add (cond x0 d0 0) (Nat.add (cond x2 d2 0) (Nat.add (cond x4 d3 0) (Nat.add (cond x7 d4 0) (cond x11 d5 0)))))
  let k2 := Nat.add (Nat.mul 100 d2) (Nat.add (cond x1 d0 0) (Nat.add (cond x2 d1 0) (Nat.add (cond x5 d3 0) (Nat.add (cond x8 d4 0) (cond x12 d5 0)))))
  let k3 := Nat.add (Nat.mul 100 d3) (Nat.add (cond x3 d0 0) (Nat.add (cond x4 d1 0) (Nat.add (cond x5 d2 0) (Nat.add (cond x9 d4 0) (cond x13 d5 0)))))
  let k4 := Nat.add (Nat.mul 100 d4) (Nat.add (cond x6 d0 0) (Nat.add (cond x7 d1 0) (Nat.add (cond x8 d2 0) (Nat.add (cond x9 d3 0) (cond x14 d5 0)))))
  let k5 := Nat.add (Nat.mul 100 d5) (Nat.add (cond x10 d0 0) (Nat.add (cond x11 d1 0) (Nat.add (cond x12 d2 0) (Nat.add (cond x13 d3 0) (cond x14 d4 0)))))
  Nat.ble k5 k0 &&
  Nat.ble k5 k1 &&
  Nat.ble k5 k2 &&
  Nat.ble k5 k3 &&
  Nat.ble k5 k4 &&
  (x10 || !x11 || (x1 != x2) || (x3 != x4) || (x6 != x7)) &&
  (x10 || !x12 || (x0 != x2) || (x3 != x5) || (x6 != x8)) &&
  (x10 || !x13 || (x0 != x4) || (x1 != x5) || (x6 != x9)) &&
  (x10 || !x14 || (x0 != x7) || (x1 != x8) || (x3 != x9)) &&
  (x11 || !x12 || (x0 != x1) || (x4 != x5) || (x7 != x8)) &&
  (x11 || !x13 || (x0 != x3) || (x2 != x5) || (x7 != x9)) &&
  (x11 || !x14 || (x0 != x6) || (x2 != x8) || (x4 != x9)) &&
  (x12 || !x13 || (x1 != x3) || (x2 != x4) || (x8 != x9)) &&
  (x12 || !x14 || (x1 != x6) || (x2 != x7) || (x5 != x9)) &&
  (x13 || !x14 || (x3 != x6) || (x4 != x7) || (x5 != x8))

def growValid6 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 : Bool) : Bool :=
  let d0 := (Nat.add x0.toNat (Nat.add x1.toNat (Nat.add x3.toNat (Nat.add x6.toNat (Nat.add x10.toNat x15.toNat)))))
  let d1 := (Nat.add x0.toNat (Nat.add x2.toNat (Nat.add x4.toNat (Nat.add x7.toNat (Nat.add x11.toNat x16.toNat)))))
  let d2 := (Nat.add x1.toNat (Nat.add x2.toNat (Nat.add x5.toNat (Nat.add x8.toNat (Nat.add x12.toNat x17.toNat)))))
  let d3 := (Nat.add x3.toNat (Nat.add x4.toNat (Nat.add x5.toNat (Nat.add x9.toNat (Nat.add x13.toNat x18.toNat)))))
  let d4 := (Nat.add x6.toNat (Nat.add x7.toNat (Nat.add x8.toNat (Nat.add x9.toNat (Nat.add x14.toNat x19.toNat)))))
  let d5 := (Nat.add x10.toNat (Nat.add x11.toNat (Nat.add x12.toNat (Nat.add x13.toNat (Nat.add x14.toNat x20.toNat)))))
  let d6 := (Nat.add x15.toNat (Nat.add x16.toNat (Nat.add x17.toNat (Nat.add x18.toNat (Nat.add x19.toNat x20.toNat)))))
  let k0 := Nat.add (Nat.mul 100 d0) (Nat.add (cond x0 d1 0) (Nat.add (cond x1 d2 0) (Nat.add (cond x3 d3 0) (Nat.add (cond x6 d4 0) (Nat.add (cond x10 d5 0) (cond x15 d6 0))))))
  let k1 := Nat.add (Nat.mul 100 d1) (Nat.add (cond x0 d0 0) (Nat.add (cond x2 d2 0) (Nat.add (cond x4 d3 0) (Nat.add (cond x7 d4 0) (Nat.add (cond x11 d5 0) (cond x16 d6 0))))))
  let k2 := Nat.add (Nat.mul 100 d2) (Nat.add (cond x1 d0 0) (Nat.add (cond x2 d1 0) (Nat.add (cond x5 d3 0) (Nat.add (cond x8 d4 0) (Nat.add (cond x12 d5 0) (cond x17 d6 0))))))
  let k3 := Nat.add (Nat.mul 100 d3) (Nat.add (cond x3 d0 0) (Nat.add (cond x4 d1 0) (Nat.add (cond x5 d2 0) (Nat.add (cond x9 d4 0) (Nat.add (cond x13 d5 0) (cond x18 d6 0))))))
  let k4 := Nat.add (Nat.mul 100 d4) (Nat.add (cond x6 d0 0) (Nat.add (cond x7 d1 0) (Nat.add (cond x8 d2 0) (Nat.add (cond x9 d3 0) (Nat.add (cond x14 d5 0) (cond x19 d6 0))))))
  let k5 := Nat.add (Nat.mul 100 d5) (Nat.add (cond x10 d0 0) (Nat.add (cond x11 d1 0) (Nat.add (cond x12 d2 0) (Nat.add (cond x13 d3 0) (Nat.add (cond x14 d4 0) (cond x20 d6 0))))))
  let k6 := Nat.add (Nat.mul 100 d6) (Nat.add (cond x15 d0 0) (Nat.add (cond x16 d1 0) (Nat.add (cond x17 d2 0) (Nat.add (cond x18 d3 0) (Nat.add (cond x19 d4 0) (cond x20 d5 0))))))
  Nat.ble k6 k0 &&
  Nat.ble k6 k1 &&
  Nat.ble k6 k2 &&
  Nat.ble k6 k3 &&
  Nat.ble k6 k4 &&
  Nat.ble k6 k5 &&
  (x15 || !x16 || (x1 != x2) || (x3 != x4) || (x6 != x7) || (x10 != x11)) &&
  (x15 || !x17 || (x0 != x2) || (x3 != x5) || (x6 != x8) || (x10 != x12)) &&
  (x15 || !x18 || (x0 != x4) || (x1 != x5) || (x6 != x9) || (x10 != x13)) &&
  (x15 || !x19 || (x0 != x7) || (x1 != x8) || (x3 != x9) || (x10 != x14)) &&
  (x15 || !x20 || (x0 != x11) || (x1 != x12) || (x3 != x13) || (x6 != x14)) &&
  (x16 || !x17 || (x0 != x1) || (x4 != x5) || (x7 != x8) || (x11 != x12)) &&
  (x16 || !x18 || (x0 != x3) || (x2 != x5) || (x7 != x9) || (x11 != x13)) &&
  (x16 || !x19 || (x0 != x6) || (x2 != x8) || (x4 != x9) || (x11 != x14)) &&
  (x16 || !x20 || (x0 != x10) || (x2 != x12) || (x4 != x13) || (x7 != x14)) &&
  (x17 || !x18 || (x1 != x3) || (x2 != x4) || (x8 != x9) || (x12 != x13)) &&
  (x17 || !x19 || (x1 != x6) || (x2 != x7) || (x5 != x9) || (x12 != x14)) &&
  (x17 || !x20 || (x1 != x10) || (x2 != x11) || (x5 != x13) || (x8 != x14)) &&
  (x18 || !x19 || (x3 != x6) || (x4 != x7) || (x5 != x8) || (x13 != x14)) &&
  (x18 || !x20 || (x3 != x10) || (x4 != x11) || (x5 != x12) || (x9 != x14)) &&
  (x19 || !x20 || (x6 != x10) || (x7 != x11) || (x8 != x12) || (x9 != x13))

def growValid7 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 x21 x22 x23 x24 x25 x26 x27 : Bool) : Bool :=
  let d0 := (Nat.add x0.toNat (Nat.add x1.toNat (Nat.add x3.toNat (Nat.add x6.toNat (Nat.add x10.toNat (Nat.add x15.toNat x21.toNat))))))
  let d1 := (Nat.add x0.toNat (Nat.add x2.toNat (Nat.add x4.toNat (Nat.add x7.toNat (Nat.add x11.toNat (Nat.add x16.toNat x22.toNat))))))
  let d2 := (Nat.add x1.toNat (Nat.add x2.toNat (Nat.add x5.toNat (Nat.add x8.toNat (Nat.add x12.toNat (Nat.add x17.toNat x23.toNat))))))
  let d3 := (Nat.add x3.toNat (Nat.add x4.toNat (Nat.add x5.toNat (Nat.add x9.toNat (Nat.add x13.toNat (Nat.add x18.toNat x24.toNat))))))
  let d4 := (Nat.add x6.toNat (Nat.add x7.toNat (Nat.add x8.toNat (Nat.add x9.toNat (Nat.add x14.toNat (Nat.add x19.toNat x25.toNat))))))
  let d5 := (Nat.add x10.toNat (Nat.add x11.toNat (Nat.add x12.toNat (Nat.add x13.toNat (Nat.add x14.toNat (Nat.add x20.toNat x26.toNat))))))
  let d6 := (Nat.add x15.toNat (Nat.add x16.toNat (Nat.add x17.toNat (Nat.add x18.toNat (Nat.add x19.toNat (Nat.add x20.toNat x27.toNat))))))
  let d7 := (Nat.add x21.toNat (Nat.add x22.toNat (Nat.add x23.toNat (Nat.add x24.toNat (Nat.add x25.toNat (Nat.add x26.toNat x27.toNat))))))
  let k0 := Nat.add (Nat.mul 100 d0) (Nat.add (cond x0 d1 0) (Nat.add (cond x1 d2 0) (Nat.add (cond x3 d3 0) (Nat.add (cond x6 d4 0) (Nat.add (cond x10 d5 0) (Nat.add (cond x15 d6 0) (cond x21 d7 0)))))))
  let k1 := Nat.add (Nat.mul 100 d1) (Nat.add (cond x0 d0 0) (Nat.add (cond x2 d2 0) (Nat.add (cond x4 d3 0) (Nat.add (cond x7 d4 0) (Nat.add (cond x11 d5 0) (Nat.add (cond x16 d6 0) (cond x22 d7 0)))))))
  let k2 := Nat.add (Nat.mul 100 d2) (Nat.add (cond x1 d0 0) (Nat.add (cond x2 d1 0) (Nat.add (cond x5 d3 0) (Nat.add (cond x8 d4 0) (Nat.add (cond x12 d5 0) (Nat.add (cond x17 d6 0) (cond x23 d7 0)))))))
  let k3 := Nat.add (Nat.mul 100 d3) (Nat.add (cond x3 d0 0) (Nat.add (cond x4 d1 0) (Nat.add (cond x5 d2 0) (Nat.add (cond x9 d4 0) (Nat.add (cond x13 d5 0) (Nat.add (cond x18 d6 0) (cond x24 d7 0)))))))
  let k4 := Nat.add (Nat.mul 100 d4) (Nat.add (cond x6 d0 0) (Nat.add (cond x7 d1 0) (Nat.add (cond x8 d2 0) (Nat.add (cond x9 d3 0) (Nat.add (cond x14 d5 0) (Nat.add (cond x19 d6 0) (cond x25 d7 0)))))))
  let k5 := Nat.add (Nat.mul 100 d5) (Nat.add (cond x10 d0 0) (Nat.add (cond x11 d1 0) (Nat.add (cond x12 d2 0) (Nat.add (cond x13 d3 0) (Nat.add (cond x14 d4 0) (Nat.add (cond x20 d6 0) (cond x26 d7 0)))))))
  let k6 := Nat.add (Nat.mul 100 d6) (Nat.add (cond x15 d0 0) (Nat.add (cond x16 d1 0) (Nat.add (cond x17 d2 0) (Nat.add (cond x18 d3 0) (Nat.add (cond x19 d4 0) (Nat.add (cond x20 d5 0) (cond x27 d7 0)))))))
  let k7 := Nat.add (Nat.mul 100 d7) (Nat.add (cond x21 d0 0) (Nat.add (cond x22 d1 0) (Nat.add (cond x23 d2 0) (Nat.add (cond x24 d3 0) (Nat.add (cond x25 d4 0) (Nat.add (cond x26 d5 0) (cond x27 d6 0)))))))
  Nat.ble k7 k0 &&
  Nat.ble k7 k1 &&
  Nat.ble k7 k2 &&
  Nat.ble k7 k3 &&
  Nat.ble k7 k4 &&
  Nat.ble k7 k5 &&
  Nat.ble k7 k6 &&
  (x21 || !x22 || (x1 != x2) || (x3 != x4) || (x6 != x7) || (x10 != x11) || (x15 != x16)) &&
  (x21 || !x23 || (x0 != x2) || (x3 != x5) || (x6 != x8) || (x10 != x12) || (x15 != x17)) &&
  (x21 || !x24 || (x0 != x4) || (x1 != x5) || (x6 != x9) || (x10 != x13) || (x15 != x18)) &&
  (x21 || !x25 || (x0 != x7) || (x1 != x8) || (x3 != x9) || (x10 != x14) || (x15 != x19)) &&
  (x21 || !x26 || (x0 != x11) || (x1 != x12) || (x3 != x13) || (x6 != x14) || (x15 != x20)) &&
  (x21 || !x27 || (x0 != x16) || (x1 != x17) || (x3 != x18) || (x6 != x19) || (x10 != x20)) &&
  (x22 || !x23 || (x0 != x1) || (x4 != x5) || (x7 != x8) || (x11 != x12) || (x16 != x17)) &&
  (x22 || !x24 || (x0 != x3) || (x2 != x5) || (x7 != x9) || (x11 != x13) || (x16 != x18)) &&
  (x22 || !x25 || (x0 != x6) || (x2 != x8) || (x4 != x9) || (x11 != x14) || (x16 != x19)) &&
  (x22 || !x26 || (x0 != x10) || (x2 != x12) || (x4 != x13) || (x7 != x14) || (x16 != x20)) &&
  (x22 || !x27 || (x0 != x15) || (x2 != x17) || (x4 != x18) || (x7 != x19) || (x11 != x20)) &&
  (x23 || !x24 || (x1 != x3) || (x2 != x4) || (x8 != x9) || (x12 != x13) || (x17 != x18)) &&
  (x23 || !x25 || (x1 != x6) || (x2 != x7) || (x5 != x9) || (x12 != x14) || (x17 != x19)) &&
  (x23 || !x26 || (x1 != x10) || (x2 != x11) || (x5 != x13) || (x8 != x14) || (x17 != x20)) &&
  (x23 || !x27 || (x1 != x15) || (x2 != x16) || (x5 != x18) || (x8 != x19) || (x12 != x20)) &&
  (x24 || !x25 || (x3 != x6) || (x4 != x7) || (x5 != x8) || (x13 != x14) || (x18 != x19)) &&
  (x24 || !x26 || (x3 != x10) || (x4 != x11) || (x5 != x12) || (x9 != x14) || (x18 != x20)) &&
  (x24 || !x27 || (x3 != x15) || (x4 != x16) || (x5 != x17) || (x9 != x19) || (x13 != x20)) &&
  (x25 || !x26 || (x6 != x10) || (x7 != x11) || (x8 != x12) || (x9 != x13) || (x19 != x20)) &&
  (x25 || !x27 || (x6 != x15) || (x7 != x16) || (x8 != x17) || (x9 != x18) || (x14 != x20)) &&
  (x26 || !x27 || (x10 != x15) || (x11 != x16) || (x12 != x17) || (x13 != x18) || (x14 != x19))

def grow7 (g : Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool)
    (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 x21 x22 x23 x24 x25 x26 x27 : Bool) : Bool :=
  cond (growValid7 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 x21 x22 x23 x24 x25 x26 x27)
    (g x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 x21 x22 x23 x24 x25 x26 x27) true

def grow6 (g : Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool)
    (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 : Bool) : Bool :=
  cond (growValid6 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20)
    (growBoth fun x21 => growBoth fun x22 => growBoth fun x23 => growBoth fun x24 => growBoth fun x25 => growBoth fun x26 => growBoth fun x27 =>
      grow7 g x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 x21 x22 x23 x24 x25 x26 x27) true

def grow5 (g : Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool)
    (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 : Bool) : Bool :=
  cond (growValid5 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14)
    (growBoth fun x15 => growBoth fun x16 => growBoth fun x17 => growBoth fun x18 => growBoth fun x19 => growBoth fun x20 =>
      grow6 g x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20) true

def grow (g : Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool)
    (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 : Bool) : Bool :=
  cond (growValid1 x0 &&
      growValid2 x0 x1 x2 &&
      growValid3 x0 x1 x2 x3 x4 x5 &&
      growValid4 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9)
    (growBoth fun x10 => growBoth fun x11 => growBoth fun x12 => growBoth fun x13 => growBoth fun x14 =>
      grow5 g x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14) true

private theorem growSum (f : Fin 8 → ℕ) :
    ∑ i, f i = f 0 + (f 1 + (f 2 + (f 3 + (f 4 + (f 5 + (f 6 + f 7)))))) := by
  simp [Fin.sum_univ_succ]

private theorem growMul (b : Bool) (n : ℕ) : b.toNat * n = cond b n 0 := by
  cases b <;> simp

private theorem growBoth_true {f : Bool → Bool} (h : growBoth f = true) (x : Bool) :
    f x = true := by
  unfold growBoth at h
  cases x
  · exact (Bool.and_eq_true_iff.mp h).1
  · exact (Bool.and_eq_true_iff.mp h).2

private theorem growValid1_true (x : Bool) : growValid1 x = true := Nat.ble_self_eq_true _

set_option maxHeartbeats 3000000 in
private theorem growValid2_true (A : Matrix (Fin 8) (Fin 8) Bool)
    (hs : ∀ i j, A i j = A j i) (hp : PrefixOK A) :
    growValid2 (A 0 1) (A 0 2) (A 1 2) = true := by
  simp only [growValid2, Bool.and_eq_true, Nat.ble_eq]
  have h0 := hp.1 2 0 (by decide)
  have h1 := hp.1 2 1 (by decide)
  simp [prefixKey, prefixDeg, growSum, growMul, hs 1 0, hs 2 0, hs 2 1] at h0 h1
  refine ⟨⟨h0, h1⟩, ?_⟩
  · have h := hp.2 2 0 1 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false'] at v
    simp [v.1, v.2] at h

set_option maxHeartbeats 3000000 in
private theorem growValid3_true (A : Matrix (Fin 8) (Fin 8) Bool)
    (hs : ∀ i j, A i j = A j i) (hp : PrefixOK A) :
    growValid3 (A 0 1) (A 0 2) (A 1 2) (A 0 3) (A 1 3) (A 2 3) = true := by
  simp only [growValid3, Bool.and_eq_true, Nat.ble_eq]
  have h0 := hp.1 3 0 (by decide)
  have h1 := hp.1 3 1 (by decide)
  have h2 := hp.1 3 2 (by decide)
  simp [prefixKey, prefixDeg, growSum, growMul, hs 1 0, hs 2 0, hs 2 1, hs 3 0, hs 3 1, hs 3 2] at h0 h1 h2
  refine ⟨⟨⟨⟨⟨h0, h1⟩, h2⟩, ?_⟩, ?_⟩, ?_⟩
  · have h := hp.2 3 0 1 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.2
    simp [v.1.1, v.1.2] at h
  · have h := hp.2 3 0 2 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 2 0, hs 2 1] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.2
    simp [v.1.1, v.1.2] at h
  · have h := hp.2 3 1 2 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0, hs 2 0, hs 2 1] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.2
    simp [v.1.1, v.1.2] at h

set_option maxHeartbeats 3000000 in
private theorem growValid4_true (A : Matrix (Fin 8) (Fin 8) Bool)
    (hs : ∀ i j, A i j = A j i) (hp : PrefixOK A) :
    growValid4 (A 0 1) (A 0 2) (A 1 2) (A 0 3) (A 1 3) (A 2 3) (A 0 4) (A 1 4) (A 2 4) (A 3 4) = true := by
  simp only [growValid4, Bool.and_eq_true, Nat.ble_eq]
  have h0 := hp.1 4 0 (by decide)
  have h1 := hp.1 4 1 (by decide)
  have h2 := hp.1 4 2 (by decide)
  have h3 := hp.1 4 3 (by decide)
  simp [prefixKey, prefixDeg, growSum, growMul, hs 1 0, hs 2 0, hs 2 1, hs 3 0, hs 3 1, hs 3 2, hs 4 0, hs 4 1, hs 4 2, hs 4 3] at h0 h1 h2 h3
  refine ⟨⟨⟨⟨⟨⟨⟨⟨⟨h0, h1⟩, h2⟩, h3⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩
  · have h := hp.2 4 0 1 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.2 v.2
    simp [v.1.1.1, v.1.1.2] at h
  · have h := hp.2 4 0 2 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 2 0, hs 2 1] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.2 v.2
    simp [v.1.1.1, v.1.1.2] at h
  · have h := hp.2 4 0 3 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 3 0, hs 3 1, hs 3 2] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.2 v.2
    simp [v.1.1.1, v.1.1.2] at h
  · have h := hp.2 4 1 2 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0, hs 2 0, hs 2 1] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.2 v.2
    simp [v.1.1.1, v.1.1.2] at h
  · have h := hp.2 4 1 3 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0, hs 3 0, hs 3 1, hs 3 2] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.2 v.2
    simp [v.1.1.1, v.1.1.2] at h
  · have h := hp.2 4 2 3 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 2 0, hs 2 1, hs 3 0, hs 3 1, hs 3 2] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.2 v.2
    simp [v.1.1.1, v.1.1.2] at h

set_option maxHeartbeats 3000000 in
private theorem growValid5_true (A : Matrix (Fin 8) (Fin 8) Bool)
    (hs : ∀ i j, A i j = A j i) (hp : PrefixOK A) :
    growValid5 (A 0 1) (A 0 2) (A 1 2) (A 0 3) (A 1 3) (A 2 3) (A 0 4) (A 1 4) (A 2 4) (A 3 4) (A 0 5) (A 1 5) (A 2 5) (A 3 5) (A 4 5) = true := by
  simp only [growValid5, Bool.and_eq_true, Nat.ble_eq]
  have h0 := hp.1 5 0 (by decide)
  have h1 := hp.1 5 1 (by decide)
  have h2 := hp.1 5 2 (by decide)
  have h3 := hp.1 5 3 (by decide)
  have h4 := hp.1 5 4 (by decide)
  simp [prefixKey, prefixDeg, growSum, growMul, hs 1 0, hs 2 0, hs 2 1, hs 3 0, hs 3 1, hs 3 2, hs 4 0, hs 4 1, hs 4 2, hs 4 3, hs 5 0, hs 5 1, hs 5 2, hs 5 3, hs 5 4] at h0 h1 h2 h3 h4
  refine ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨h0, h1⟩, h2⟩, h3⟩, h4⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩
  · have h := hp.2 5 0 1 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1, v.1.1.1.2] at h
  · have h := hp.2 5 0 2 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 2 0, hs 2 1] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1, v.1.1.1.2] at h
  · have h := hp.2 5 0 3 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 3 0, hs 3 1, hs 3 2] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1, v.1.1.1.2] at h
  · have h := hp.2 5 0 4 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 4 0, hs 4 1, hs 4 2, hs 4 3] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1, v.1.1.1.2] at h
  · have h := hp.2 5 1 2 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0, hs 2 0, hs 2 1] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1, v.1.1.1.2] at h
  · have h := hp.2 5 1 3 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0, hs 3 0, hs 3 1, hs 3 2] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1, v.1.1.1.2] at h
  · have h := hp.2 5 1 4 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0, hs 4 0, hs 4 1, hs 4 2, hs 4 3] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1, v.1.1.1.2] at h
  · have h := hp.2 5 2 3 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 2 0, hs 2 1, hs 3 0, hs 3 1, hs 3 2] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1, v.1.1.1.2] at h
  · have h := hp.2 5 2 4 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 2 0, hs 2 1, hs 4 0, hs 4 1, hs 4 2, hs 4 3] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1, v.1.1.1.2] at h
  · have h := hp.2 5 3 4 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 3 0, hs 3 1, hs 3 2, hs 4 0, hs 4 1, hs 4 2, hs 4 3] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1, v.1.1.1.2] at h

set_option maxHeartbeats 3000000 in
private theorem growValid6_true (A : Matrix (Fin 8) (Fin 8) Bool)
    (hs : ∀ i j, A i j = A j i) (hp : PrefixOK A) :
    growValid6 (A 0 1) (A 0 2) (A 1 2) (A 0 3) (A 1 3) (A 2 3) (A 0 4) (A 1 4) (A 2 4) (A 3 4) (A 0 5) (A 1 5) (A 2 5) (A 3 5) (A 4 5) (A 0 6) (A 1 6) (A 2 6) (A 3 6) (A 4 6) (A 5 6) = true := by
  simp only [growValid6, Bool.and_eq_true, Nat.ble_eq]
  have h0 := hp.1 6 0 (by decide)
  have h1 := hp.1 6 1 (by decide)
  have h2 := hp.1 6 2 (by decide)
  have h3 := hp.1 6 3 (by decide)
  have h4 := hp.1 6 4 (by decide)
  have h5 := hp.1 6 5 (by decide)
  simp [prefixKey, prefixDeg, growSum, growMul, hs 1 0, hs 2 0, hs 2 1, hs 3 0, hs 3 1, hs 3 2, hs 4 0, hs 4 1, hs 4 2, hs 4 3, hs 5 0, hs 5 1, hs 5 2, hs 5 3, hs 5 4, hs 6 0, hs 6 1, hs 6 2, hs 6 3, hs 6 4, hs 6 5] at h0 h1 h2 h3 h4 h5
  refine ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨h0, h1⟩, h2⟩, h3⟩, h4⟩, h5⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩
  · have h := hp.2 6 0 1 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1, v.1.1.1.1.2] at h
  · have h := hp.2 6 0 2 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 2 0, hs 2 1] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1, v.1.1.1.1.2] at h
  · have h := hp.2 6 0 3 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 3 0, hs 3 1, hs 3 2] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1, v.1.1.1.1.2] at h
  · have h := hp.2 6 0 4 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 4 0, hs 4 1, hs 4 2, hs 4 3] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1, v.1.1.1.1.2] at h
  · have h := hp.2 6 0 5 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 5 0, hs 5 1, hs 5 2, hs 5 3, hs 5 4] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1, v.1.1.1.1.2] at h
  · have h := hp.2 6 1 2 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0, hs 2 0, hs 2 1] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1, v.1.1.1.1.2] at h
  · have h := hp.2 6 1 3 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0, hs 3 0, hs 3 1, hs 3 2] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1, v.1.1.1.1.2] at h
  · have h := hp.2 6 1 4 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0, hs 4 0, hs 4 1, hs 4 2, hs 4 3] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1, v.1.1.1.1.2] at h
  · have h := hp.2 6 1 5 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0, hs 5 0, hs 5 1, hs 5 2, hs 5 3, hs 5 4] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1, v.1.1.1.1.2] at h
  · have h := hp.2 6 2 3 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 2 0, hs 2 1, hs 3 0, hs 3 1, hs 3 2] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1, v.1.1.1.1.2] at h
  · have h := hp.2 6 2 4 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 2 0, hs 2 1, hs 4 0, hs 4 1, hs 4 2, hs 4 3] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1, v.1.1.1.1.2] at h
  · have h := hp.2 6 2 5 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 2 0, hs 2 1, hs 5 0, hs 5 1, hs 5 2, hs 5 3, hs 5 4] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1, v.1.1.1.1.2] at h
  · have h := hp.2 6 3 4 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 3 0, hs 3 1, hs 3 2, hs 4 0, hs 4 1, hs 4 2, hs 4 3] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1, v.1.1.1.1.2] at h
  · have h := hp.2 6 3 5 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 3 0, hs 3 1, hs 3 2, hs 5 0, hs 5 1, hs 5 2, hs 5 3, hs 5 4] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1, v.1.1.1.1.2] at h
  · have h := hp.2 6 4 5 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 4 0, hs 4 1, hs 4 2, hs 4 3, hs 5 0, hs 5 1, hs 5 2, hs 5 3, hs 5 4] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1, v.1.1.1.1.2] at h

set_option maxHeartbeats 3000000 in
private theorem growValid7_true (A : Matrix (Fin 8) (Fin 8) Bool)
    (hs : ∀ i j, A i j = A j i) (hp : PrefixOK A) :
    growValid7 (A 0 1) (A 0 2) (A 1 2) (A 0 3) (A 1 3) (A 2 3) (A 0 4) (A 1 4) (A 2 4) (A 3 4) (A 0 5) (A 1 5) (A 2 5) (A 3 5) (A 4 5) (A 0 6) (A 1 6) (A 2 6) (A 3 6) (A 4 6) (A 5 6) (A 0 7) (A 1 7) (A 2 7) (A 3 7) (A 4 7) (A 5 7) (A 6 7) = true := by
  simp only [growValid7, Bool.and_eq_true, Nat.ble_eq]
  have h0 := hp.1 7 0 (by decide)
  have h1 := hp.1 7 1 (by decide)
  have h2 := hp.1 7 2 (by decide)
  have h3 := hp.1 7 3 (by decide)
  have h4 := hp.1 7 4 (by decide)
  have h5 := hp.1 7 5 (by decide)
  have h6 := hp.1 7 6 (by decide)
  simp [prefixKey, prefixDeg, growSum, growMul, hs 1 0, hs 2 0, hs 2 1, hs 3 0, hs 3 1, hs 3 2, hs 4 0, hs 4 1, hs 4 2, hs 4 3, hs 5 0, hs 5 1, hs 5 2, hs 5 3, hs 5 4, hs 6 0, hs 6 1, hs 6 2, hs 6 3, hs 6 4, hs 6 5, hs 7 0, hs 7 1, hs 7 2, hs 7 3, hs 7 4, hs 7 5, hs 7 6] at h0 h1 h2 h3 h4 h5 h6
  refine ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨h0, h1⟩, h2⟩, h3⟩, h4⟩, h5⟩, h6⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩
  · have h := hp.2 7 0 1 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 0 2 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 2 0, hs 2 1] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 0 3 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 3 0, hs 3 1, hs 3 2] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 0 4 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 4 0, hs 4 1, hs 4 2, hs 4 3] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 0 5 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 5 0, hs 5 1, hs 5 2, hs 5 3, hs 5 4] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 0 6 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 6 0, hs 6 1, hs 6 2, hs 6 3, hs 6 4, hs 6 5] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 1 2 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0, hs 2 0, hs 2 1] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 1 3 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0, hs 3 0, hs 3 1, hs 3 2] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 1 4 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0, hs 4 0, hs 4 1, hs 4 2, hs 4 3] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 1 5 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0, hs 5 0, hs 5 1, hs 5 2, hs 5 3, hs 5 4] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 1 6 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 1 0, hs 6 0, hs 6 1, hs 6 2, hs 6 3, hs 6 4, hs 6 5] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 2 3 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 2 0, hs 2 1, hs 3 0, hs 3 1, hs 3 2] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 2 4 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 2 0, hs 2 1, hs 4 0, hs 4 1, hs 4 2, hs 4 3] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 2 5 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 2 0, hs 2 1, hs 5 0, hs 5 1, hs 5 2, hs 5 3, hs 5 4] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 2 6 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 2 0, hs 2 1, hs 6 0, hs 6 1, hs 6 2, hs 6 3, hs 6 4, hs 6 5] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 3 4 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 3 0, hs 3 1, hs 3 2, hs 4 0, hs 4 1, hs 4 2, hs 4 3] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 3 5 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 3 0, hs 3 1, hs 3 2, hs 5 0, hs 5 1, hs 5 2, hs 5 3, hs 5 4] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 3 6 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 3 0, hs 3 1, hs 3 2, hs 6 0, hs 6 1, hs 6 2, hs 6 3, hs 6 4, hs 6 5] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 4 5 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 4 0, hs 4 1, hs 4 2, hs 4 3, hs 5 0, hs 5 1, hs 5 2, hs 5 3, hs 5 4] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 4 6 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 4 0, hs 4 1, hs 4 2, hs 4 3, hs 6 0, hs 6 1, hs 6 2, hs 6 3, hs 6 4, hs 6 5] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h
  · have h := hp.2 7 5 6 (by decide) (by decide)
    simp [Fin.forall_fin_succ, hs 5 0, hs 5 1, hs 5 2, hs 5 3, hs 5 4, hs 6 0, hs 6 1, hs 6 2, hs 6 3, hs 6 4, hs 6 5] at h
    apply Bool.eq_true_of_not_eq_false
    intro v
    simp only [Bool.or_eq_false_iff, Bool.not_eq_false', bne_eq_false_iff_eq] at v
    have h := h v.1.1.1.1.2 v.1.1.1.2 v.1.1.2 v.1.2 v.2
    simp [v.1.1.1.1.1.1, v.1.1.1.1.1.2] at h

theorem grow_sound (g : Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool → Bool)
    (A : Matrix (Fin 8) (Fin 8) Bool)
    (hs : ∀ i j, A i j = A j i) (hp : PrefixOK A)
    (hg : ∀ x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 : Bool, grow g x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 = true) :
    g (A 0 1) (A 0 2) (A 1 2) (A 0 3) (A 1 3) (A 2 3) (A 0 4) (A 1 4) (A 2 4) (A 3 4) (A 0 5) (A 1 5) (A 2 5) (A 3 5) (A 4 5) (A 0 6) (A 1 6) (A 2 6) (A 3 6) (A 4 6) (A 5 6) (A 0 7) (A 1 7) (A 2 7) (A 3 7) (A 4 7) (A 5 7) (A 6 7) = true := by
  have h := hg (A 0 1) (A 0 2) (A 1 2) (A 0 3) (A 1 3) (A 2 3) (A 0 4) (A 1 4) (A 2 4) (A 3 4)
  simp only [grow, growValid1_true, growValid2_true A hs hp, growValid3_true A hs hp, growValid4_true A hs hp, Bool.and_true, cond_true] at h
  have h := growBoth_true h (A 0 5)
  have h := growBoth_true h (A 1 5)
  have h := growBoth_true h (A 2 5)
  have h := growBoth_true h (A 3 5)
  have h := growBoth_true h (A 4 5)
  simp only [grow5, growValid5_true A hs hp, cond_true] at h
  have h := growBoth_true h (A 0 6)
  have h := growBoth_true h (A 1 6)
  have h := growBoth_true h (A 2 6)
  have h := growBoth_true h (A 3 6)
  have h := growBoth_true h (A 4 6)
  have h := growBoth_true h (A 5 6)
  simp only [grow6, growValid6_true A hs hp, cond_true] at h
  have h := growBoth_true h (A 0 7)
  have h := growBoth_true h (A 1 7)
  have h := growBoth_true h (A 2 7)
  have h := growBoth_true h (A 3 7)
  have h := growBoth_true h (A 4 7)
  have h := growBoth_true h (A 5 7)
  have h := growBoth_true h (A 6 7)
  simp only [grow7, growValid7_true A hs hp, cond_true] at h
  exact h

end Eight

namespace Eight
open OMA.S_oeis_a351984

/- The orbit argument follows the order-six and order-seven proofs linked below.
   Length-three walks, counting diagonal ones as loops, separate the vertices.
   We use realMatrix_eq from the first reduction, open-math-agents PR 356114.
   https://github.com/lefttosolve2/open-math-agents/pull/371826
   https://github.com/lefttosolve2/open-math-agents/pull/382448 -/

def win1 : BinaryMatrix 8 :=
  !![false, true, true, true, true, true, false, false;
     true, false, true, true, true, false, true, false;
     true, true, true, false, false, true, false, false;
     true, true, false, false, false, false, true, false;
     true, true, false, false, true, false, false, true;
     true, false, true, false, false, true, false, true;
     false, true, false, true, false, false, true, true;
     false, false, false, false, true, true, true, false]

def win2 : BinaryMatrix 8 :=
  !![false, true, true, true, true, true, false, false;
     true, false, true, true, true, false, true, false;
     true, true, false, false, false, true, false, false;
     true, true, false, true, false, false, true, false;
     true, true, false, false, true, false, false, true;
     true, false, true, false, false, true, false, true;
     false, true, false, true, false, false, true, true;
     false, false, false, false, true, true, true, false]

private def win1Inv : Matrix (Fin 8) (Fin 8) ℤ :=
  !![8, -3, -12, 11, -2, 7, -5, -3;
     -3, 1, 5, -4, 1, -3, 2, 1;
     -12, 5, 18, -16, 3, -10, 7, 4;
     11, -4, -16, 14, -3, 9, -6, -4;
     -2, 1, 3, -3, 1, -2, 1, 1;
     7, -3, -10, 9, -2, 6, -4, -2;
     -5, 2, 7, -6, 1, -4, 3, 2;
     -3, 1, 4, -4, 1, -2, 2, 1]

theorem win1_witness : Admissible win1 ∧ score win1 = 2670 := by
  have hm : win1.map Bool.toInt * win1Inv = 1 := by decide +kernel
  have hr : realMatrix win1 * (Int.castRingHom ℝ).mapMatrix win1Inv = 1 := by
    rw [OMA.R_oeis_a351984_R1.realMatrix_eq, ← map_mul, hm, map_one]
  have hT : win1 = win1.transpose := by decide +kernel
  have hsym : ∀ i j : Fin 8, win1 i j = win1 j i := fun i j => congr_fun (congr_fun hT i) j
  refine ⟨⟨hsym, Matrix.det_ne_zero_of_right_inverse hr⟩, ?_⟩
  have hs : (∑ i, ∑ j, win1Inv i j ^ 2) = 2670 := by decide +kernel
  unfold score
  rw [Matrix.inv_eq_right_inv hr]
  simp only [RingHom.mapMatrix_apply, Matrix.map_apply, eq_intCast]
  exact_mod_cast hs

theorem score_relabel (A : BinaryMatrix 8) (σ : Equiv.Perm (Fin 8)) :
    score (A.submatrix σ σ) = score A := by
  have hr : realMatrix (A.submatrix σ σ) = (realMatrix A).submatrix σ σ := rfl
  unfold score
  rw [hr, Matrix.inv_submatrix_equiv]
  simp only [Matrix.submatrix_apply]
  refine (Finset.sum_congr rfl fun i _ =>
    Equiv.sum_comp σ (fun j => ((realMatrix A)⁻¹) (σ i) j ^ 2)).trans ?_
  exact Equiv.sum_comp σ (fun i => ∑ j, ((realMatrix A)⁻¹) i j ^ 2)

theorem admissible_relabel (A : BinaryMatrix 8) (σ : Equiv.Perm (Fin 8))
    (h : Admissible A) : Admissible (A.submatrix σ σ) := by
  refine ⟨fun i j => h.1 (σ i) (σ j), ?_⟩
  change ((realMatrix A).submatrix σ σ).det ≠ 0
  rw [Matrix.det_submatrix_equiv_self]
  exact h.2

private theorem win2_relabel :
    ∃ σ : Equiv.Perm (Fin 8), win2 = win1.submatrix σ σ := by
  refine ⟨Equiv.swap 0 1 * Equiv.swap 2 3 * Equiv.swap 5 6, ?_⟩
  decide +kernel

/- Count walks from each vertex. The eight length-three counts distinguish
   every vertex of win1, so no nonidentity permutation fixes it. -/
private def walkCnt (A : BinaryMatrix 8) : ℕ → Fin 8 → ℕ
  | 0, _ => 1
  | k + 1, i => ∑ j, (A i j).toNat * walkCnt A k j

private theorem walkCnt_relabel (A : BinaryMatrix 8) (σ : Equiv.Perm (Fin 8))
    (k : ℕ) (i : Fin 8) : walkCnt (A.submatrix σ σ) k i = walkCnt A k (σ i) := by
  induction k generalizing i with
  | zero => rfl
  | succ k ih =>
    simp only [walkCnt, Matrix.submatrix_apply, ih]
    exact Equiv.sum_comp σ (fun j => (A (σ i) j).toNat * walkCnt A k j)

theorem win1_free :
    Function.Injective (fun σ : Equiv.Perm (Fin 8) => win1.submatrix σ σ) := by
  have hk : ∀ i j, walkCnt win1 3 i = walkCnt win1 3 j → i = j := by decide +kernel
  intro σ τ h
  apply Equiv.ext
  intro i
  apply hk
  rw [← walkCnt_relabel win1 σ, ← walkCnt_relabel win1 τ]
  exact congrArg (fun A => walkCnt A 3 i) h

private theorem orbit_of_representatives
    (hs : ∀ A : BinaryMatrix 8, Admissible A → 2670 ≤ score A →
      ∃ σ : Equiv.Perm (Fin 8), A.submatrix σ σ = win1 ∨ A.submatrix σ σ = win2) :
    {A : BinaryMatrix 8 | Maximizer A} = Set.range (fun σ : Equiv.Perm (Fin 8) => win1.submatrix σ σ) := by
  let f := fun σ : Equiv.Perm (Fin 8) => win1.submatrix σ σ
  have orbit : ∀ A : BinaryMatrix 8, Admissible A → 2670 ≤ score A → A ∈ Set.range f := by
    intro A ha hscore
    obtain ⟨σ, hσ⟩ := hs A ha hscore
    have he : ∃ τ : Equiv.Perm (Fin 8), A.submatrix σ σ = f τ := by
      rcases hσ with h | h
      · exact ⟨Equiv.refl _, h⟩
      · obtain ⟨τ, hτ⟩ := win2_relabel
        exact ⟨τ, h.trans hτ⟩
    obtain ⟨τ, hτ⟩ := he
    refine ⟨σ.symm.trans τ, ?_⟩
    ext i j
    simpa [f] using congr_fun (congr_fun hτ.symm (σ.symm i)) (σ.symm j)
  obtain ⟨hw, hwscore⟩ := win1_witness
  have hf : ∀ σ, score (f σ) = 2670 := fun σ => (score_relabel win1 σ).trans hwscore
  have all : {A : BinaryMatrix 8 | Maximizer A} = Set.range f := by
    ext A
    constructor
    · intro h
      exact orbit A h.1 (hwscore ▸ h.2 win1 hw)
    · rintro ⟨σ, rfl⟩
      refine ⟨admissible_relabel win1 σ hw, ?_⟩
      intro B hB
      rw [hf]
      rcases le_total (score B) 2670 with h | h
      · exact h
      · obtain ⟨τ, rfl⟩ := orbit B hB h
        exact (hf τ).le
  exact all

end Eight

namespace Eight
open OMA.S_oeis_a351984

private def slowDigit (x k : ℕ) : ℕ :=
  Nat.mod (Nat.shiftRight x (Nat.mul 32 k)) 4294967296

/- Expand T² - D U < 2670 D² in the three unsigned digits x, y and z.
   The constant terms 645120² and 40320 · 10321920 cancel. -/
private def slowLess (x y z : ℕ) : Bool :=
  Nat.blt
    (Nat.add (Nat.mul y y) (Nat.add (Nat.mul 225630720 x) (Nat.mul 40320 z)))
    (Nat.add (Nat.mul 2670 (Nat.mul x x))
      (Nat.add (Nat.mul x z) (Nat.add (Nat.mul 1290240 y) 4340625408000)))

private def slowOne (d t u : ℕ) (star : Bool) (k : ℕ) : Bool :=
  Nat.beq (slowDigit d k) 40320 ||
    slowLess (slowDigit d k) (slowDigit t k) (slowDigit u k) ||
    (star && (Nat.beq k 116 || Nat.beq k 120))

private def slowAll (d t u : ℕ) (star : Bool) : ℕ → Bool
  | 0 => true
  | n + 1 => slowOne d t u star n && slowAll d t u star n

def slow (d t u : ℕ) (star : Bool) : Bool :=
  slowAll d t u star 256

private lemma slowDigit_eq (x k : ℕ) : slowDigit x k = dig x k := by
  rw [slowDigit, Nat.shiftRight_eq', Nat.shiftRight_eq_div_pow]
  rfl

private lemma slowLess_lt (x y z : ℕ) (h : slowLess x y z = true) :
    ((y : ℤ) - 645120) ^ 2 - ((x : ℤ) - 40320) * ((z : ℤ) - 10321920) <
      2670 * ((x : ℤ) - 40320) ^ 2 := by
  rw [slowLess, Nat.blt_eq] at h
  change y * y + (225630720 * x + 40320 * z) <
    2670 * (x * x) + (x * z + (1290240 * y + 4340625408000)) at h
  have hz : (y : ℤ) * y + (225630720 * x + 40320 * z) <
      2670 * ((x : ℤ) * x) + (x * (z : ℤ) + (1290240 * y + 4340625408000)) := by
    exact_mod_cast h
  linarith only [hz]

private lemma slowAll_at (d t u : ℕ) (star : Bool) (n : ℕ)
    (hf : slowAll d t u star n = true) (k : ℕ) (hk : k < n) : slowOne d t u star k = true := by
  induction n with
  | zero => omega
  | succ n ih =>
    rw [slowAll, Bool.and_eq_true] at hf
    rcases Nat.lt_or_eq_of_le (Nat.le_of_lt_succ hk) with h | rfl
    · exact ih hf.2 h
    · exact hf.1

theorem slow_sound (d t u : ℕ) (star : Bool) (hf : slow d t u star = true)
    (k : ℕ) (hk : k < 256) (hne : valAt 40320 d k ≠ 0)
    (hle : 2670 * valAt 40320 d k ^ 2 ≤
      valAt 645120 t k ^ 2 - valAt 40320 d k * valAt 10321920 u k) :
    star = true ∧ (k = 116 ∨ k = 120) := by
  have h := slowAll_at d t u star 256 hf k hk
  simp only [slowOne, slowDigit_eq, Bool.or_eq_true, Bool.and_eq_true, Nat.beq_eq] at h
  rcases h with (h | h) | h
  · exact (hne (by simp [valAt, h])).elim
  · exact (not_lt_of_ge hle (slowLess_lt _ _ _ h)).elim
  · exact h

lemma mask_exists (A : BinaryMatrix 8) :
    ∃ k : ℕ, k < 256 ∧ dmat A k = A.map Bool.toInt := by
  let bits := List.ofFn (fun i : Fin 8 => A i i)
  let v := BitVec.ofBoolListLE bits
  have hv (i : Fin 8) : v.toNat.testBit i.val = A i i := by
    change (BitVec.ofBoolListLE bits).getLsbD i.val = _
    rw [BitVec.getLsbD_ofBoolListLE, List.getD_eq_getElem?_getD,
      List.getElem?_eq_getElem (by simp [bits])]
    simp only [bits, List.getElem_ofFn, Option.getD_some]
  refine ⟨v.toNat, ?_, ?_⟩
  · simpa [bits] using v.isLt
  · ext i j
    by_cases hij : i = j
    · subst j
      simp [dmat, hv]
    · simp [dmat, hij]

private def withWinningEdges (k : ℕ) : BinaryMatrix 8 := fun i j =>
  if i = j then k.testBit i.val else if i < j then win1 i j else win1 j i

lemma winner_of_mask (A : BinaryMatrix 8) (hs : ∀ i j, A i j = A j i)
    (k : ℕ) (hk : dmat A k = A.map Bool.toInt) (hm : k = 116 ∨ k = 120)
    (he : ∀ i j, i < j → A i j = win1 i j) : A = win1 ∨ A = win2 := by
  have hA : A = withWinningEdges k := by
    ext i j
    by_cases hij : i = j
    · subst j
      have hi := congr_fun (congr_fun hk i) i
      have inj : ∀ a b : Bool, a.toInt = b.toInt → b = a := by decide
      simp [withWinningEdges]
      apply inj
      simpa [dmat] using hi
    · simp only [withWinningEdges, if_neg hij]
      split
      · next h => exact he i j h
      · next h => exact (hs i j).trans (he j i (lt_of_le_of_ne (le_of_not_gt h) (Ne.symm hij)))
  rw [hA]
  rcases hm with rfl | rfl
  · left
    decide +kernel
  · right
    decide +kernel

end Eight

namespace Eight
open OMA.S_oeis_a351984

def atD (A : BinaryMatrix 8) : ℕ :=
  packedD
    (A 0 1)
    (A 0 2) (A 1 2)
    (A 0 3) (A 1 3) (A 2 3)
    (A 0 4) (A 1 4) (A 2 4) (A 3 4)
    (A 0 5) (A 1 5) (A 2 5) (A 3 5) (A 4 5)
    (A 0 6) (A 1 6) (A 2 6) (A 3 6) (A 4 6) (A 5 6)
    (A 0 7) (A 1 7) (A 2 7) (A 3 7) (A 4 7) (A 5 7) (A 6 7)

def star (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 x21 x22 x23 x24 x25 x26 x27 : Bool) : Bool :=
  x0 && x1 && x2 && x3 && x4 && (!x5) && x6 &&
  x7 && (!x8) && (!x9) && x10 && (!x11) && x12 && (!x13) &&
  (!x14) && (!x15) && x16 && (!x17) && x18 && (!x19) && (!x20) &&
  (!x21) && (!x22) && (!x23) && (!x24) && x25 && x26 && x27

def ev {α : Type} (x : ℕ) (f : ℕ → α) := match x with | 0 => f 0 | n+1 => f (n+1)

def check8 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 x21 x22 x23 x24 x25 x26 x27 : Bool) : Bool :=
  ev (packedD x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 x21 x22 x23 x24 x25 x26 x27) fun d =>
    ev (diff 40320 d) fun t =>
      ev (diff 645120 t) fun u =>
        fast d t u || slow d t u (star x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 x21 x22 x23 x24 x25 x26 x27)

private def hasWinningEdges (A : BinaryMatrix 8) : Bool :=
  star
    (A 0 1)
    (A 0 2) (A 1 2)
    (A 0 3) (A 1 3) (A 2 3)
    (A 0 4) (A 1 4) (A 2 4) (A 3 4)
    (A 0 5) (A 1 5) (A 2 5) (A 3 5) (A 4 5)
    (A 0 6) (A 1 6) (A 2 6) (A 3 6) (A 4 6) (A 5 6)
    (A 0 7) (A 1 7) (A 2 7) (A 3 7) (A 4 7) (A 5 7) (A 6 7)

private lemma ev_apply {α : Type} (x : ℕ) (f : ℕ → α) : ev x f = f x := by
  cases x <;> rfl

private lemma star_edges (A : BinaryMatrix 8) (h : hasWinningEdges A = true) :
    ∀ i j, i < j → A i j = win1 i j := by
  simp only [hasWinningEdges, star, Bool.and_eq_true, Bool.not_eq_true'] at h
  intro i j hij
  fin_cases i <;> fin_cases j <;> first | exact (absurd hij (by decide)) | simp [win1, h]

private lemma trace_bound (A : BinaryMatrix 8) (ha : Admissible A)
    (hs : 2670 ≤ score A) :
    2670 * (A.map Bool.toInt).det ^ 2 ≤
      tr1 (A.map Bool.toInt) ^ 2 - (A.map Bool.toInt).det * tr2 (A.map Bool.toInt) := by
  have hsymmetric : (A.map Bool.toInt).IsSymm := by
    ext i j
    exact congrArg Bool.toInt (ha.1 j i)
  rw [← adjugate_sum_sq _ hsymmetric]
  have hd := ((OMA.R_oeis_a351984_R1.admissible_iff A).mp ha).2
  rw [OMA.R_oeis_a351984_R1.score_eq, le_div_iff₀ (by positivity)] at hs
  exact_mod_cast hs

private lemma classified (A : BinaryMatrix 8) (ha : Admissible A)
    (hs : 2670 ≤ score A) (d : ℕ)
    (hp : Fits 40320 d ∧ ∀ k : ℕ, k < 256 → valAt 40320 d k = (dmat A k).det)
    (hc : (fast d (diff 40320 d) (diff 645120 (diff 40320 d)) ||
      slow d (diff 40320 d) (diff 645120 (diff 40320 d)) (hasWinningEdges A)) = true) :
    A = win1 ∨ A = win2 := by
  let t := diff 40320 d
  let u := diff 645120 t
  have ht : Fits 645120 t ∧ ∀ k : ℕ, k < 256 → valAt 645120 t k = tr1 (dmat A k) :=
    diff_spec 40320 d (by decide) hp.1 A Matrix.det hp.2
  have hu : Fits 10321920 u ∧ ∀ k : ℕ, k < 256 → valAt 10321920 u k = tr2 (dmat A k) :=
    diff_spec 645120 t (by decide) ht.1 A tr1 ht.2
  obtain ⟨k, hk, hm⟩ := mask_exists A
  have hne : valAt 40320 d k ≠ 0 := by
    rw [hp.2 k hk, hm]
    exact ((OMA.R_oeis_a351984_R1.admissible_iff A).mp ha).2
  have hle : 2670 * valAt 40320 d k ^ 2 ≤
      valAt 645120 t k ^ 2 - valAt 40320 d k * valAt 10321920 u k := by
    rw [hp.2 k hk, ht.2 k hk, hu.2 k hk, hm]
    exact trace_bound A ha hs
  rw [Bool.or_eq_true] at hc
  rcases hc with hf | hf
  · exact (not_lt_of_ge hle (fast_sound d t u hp.1 ht.1 hu.1 hf k hk hne)).elim
  · obtain ⟨hstar, hmask⟩ := slow_sound d t u _ hf k hk hne hle
    exact winner_of_mask A ha.1 k hm hmask (star_edges A hstar)

private theorem reach
    (hp : ∀ A : BinaryMatrix 8, (∀ i j, A i j = A j i) →
      Fits 40320 (atD A) ∧ ∀ k : ℕ, k < 256 → valAt 40320 (atD A) k = (dmat A k).det)
    (ht : ∀ x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 : Bool,
      grow check8 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 = true) :
    ∀ A : BinaryMatrix 8, Admissible A → 2670 ≤ score A →
      ∃ σ : Equiv.Perm (Fin 8), A.submatrix σ σ = win1 ∨ A.submatrix σ σ = win2 := by
  intro A ha hs
  obtain ⟨σ, hsrt⟩ := exists_prefixOK A ha.1
  have hb := admissible_relabel A σ ha
  have hc := grow_sound check8 (A.submatrix σ σ) hb.1 hsrt ht
  simp only [check8, ev_apply] at hc
  refine ⟨σ, classified _ hb ?_ _ (hp _ hb.1) hc⟩
  rwa [score_relabel]

end Eight

namespace Eight
open OMA.S_oeis_a351984

private def b21 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 : Bool) : Bool := grow6 check8 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20

private def b20 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 : Bool) : Bool := growBoth fun x20 => b21 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20

private theorem pair20 {x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 : Bool} (h : b21 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 false = true) (j : b21 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 true = true) :
    b20 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 = true := by
  change (b21 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 false && b21 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 true) = true
  rw [h, j]
  rfl

private def b19 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 : Bool) : Bool := growBoth fun x19 => b20 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19

private theorem pair19 {x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 : Bool} (h : b20 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 false = true) (j : b20 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 true = true) :
    b19 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 = true := by
  change (b20 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 false && b20 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 true) = true
  rw [h, j]
  rfl

private def b18 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 : Bool) : Bool := growBoth fun x18 => b19 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18

private theorem pair18 {x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 : Bool} (h : b19 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 false = true) (j : b19 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 true = true) :
    b18 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 = true := by
  change (b19 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 false && b19 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 true) = true
  rw [h, j]
  rfl

private def b17 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 : Bool) : Bool := growBoth fun x17 => b18 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17

private theorem pair17 {x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 : Bool} (h : b18 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 false = true) (j : b18 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 true = true) :
    b17 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 = true := by
  change (b18 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 false && b18 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 true) = true
  rw [h, j]
  rfl

private def b16 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 : Bool) : Bool := growBoth fun x16 => b17 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16

private theorem pair16 {x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 : Bool} (h : b17 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 false = true) (j : b17 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 true = true) :
    b16 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 = true := by
  change (b17 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 false && b17 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 true) = true
  rw [h, j]
  rfl

private def b15 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 : Bool) : Bool := grow5 check8 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14

private theorem pair15 {x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 : Bool} (h : b16 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 false = true) (j : b16 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 true = true) :
    b15 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 = true := by
  change cond (growValid5 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14) (b16 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 false && b16 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 true) true = true
  rw [h, j]
  cases (growValid5 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14) <;> rfl

private def b14 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 : Bool) : Bool := growBoth fun x14 => b15 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14

private theorem pair14 {x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 : Bool} (h : b15 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 false = true) (j : b15 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 true = true) :
    b14 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 = true := by
  change (b15 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 false && b15 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 true) = true
  rw [h, j]
  rfl

private def b13 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 : Bool) : Bool := growBoth fun x13 => b14 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13

private theorem pair13 {x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 : Bool} (h : b14 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 false = true) (j : b14 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 true = true) :
    b13 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 = true := by
  change (b14 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 false && b14 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 true) = true
  rw [h, j]
  rfl

private def b12 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 : Bool) : Bool := growBoth fun x12 => b13 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12

private theorem pair12 {x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 : Bool} (h : b13 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 false = true) (j : b13 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 true = true) :
    b12 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 = true := by
  change (b13 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 false && b13 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 true) = true
  rw [h, j]
  rfl

private def b11 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 : Bool) : Bool := growBoth fun x11 => b12 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11

private theorem pair11 {x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 : Bool} (h : b12 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 false = true) (j : b12 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 true = true) :
    b11 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 = true := by
  change (b12 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 false && b12 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 true) = true
  rw [h, j]
  rfl

private def b10 (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 : Bool) : Bool := grow check8 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9

private theorem pair10 {x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 : Bool} (h : b11 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 false = true) (j : b11 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 true = true) :
    b10 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 = true := by
  change cond (growValid1 x0 && growValid2 x0 x1 x2 && growValid3 x0 x1 x2 x3 x4 x5 && growValid4 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9) (b11 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 false && b11 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 true) true = true
  rw [h, j]
  cases (growValid1 x0 && growValid2 x0 x1 x2 && growValid3 x0 x1 x2 x3 x4 x5 && growValid4 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9) <;> rfl

private def b9 (x0 x1 x2 x3 x4 x5 x6 x7 x8 : Bool) : Bool := growBoth fun x9 => b10 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9

private theorem pair9 {x0 x1 x2 x3 x4 x5 x6 x7 x8 : Bool} (h : b10 x0 x1 x2 x3 x4 x5 x6 x7 x8 false = true) (j : b10 x0 x1 x2 x3 x4 x5 x6 x7 x8 true = true) :
    b9 x0 x1 x2 x3 x4 x5 x6 x7 x8 = true := by
  change (b10 x0 x1 x2 x3 x4 x5 x6 x7 x8 false && b10 x0 x1 x2 x3 x4 x5 x6 x7 x8 true) = true
  rw [h, j]
  rfl

private def b8 (x0 x1 x2 x3 x4 x5 x6 x7 : Bool) : Bool := growBoth fun x8 => b9 x0 x1 x2 x3 x4 x5 x6 x7 x8

private theorem pair8 {x0 x1 x2 x3 x4 x5 x6 x7 : Bool} (h : b9 x0 x1 x2 x3 x4 x5 x6 x7 false = true) (j : b9 x0 x1 x2 x3 x4 x5 x6 x7 true = true) :
    b8 x0 x1 x2 x3 x4 x5 x6 x7 = true := by
  change (b9 x0 x1 x2 x3 x4 x5 x6 x7 false && b9 x0 x1 x2 x3 x4 x5 x6 x7 true) = true
  rw [h, j]
  rfl

private def b7 (x0 x1 x2 x3 x4 x5 x6 : Bool) : Bool := growBoth fun x7 => b8 x0 x1 x2 x3 x4 x5 x6 x7

private theorem pair7 {x0 x1 x2 x3 x4 x5 x6 : Bool} (h : b8 x0 x1 x2 x3 x4 x5 x6 false = true) (j : b8 x0 x1 x2 x3 x4 x5 x6 true = true) :
    b7 x0 x1 x2 x3 x4 x5 x6 = true := by
  change (b8 x0 x1 x2 x3 x4 x5 x6 false && b8 x0 x1 x2 x3 x4 x5 x6 true) = true
  rw [h, j]
  rfl

private def b6 (x0 x1 x2 x3 x4 x5 : Bool) : Bool := growBoth fun x6 => b7 x0 x1 x2 x3 x4 x5 x6

private theorem pair6 {x0 x1 x2 x3 x4 x5 : Bool} (h : b7 x0 x1 x2 x3 x4 x5 false = true) (j : b7 x0 x1 x2 x3 x4 x5 true = true) :
    b6 x0 x1 x2 x3 x4 x5 = true := by
  change (b7 x0 x1 x2 x3 x4 x5 false && b7 x0 x1 x2 x3 x4 x5 true) = true
  rw [h, j]
  rfl

private def b5 (x0 x1 x2 x3 x4 : Bool) : Bool := growBoth fun x5 => b6 x0 x1 x2 x3 x4 x5

private theorem pair5 {x0 x1 x2 x3 x4 : Bool} (h : b6 x0 x1 x2 x3 x4 false = true) (j : b6 x0 x1 x2 x3 x4 true = true) :
    b5 x0 x1 x2 x3 x4 = true := by
  change (b6 x0 x1 x2 x3 x4 false && b6 x0 x1 x2 x3 x4 true) = true
  rw [h, j]
  rfl

private def b4 (x0 x1 x2 x3 : Bool) : Bool := growBoth fun x4 => b5 x0 x1 x2 x3 x4

private theorem pair4 {x0 x1 x2 x3 : Bool} (h : b5 x0 x1 x2 x3 false = true) (j : b5 x0 x1 x2 x3 true = true) :
    b4 x0 x1 x2 x3 = true := by
  change (b5 x0 x1 x2 x3 false && b5 x0 x1 x2 x3 true) = true
  rw [h, j]
  rfl

private def b3 (x0 x1 x2 : Bool) : Bool := growBoth fun x3 => b4 x0 x1 x2 x3

private theorem pair3 {x0 x1 x2 : Bool} (h : b4 x0 x1 x2 false = true) (j : b4 x0 x1 x2 true = true) :
    b3 x0 x1 x2 = true := by
  change (b4 x0 x1 x2 false && b4 x0 x1 x2 true) = true
  rw [h, j]
  rfl

private def b2 (x0 x1 : Bool) : Bool := growBoth fun x2 => b3 x0 x1 x2

private theorem pair2 {x0 x1 : Bool} (h : b3 x0 x1 false = true) (j : b3 x0 x1 true = true) :
    b2 x0 x1 = true := by
  change (b3 x0 x1 false && b3 x0 x1 true) = true
  rw [h, j]
  rfl

private def b1 (x0 : Bool) : Bool := growBoth fun x1 => b2 x0 x1

private theorem pair1 {x0 : Bool} (h : b2 x0 false = true) (j : b2 x0 true = true) :
    b1 x0 = true := by
  change (b2 x0 false && b2 x0 true) = true
  rw [h, j]
  rfl

private def b0 : Bool := growBoth fun x0 => b1 x0

private theorem pair0 (h : b1 false = true) (j : b1 true = true) :
    b0 = true := by
  change (b1 false && b1 true) = true
  rw [h, j]
  rfl

private theorem specializeBit {f : Bool → Bool} (h : growBoth f = true) (x : Bool) : f x = true := by
  cases x
  · exact (Bool.and_eq_true_iff.mp h).1
  · exact (Bool.and_eq_true_iff.mp h).2

/- Each block has its own kernel computation. A data wrapper lets the checker
   free the intermediate expressions before checking the next block. -/
private structure Verified (x : Bool) : Type where
  ok : x = true

set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2 : Verified (b1 false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r6 : Verified (b2 true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r56 : Verified (b5 true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r912 : Verified (b9 true true false false true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1826 : Verified (b10 true true false false true false false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r14616 : Verified (b13 true true false false true false false false true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r14617 : Verified (b13 true true false false true false false false true true false false true) := ⟨by decide +kernel⟩
private def r7308 : Verified (b12 true true false false true false false false true true false false) := ⟨pair12 r14616.ok r14617.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r7309 : Verified (b12 true true false false true false false false true true false true) := ⟨by decide +kernel⟩
private def r3654 : Verified (b11 true true false false true false false false true true false) := ⟨pair11 r7308.ok r7309.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r3655 : Verified (b11 true true false false true false false false true true true) := ⟨by decide +kernel⟩
private def r1827 : Verified (b10 true true false false true false false false true true) := ⟨pair10 r3654.ok r3655.ok⟩
private def r913 : Verified (b9 true true false false true false false false true) := ⟨pair9 r1826.ok r1827.ok⟩
private def r456 : Verified (b8 true true false false true false false false) := ⟨pair8 r912.ok r913.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r457 : Verified (b8 true true false false true false false true) := ⟨by decide +kernel⟩
private def r228 : Verified (b7 true true false false true false false) := ⟨pair7 r456.ok r457.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r229 : Verified (b7 true true false false true false true) := ⟨by decide +kernel⟩
private def r114 : Verified (b6 true true false false true false) := ⟨pair6 r228.ok r229.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r460 : Verified (b8 true true false false true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r14752 : Verified (b13 true true false false true true false true false false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r14753 : Verified (b13 true true false false true true false true false false false false true) := ⟨by decide +kernel⟩
private def r7376 : Verified (b12 true true false false true true false true false false false false) := ⟨pair12 r14752.ok r14753.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r7377 : Verified (b12 true true false false true true false true false false false true) := ⟨by decide +kernel⟩
private def r3688 : Verified (b11 true true false false true true false true false false false) := ⟨pair11 r7376.ok r7377.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r3689 : Verified (b11 true true false false true true false true false false true) := ⟨by decide +kernel⟩
private def r1844 : Verified (b10 true true false false true true false true false false) := ⟨pair10 r3688.ok r3689.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1845 : Verified (b10 true true false false true true false true false true) := ⟨by decide +kernel⟩
private def r922 : Verified (b9 true true false false true true false true false) := ⟨pair9 r1844.ok r1845.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r3692 : Verified (b11 true true false false true true false true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r29544 : Verified (b14 true true false false true true false true true false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r59090 : Verified (b15 true true false false true true false true true false true false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r59091 : Verified (b15 true true false false true true false true true false true false false true true) := ⟨by decide +kernel⟩
private def r29545 : Verified (b14 true true false false true true false true true false true false false true) := ⟨pair14 r59090.ok r59091.ok⟩
private def r14772 : Verified (b13 true true false false true true false true true false true false false) := ⟨pair13 r29544.ok r29545.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r14773 : Verified (b13 true true false false true true false true true false true false true) := ⟨by decide +kernel⟩
private def r7386 : Verified (b12 true true false false true true false true true false true false) := ⟨pair12 r14772.ok r14773.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r236384 : Verified (b17 true true false false true true false true true false true true false false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r236385 : Verified (b17 true true false false true true false true true false true true false false false false true) := ⟨by decide +kernel⟩
private def r118192 : Verified (b16 true true false false true true false true true false true true false false false false) := ⟨pair16 r236384.ok r236385.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r118193 : Verified (b16 true true false false true true false true true false true true false false false true) := ⟨by decide +kernel⟩
private def r59096 : Verified (b15 true true false false true true false true true false true true false false false) := ⟨pair15 r118192.ok r118193.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r59097 : Verified (b15 true true false false true true false true true false true true false false true) := ⟨by decide +kernel⟩
private def r29548 : Verified (b14 true true false false true true false true true false true true false false) := ⟨pair14 r59096.ok r59097.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r29549 : Verified (b14 true true false false true true false true true false true true false true) := ⟨by decide +kernel⟩
private def r14774 : Verified (b13 true true false false true true false true true false true true false) := ⟨pair13 r29548.ok r29549.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r14775 : Verified (b13 true true false false true true false true true false true true true) := ⟨by decide +kernel⟩
private def r7387 : Verified (b12 true true false false true true false true true false true true) := ⟨pair12 r14774.ok r14775.ok⟩
private def r3693 : Verified (b11 true true false false true true false true true false true) := ⟨pair11 r7386.ok r7387.ok⟩
private def r1846 : Verified (b10 true true false false true true false true true false) := ⟨pair10 r3692.ok r3693.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1847 : Verified (b10 true true false false true true false true true true) := ⟨by decide +kernel⟩
private def r923 : Verified (b9 true true false false true true false true true) := ⟨pair9 r1846.ok r1847.ok⟩
private def r461 : Verified (b8 true true false false true true false true) := ⟨pair8 r922.ok r923.ok⟩
private def r230 : Verified (b7 true true false false true true false) := ⟨pair7 r460.ok r461.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r29568 : Verified (b14 true true false false true true true false false false false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r29569 : Verified (b14 true true false false true true true false false false false false false true) := ⟨by decide +kernel⟩
private def r14784 : Verified (b13 true true false false true true true false false false false false false) := ⟨pair13 r29568.ok r29569.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r14785 : Verified (b13 true true false false true true true false false false false false true) := ⟨by decide +kernel⟩
private def r7392 : Verified (b12 true true false false true true true false false false false false) := ⟨pair12 r14784.ok r14785.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r7393 : Verified (b12 true true false false true true true false false false false true) := ⟨by decide +kernel⟩
private def r3696 : Verified (b11 true true false false true true true false false false false) := ⟨pair11 r7392.ok r7393.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r3697 : Verified (b11 true true false false true true true false false false true) := ⟨by decide +kernel⟩
private def r1848 : Verified (b10 true true false false true true true false false false) := ⟨pair10 r3696.ok r3697.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r7396 : Verified (b12 true true false false true true true false false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r14794 : Verified (b13 true true false false true true true false false true false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r59180 : Verified (b15 true true false false true true true false false true false true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r59181 : Verified (b15 true true false false true true true false false true false true true false true) := ⟨by decide +kernel⟩
private def r29590 : Verified (b14 true true false false true true true false false true false true true false) := ⟨pair14 r59180.ok r59181.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r29591 : Verified (b14 true true false false true true true false false true false true true true) := ⟨by decide +kernel⟩
private def r14795 : Verified (b13 true true false false true true true false false true false true true) := ⟨pair13 r29590.ok r29591.ok⟩
private def r7397 : Verified (b12 true true false false true true true false false true false true) := ⟨pair12 r14794.ok r14795.ok⟩
private def r3698 : Verified (b11 true true false false true true true false false true false) := ⟨pair11 r7396.ok r7397.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r7398 : Verified (b12 true true false false true true true false false true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r236768 : Verified (b17 true true false false true true true false false true true true false false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r236769 : Verified (b17 true true false false true true true false false true true true false false false false true) := ⟨by decide +kernel⟩
private def r118384 : Verified (b16 true true false false true true true false false true true true false false false false) := ⟨pair16 r236768.ok r236769.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r118385 : Verified (b16 true true false false true true true false false true true true false false false true) := ⟨by decide +kernel⟩
private def r59192 : Verified (b15 true true false false true true true false false true true true false false false) := ⟨pair15 r118384.ok r118385.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r59193 : Verified (b15 true true false false true true true false false true true true false false true) := ⟨by decide +kernel⟩
private def r29596 : Verified (b14 true true false false true true true false false true true true false false) := ⟨pair14 r59192.ok r59193.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r29597 : Verified (b14 true true false false true true true false false true true true false true) := ⟨by decide +kernel⟩
private def r14798 : Verified (b13 true true false false true true true false false true true true false) := ⟨pair13 r29596.ok r29597.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r14799 : Verified (b13 true true false false true true true false false true true true true) := ⟨by decide +kernel⟩
private def r7399 : Verified (b12 true true false false true true true false false true true true) := ⟨pair12 r14798.ok r14799.ok⟩
private def r3699 : Verified (b11 true true false false true true true false false true true) := ⟨pair11 r7398.ok r7399.ok⟩
private def r1849 : Verified (b10 true true false false true true true false false true) := ⟨pair10 r3698.ok r3699.ok⟩
private def r924 : Verified (b9 true true false false true true true false false) := ⟨pair9 r1848.ok r1849.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r925 : Verified (b9 true true false false true true true false true) := ⟨by decide +kernel⟩
private def r462 : Verified (b8 true true false false true true true false) := ⟨pair8 r924.ok r925.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r463 : Verified (b8 true true false false true true true true) := ⟨by decide +kernel⟩
private def r231 : Verified (b7 true true false false true true true) := ⟨pair7 r462.ok r463.ok⟩
private def r115 : Verified (b6 true true false false true true) := ⟨pair6 r230.ok r231.ok⟩
private def r57 : Verified (b5 true true false false true) := ⟨pair5 r114.ok r115.ok⟩
private def r28 : Verified (b4 true true false false) := ⟨pair4 r56.ok r57.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r29 : Verified (b4 true true false true) := ⟨by decide +kernel⟩
private def r14 : Verified (b3 true true false) := ⟨pair3 r28.ok r29.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r30 : Verified (b4 true true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r496 : Verified (b8 true true true true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r31808 : Verified (b14 true true true true false false false true false false false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r31809 : Verified (b14 true true true true false false false true false false false false false true) := ⟨by decide +kernel⟩
private def r15904 : Verified (b13 true true true true false false false true false false false false false) := ⟨pair13 r31808.ok r31809.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r15905 : Verified (b13 true true true true false false false true false false false false true) := ⟨by decide +kernel⟩
private def r7952 : Verified (b12 true true true true false false false true false false false false) := ⟨pair12 r15904.ok r15905.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r7953 : Verified (b12 true true true true false false false true false false false true) := ⟨by decide +kernel⟩
private def r3976 : Verified (b11 true true true true false false false true false false false) := ⟨pair11 r7952.ok r7953.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r3977 : Verified (b11 true true true true false false false true false false true) := ⟨by decide +kernel⟩
private def r1988 : Verified (b10 true true true true false false false true false false) := ⟨pair10 r3976.ok r3977.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r31824 : Verified (b14 true true true true false false false true false true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r63650 : Verified (b15 true true true true false false false true false true false false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r127302 : Verified (b16 true true true true false false false true false true false false false true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r127303 : Verified (b16 true true true true false false false true false true false false false true true true) := ⟨by decide +kernel⟩
private def r63651 : Verified (b15 true true true true false false false true false true false false false true true) := ⟨pair15 r127302.ok r127303.ok⟩
private def r31825 : Verified (b14 true true true true false false false true false true false false false true) := ⟨pair14 r63650.ok r63651.ok⟩
private def r15912 : Verified (b13 true true true true false false false true false true false false false) := ⟨pair13 r31824.ok r31825.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r63652 : Verified (b15 true true true true false false false true false true false false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r127306 : Verified (b16 true true true true false false false true false true false false true false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r127307 : Verified (b16 true true true true false false false true false true false false true false true true) := ⟨by decide +kernel⟩
private def r63653 : Verified (b15 true true true true false false false true false true false false true false true) := ⟨pair15 r127306.ok r127307.ok⟩
private def r31826 : Verified (b14 true true true true false false false true false true false false true false) := ⟨pair14 r63652.ok r63653.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r127308 : Verified (b16 true true true true false false false true false true false false true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r127309 : Verified (b16 true true true true false false false true false true false false true true false true) := ⟨by decide +kernel⟩
private def r63654 : Verified (b15 true true true true false false false true false true false false true true false) := ⟨pair15 r127308.ok r127309.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r509240 : Verified (b18 true true true true false false false true false true false false true true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r509241 : Verified (b18 true true true true false false false true false true false false true true true false false true) := ⟨by decide +kernel⟩
private def r254620 : Verified (b17 true true true true false false false true false true false false true true true false false) := ⟨pair17 r509240.ok r509241.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r254621 : Verified (b17 true true true true false false false true false true false false true true true false true) := ⟨by decide +kernel⟩
private def r127310 : Verified (b16 true true true true false false false true false true false false true true true false) := ⟨pair16 r254620.ok r254621.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r254622 : Verified (b17 true true true true false false false true false true false false true true true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r254623 : Verified (b17 true true true true false false false true false true false false true true true true true) := ⟨by decide +kernel⟩
private def r127311 : Verified (b16 true true true true false false false true false true false false true true true true) := ⟨pair16 r254622.ok r254623.ok⟩
private def r63655 : Verified (b15 true true true true false false false true false true false false true true true) := ⟨pair15 r127310.ok r127311.ok⟩
private def r31827 : Verified (b14 true true true true false false false true false true false false true true) := ⟨pair14 r63654.ok r63655.ok⟩
private def r15913 : Verified (b13 true true true true false false false true false true false false true) := ⟨pair13 r31826.ok r31827.ok⟩
private def r7956 : Verified (b12 true true true true false false false true false true false false) := ⟨pair12 r15912.ok r15913.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r31828 : Verified (b14 true true true true false false false true false true false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r254632 : Verified (b17 true true true true false false false true false true false true false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r254633 : Verified (b17 true true true true false false false true false true false true false true false false true) := ⟨by decide +kernel⟩
private def r127316 : Verified (b16 true true true true false false false true false true false true false true false false) := ⟨pair16 r254632.ok r254633.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r127317 : Verified (b16 true true true true false false false true false true false true false true false true) := ⟨by decide +kernel⟩
private def r63658 : Verified (b15 true true true true false false false true false true false true false true false) := ⟨pair15 r127316.ok r127317.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r63659 : Verified (b15 true true true true false false false true false true false true false true true) := ⟨by decide +kernel⟩
private def r31829 : Verified (b14 true true true true false false false true false true false true false true) := ⟨pair14 r63658.ok r63659.ok⟩
private def r15914 : Verified (b13 true true true true false false false true false true false true false) := ⟨pair13 r31828.ok r31829.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r15915 : Verified (b13 true true true true false false false true false true false true true) := ⟨by decide +kernel⟩
private def r7957 : Verified (b12 true true true true false false false true false true false true) := ⟨pair12 r15914.ok r15915.ok⟩
private def r3978 : Verified (b11 true true true true false false false true false true false) := ⟨pair11 r7956.ok r7957.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r63664 : Verified (b15 true true true true false false false true false true true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r254660 : Verified (b17 true true true true false false false true false true true false false false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r254661 : Verified (b17 true true true true false false false true false true true false false false true false true) := ⟨by decide +kernel⟩
private def r127330 : Verified (b16 true true true true false false false true false true true false false false true false) := ⟨pair16 r254660.ok r254661.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r127331 : Verified (b16 true true true true false false false true false true true false false false true true) := ⟨by decide +kernel⟩
private def r63665 : Verified (b15 true true true true false false false true false true true false false false true) := ⟨pair15 r127330.ok r127331.ok⟩
private def r31832 : Verified (b14 true true true true false false false true false true true false false false) := ⟨pair14 r63664.ok r63665.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r31833 : Verified (b14 true true true true false false false true false true true false false true) := ⟨by decide +kernel⟩
private def r15916 : Verified (b13 true true true true false false false true false true true false false) := ⟨pair13 r31832.ok r31833.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r15917 : Verified (b13 true true true true false false false true false true true false true) := ⟨by decide +kernel⟩
private def r7958 : Verified (b12 true true true true false false false true false true true false) := ⟨pair12 r15916.ok r15917.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r7959 : Verified (b12 true true true true false false false true false true true true) := ⟨by decide +kernel⟩
private def r3979 : Verified (b11 true true true true false false false true false true true) := ⟨pair11 r7958.ok r7959.ok⟩
private def r1989 : Verified (b10 true true true true false false false true false true) := ⟨pair10 r3978.ok r3979.ok⟩
private def r994 : Verified (b9 true true true true false false false true false) := ⟨pair9 r1988.ok r1989.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r995 : Verified (b9 true true true true false false false true true) := ⟨by decide +kernel⟩
private def r497 : Verified (b8 true true true true false false false true) := ⟨pair8 r994.ok r995.ok⟩
private def r248 : Verified (b7 true true true true false false false) := ⟨pair7 r496.ok r497.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1992 : Verified (b10 true true true true false false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r7972 : Verified (b12 true true true true false false true false false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r31892 : Verified (b14 true true true true false false true false false true false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r510288 : Verified (b18 true true true true false false true false false true false true false true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r510289 : Verified (b18 true true true true false false true false false true false true false true false false false true) := ⟨by decide +kernel⟩
private def r255144 : Verified (b17 true true true true false false true false false true false true false true false false false) := ⟨pair17 r510288.ok r510289.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r255145 : Verified (b17 true true true true false false true false false true false true false true false false true) := ⟨by decide +kernel⟩
private def r127572 : Verified (b16 true true true true false false true false false true false true false true false false) := ⟨pair16 r255144.ok r255145.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r127573 : Verified (b16 true true true true false false true false false true false true false true false true) := ⟨by decide +kernel⟩
private def r63786 : Verified (b15 true true true true false false true false false true false true false true false) := ⟨pair15 r127572.ok r127573.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r63787 : Verified (b15 true true true true false false true false false true false true false true true) := ⟨by decide +kernel⟩
private def r31893 : Verified (b14 true true true true false false true false false true false true false true) := ⟨pair14 r63786.ok r63787.ok⟩
private def r15946 : Verified (b13 true true true true false false true false false true false true false) := ⟨pair13 r31892.ok r31893.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r15947 : Verified (b13 true true true true false false true false false true false true true) := ⟨by decide +kernel⟩
private def r7973 : Verified (b12 true true true true false false true false false true false true) := ⟨pair12 r15946.ok r15947.ok⟩
private def r3986 : Verified (b11 true true true true false false true false false true false) := ⟨pair11 r7972.ok r7973.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r3987 : Verified (b11 true true true true false false true false false true true) := ⟨by decide +kernel⟩
private def r1993 : Verified (b10 true true true true false false true false false true) := ⟨pair10 r3986.ok r3987.ok⟩
private def r996 : Verified (b9 true true true true false false true false false) := ⟨pair9 r1992.ok r1993.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r997 : Verified (b9 true true true true false false true false true) := ⟨by decide +kernel⟩
private def r498 : Verified (b8 true true true true false false true false) := ⟨pair8 r996.ok r997.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r499 : Verified (b8 true true true true false false true true) := ⟨by decide +kernel⟩
private def r249 : Verified (b7 true true true true false false true) := ⟨pair7 r498.ok r499.ok⟩
private def r124 : Verified (b6 true true true true false false) := ⟨pair6 r248.ok r249.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r125 : Verified (b6 true true true true false true) := ⟨by decide +kernel⟩
private def r62 : Verified (b5 true true true true false) := ⟨pair5 r124.ok r125.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1008 : Verified (b9 true true true true true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16144 : Verified (b13 true true true true true false false false true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16145 : Verified (b13 true true true true true false false false true false false false true) := ⟨by decide +kernel⟩
private def r8072 : Verified (b12 true true true true true false false false true false false false) := ⟨pair12 r16144.ok r16145.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r8073 : Verified (b12 true true true true true false false false true false false true) := ⟨by decide +kernel⟩
private def r4036 : Verified (b11 true true true true true false false false true false false) := ⟨pair11 r8072.ok r8073.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r4037 : Verified (b11 true true true true true false false false true false true) := ⟨by decide +kernel⟩
private def r2018 : Verified (b10 true true true true true false false false true false) := ⟨pair10 r4036.ok r4037.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16152 : Verified (b13 true true true true true false false false true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64612 : Verified (b15 true true true true true false false false true true false false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r516904 : Verified (b18 true true true true true false false false true true false false true false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r516905 : Verified (b18 true true true true true false false false true true false false true false true false false true) := ⟨by decide +kernel⟩
private def r258452 : Verified (b17 true true true true true false false false true true false false true false true false false) := ⟨pair17 r516904.ok r516905.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r258453 : Verified (b17 true true true true true false false false true true false false true false true false true) := ⟨by decide +kernel⟩
private def r129226 : Verified (b16 true true true true true false false false true true false false true false true false) := ⟨pair16 r258452.ok r258453.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129227 : Verified (b16 true true true true true false false false true true false false true false true true) := ⟨by decide +kernel⟩
private def r64613 : Verified (b15 true true true true true false false false true true false false true false true) := ⟨pair15 r129226.ok r129227.ok⟩
private def r32306 : Verified (b14 true true true true true false false false true true false false true false) := ⟨pair14 r64612.ok r64613.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129228 : Verified (b16 true true true true true false false false true true false false true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129229 : Verified (b16 true true true true true false false false true true false false true true false true) := ⟨by decide +kernel⟩
private def r64614 : Verified (b15 true true true true true false false false true true false false true true false) := ⟨pair15 r129228.ok r129229.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129230 : Verified (b16 true true true true true false false false true true false false true true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r258462 : Verified (b17 true true true true true false false false true true false false true true true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r258463 : Verified (b17 true true true true true false false false true true false false true true true true true) := ⟨by decide +kernel⟩
private def r129231 : Verified (b16 true true true true true false false false true true false false true true true true) := ⟨pair16 r258462.ok r258463.ok⟩
private def r64615 : Verified (b15 true true true true true false false false true true false false true true true) := ⟨pair15 r129230.ok r129231.ok⟩
private def r32307 : Verified (b14 true true true true true false false false true true false false true true) := ⟨pair14 r64614.ok r64615.ok⟩
private def r16153 : Verified (b13 true true true true true false false false true true false false true) := ⟨pair13 r32306.ok r32307.ok⟩
private def r8076 : Verified (b12 true true true true true false false false true true false false) := ⟨pair12 r16152.ok r16153.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r8077 : Verified (b12 true true true true true false false false true true false true) := ⟨by decide +kernel⟩
private def r4038 : Verified (b11 true true true true true false false false true true false) := ⟨pair11 r8076.ok r8077.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64624 : Verified (b15 true true true true true false false false true true true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r258500 : Verified (b17 true true true true true false false false true true true false false false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r258501 : Verified (b17 true true true true true false false false true true true false false false true false true) := ⟨by decide +kernel⟩
private def r129250 : Verified (b16 true true true true true false false false true true true false false false true false) := ⟨pair16 r258500.ok r258501.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129251 : Verified (b16 true true true true true false false false true true true false false false true true) := ⟨by decide +kernel⟩
private def r64625 : Verified (b15 true true true true true false false false true true true false false false true) := ⟨pair15 r129250.ok r129251.ok⟩
private def r32312 : Verified (b14 true true true true true false false false true true true false false false) := ⟨pair14 r64624.ok r64625.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32313 : Verified (b14 true true true true true false false false true true true false false true) := ⟨by decide +kernel⟩
private def r16156 : Verified (b13 true true true true true false false false true true true false false) := ⟨pair13 r32312.ok r32313.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16157 : Verified (b13 true true true true true false false false true true true false true) := ⟨by decide +kernel⟩
private def r8078 : Verified (b12 true true true true true false false false true true true false) := ⟨pair12 r16156.ok r16157.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r8079 : Verified (b12 true true true true true false false false true true true true) := ⟨by decide +kernel⟩
private def r4039 : Verified (b11 true true true true true false false false true true true) := ⟨pair11 r8078.ok r8079.ok⟩
private def r2019 : Verified (b10 true true true true true false false false true true) := ⟨pair10 r4038.ok r4039.ok⟩
private def r1009 : Verified (b9 true true true true true false false false true) := ⟨pair9 r2018.ok r2019.ok⟩
private def r504 : Verified (b8 true true true true true false false false) := ⟨pair8 r1008.ok r1009.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r505 : Verified (b8 true true true true true false false true) := ⟨by decide +kernel⟩
private def r252 : Verified (b7 true true true true true false false) := ⟨pair7 r504.ok r505.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16192 : Verified (b13 true true true true true false true false false false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64772 : Verified (b15 true true true true true false true false false false false false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259092 : Verified (b17 true true true true true false true false false false false false true false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259093 : Verified (b17 true true true true true false true false false false false false true false true false true) := ⟨by decide +kernel⟩
private def r129546 : Verified (b16 true true true true true false true false false false false false true false true false) := ⟨pair16 r259092.ok r259093.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129547 : Verified (b16 true true true true true false true false false false false false true false true true) := ⟨by decide +kernel⟩
private def r64773 : Verified (b15 true true true true true false true false false false false false true false true) := ⟨pair15 r129546.ok r129547.ok⟩
private def r32386 : Verified (b14 true true true true true false true false false false false false true false) := ⟨pair14 r64772.ok r64773.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32387 : Verified (b14 true true true true true false true false false false false false true true) := ⟨by decide +kernel⟩
private def r16193 : Verified (b13 true true true true true false true false false false false false true) := ⟨pair13 r32386.ok r32387.ok⟩
private def r8096 : Verified (b12 true true true true true false true false false false false false) := ⟨pair12 r16192.ok r16193.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64776 : Verified (b15 true true true true true false true false false false false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64777 : Verified (b15 true true true true true false true false false false false true false false true) := ⟨by decide +kernel⟩
private def r32388 : Verified (b14 true true true true true false true false false false false true false false) := ⟨pair14 r64776.ok r64777.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32389 : Verified (b14 true true true true true false true false false false false true false true) := ⟨by decide +kernel⟩
private def r16194 : Verified (b13 true true true true true false true false false false false true false) := ⟨pair13 r32388.ok r32389.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16195 : Verified (b13 true true true true true false true false false false false true true) := ⟨by decide +kernel⟩
private def r8097 : Verified (b12 true true true true true false true false false false false true) := ⟨pair12 r16194.ok r16195.ok⟩
private def r4048 : Verified (b11 true true true true true false true false false false false) := ⟨pair11 r8096.ok r8097.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64784 : Verified (b15 true true true true true false true false false false true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64785 : Verified (b15 true true true true true false true false false false true false false false true) := ⟨by decide +kernel⟩
private def r32392 : Verified (b14 true true true true true false true false false false true false false false) := ⟨pair14 r64784.ok r64785.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32393 : Verified (b14 true true true true true false true false false false true false false true) := ⟨by decide +kernel⟩
private def r16196 : Verified (b13 true true true true true false true false false false true false false) := ⟨pair13 r32392.ok r32393.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16197 : Verified (b13 true true true true true false true false false false true false true) := ⟨by decide +kernel⟩
private def r8098 : Verified (b12 true true true true true false true false false false true false) := ⟨pair12 r16196.ok r16197.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r8099 : Verified (b12 true true true true true false true false false false true true) := ⟨by decide +kernel⟩
private def r4049 : Verified (b11 true true true true true false true false false false true) := ⟨pair11 r8098.ok r8099.ok⟩
private def r2024 : Verified (b10 true true true true true false true false false false) := ⟨pair10 r4048.ok r4049.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2025 : Verified (b10 true true true true true false true false false true) := ⟨by decide +kernel⟩
private def r1012 : Verified (b9 true true true true true false true false false) := ⟨pair9 r2024.ok r2025.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32416 : Verified (b14 true true true true true false true false true false false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64834 : Verified (b15 true true true true true false true false true false false false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259340 : Verified (b17 true true true true true false true false true false false false false true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259341 : Verified (b17 true true true true true false true false true false false false false true true false true) := ⟨by decide +kernel⟩
private def r129670 : Verified (b16 true true true true true false true false true false false false false true true false) := ⟨pair16 r259340.ok r259341.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129671 : Verified (b16 true true true true true false true false true false false false false true true true) := ⟨by decide +kernel⟩
private def r64835 : Verified (b15 true true true true true false true false true false false false false true true) := ⟨pair15 r129670.ok r129671.ok⟩
private def r32417 : Verified (b14 true true true true true false true false true false false false false true) := ⟨pair14 r64834.ok r64835.ok⟩
private def r16208 : Verified (b13 true true true true true false true false true false false false false) := ⟨pair13 r32416.ok r32417.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64836 : Verified (b15 true true true true true false true false true false false false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259348 : Verified (b17 true true true true true false true false true false false false true false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259349 : Verified (b17 true true true true true false true false true false false false true false true false true) := ⟨by decide +kernel⟩
private def r129674 : Verified (b16 true true true true true false true false true false false false true false true false) := ⟨pair16 r259348.ok r259349.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129675 : Verified (b16 true true true true true false true false true false false false true false true true) := ⟨by decide +kernel⟩
private def r64837 : Verified (b15 true true true true true false true false true false false false true false true) := ⟨pair15 r129674.ok r129675.ok⟩
private def r32418 : Verified (b14 true true true true true false true false true false false false true false) := ⟨pair14 r64836.ok r64837.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518704 : Verified (b18 true true true true true false true false true false false false true true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518705 : Verified (b18 true true true true true false true false true false false false true true false false false true) := ⟨by decide +kernel⟩
private def r259352 : Verified (b17 true true true true true false true false true false false false true true false false false) := ⟨pair17 r518704.ok r518705.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259353 : Verified (b17 true true true true true false true false true false false false true true false false true) := ⟨by decide +kernel⟩
private def r129676 : Verified (b16 true true true true true false true false true false false false true true false false) := ⟨pair16 r259352.ok r259353.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129677 : Verified (b16 true true true true true false true false true false false false true true false true) := ⟨by decide +kernel⟩
private def r64838 : Verified (b15 true true true true true false true false true false false false true true false) := ⟨pair15 r129676.ok r129677.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518712 : Verified (b18 true true true true true false true false true false false false true true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037426 : Verified (b19 true true true true true false true false true false false false true true true false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037427 : Verified (b19 true true true true true false true false true false false false true true true false false true true) := ⟨by decide +kernel⟩
private def r518713 : Verified (b18 true true true true true false true false true false false false true true true false false true) := ⟨pair18 r1037426.ok r1037427.ok⟩
private def r259356 : Verified (b17 true true true true true false true false true false false false true true true false false) := ⟨pair17 r518712.ok r518713.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037428 : Verified (b19 true true true true true false true false true false false false true true true false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2074858 : Verified (b20 true true true true true false true false true false false false true true true false true false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2074859 : Verified (b20 true true true true true false true false true false false false true true true false true false true true) := ⟨by decide +kernel⟩
private def r1037429 : Verified (b19 true true true true true false true false true false false false true true true false true false true) := ⟨pair19 r2074858.ok r2074859.ok⟩
private def r518714 : Verified (b18 true true true true true false true false true false false false true true true false true false) := ⟨pair18 r1037428.ok r1037429.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518715 : Verified (b18 true true true true true false true false true false false false true true true false true true) := ⟨by decide +kernel⟩
private def r259357 : Verified (b17 true true true true true false true false true false false false true true true false true) := ⟨pair17 r518714.ok r518715.ok⟩
private def r129678 : Verified (b16 true true true true true false true false true false false false true true true false) := ⟨pair16 r259356.ok r259357.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037432 : Verified (b19 true true true true true false true false true false false false true true true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037433 : Verified (b19 true true true true true false true false true false false false true true true true false false true) := ⟨by decide +kernel⟩
private def r518716 : Verified (b18 true true true true true false true false true false false false true true true true false false) := ⟨pair18 r1037432.ok r1037433.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518717 : Verified (b18 true true true true true false true false true false false false true true true true false true) := ⟨by decide +kernel⟩
private def r259358 : Verified (b17 true true true true true false true false true false false false true true true true false) := ⟨pair17 r518716.ok r518717.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259359 : Verified (b17 true true true true true false true false true false false false true true true true true) := ⟨by decide +kernel⟩
private def r129679 : Verified (b16 true true true true true false true false true false false false true true true true) := ⟨pair16 r259358.ok r259359.ok⟩
private def r64839 : Verified (b15 true true true true true false true false true false false false true true true) := ⟨pair15 r129678.ok r129679.ok⟩
private def r32419 : Verified (b14 true true true true true false true false true false false false true true) := ⟨pair14 r64838.ok r64839.ok⟩
private def r16209 : Verified (b13 true true true true true false true false true false false false true) := ⟨pair13 r32418.ok r32419.ok⟩
private def r8104 : Verified (b12 true true true true true false true false true false false false) := ⟨pair12 r16208.ok r16209.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64840 : Verified (b15 true true true true true false true false true false false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518728 : Verified (b18 true true true true true false true false true false false true false false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518729 : Verified (b18 true true true true true false true false true false false true false false true false false true) := ⟨by decide +kernel⟩
private def r259364 : Verified (b17 true true true true true false true false true false false true false false true false false) := ⟨pair17 r518728.ok r518729.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259365 : Verified (b17 true true true true true false true false true false false true false false true false true) := ⟨by decide +kernel⟩
private def r129682 : Verified (b16 true true true true true false true false true false false true false false true false) := ⟨pair16 r259364.ok r259365.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129683 : Verified (b16 true true true true true false true false true false false true false false true true) := ⟨by decide +kernel⟩
private def r64841 : Verified (b15 true true true true true false true false true false false true false false true) := ⟨pair15 r129682.ok r129683.ok⟩
private def r32420 : Verified (b14 true true true true true false true false true false false true false false) := ⟨pair14 r64840.ok r64841.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518736 : Verified (b18 true true true true true false true false true false false true false true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518737 : Verified (b18 true true true true true false true false true false false true false true false false false true) := ⟨by decide +kernel⟩
private def r259368 : Verified (b17 true true true true true false true false true false false true false true false false false) := ⟨pair17 r518736.ok r518737.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259369 : Verified (b17 true true true true true false true false true false false true false true false false true) := ⟨by decide +kernel⟩
private def r129684 : Verified (b16 true true true true true false true false true false false true false true false false) := ⟨pair16 r259368.ok r259369.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129685 : Verified (b16 true true true true true false true false true false false true false true false true) := ⟨by decide +kernel⟩
private def r64842 : Verified (b15 true true true true true false true false true false false true false true false) := ⟨pair15 r129684.ok r129685.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518744 : Verified (b18 true true true true true false true false true false false true false true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037490 : Verified (b19 true true true true true false true false true false false true false true true false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2074982 : Verified (b20 true true true true true false true false true false false true false true true false false true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2074983 : Verified (b20 true true true true true false true false true false false true false true true false false true true true) := ⟨by decide +kernel⟩
private def r1037491 : Verified (b19 true true true true true false true false true false false true false true true false false true true) := ⟨pair19 r2074982.ok r2074983.ok⟩
private def r518745 : Verified (b18 true true true true true false true false true false false true false true true false false true) := ⟨pair18 r1037490.ok r1037491.ok⟩
private def r259372 : Verified (b17 true true true true true false true false true false false true false true true false false) := ⟨pair17 r518744.ok r518745.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037492 : Verified (b19 true true true true true false true false true false false true false true true false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037493 : Verified (b19 true true true true true false true false true false false true false true true false true false true) := ⟨by decide +kernel⟩
private def r518746 : Verified (b18 true true true true true false true false true false false true false true true false true false) := ⟨pair18 r1037492.ok r1037493.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518747 : Verified (b18 true true true true true false true false true false false true false true true false true true) := ⟨by decide +kernel⟩
private def r259373 : Verified (b17 true true true true true false true false true false false true false true true false true) := ⟨pair17 r518746.ok r518747.ok⟩
private def r129686 : Verified (b16 true true true true true false true false true false false true false true true false) := ⟨pair16 r259372.ok r259373.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037496 : Verified (b19 true true true true true false true false true false false true false true true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037497 : Verified (b19 true true true true true false true false true false false true false true true true false false true) := ⟨by decide +kernel⟩
private def r518748 : Verified (b18 true true true true true false true false true false false true false true true true false false) := ⟨pair18 r1037496.ok r1037497.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518749 : Verified (b18 true true true true true false true false true false false true false true true true false true) := ⟨by decide +kernel⟩
private def r259374 : Verified (b17 true true true true true false true false true false false true false true true true false) := ⟨pair17 r518748.ok r518749.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259375 : Verified (b17 true true true true true false true false true false false true false true true true true) := ⟨by decide +kernel⟩
private def r129687 : Verified (b16 true true true true true false true false true false false true false true true true) := ⟨pair16 r259374.ok r259375.ok⟩
private def r64843 : Verified (b15 true true true true true false true false true false false true false true true) := ⟨pair15 r129686.ok r129687.ok⟩
private def r32421 : Verified (b14 true true true true true false true false true false false true false true) := ⟨pair14 r64842.ok r64843.ok⟩
private def r16210 : Verified (b13 true true true true true false true false true false false true false) := ⟨pair13 r32420.ok r32421.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518752 : Verified (b18 true true true true true false true false true false false true true false false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518753 : Verified (b18 true true true true true false true false true false false true true false false false false true) := ⟨by decide +kernel⟩
private def r259376 : Verified (b17 true true true true true false true false true false false true true false false false false) := ⟨pair17 r518752.ok r518753.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259377 : Verified (b17 true true true true true false true false true false false true true false false false true) := ⟨by decide +kernel⟩
private def r129688 : Verified (b16 true true true true true false true false true false false true true false false false) := ⟨pair16 r259376.ok r259377.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129689 : Verified (b16 true true true true true false true false true false false true true false false true) := ⟨by decide +kernel⟩
private def r64844 : Verified (b15 true true true true true false true false true false false true true false false) := ⟨pair15 r129688.ok r129689.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64845 : Verified (b15 true true true true true false true false true false false true true false true) := ⟨by decide +kernel⟩
private def r32422 : Verified (b14 true true true true true false true false true false false true true false) := ⟨pair14 r64844.ok r64845.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32423 : Verified (b14 true true true true true false true false true false false true true true) := ⟨by decide +kernel⟩
private def r16211 : Verified (b13 true true true true true false true false true false false true true) := ⟨pair13 r32422.ok r32423.ok⟩
private def r8105 : Verified (b12 true true true true true false true false true false false true) := ⟨pair12 r16210.ok r16211.ok⟩
private def r4052 : Verified (b11 true true true true true false true false true false false) := ⟨pair11 r8104.ok r8105.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64848 : Verified (b15 true true true true true false true false true false true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518792 : Verified (b18 true true true true true false true false true false true false false false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518793 : Verified (b18 true true true true true false true false true false true false false false true false false true) := ⟨by decide +kernel⟩
private def r259396 : Verified (b17 true true true true true false true false true false true false false false true false false) := ⟨pair17 r518792.ok r518793.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259397 : Verified (b17 true true true true true false true false true false true false false false true false true) := ⟨by decide +kernel⟩
private def r129698 : Verified (b16 true true true true true false true false true false true false false false true false) := ⟨pair16 r259396.ok r259397.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129699 : Verified (b16 true true true true true false true false true false true false false false true true) := ⟨by decide +kernel⟩
private def r64849 : Verified (b15 true true true true true false true false true false true false false false true) := ⟨pair15 r129698.ok r129699.ok⟩
private def r32424 : Verified (b14 true true true true true false true false true false true false false false) := ⟨pair14 r64848.ok r64849.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518800 : Verified (b18 true true true true true false true false true false true false false true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518801 : Verified (b18 true true true true true false true false true false true false false true false false false true) := ⟨by decide +kernel⟩
private def r259400 : Verified (b17 true true true true true false true false true false true false false true false false false) := ⟨pair17 r518800.ok r518801.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259401 : Verified (b17 true true true true true false true false true false true false false true false false true) := ⟨by decide +kernel⟩
private def r129700 : Verified (b16 true true true true true false true false true false true false false true false false) := ⟨pair16 r259400.ok r259401.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129701 : Verified (b16 true true true true true false true false true false true false false true false true) := ⟨by decide +kernel⟩
private def r64850 : Verified (b15 true true true true true false true false true false true false false true false) := ⟨pair15 r129700.ok r129701.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037616 : Verified (b19 true true true true true false true false true false true false false true true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037617 : Verified (b19 true true true true true false true false true false true false false true true false false false true) := ⟨by decide +kernel⟩
private def r518808 : Verified (b18 true true true true true false true false true false true false false true true false false false) := ⟨pair18 r1037616.ok r1037617.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037618 : Verified (b19 true true true true true false true false true false true false false true true false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037619 : Verified (b19 true true true true true false true false true false true false false true true false false true true) := ⟨by decide +kernel⟩
private def r518809 : Verified (b18 true true true true true false true false true false true false false true true false false true) := ⟨pair18 r1037618.ok r1037619.ok⟩
private def r259404 : Verified (b17 true true true true true false true false true false true false false true true false false) := ⟨pair17 r518808.ok r518809.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037620 : Verified (b19 true true true true true false true false true false true false false true true false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037621 : Verified (b19 true true true true true false true false true false true false false true true false true false true) := ⟨by decide +kernel⟩
private def r518810 : Verified (b18 true true true true true false true false true false true false false true true false true false) := ⟨pair18 r1037620.ok r1037621.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037622 : Verified (b19 true true true true true false true false true false true false false true true false true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1037623 : Verified (b19 true true true true true false true false true false true false false true true false true true true) := ⟨by decide +kernel⟩
private def r518811 : Verified (b18 true true true true true false true false true false true false false true true false true true) := ⟨pair18 r1037622.ok r1037623.ok⟩
private def r259405 : Verified (b17 true true true true true false true false true false true false false true true false true) := ⟨pair17 r518810.ok r518811.ok⟩
private def r129702 : Verified (b16 true true true true true false true false true false true false false true true false) := ⟨pair16 r259404.ok r259405.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518812 : Verified (b18 true true true true true false true false true false true false false true true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r518813 : Verified (b18 true true true true true false true false true false true false false true true true false true) := ⟨by decide +kernel⟩
private def r259406 : Verified (b17 true true true true true false true false true false true false false true true true false) := ⟨pair17 r518812.ok r518813.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259407 : Verified (b17 true true true true true false true false true false true false false true true true true) := ⟨by decide +kernel⟩
private def r129703 : Verified (b16 true true true true true false true false true false true false false true true true) := ⟨pair16 r259406.ok r259407.ok⟩
private def r64851 : Verified (b15 true true true true true false true false true false true false false true true) := ⟨pair15 r129702.ok r129703.ok⟩
private def r32425 : Verified (b14 true true true true true false true false true false true false false true) := ⟨pair14 r64850.ok r64851.ok⟩
private def r16212 : Verified (b13 true true true true true false true false true false true false false) := ⟨pair13 r32424.ok r32425.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16213 : Verified (b13 true true true true true false true false true false true false true) := ⟨by decide +kernel⟩
private def r8106 : Verified (b12 true true true true true false true false true false true false) := ⟨pair12 r16212.ok r16213.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r8107 : Verified (b12 true true true true true false true false true false true true) := ⟨by decide +kernel⟩
private def r4053 : Verified (b11 true true true true true false true false true false true) := ⟨pair11 r8106.ok r8107.ok⟩
private def r2026 : Verified (b10 true true true true true false true false true false) := ⟨pair10 r4052.ok r4053.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16216 : Verified (b13 true true true true true false true false true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32434 : Verified (b14 true true true true true false true false true true false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259480 : Verified (b17 true true true true true false true false true true false false true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259481 : Verified (b17 true true true true true false true false true true false false true true false false true) := ⟨by decide +kernel⟩
private def r129740 : Verified (b16 true true true true true false true false true true false false true true false false) := ⟨pair16 r259480.ok r259481.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129741 : Verified (b16 true true true true true false true false true true false false true true false true) := ⟨by decide +kernel⟩
private def r64870 : Verified (b15 true true true true true false true false true true false false true true false) := ⟨pair15 r129740.ok r129741.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64871 : Verified (b15 true true true true true false true false true true false false true true true) := ⟨by decide +kernel⟩
private def r32435 : Verified (b14 true true true true true false true false true true false false true true) := ⟨pair14 r64870.ok r64871.ok⟩
private def r16217 : Verified (b13 true true true true true false true false true true false false true) := ⟨pair13 r32434.ok r32435.ok⟩
private def r8108 : Verified (b12 true true true true true false true false true true false false) := ⟨pair12 r16216.ok r16217.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64872 : Verified (b15 true true true true true false true false true true false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259492 : Verified (b17 true true true true true false true false true true false true false false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259493 : Verified (b17 true true true true true false true false true true false true false false true false true) := ⟨by decide +kernel⟩
private def r129746 : Verified (b16 true true true true true false true false true true false true false false true false) := ⟨pair16 r259492.ok r259493.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129747 : Verified (b16 true true true true true false true false true true false true false false true true) := ⟨by decide +kernel⟩
private def r64873 : Verified (b15 true true true true true false true false true true false true false false true) := ⟨pair15 r129746.ok r129747.ok⟩
private def r32436 : Verified (b14 true true true true true false true false true true false true false false) := ⟨pair14 r64872.ok r64873.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32437 : Verified (b14 true true true true true false true false true true false true false true) := ⟨by decide +kernel⟩
private def r16218 : Verified (b13 true true true true true false true false true true false true false) := ⟨pair13 r32436.ok r32437.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519008 : Verified (b18 true true true true true false true false true true false true true false false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1038018 : Verified (b19 true true true true true false true false true true false true true false false false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1038019 : Verified (b19 true true true true true false true false true true false true true false false false false true true) := ⟨by decide +kernel⟩
private def r519009 : Verified (b18 true true true true true false true false true true false true true false false false false true) := ⟨pair18 r1038018.ok r1038019.ok⟩
private def r259504 : Verified (b17 true true true true true false true false true true false true true false false false false) := ⟨pair17 r519008.ok r519009.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1038020 : Verified (b19 true true true true true false true false true true false true true false false false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1038021 : Verified (b19 true true true true true false true false true true false true true false false false true false true) := ⟨by decide +kernel⟩
private def r519010 : Verified (b18 true true true true true false true false true true false true true false false false true false) := ⟨pair18 r1038020.ok r1038021.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519011 : Verified (b18 true true true true true false true false true true false true true false false false true true) := ⟨by decide +kernel⟩
private def r259505 : Verified (b17 true true true true true false true false true true false true true false false false true) := ⟨pair17 r519010.ok r519011.ok⟩
private def r129752 : Verified (b16 true true true true true false true false true true false true true false false false) := ⟨pair16 r259504.ok r259505.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129753 : Verified (b16 true true true true true false true false true true false true true false false true) := ⟨by decide +kernel⟩
private def r64876 : Verified (b15 true true true true true false true false true true false true true false false) := ⟨pair15 r129752.ok r129753.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259508 : Verified (b17 true true true true true false true false true true false true true false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1038036 : Verified (b19 true true true true true false true false true true false true true false true false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2076074 : Verified (b20 true true true true true false true false true true false true true false true false true false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2076075 : Verified (b20 true true true true true false true false true true false true true false true false true false true true) := ⟨by decide +kernel⟩
private def r1038037 : Verified (b19 true true true true true false true false true true false true true false true false true false true) := ⟨pair19 r2076074.ok r2076075.ok⟩
private def r519018 : Verified (b18 true true true true true false true false true true false true true false true false true false) := ⟨pair18 r1038036.ok r1038037.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519019 : Verified (b18 true true true true true false true false true true false true true false true false true true) := ⟨by decide +kernel⟩
private def r259509 : Verified (b17 true true true true true false true false true true false true true false true false true) := ⟨pair17 r519018.ok r519019.ok⟩
private def r129754 : Verified (b16 true true true true true false true false true true false true true false true false) := ⟨pair16 r259508.ok r259509.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259510 : Verified (b17 true true true true true false true false true true false true true false true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259511 : Verified (b17 true true true true true false true false true true false true true false true true true) := ⟨by decide +kernel⟩
private def r129755 : Verified (b16 true true true true true false true false true true false true true false true true) := ⟨pair16 r259510.ok r259511.ok⟩
private def r64877 : Verified (b15 true true true true true false true false true true false true true false true) := ⟨pair15 r129754.ok r129755.ok⟩
private def r32438 : Verified (b14 true true true true true false true false true true false true true false) := ⟨pair14 r64876.ok r64877.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519024 : Verified (b18 true true true true true false true false true true false true true true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1038050 : Verified (b19 true true true true true false true false true true false true true true false false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2076102 : Verified (b20 true true true true true false true false true true false true true true false false false true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2076103 : Verified (b20 true true true true true false true false true true false true true true false false false true true true) := ⟨by decide +kernel⟩
private def r1038051 : Verified (b19 true true true true true false true false true true false true true true false false false true true) := ⟨pair19 r2076102.ok r2076103.ok⟩
private def r519025 : Verified (b18 true true true true true false true false true true false true true true false false false true) := ⟨pair18 r1038050.ok r1038051.ok⟩
private def r259512 : Verified (b17 true true true true true false true false true true false true true true false false false) := ⟨pair17 r519024.ok r519025.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519026 : Verified (b18 true true true true true false true false true true false true true true false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519027 : Verified (b18 true true true true true false true false true true false true true true false false true true) := ⟨by decide +kernel⟩
private def r259513 : Verified (b17 true true true true true false true false true true false true true true false false true) := ⟨pair17 r519026.ok r519027.ok⟩
private def r129756 : Verified (b16 true true true true true false true false true true false true true true false false) := ⟨pair16 r259512.ok r259513.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519028 : Verified (b18 true true true true true false true false true true false true true true false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519029 : Verified (b18 true true true true true false true false true true false true true true false true false true) := ⟨by decide +kernel⟩
private def r259514 : Verified (b17 true true true true true false true false true true false true true true false true false) := ⟨pair17 r519028.ok r519029.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259515 : Verified (b17 true true true true true false true false true true false true true true false true true) := ⟨by decide +kernel⟩
private def r129757 : Verified (b16 true true true true true false true false true true false true true true false true) := ⟨pair16 r259514.ok r259515.ok⟩
private def r64878 : Verified (b15 true true true true true false true false true true false true true true false) := ⟨pair15 r129756.ok r129757.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259516 : Verified (b17 true true true true true false true false true true false true true true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519034 : Verified (b18 true true true true true false true false true true false true true true true false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519035 : Verified (b18 true true true true true false true false true true false true true true true false true true) := ⟨by decide +kernel⟩
private def r259517 : Verified (b17 true true true true true false true false true true false true true true true false true) := ⟨pair17 r519034.ok r519035.ok⟩
private def r129758 : Verified (b16 true true true true true false true false true true false true true true true false) := ⟨pair16 r259516.ok r259517.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519036 : Verified (b18 true true true true true false true false true true false true true true true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519037 : Verified (b18 true true true true true false true false true true false true true true true true false true) := ⟨by decide +kernel⟩
private def r259518 : Verified (b17 true true true true true false true false true true false true true true true true false) := ⟨pair17 r519036.ok r519037.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519038 : Verified (b18 true true true true true false true false true true false true true true true true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519039 : Verified (b18 true true true true true false true false true true false true true true true true true true) := ⟨by decide +kernel⟩
private def r259519 : Verified (b17 true true true true true false true false true true false true true true true true true) := ⟨pair17 r519038.ok r519039.ok⟩
private def r129759 : Verified (b16 true true true true true false true false true true false true true true true true) := ⟨pair16 r259518.ok r259519.ok⟩
private def r64879 : Verified (b15 true true true true true false true false true true false true true true true) := ⟨pair15 r129758.ok r129759.ok⟩
private def r32439 : Verified (b14 true true true true true false true false true true false true true true) := ⟨pair14 r64878.ok r64879.ok⟩
private def r16219 : Verified (b13 true true true true true false true false true true false true true) := ⟨pair13 r32438.ok r32439.ok⟩
private def r8109 : Verified (b12 true true true true true false true false true true false true) := ⟨pair12 r16218.ok r16219.ok⟩
private def r4054 : Verified (b11 true true true true true false true false true true false) := ⟨pair11 r8108.ok r8109.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16220 : Verified (b13 true true true true true false true false true true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259536 : Verified (b17 true true true true true false true false true true true false true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519074 : Verified (b18 true true true true true false true false true true true false true false false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519075 : Verified (b18 true true true true true false true false true true true false true false false false true true) := ⟨by decide +kernel⟩
private def r259537 : Verified (b17 true true true true true false true false true true true false true false false false true) := ⟨pair17 r519074.ok r519075.ok⟩
private def r129768 : Verified (b16 true true true true true false true false true true true false true false false false) := ⟨pair16 r259536.ok r259537.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259538 : Verified (b17 true true true true true false true false true true true false true false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259539 : Verified (b17 true true true true true false true false true true true false true false false true true) := ⟨by decide +kernel⟩
private def r129769 : Verified (b16 true true true true true false true false true true true false true false false true) := ⟨pair16 r259538.ok r259539.ok⟩
private def r64884 : Verified (b15 true true true true true false true false true true true false true false false) := ⟨pair15 r129768.ok r129769.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64885 : Verified (b15 true true true true true false true false true true true false true false true) := ⟨by decide +kernel⟩
private def r32442 : Verified (b14 true true true true true false true false true true true false true false) := ⟨pair14 r64884.ok r64885.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259544 : Verified (b17 true true true true true false true false true true true false true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519090 : Verified (b18 true true true true true false true false true true true false true true false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519091 : Verified (b18 true true true true true false true false true true true false true true false false true true) := ⟨by decide +kernel⟩
private def r259545 : Verified (b17 true true true true true false true false true true true false true true false false true) := ⟨pair17 r519090.ok r519091.ok⟩
private def r129772 : Verified (b16 true true true true true false true false true true true false true true false false) := ⟨pair16 r259544.ok r259545.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259546 : Verified (b17 true true true true true false true false true true true false true true false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259547 : Verified (b17 true true true true true false true false true true true false true true false true true) := ⟨by decide +kernel⟩
private def r129773 : Verified (b16 true true true true true false true false true true true false true true false true) := ⟨pair16 r259546.ok r259547.ok⟩
private def r64886 : Verified (b15 true true true true true false true false true true true false true true false) := ⟨pair15 r129772.ok r129773.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64887 : Verified (b15 true true true true true false true false true true true false true true true) := ⟨by decide +kernel⟩
private def r32443 : Verified (b14 true true true true true false true false true true true false true true) := ⟨pair14 r64886.ok r64887.ok⟩
private def r16221 : Verified (b13 true true true true true false true false true true true false true) := ⟨pair13 r32442.ok r32443.ok⟩
private def r8110 : Verified (b12 true true true true true false true false true true true false) := ⟨pair12 r16220.ok r16221.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519104 : Verified (b18 true true true true true false true false true true true true false false false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519105 : Verified (b18 true true true true true false true false true true true true false false false false false true) := ⟨by decide +kernel⟩
private def r259552 : Verified (b17 true true true true true false true false true true true true false false false false false) := ⟨pair17 r519104.ok r519105.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519106 : Verified (b18 true true true true true false true false true true true true false false false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519107 : Verified (b18 true true true true true false true false true true true true false false false false true true) := ⟨by decide +kernel⟩
private def r259553 : Verified (b17 true true true true true false true false true true true true false false false false true) := ⟨pair17 r519106.ok r519107.ok⟩
private def r129776 : Verified (b16 true true true true true false true false true true true true false false false false) := ⟨pair16 r259552.ok r259553.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519108 : Verified (b18 true true true true true false true false true true true true false false false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519109 : Verified (b18 true true true true true false true false true true true true false false false true false true) := ⟨by decide +kernel⟩
private def r259554 : Verified (b17 true true true true true false true false true true true true false false false true false) := ⟨pair17 r519108.ok r519109.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259555 : Verified (b17 true true true true true false true false true true true true false false false true true) := ⟨by decide +kernel⟩
private def r129777 : Verified (b16 true true true true true false true false true true true true false false false true) := ⟨pair16 r259554.ok r259555.ok⟩
private def r64888 : Verified (b15 true true true true true false true false true true true true false false false) := ⟨pair15 r129776.ok r129777.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259556 : Verified (b17 true true true true true false true false true true true true false false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519114 : Verified (b18 true true true true true false true false true true true true false false true false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r519115 : Verified (b18 true true true true true false true false true true true true false false true false true true) := ⟨by decide +kernel⟩
private def r259557 : Verified (b17 true true true true true false true false true true true true false false true false true) := ⟨pair17 r519114.ok r519115.ok⟩
private def r129778 : Verified (b16 true true true true true false true false true true true true false false true false) := ⟨pair16 r259556.ok r259557.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259558 : Verified (b17 true true true true true false true false true true true true false false true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259559 : Verified (b17 true true true true true false true false true true true true false false true true true) := ⟨by decide +kernel⟩
private def r129779 : Verified (b16 true true true true true false true false true true true true false false true true) := ⟨pair16 r259558.ok r259559.ok⟩
private def r64889 : Verified (b15 true true true true true false true false true true true true false false true) := ⟨pair15 r129778.ok r129779.ok⟩
private def r32444 : Verified (b14 true true true true true false true false true true true true false false) := ⟨pair14 r64888.ok r64889.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32445 : Verified (b14 true true true true true false true false true true true true false true) := ⟨by decide +kernel⟩
private def r16222 : Verified (b13 true true true true true false true false true true true true false) := ⟨pair13 r32444.ok r32445.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16223 : Verified (b13 true true true true true false true false true true true true true) := ⟨by decide +kernel⟩
private def r8111 : Verified (b12 true true true true true false true false true true true true) := ⟨pair12 r16222.ok r16223.ok⟩
private def r4055 : Verified (b11 true true true true true false true false true true true) := ⟨pair11 r8110.ok r8111.ok⟩
private def r2027 : Verified (b10 true true true true true false true false true true) := ⟨pair10 r4054.ok r4055.ok⟩
private def r1013 : Verified (b9 true true true true true false true false true) := ⟨pair9 r2026.ok r2027.ok⟩
private def r506 : Verified (b8 true true true true true false true false) := ⟨pair8 r1012.ok r1013.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16224 : Verified (b13 true true true true true false true true false false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32450 : Verified (b14 true true true true true false true true false false false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64902 : Verified (b15 true true true true true false true true false false false false true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129806 : Verified (b16 true true true true true false true true false false false false true true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129807 : Verified (b16 true true true true true false true true false false false false true true true true) := ⟨by decide +kernel⟩
private def r64903 : Verified (b15 true true true true true false true true false false false false true true true) := ⟨pair15 r129806.ok r129807.ok⟩
private def r32451 : Verified (b14 true true true true true false true true false false false false true true) := ⟨pair14 r64902.ok r64903.ok⟩
private def r16225 : Verified (b13 true true true true true false true true false false false false true) := ⟨pair13 r32450.ok r32451.ok⟩
private def r8112 : Verified (b12 true true true true true false true true false false false false) := ⟨pair12 r16224.ok r16225.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r8113 : Verified (b12 true true true true true false true true false false false true) := ⟨by decide +kernel⟩
private def r4056 : Verified (b11 true true true true true false true true false false false) := ⟨pair11 r8112.ok r8113.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16228 : Verified (b13 true true true true true false true true false false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259664 : Verified (b17 true true true true true false true true false false true false true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r259665 : Verified (b17 true true true true true false true true false false true false true false false false true) := ⟨by decide +kernel⟩
private def r129832 : Verified (b16 true true true true true false true true false false true false true false false false) := ⟨pair16 r259664.ok r259665.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r129833 : Verified (b16 true true true true true false true true false false true false true false false true) := ⟨by decide +kernel⟩
private def r64916 : Verified (b15 true true true true true false true true false false true false true false false) := ⟨pair15 r129832.ok r129833.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r64917 : Verified (b15 true true true true true false true true false false true false true false true) := ⟨by decide +kernel⟩
private def r32458 : Verified (b14 true true true true true false true true false false true false true false) := ⟨pair14 r64916.ok r64917.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32459 : Verified (b14 true true true true true false true true false false true false true true) := ⟨by decide +kernel⟩
private def r16229 : Verified (b13 true true true true true false true true false false true false true) := ⟨pair13 r32458.ok r32459.ok⟩
private def r8114 : Verified (b12 true true true true true false true true false false true false) := ⟨pair12 r16228.ok r16229.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r8115 : Verified (b12 true true true true true false true true false false true true) := ⟨by decide +kernel⟩
private def r4057 : Verified (b11 true true true true true false true true false false true) := ⟨pair11 r8114.ok r8115.ok⟩
private def r2028 : Verified (b10 true true true true true false true true false false) := ⟨pair10 r4056.ok r4057.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2029 : Verified (b10 true true true true true false true true false true) := ⟨by decide +kernel⟩
private def r1014 : Verified (b9 true true true true true false true true false) := ⟨pair9 r2028.ok r2029.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1015 : Verified (b9 true true true true true false true true true) := ⟨by decide +kernel⟩
private def r507 : Verified (b8 true true true true true false true true) := ⟨pair8 r1014.ok r1015.ok⟩
private def r253 : Verified (b7 true true true true true false true) := ⟨pair7 r506.ok r507.ok⟩
private def r126 : Verified (b6 true true true true true false) := ⟨pair6 r252.ok r253.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r254 : Verified (b7 true true true true true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r8160 : Verified (b12 true true true true true true true false false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r65288 : Verified (b15 true true true true true true true false false false false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r130578 : Verified (b16 true true true true true true true false false false false true false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r130579 : Verified (b16 true true true true true true true false false false false true false false true true) := ⟨by decide +kernel⟩
private def r65289 : Verified (b15 true true true true true true true false false false false true false false true) := ⟨pair15 r130578.ok r130579.ok⟩
private def r32644 : Verified (b14 true true true true true true true false false false false true false false) := ⟨pair14 r65288.ok r65289.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32645 : Verified (b14 true true true true true true true false false false false true false true) := ⟨by decide +kernel⟩
private def r16322 : Verified (b13 true true true true true true true false false false false true false) := ⟨pair13 r32644.ok r32645.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16323 : Verified (b13 true true true true true true true false false false false true true) := ⟨by decide +kernel⟩
private def r8161 : Verified (b12 true true true true true true true false false false false true) := ⟨pair12 r16322.ok r16323.ok⟩
private def r4080 : Verified (b11 true true true true true true true false false false false) := ⟨pair11 r8160.ok r8161.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r4081 : Verified (b11 true true true true true true true false false false true) := ⟨by decide +kernel⟩
private def r2040 : Verified (b10 true true true true true true true false false false) := ⟨pair10 r4080.ok r4081.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2041 : Verified (b10 true true true true true true true false false true) := ⟨by decide +kernel⟩
private def r1020 : Verified (b9 true true true true true true true false false) := ⟨pair9 r2040.ok r2041.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1021 : Verified (b9 true true true true true true true false true) := ⟨by decide +kernel⟩
private def r510 : Verified (b8 true true true true true true true false) := ⟨pair8 r1020.ok r1021.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16352 : Verified (b13 true true true true true true true true false false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r65412 : Verified (b15 true true true true true true true true false false false false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523304 : Verified (b18 true true true true true true true true false false false false true false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523305 : Verified (b18 true true true true true true true true false false false false true false true false false true) := ⟨by decide +kernel⟩
private def r261652 : Verified (b17 true true true true true true true true false false false false true false true false false) := ⟨pair17 r523304.ok r523305.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r261653 : Verified (b17 true true true true true true true true false false false false true false true false true) := ⟨by decide +kernel⟩
private def r130826 : Verified (b16 true true true true true true true true false false false false true false true false) := ⟨pair16 r261652.ok r261653.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r130827 : Verified (b16 true true true true true true true true false false false false true false true true) := ⟨by decide +kernel⟩
private def r65413 : Verified (b15 true true true true true true true true false false false false true false true) := ⟨pair15 r130826.ok r130827.ok⟩
private def r32706 : Verified (b14 true true true true true true true true false false false false true false) := ⟨pair14 r65412.ok r65413.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r130828 : Verified (b16 true true true true true true true true false false false false true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r130829 : Verified (b16 true true true true true true true true false false false false true true false true) := ⟨by decide +kernel⟩
private def r65414 : Verified (b15 true true true true true true true true false false false false true true false) := ⟨pair15 r130828.ok r130829.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523320 : Verified (b18 true true true true true true true true false false false false true true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523321 : Verified (b18 true true true true true true true true false false false false true true true false false true) := ⟨by decide +kernel⟩
private def r261660 : Verified (b17 true true true true true true true true false false false false true true true false false) := ⟨pair17 r523320.ok r523321.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r261661 : Verified (b17 true true true true true true true true false false false false true true true false true) := ⟨by decide +kernel⟩
private def r130830 : Verified (b16 true true true true true true true true false false false false true true true false) := ⟨pair16 r261660.ok r261661.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r261662 : Verified (b17 true true true true true true true true false false false false true true true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r261663 : Verified (b17 true true true true true true true true false false false false true true true true true) := ⟨by decide +kernel⟩
private def r130831 : Verified (b16 true true true true true true true true false false false false true true true true) := ⟨pair16 r261662.ok r261663.ok⟩
private def r65415 : Verified (b15 true true true true true true true true false false false false true true true) := ⟨pair15 r130830.ok r130831.ok⟩
private def r32707 : Verified (b14 true true true true true true true true false false false false true true) := ⟨pair14 r65414.ok r65415.ok⟩
private def r16353 : Verified (b13 true true true true true true true true false false false false true) := ⟨pair13 r32706.ok r32707.ok⟩
private def r8176 : Verified (b12 true true true true true true true true false false false false) := ⟨pair12 r16352.ok r16353.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r8177 : Verified (b12 true true true true true true true true false false false true) := ⟨by decide +kernel⟩
private def r4088 : Verified (b11 true true true true true true true true false false false) := ⟨pair11 r8176.ok r8177.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r65424 : Verified (b15 true true true true true true true true false false true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523400 : Verified (b18 true true true true true true true true false false true false false false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523401 : Verified (b18 true true true true true true true true false false true false false false true false false true) := ⟨by decide +kernel⟩
private def r261700 : Verified (b17 true true true true true true true true false false true false false false true false false) := ⟨pair17 r523400.ok r523401.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r261701 : Verified (b17 true true true true true true true true false false true false false false true false true) := ⟨by decide +kernel⟩
private def r130850 : Verified (b16 true true true true true true true true false false true false false false true false) := ⟨pair16 r261700.ok r261701.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r130851 : Verified (b16 true true true true true true true true false false true false false false true true) := ⟨by decide +kernel⟩
private def r65425 : Verified (b15 true true true true true true true true false false true false false false true) := ⟨pair15 r130850.ok r130851.ok⟩
private def r32712 : Verified (b14 true true true true true true true true false false true false false false) := ⟨pair14 r65424.ok r65425.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32713 : Verified (b14 true true true true true true true true false false true false false true) := ⟨by decide +kernel⟩
private def r16356 : Verified (b13 true true true true true true true true false false true false false) := ⟨pair13 r32712.ok r32713.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523424 : Verified (b18 true true true true true true true true false false true false true false false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523425 : Verified (b18 true true true true true true true true false false true false true false false false false true) := ⟨by decide +kernel⟩
private def r261712 : Verified (b17 true true true true true true true true false false true false true false false false false) := ⟨pair17 r523424.ok r523425.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r261713 : Verified (b17 true true true true true true true true false false true false true false false false true) := ⟨by decide +kernel⟩
private def r130856 : Verified (b16 true true true true true true true true false false true false true false false false) := ⟨pair16 r261712.ok r261713.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r130857 : Verified (b16 true true true true true true true true false false true false true false false true) := ⟨by decide +kernel⟩
private def r65428 : Verified (b15 true true true true true true true true false false true false true false false) := ⟨pair15 r130856.ok r130857.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523432 : Verified (b18 true true true true true true true true false false true false true false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1046866 : Verified (b19 true true true true true true true true false false true false true false true false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2093734 : Verified (b20 true true true true true true true true false false true false true false true false false true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2093735 : Verified (b20 true true true true true true true true false false true false true false true false false true true true) := ⟨by decide +kernel⟩
private def r1046867 : Verified (b19 true true true true true true true true false false true false true false true false false true true) := ⟨pair19 r2093734.ok r2093735.ok⟩
private def r523433 : Verified (b18 true true true true true true true true false false true false true false true false false true) := ⟨pair18 r1046866.ok r1046867.ok⟩
private def r261716 : Verified (b17 true true true true true true true true false false true false true false true false false) := ⟨pair17 r523432.ok r523433.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1046868 : Verified (b19 true true true true true true true true false false true false true false true false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2093738 : Verified (b20 true true true true true true true true false false true false true false true false true false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2093739 : Verified (b20 true true true true true true true true false false true false true false true false true false true true) := ⟨by decide +kernel⟩
private def r1046869 : Verified (b19 true true true true true true true true false false true false true false true false true false true) := ⟨pair19 r2093738.ok r2093739.ok⟩
private def r523434 : Verified (b18 true true true true true true true true false false true false true false true false true false) := ⟨pair18 r1046868.ok r1046869.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523435 : Verified (b18 true true true true true true true true false false true false true false true false true true) := ⟨by decide +kernel⟩
private def r261717 : Verified (b17 true true true true true true true true false false true false true false true false true) := ⟨pair17 r523434.ok r523435.ok⟩
private def r130858 : Verified (b16 true true true true true true true true false false true false true false true false) := ⟨pair16 r261716.ok r261717.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1046872 : Verified (b19 true true true true true true true true false false true false true false true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2093746 : Verified (b20 true true true true true true true true false false true false true false true true false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2093747 : Verified (b20 true true true true true true true true false false true false true false true true false false true true) := ⟨by decide +kernel⟩
private def r1046873 : Verified (b19 true true true true true true true true false false true false true false true true false false true) := ⟨pair19 r2093746.ok r2093747.ok⟩
private def r523436 : Verified (b18 true true true true true true true true false false true false true false true true false false) := ⟨pair18 r1046872.ok r1046873.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523437 : Verified (b18 true true true true true true true true false false true false true false true true false true) := ⟨by decide +kernel⟩
private def r261718 : Verified (b17 true true true true true true true true false false true false true false true true false) := ⟨pair17 r523436.ok r523437.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r261719 : Verified (b17 true true true true true true true true false false true false true false true true true) := ⟨by decide +kernel⟩
private def r130859 : Verified (b16 true true true true true true true true false false true false true false true true) := ⟨pair16 r261718.ok r261719.ok⟩
private def r65429 : Verified (b15 true true true true true true true true false false true false true false true) := ⟨pair15 r130858.ok r130859.ok⟩
private def r32714 : Verified (b14 true true true true true true true true false false true false true false) := ⟨pair14 r65428.ok r65429.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32715 : Verified (b14 true true true true true true true true false false true false true true) := ⟨by decide +kernel⟩
private def r16357 : Verified (b13 true true true true true true true true false false true false true) := ⟨pair13 r32714.ok r32715.ok⟩
private def r8178 : Verified (b12 true true true true true true true true false false true false) := ⟨pair12 r16356.ok r16357.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r130864 : Verified (b16 true true true true true true true true false false true true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r130865 : Verified (b16 true true true true true true true true false false true true false false false true) := ⟨by decide +kernel⟩
private def r65432 : Verified (b15 true true true true true true true true false false true true false false false) := ⟨pair15 r130864.ok r130865.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523464 : Verified (b18 true true true true true true true true false false true true false false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523465 : Verified (b18 true true true true true true true true false false true true false false true false false true) := ⟨by decide +kernel⟩
private def r261732 : Verified (b17 true true true true true true true true false false true true false false true false false) := ⟨pair17 r523464.ok r523465.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r261733 : Verified (b17 true true true true true true true true false false true true false false true false true) := ⟨by decide +kernel⟩
private def r130866 : Verified (b16 true true true true true true true true false false true true false false true false) := ⟨pair16 r261732.ok r261733.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523468 : Verified (b18 true true true true true true true true false false true true false false true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523469 : Verified (b18 true true true true true true true true false false true true false false true true false true) := ⟨by decide +kernel⟩
private def r261734 : Verified (b17 true true true true true true true true false false true true false false true true false) := ⟨pair17 r523468.ok r523469.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r261735 : Verified (b17 true true true true true true true true false false true true false false true true true) := ⟨by decide +kernel⟩
private def r130867 : Verified (b16 true true true true true true true true false false true true false false true true) := ⟨pair16 r261734.ok r261735.ok⟩
private def r65433 : Verified (b15 true true true true true true true true false false true true false false true) := ⟨pair15 r130866.ok r130867.ok⟩
private def r32716 : Verified (b14 true true true true true true true true false false true true false false) := ⟨pair14 r65432.ok r65433.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32717 : Verified (b14 true true true true true true true true false false true true false true) := ⟨by decide +kernel⟩
private def r16358 : Verified (b13 true true true true true true true true false false true true false) := ⟨pair13 r32716.ok r32717.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16359 : Verified (b13 true true true true true true true true false false true true true) := ⟨by decide +kernel⟩
private def r8179 : Verified (b12 true true true true true true true true false false true true) := ⟨pair12 r16358.ok r16359.ok⟩
private def r4089 : Verified (b11 true true true true true true true true false false true) := ⟨pair11 r8178.ok r8179.ok⟩
private def r2044 : Verified (b10 true true true true true true true true false false) := ⟨pair10 r4088.ok r4089.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2045 : Verified (b10 true true true true true true true true false true) := ⟨by decide +kernel⟩
private def r1022 : Verified (b9 true true true true true true true true false) := ⟨pair9 r2044.ok r2045.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r4092 : Verified (b11 true true true true true true true true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32744 : Verified (b14 true true true true true true true true true false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r261960 : Verified (b17 true true true true true true true true true false true false false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1047844 : Verified (b19 true true true true true true true true true false true false false true false false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1047845 : Verified (b19 true true true true true true true true true false true false false true false false true false true) := ⟨by decide +kernel⟩
private def r523922 : Verified (b18 true true true true true true true true true false true false false true false false true false) := ⟨pair18 r1047844.ok r1047845.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523923 : Verified (b18 true true true true true true true true true false true false false true false false true true) := ⟨by decide +kernel⟩
private def r261961 : Verified (b17 true true true true true true true true true false true false false true false false true) := ⟨pair17 r523922.ok r523923.ok⟩
private def r130980 : Verified (b16 true true true true true true true true true false true false false true false false) := ⟨pair16 r261960.ok r261961.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r130981 : Verified (b16 true true true true true true true true true false true false false true false true) := ⟨by decide +kernel⟩
private def r65490 : Verified (b15 true true true true true true true true true false true false false true false) := ⟨pair15 r130980.ok r130981.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r261964 : Verified (b17 true true true true true true true true true false true false false true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1047860 : Verified (b19 true true true true true true true true true false true false false true true false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2095722 : Verified (b20 true true true true true true true true true false true false false true true false true false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2095723 : Verified (b20 true true true true true true true true true false true false false true true false true false true true) := ⟨by decide +kernel⟩
private def r1047861 : Verified (b19 true true true true true true true true true false true false false true true false true false true) := ⟨pair19 r2095722.ok r2095723.ok⟩
private def r523930 : Verified (b18 true true true true true true true true true false true false false true true false true false) := ⟨pair18 r1047860.ok r1047861.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523931 : Verified (b18 true true true true true true true true true false true false false true true false true true) := ⟨by decide +kernel⟩
private def r261965 : Verified (b17 true true true true true true true true true false true false false true true false true) := ⟨pair17 r523930.ok r523931.ok⟩
private def r130982 : Verified (b16 true true true true true true true true true false true false false true true false) := ⟨pair16 r261964.ok r261965.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1047864 : Verified (b19 true true true true true true true true true false true false false true true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1047865 : Verified (b19 true true true true true true true true true false true false false true true true false false true) := ⟨by decide +kernel⟩
private def r523932 : Verified (b18 true true true true true true true true true false true false false true true true false false) := ⟨pair18 r1047864.ok r1047865.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523933 : Verified (b18 true true true true true true true true true false true false false true true true false true) := ⟨by decide +kernel⟩
private def r261966 : Verified (b17 true true true true true true true true true false true false false true true true false) := ⟨pair17 r523932.ok r523933.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r261967 : Verified (b17 true true true true true true true true true false true false false true true true true) := ⟨by decide +kernel⟩
private def r130983 : Verified (b16 true true true true true true true true true false true false false true true true) := ⟨pair16 r261966.ok r261967.ok⟩
private def r65491 : Verified (b15 true true true true true true true true true false true false false true true) := ⟨pair15 r130982.ok r130983.ok⟩
private def r32745 : Verified (b14 true true true true true true true true true false true false false true) := ⟨pair14 r65490.ok r65491.ok⟩
private def r16372 : Verified (b13 true true true true true true true true true false true false false) := ⟨pair13 r32744.ok r32745.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r16373 : Verified (b13 true true true true true true true true true false true false true) := ⟨by decide +kernel⟩
private def r8186 : Verified (b12 true true true true true true true true true false true false) := ⟨pair12 r16372.ok r16373.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r130992 : Verified (b16 true true true true true true true true true false true true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523972 : Verified (b18 true true true true true true true true true false true true false false false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523973 : Verified (b18 true true true true true true true true true false true true false false false true false true) := ⟨by decide +kernel⟩
private def r261986 : Verified (b17 true true true true true true true true true false true true false false false true false) := ⟨pair17 r523972.ok r523973.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r261987 : Verified (b17 true true true true true true true true true false true true false false false true true) := ⟨by decide +kernel⟩
private def r130993 : Verified (b16 true true true true true true true true true false true true false false false true) := ⟨pair16 r261986.ok r261987.ok⟩
private def r65496 : Verified (b15 true true true true true true true true true false true true false false false) := ⟨pair15 r130992.ok r130993.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r65497 : Verified (b15 true true true true true true true true true false true true false false true) := ⟨by decide +kernel⟩
private def r32748 : Verified (b14 true true true true true true true true true false true true false false) := ⟨pair14 r65496.ok r65497.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523984 : Verified (b18 true true true true true true true true true false true true false true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1047970 : Verified (b19 true true true true true true true true true false true true false true false false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2095942 : Verified (b20 true true true true true true true true true false true true false true false false false true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2095943 : Verified (b20 true true true true true true true true true false true true false true false false false true true true) := ⟨by decide +kernel⟩
private def r1047971 : Verified (b19 true true true true true true true true true false true true false true false false false true true) := ⟨pair19 r2095942.ok r2095943.ok⟩
private def r523985 : Verified (b18 true true true true true true true true true false true true false true false false false true) := ⟨pair18 r1047970.ok r1047971.ok⟩
private def r261992 : Verified (b17 true true true true true true true true true false true true false true false false false) := ⟨pair17 r523984.ok r523985.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r261993 : Verified (b17 true true true true true true true true true false true true false true false false true) := ⟨by decide +kernel⟩
private def r130996 : Verified (b16 true true true true true true true true true false true true false true false false) := ⟨pair16 r261992.ok r261993.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1047976 : Verified (b19 true true true true true true true true true false true true false true false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2095954 : Verified (b20 true true true true true true true true true false true true false true false true false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2095955 : Verified (b20 true true true true true true true true true false true true false true false true false false true true) := ⟨by decide +kernel⟩
private def r1047977 : Verified (b19 true true true true true true true true true false true true false true false true false false true) := ⟨pair19 r2095954.ok r2095955.ok⟩
private def r523988 : Verified (b18 true true true true true true true true true false true true false true false true false false) := ⟨pair18 r1047976.ok r1047977.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2095956 : Verified (b20 true true true true true true true true true false true true false true false true false true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2095957 : Verified (b20 true true true true true true true true true false true true false true false true false true false true) := ⟨by decide +kernel⟩
private def r1047978 : Verified (b19 true true true true true true true true true false true true false true false true false true false) := ⟨pair19 r2095956.ok r2095957.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1047979 : Verified (b19 true true true true true true true true true false true true false true false true false true true) := ⟨by decide +kernel⟩
private def r523989 : Verified (b18 true true true true true true true true true false true true false true false true false true) := ⟨pair18 r1047978.ok r1047979.ok⟩
private def r261994 : Verified (b17 true true true true true true true true true false true true false true false true false) := ⟨pair17 r523988.ok r523989.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2095960 : Verified (b20 true true true true true true true true true false true true false true false true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2095961 : Verified (b20 true true true true true true true true true false true true false true false true true false false true) := ⟨by decide +kernel⟩
private def r1047980 : Verified (b19 true true true true true true true true true false true true false true false true true false false) := ⟨pair19 r2095960.ok r2095961.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1047981 : Verified (b19 true true true true true true true true true false true true false true false true true false true) := ⟨by decide +kernel⟩
private def r523990 : Verified (b18 true true true true true true true true true false true true false true false true true false) := ⟨pair18 r1047980.ok r1047981.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523991 : Verified (b18 true true true true true true true true true false true true false true false true true true) := ⟨by decide +kernel⟩
private def r261995 : Verified (b17 true true true true true true true true true false true true false true false true true) := ⟨pair17 r523990.ok r523991.ok⟩
private def r130997 : Verified (b16 true true true true true true true true true false true true false true false true) := ⟨pair16 r261994.ok r261995.ok⟩
private def r65498 : Verified (b15 true true true true true true true true true false true true false true false) := ⟨pair15 r130996.ok r130997.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523992 : Verified (b18 true true true true true true true true true false true true false true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523993 : Verified (b18 true true true true true true true true true false true true false true true false false true) := ⟨by decide +kernel⟩
private def r261996 : Verified (b17 true true true true true true true true true false true true false true true false false) := ⟨pair17 r523992.ok r523993.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r261997 : Verified (b17 true true true true true true true true true false true true false true true false true) := ⟨by decide +kernel⟩
private def r130998 : Verified (b16 true true true true true true true true true false true true false true true false) := ⟨pair16 r261996.ok r261997.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523996 : Verified (b18 true true true true true true true true true false true true false true true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1047994 : Verified (b19 true true true true true true true true true false true true false true true true false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2095990 : Verified (b20 true true true true true true true true true false true true false true true true false true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r2095991 : Verified (b20 true true true true true true true true true false true true false true true true false true true true) := ⟨by decide +kernel⟩
private def r1047995 : Verified (b19 true true true true true true true true true false true true false true true true false true true) := ⟨pair19 r2095990.ok r2095991.ok⟩
private def r523997 : Verified (b18 true true true true true true true true true false true true false true true true false true) := ⟨pair18 r1047994.ok r1047995.ok⟩
private def r261998 : Verified (b17 true true true true true true true true true false true true false true true true false) := ⟨pair17 r523996.ok r523997.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523998 : Verified (b18 true true true true true true true true true false true true false true true true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r523999 : Verified (b18 true true true true true true true true true false true true false true true true true true) := ⟨by decide +kernel⟩
private def r261999 : Verified (b17 true true true true true true true true true false true true false true true true true) := ⟨pair17 r523998.ok r523999.ok⟩
private def r130999 : Verified (b16 true true true true true true true true true false true true false true true true) := ⟨pair16 r261998.ok r261999.ok⟩
private def r65499 : Verified (b15 true true true true true true true true true false true true false true true) := ⟨pair15 r130998.ok r130999.ok⟩
private def r32749 : Verified (b14 true true true true true true true true true false true true false true) := ⟨pair14 r65498.ok r65499.ok⟩
private def r16374 : Verified (b13 true true true true true true true true true false true true false) := ⟨pair13 r32748.ok r32749.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r131000 : Verified (b16 true true true true true true true true true false true true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r262002 : Verified (b17 true true true true true true true true true false true true true false false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r262003 : Verified (b17 true true true true true true true true true false true true true false false true true) := ⟨by decide +kernel⟩
private def r131001 : Verified (b16 true true true true true true true true true false true true true false false true) := ⟨pair16 r262002.ok r262003.ok⟩
private def r65500 : Verified (b15 true true true true true true true true true false true true true false false) := ⟨pair15 r131000.ok r131001.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r65501 : Verified (b15 true true true true true true true true true false true true true false true) := ⟨by decide +kernel⟩
private def r32750 : Verified (b14 true true true true true true true true true false true true true false) := ⟨pair14 r65500.ok r65501.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32751 : Verified (b14 true true true true true true true true true false true true true true) := ⟨by decide +kernel⟩
private def r16375 : Verified (b13 true true true true true true true true true false true true true) := ⟨pair13 r32750.ok r32751.ok⟩
private def r8187 : Verified (b12 true true true true true true true true true false true true) := ⟨pair12 r16374.ok r16375.ok⟩
private def r4093 : Verified (b11 true true true true true true true true true false true) := ⟨pair11 r8186.ok r8187.ok⟩
private def r2046 : Verified (b10 true true true true true true true true true false) := ⟨pair10 r4092.ok r4093.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r4094 : Verified (b11 true true true true true true true true true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r8190 : Verified (b12 true true true true true true true true true true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r131056 : Verified (b16 true true true true true true true true true true true true false false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r131057 : Verified (b16 true true true true true true true true true true true true false false false true) := ⟨by decide +kernel⟩
private def r65528 : Verified (b15 true true true true true true true true true true true true false false false) := ⟨pair15 r131056.ok r131057.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r65529 : Verified (b15 true true true true true true true true true true true true false false true) := ⟨by decide +kernel⟩
private def r32764 : Verified (b14 true true true true true true true true true true true true false false) := ⟨pair14 r65528.ok r65529.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r32765 : Verified (b14 true true true true true true true true true true true true false true) := ⟨by decide +kernel⟩
private def r16382 : Verified (b13 true true true true true true true true true true true true false) := ⟨pair13 r32764.ok r32765.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r131064 : Verified (b16 true true true true true true true true true true true true true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1048520 : Verified (b19 true true true true true true true true true true true true true false false true false false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1048521 : Verified (b19 true true true true true true true true true true true true true false false true false false true) := ⟨by decide +kernel⟩
private def r524260 : Verified (b18 true true true true true true true true true true true true true false false true false false) := ⟨pair18 r1048520.ok r1048521.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r524261 : Verified (b18 true true true true true true true true true true true true true false false true false true) := ⟨by decide +kernel⟩
private def r262130 : Verified (b17 true true true true true true true true true true true true true false false true false) := ⟨pair17 r524260.ok r524261.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1048524 : Verified (b19 true true true true true true true true true true true true true false false true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r1048525 : Verified (b19 true true true true true true true true true true true true true false false true true false true) := ⟨by decide +kernel⟩
private def r524262 : Verified (b18 true true true true true true true true true true true true true false false true true false) := ⟨pair18 r1048524.ok r1048525.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r524263 : Verified (b18 true true true true true true true true true true true true true false false true true true) := ⟨by decide +kernel⟩
private def r262131 : Verified (b17 true true true true true true true true true true true true true false false true true) := ⟨pair17 r524262.ok r524263.ok⟩
private def r131065 : Verified (b16 true true true true true true true true true true true true true false false true) := ⟨pair16 r262130.ok r262131.ok⟩
private def r65532 : Verified (b15 true true true true true true true true true true true true true false false) := ⟨pair15 r131064.ok r131065.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r65533 : Verified (b15 true true true true true true true true true true true true true false true) := ⟨by decide +kernel⟩
private def r32766 : Verified (b14 true true true true true true true true true true true true true false) := ⟨pair14 r65532.ok r65533.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r131068 : Verified (b16 true true true true true true true true true true true true true true false false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r262138 : Verified (b17 true true true true true true true true true true true true true true false true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r524278 : Verified (b18 true true true true true true true true true true true true true true false true true false) := ⟨by decide +kernel⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r524279 : Verified (b18 true true true true true true true true true true true true true true false true true true) := ⟨by decide +kernel⟩
private def r262139 : Verified (b17 true true true true true true true true true true true true true true false true true) := ⟨pair17 r524278.ok r524279.ok⟩
private def r131069 : Verified (b16 true true true true true true true true true true true true true true false true) := ⟨pair16 r262138.ok r262139.ok⟩
private def r65534 : Verified (b15 true true true true true true true true true true true true true true false) := ⟨pair15 r131068.ok r131069.ok⟩
set_option maxHeartbeats 0 in
set_option maxRecDepth 65536 in
private def r65535 : Verified (b15 true true true true true true true true true true true true true true true) := ⟨by decide +kernel⟩
private def r32767 : Verified (b14 true true true true true true true true true true true true true true) := ⟨pair14 r65534.ok r65535.ok⟩
private def r16383 : Verified (b13 true true true true true true true true true true true true true) := ⟨pair13 r32766.ok r32767.ok⟩
private def r8191 : Verified (b12 true true true true true true true true true true true true) := ⟨pair12 r16382.ok r16383.ok⟩
private def r4095 : Verified (b11 true true true true true true true true true true true) := ⟨pair11 r8190.ok r8191.ok⟩
private def r2047 : Verified (b10 true true true true true true true true true true) := ⟨pair10 r4094.ok r4095.ok⟩
private def r1023 : Verified (b9 true true true true true true true true true) := ⟨pair9 r2046.ok r2047.ok⟩
private def r511 : Verified (b8 true true true true true true true true) := ⟨pair8 r1022.ok r1023.ok⟩
private def r255 : Verified (b7 true true true true true true true) := ⟨pair7 r510.ok r511.ok⟩
private def r127 : Verified (b6 true true true true true true) := ⟨pair6 r254.ok r255.ok⟩
private def r63 : Verified (b5 true true true true true) := ⟨pair5 r126.ok r127.ok⟩
private def r31 : Verified (b4 true true true true) := ⟨pair4 r62.ok r63.ok⟩
private def r15 : Verified (b3 true true true) := ⟨pair3 r30.ok r31.ok⟩
private def r7 : Verified (b2 true true) := ⟨pair2 r14.ok r15.ok⟩
private def r3 : Verified (b1 true) := ⟨pair1 r6.ok r7.ok⟩
private def r1 : Verified (b0) := ⟨pair0 r2.ok r3.ok⟩
theorem allChecked (x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 : Bool) : grow check8 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 = true := by
  have h0 : b0 = true := r1.ok
  have h1 := specializeBit (f := fun x0 => b1 x0) h0 x0
  have h2 := specializeBit (f := fun x1 => b2 x0 x1) h1 x1
  have h3 := specializeBit (f := fun x2 => b3 x0 x1 x2) h2 x2
  have h4 := specializeBit (f := fun x3 => b4 x0 x1 x2 x3) h3 x3
  have h5 := specializeBit (f := fun x4 => b5 x0 x1 x2 x3 x4) h4 x4
  have h6 := specializeBit (f := fun x5 => b6 x0 x1 x2 x3 x4 x5) h5 x5
  have h7 := specializeBit (f := fun x6 => b7 x0 x1 x2 x3 x4 x5 x6) h6 x6
  have h8 := specializeBit (f := fun x7 => b8 x0 x1 x2 x3 x4 x5 x6 x7) h7 x7
  have h9 := specializeBit (f := fun x8 => b9 x0 x1 x2 x3 x4 x5 x6 x7 x8) h8 x8
  have h10 := specializeBit (f := fun x9 => b10 x0 x1 x2 x3 x4 x5 x6 x7 x8 x9) h9 x9
  exact h10

theorem orbit8 :
    {A : BinaryMatrix 8 | Maximizer A} =
      Set.range (fun σ : Equiv.Perm (Fin 8) => win1.submatrix σ σ) :=
  orbit_of_representatives (reach determinant_spec allChecked)

theorem maximum8 : Maximizer win1 ∧ score win1 = 2670 := by
  refine ⟨?_, win1_witness.2⟩
  change win1 ∈ {A : BinaryMatrix 8 | Maximizer A}
  rw [orbit8]
  exact ⟨Equiv.refl _, rfl⟩

theorem count8 : Nat.card {A : BinaryMatrix 8 // Maximizer A} = Nat.factorial 8 := by
  change Nat.card {A : BinaryMatrix 8 | Maximizer A} = _
  rw [orbit8, Nat.card_range_of_injective win1_free]
  simp [Nat.card_eq_fintype_card, Fintype.card_perm]

end Eight

theorem OMA.solution : OMA.R_oeis_a351984_R1_H1_R1.H3 :=
  Eight.count8
