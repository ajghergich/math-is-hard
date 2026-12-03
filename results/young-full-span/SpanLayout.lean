import YoungSpanStatement
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OMA.S_oeis_a363381.Span

def ax (a : Bool) (c : Cell) : ℤ := if a then c.2 else c.1
def signed (b : Bool) (z : ℤ) : ℤ := if b then -z else z
def sign (b : Bool) : ℤ := if b then -1 else 1
theorem signed_mul (b : Bool) (z : ℤ) : signed b z = sign b * z := by
  cases b <;> simp [signed, sign]

def WSum (n : ℕ) (w : Cell → ℤ) : ℤ :=
  ∑ i ∈ Finset.range n, ∑ j ∈ Finset.range n, w (i, j)

structure Layout (n : ℕ) (P : Finset Cell) (a : Bool) where
  dest : Fin n → Bool
  rev : Fin n → Bool
  neg : Fin n → Bool
  shift : Fin n → ℤ
  img : Fin n → Cell → Cell
  long_at (j : Fin n) (c : Cell) : ax (dest j) (img j c) =
    if rev j then (n : ℤ) - 1 - ax a c else ax a c
  short_at (j : Fin n) (c : Cell) : ax (!(dest j)) (img j c) =
    signed (neg j) (ax (!a) c) + shift j
  total (w : Cell → ℤ) : (∑ j, ∑ c ∈ P, w (img j c)) = WSum n w

def SpansAxis (n : ℕ) (P : Finset Cell) (a : Bool) : Prop :=
  (∃ c ∈ P, ax a c = 0) ∧ (∃ d ∈ P, ax a d = (n : ℤ) - 1)

theorem board_ax_bound {n : ℕ} {c : Cell} (hc : c ∈ board n) (a : Bool) :
    0 ≤ ax a c ∧ ax a c < (n : ℤ) := by
  obtain ⟨⟨i,j⟩,hij,rfl⟩ := Finset.mem_image.mp hc
  obtain ⟨hi,hj⟩ := Finset.mem_product.mp hij
  have := Finset.mem_range.mp hi
  have := Finset.mem_range.mp hj
  cases a <;> dsimp [ax] <;> omega

private def axisNeg (m : Motion) (a : Bool) := if a then m.negy else m.negx

private theorem image_axis (m : Motion) (v c : Cell) (a : Bool) :
    ax (a.xor m.swap) (m.move c + v) =
    signed (axisNeg m (a.xor m.swap)) (ax a c) + ax (a.xor m.swap) v := by
  rcases m with ⟨s, x, y⟩
  cases a <;> cases s <;> rfl

private theorem image_inj (m : Motion) (v : Cell) :
    Function.Injective (fun c => m.move c + v) := by
  rintro ⟨a,b⟩ ⟨c,d⟩ h
  have h' := add_right_cancel h
  rcases m with ⟨s,x,y⟩
  cases s <;> cases x <;> cases y <;> simp_all [Motion.move]

theorem makeLayout {n : ℕ} {P : Finset Cell} (a : Bool) (span : SpansAxis n P a)
    (pat : IsPattern n P) : Nonempty (Layout n P a) := by
  obtain ⟨_, _, m, v, inside, disjoint, cover⟩ := pat
  let dst (j : Fin n) := a.xor (m j).swap
  let rev (j : Fin n) := axisNeg (m j) (dst j)
  let neg (j : Fin n) := axisNeg (m j) (!(dst j))
  let t (j : Fin n) := ax (!(dst j)) (v j)
  let f (j : Fin n) (c : Cell) := (m j).move c + v j
  have lin (j : Fin n) (c : Cell) :
      ax (dst j) (f j c) = signed (rev j) (ax a c) + ax (dst j) (v j) :=
    image_axis _ _ _ _
  have offset (j : Fin n) :
      ax (dst j) (v j) = if rev j then (n : ℤ)-1 else 0 := by
    obtain ⟨⟨c,hc,h0⟩, ⟨d,hd,hn⟩⟩ := span
    have bound (u : Cell) (hu : u ∈ P) := board_ax_bound
      (inside j (Finset.mem_image_of_mem (fun c => (m j).move c + v j) hu)) (dst j)
    have h1 := bound c hc
    have h2 := bound d hd
    change 0 ≤ ax (dst j) (f j c) ∧ _ at h1
    change 0 ≤ ax (dst j) (f j d) ∧ _ at h2
    rw [lin, h0] at h1
    rw [lin, hn] at h2
    cases h : rev j <;> simp [signed, h] at * <;> omega
  refine ⟨⟨dst,rev,neg,t,f,?_,?_,?_⟩⟩
  · intro j c
    rw [lin, offset]
    cases rev j <;> simp [signed]
    omega
  · intro j c
    have h : (!a).xor (m j).swap = !(dst j) := by
      change (!a).xor (m j).swap = !(a.xor (m j).swap)
      cases a <;> cases (m j).swap <;> rfl
    simpa only [h] using image_axis (m j) (v j) c (!a)
  · intro weight
    have sumBoard : (∑ c ∈ board n, weight c) = WSum n weight := by
      unfold board WSum
      rw [Finset.sum_image]
      · exact Finset.sum_product _ _ (fun x : ℕ × ℕ => weight (x.1, x.2))
      rintro ⟨i,j⟩ _ ⟨k,l⟩ _ h
      obtain ⟨h1,h2⟩ := Prod.mk.inj h
      exact Prod.ext (Int.ofNat_inj.mp h1) (Int.ofNat_inj.mp h2)
    rw [← sumBoard, ← Finset.sum_product']
    apply Finset.sum_bij (fun p _ => f p.1 p.2)
    · intro p hp
      exact inside p.1 (Finset.mem_image_of_mem _ (Finset.mem_product.mp hp).2)
    · rintro ⟨j,c⟩ hp ⟨k,d⟩ hq heq
      have hc := (Finset.mem_product.mp hp).2
      have hd := (Finset.mem_product.mp hq).2
      by_cases hjk : j = k
      · subst k
        exact Prod.ext rfl (image_inj (m j) (v j) heq)
      · have hj : f j c ∈ copy P (m j) (v j) := Finset.mem_image_of_mem _ hc
        have hk : f k d ∈ copy P (m k) (v k) := Finset.mem_image_of_mem _ hd
        have hcommon := Finset.mem_inter.mpr ⟨heq ▸ hj, hk⟩
        rw [disjoint j k hjk] at hcommon
        exact False.elim (Finset.notMem_empty _ hcommon)
    · intro x hx
      obtain ⟨j,hj⟩ := cover x hx
      obtain ⟨c,hc,heq⟩ := Finset.mem_image.mp hj
      exact ⟨(j,c), Finset.mem_product.mpr ⟨Finset.mem_univ j,hc⟩,heq⟩
    · intros
      rfl

end OMA.S_oeis_a363381.Span
