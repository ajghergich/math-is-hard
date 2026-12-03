import SpanParity

namespace OMA.S_oeis_a363381.Span

theorem board_sep (n : ℕ) (b : Bool) (u v : ℤ → ℤ) :
    WSum n (fun c => u (ax b c) * v (ax (!b) c)) =
    (∑ i ∈ Finset.range n, u i) * (∑ i ∈ Finset.range n, v i) := by
  cases b <;> simp [WSum,ax, ← Finset.mul_sum, ← Finset.sum_mul, mul_comm]

theorem board_slice (n : ℕ) (b : Bool) (x : ℤ) (hx : 0 ≤ x ∧ x < (n : ℤ)) (w : ℤ → ℤ) :
    WSum n (fun c => if ax b c = x then w (ax (!b) c) else 0) =
      ∑ i ∈ Finset.range n, w i := by
  have hi : x.toNat ∈ Finset.range n := Finset.mem_range.mpr (by omega)
  have cast : (x.toNat : ℤ) = x := Int.toNat_of_nonneg hx.1
  have single : (∑ i ∈ Finset.range n, if (i : ℤ) = x then (1 : ℤ) else 0) = 1 := by
    rw [Finset.sum_eq_single_of_mem x.toNat hi]
    · simp [cast]
    · intro j _ hj
      have ne : (j : ℤ) ≠ x := by omega
      simp [ne]
  have sep := board_sep n b (fun z => if z = x then (1:ℤ) else 0) w
  simpa [ite_mul, single] using sep

def fiber (P : Finset Cell) (a : Bool) (x : ℤ) := P.filter (fun c => ax a c = x)

theorem booleanSignNonzero {n k : ℕ} (hn : n = 2*k+1) (rev : Fin n → Bool) :
    (∑ j, sign (rev j)) ≠ 0 := by
  have h (j : Fin n) : sign (rev j) = 1 ∨ sign (rev j) = -1 := by
    cases rev j <;> simp [sign]
  have hp := (sign_sum Finset.univ (fun j => sign (rev j)) (fun j _ => h j)).2.2.1
  simp only [Finset.card_univ, Fintype.card_fin] at hp
  omega

private theorem oddMix {n k : ℕ} (hn : n = 2*k+1) (rev : Fin n → Bool) (A B : ℤ)
    (h₁ : (∑ j, if rev j then B else A) = n)
    (h₂ : (∑ j, if rev j then A else B) = n) : A = 1 := by
  have point (j : Fin n) : (if rev j then B else A) - (if rev j then A else B) =
      sign (rev j) * (A-B) := by cases rev j <;> simp [sign]
  have diff : (∑ j, sign (rev j)) * (A-B) = 0 := by
    rw [Finset.sum_mul]
    simp_rw [← point]
    rw [Finset.sum_sub_distrib,h₁,h₂,sub_self]
  have eq := (mul_eq_zero.mp diff).resolve_left (booleanSignNonzero hn rev)
  have hab : A = B := by omega
  simp [← hab] at h₁
  exact mul_left_cancel₀ (show (n : ℤ) ≠ 0 by omega) (show (n:ℤ)*A = n*1 by simpa using h₁)

theorem fiberCard {n k : ℕ} {P : Finset Cell} {a b : Bool} (hn : n = 2*k+1)
    (t : Layout n P a) (same : ∀ j, t.dest j = b)
    (x : ℤ) (hx : 0 ≤ x ∧ x < (n:ℤ)) : (fiber P a x).card = 1 := by
  let A (z : ℤ) : ℤ := (fiber P a z).card
  have count (z : ℤ) (hz : 0 ≤ z ∧ z < (n:ℤ)) :
      (∑ j, if t.rev j then A ((n:ℤ)-1-z) else A z) = (n:ℤ) := by
    have row (j) :
        (∑ c ∈ P, if ax b (t.img j c) = z then (1:ℤ) else 0) =
        if t.rev j then A ((n:ℤ)-1-z) else A z := by
      rw [← same j]
      simp_rw [t.long_at]
      cases h : t.rev j
      · simp [A, fiber]
      · have eq (c : Cell) : (n:ℤ)-1-ax a c = z ↔ ax a c = (n:ℤ)-1-z := by omega
        simp [A, fiber, eq]
    have sumRule := t.total (fun c => if ax b c = z then (1:ℤ) else 0)
    simp_rw [row] at sumRule
    exact sumRule.trans (by simpa using board_slice n b z hz (fun _ => (1:ℤ)))
  have h₂ := count ((n:ℤ)-1-x) (by omega)
  rw [show (n:ℤ)-1-((n:ℤ)-1-x) = x by omega] at h₂
  have h := oddMix hn t.rev (A x) (A ((n:ℤ)-1-x)) (count x hx) h₂
  change ((fiber P a x).card : ℤ) = 1 at h
  omega

noncomputable def pick (P : Finset Cell) (a : Bool) (x : ℤ) : Cell :=
  if h : (fiber P a x).Nonempty then h.choose else (0,0)

theorem fiber_pick {P : Finset Cell} {a : Bool} {x : ℤ} (hc : (fiber P a x).card = 1) :
    fiber P a x = {pick P a x} := by
  obtain ⟨z,hz⟩ := Finset.card_eq_one.mp hc
  have h : (fiber P a x).Nonempty := hz ▸ Finset.singleton_nonempty z
  have hp : pick P a x = z := by
    unfold pick
    rw [dif_pos h]
    exact Finset.mem_singleton.mp (hz.le h.choose_spec)
  rw [hp,hz]

end OMA.S_oeis_a363381.Span
