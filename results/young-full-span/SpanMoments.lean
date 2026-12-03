import SpanColumns

namespace OMA.S_oeis_a363381.Span

noncomputable def heightAt (P : Finset Cell) (a : Bool) (x : ℤ) := ax (!a) (pick P a x)

theorem columnMoment {n k : ℕ} {P : Finset Cell} {a b : Bool} (hn : n = 2*k+1)
    (t : Layout n P a) (same : ∀ j, t.dest j = b) (x : ℤ) (hx : 0 ≤ x ∧ x < (n : ℤ))
    (w : ℤ → ℤ) :
    (∑ j, w (signed (t.neg j) (heightAt P a (if t.rev j then (n:ℤ)-1-x else x)) + t.shift j)) =
      ∑ i ∈ Finset.range n, w i := by
  let weight (c : Cell) := if ax b c = x then w (ax (!b) c) else 0
  have inner (j : Fin n) : (∑ c ∈ P, weight (t.img j c)) =
      w (signed (t.neg j) (heightAt P a (if t.rev j then (n:ℤ)-1-x else x)) + t.shift j) := by
    let r := if t.rev j then (n:ℤ)-1-x else x
    have hr : 0 ≤ r ∧ r < (n:ℤ) := by dsimp [r]; split <;> omega
    have point (c) : weight (t.img j c) =
        if ax a c = r then w (signed (t.neg j) (ax (!a) c) + t.shift j) else 0 := by
      unfold weight
      rw [← same j,t.long_at,t.short_at]
      have h : (if t.rev j then (n:ℤ)-1-ax a c else ax a c) = x ↔ ax a c = r := by
        dsimp [r]
        cases t.rev j <;> simp
        omega
      simp only [h]
    simp_rw [point]
    rw [← Finset.sum_filter]
    change (∑ c ∈ fiber P a r, _) = _
    rw [fiber_pick (fiberCard hn t same r hr),Finset.sum_singleton]
    rfl
  have eq := (t.total weight).trans (board_slice n b x hx w)
  simpa only [inner] using eq

private theorem pairedRows {n k : ℕ} (hn : n = 2*k+1) (rev neg : Fin n → Bool)
    (sh : Fin n → ℤ) (A B O : ℤ)
    (e₁ : ∀ w : ℤ → ℤ, (∑ j, w (signed (neg j) (if rev j then B else A) + sh j)) =
      ∑ j, w (signed (neg j) O + sh j))
    (e₂ : ∀ w : ℤ → ℤ, (∑ j, w (signed (neg j) (if rev j then A else B) + sh j)) =
      ∑ j, w (signed (neg j) O + sh j)) : A = O := by
  let X (j : Fin n) := signed (neg j) (if rev j then B else A) + sh j
  let Y (j : Fin n) := signed (neg j) (if rev j then A else B) + sh j
  let Z (j : Fin n) := signed (neg j) O + sh j
  have moment (w : ℤ → ℤ) :
      (∑ j, (w (X j) + w (Y j) - 2*w (Z j))) = 0 := by
    rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum]
    change ((∑ j, w (X j)) + (∑ j, w (Y j))) - 2*(∑ j, w (Z j)) = 0
    have eX : (∑ j, w (X j)) = ∑ j, w (Z j) := e₁ w
    have eY : (∑ j, w (Y j)) = ∑ j, w (Z j) := e₂ w
    rw [eX,eY]
    ring
  have first (j) : X j + Y j - 2*Z j = sign (neg j)*(A+B-2*O) := by
    cases h : rev j <;> simp [X,Y,Z,h,signed_mul] <;> ring
  have eq : (∑ j, sign (neg j))*(A+B-2*O) = 0 := by
    have h := moment id
    change (∑ j, (X j + Y j - 2*Z j)) = 0 at h
    simp_rw [first] at h
    rwa [← Finset.sum_mul] at h
  have esum := (mul_eq_zero.mp eq).resolve_left (booleanSignNonzero hn neg)
  have hB : B = 2*O-A := by omega
  have second (j) : (X j)^2 + (Y j)^2 - 2*(Z j)^2 = 2*(A-O)^2 := by
    cases h : rev j <;> cases s : neg j <;> simp [X,Y,Z,h,s,signed,hB] <;> ring
  have e := moment (fun u => u^2)
  change (∑ j, ((X j)^2 + (Y j)^2 - 2*(Z j)^2)) = 0 at e
  simp_rw [second] at e
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at e
  have ep := (mul_eq_zero.mp e).resolve_left (by omega)
  have sq : (A-O)^2 = 0 := by omega
  have : A-O = 0 := by simpa using sq
  omega

theorem heightConstant {n k : ℕ} {P : Finset Cell} {a b : Bool} (hn : n = 2*k+1)
    (t : Layout n P a) (same : ∀ j, t.dest j = b) (x : ℤ) (hx : 0 ≤ x ∧ x < (n:ℤ)) :
    heightAt P a x = heightAt P a k := by
  let r := (n:ℤ)-1-x
  have hr : 0 ≤ r ∧ r < (n:ℤ) := by dsimp [r]; omega
  have mid : 0 ≤ (k:ℤ) ∧ (k:ℤ) < (n:ℤ) := by omega
  have reflMid : (n:ℤ)-1-k = k := by omega
  have reflR : (n:ℤ)-1-r = x := by dsimp [r]; omega
  have center (w : ℤ → ℤ) := columnMoment hn t same k mid w
  simp only [reflMid,ite_self] at center
  apply pairedRows hn t.rev t.neg t.shift _ (heightAt P a r)
  · intro w
    have h := (columnMoment hn t same x hx w).trans (center w).symm
    simpa only [apply_ite] using h
  · intro w
    have h := (columnMoment hn t same r hr w).trans (center w).symm
    simpa only [reflR,apply_ite] using h

#print axioms heightConstant

end OMA.S_oeis_a363381.Span
