import SpanParity

namespace OMA.S_oeis_a363381.Span

private theorem extreme {N F G D : ℤ} (hN : 0 < N) (glo : -N ≤ G) (ghi : G ≤ N)
    (gne : G ≠ 0) (hD : D = 1 ∨ D = -1) (he : N*F + G*D = 2*N) :
    (F = 1 ∨ F = 3) ∧ (G = N ∨ G = -N) := by
  rcases hD with rfl | rfl <;> simp at he
  · have hx := sign_scale (X := 2-F) hN glo ghi gne (by nlinarith only [he])
    rcases hx with h | h
    · have hf : F = 1 := by omega
      rw [hf] at he
      exact ⟨Or.inl hf, Or.inl (by nlinarith only [he])⟩
    · have hf : F = 3 := by omega
      rw [hf] at he
      exact ⟨Or.inr hf, Or.inr (by nlinarith only [he])⟩
  · have hx := sign_scale (X := 2-F) (Y := -G) hN (by omega) (by omega) (by omega)
      (by nlinarith only [he])
    rcases hx with h | h
    · have hf : F = 1 := by omega
      rw [hf] at he
      exact ⟨Or.inl hf, Or.inr (by nlinarith only [he])⟩
    · have hf : F = 3 := by omega
      rw [hf] at he
      exact ⟨Or.inr hf, Or.inl (by nlinarith only [he])⟩

theorem aligned {n k : ℕ} {P : Finset Cell} {a : Bool} (hn : n = 2*k+1)
    (card : P.card = n) (t : Layout n P a) : ∃ b, ∀ j, t.dest j = b := by
  classical
  let L (c : Cell) := eps (ax a c)
  let S (c : Cell) := eps (ax (!a) c)
  let T (j : Fin n) := eps (t.shift j)
  let F := ∑ c ∈ P, L c
  let G := ∑ c ∈ P, S c
  let C := ∑ c ∈ P, L c * S c
  let D := ∑ j, T j
  have hN : 0 < (n : ℤ) := by omega
  have longSig (j) (c) : eps (ax (t.dest j) (t.img j c)) = L c := by
    rw [t.long_at]
    cases t.rev j <;> simp [L,eps_reflected n k hn]
  have shortSig (j) (c) : eps (ax (!(t.dest j)) (t.img j c)) = S c * T j := by
    rw [t.short_at, eps_add, eps_signed]
  have swplus (b : Bool) (c : Cell) : eps c.1 + eps c.2 = eps (ax b c) + eps (ax (!b) c) := by
    cases b <;> simp [ax, add_comm]
  have swmul (b : Bool) (c : Cell) : eps c.1 * eps c.2 = eps (ax b c) * eps (ax (!b) c) := by
    cases b <;> simp [ax, mul_comm]
  have plus (j) (c) : eps (t.img j c).1 + eps (t.img j c).2 = L c + S c * T j := by
    rw [swplus (t.dest j), longSig, shortSig]
  have mul (j) (c) : eps (t.img j c).1 * eps (t.img j c).2 = (L c * S c) * T j := by
    rw [swmul (t.dest j), longSig, shortSig, mul_assoc]
  have stripe := (t.total (fun c => eps c.1 + eps c.2)).trans (twoStripeBoard n k hn)
  have checker := (t.total (fun c => eps c.1 * eps c.2)).trans (checkerBoard n k hn)
  simp_rw [plus] at stripe
  simp_rw [mul] at checker
  have he : (n : ℤ)*F + G*D = 2*n := by
    simpa [Finset.sum_add_distrib, ← Finset.sum_mul, ← Finset.mul_sum, F,G,D] using stripe
  have hm : C*D = 1 := by
    simpa [← Finset.sum_mul, ← Finset.mul_sum, C,D] using checker
  have hD : D = 1 ∨ D = -1 := Int.eq_one_or_neg_one_of_mul_eq_one (mul_comm C D ▸ hm)
  have hC : C = 1 ∨ C = -1 := Int.eq_one_or_neg_one_of_mul_eq_one hm
  obtain ⟨glo,ghi,gpar,gpos,gneg⟩ := sign_sum P S (fun c _ => eps_cases _)
  rw [card] at glo ghi gpar gpos gneg
  change -(n : ℤ) ≤ G at glo
  change G ≤ (n : ℤ) at ghi
  change G % 2 = (n : ℤ)%2 at gpar
  have gne : G ≠ 0 := by omega
  obtain ⟨fval,gExtreme⟩ := extreme hN glo ghi gne hD he
  obtain ⟨s,hs,hall,hG⟩ : ∃ s : ℤ, (s = 1 ∨ s = -1) ∧ (∀ c ∈ P, S c = s) ∧ G = n*s := by
    obtain hp | hm := gExtreme
    · exact ⟨1, Or.inl rfl, gpos hp, by simpa using hp⟩
    · exact ⟨-1, Or.inr rfl, gneg hm, by simpa using hm⟩
  have hCF : C = F*s := by
    dsimp [C,F]
    rw [Finset.sum_mul]
    exact Finset.sum_congr rfl (fun c hc => by rw [hall c hc])
  have hF : F = 1 := by
    rcases hs with hs | hs <;> rw [hs] at hCF <;> simp at hCF <;> omega
  let Hset := Finset.univ.filter (fun j => t.dest j = false)
  let H := Hset.card
  let V := ∑ j, if t.dest j then s*T j else 0
  have ind : (∑ j, if t.dest j then (0:ℤ) else 1) = (H:ℤ) := by
    simp [H,Hset, Finset.sum_ite]
  have row (j) : (∑ c ∈ P, eps (t.img j c).1) =
      (if t.dest j then 0 else 1) + (n : ℤ)*(if t.dest j then s*T j else 0) := by
    cases hd : t.dest j
    · have h (c : Cell) : eps (t.img j c).1 = L c := by simpa [hd,ax] using longSig j c
      simpa [h, F] using hF
    · have h (c : Cell) : eps (t.img j c).1 = S c * T j := by simpa [hd,ax] using shortSig j c
      simp [h, ← Finset.sum_mul, ← mul_assoc]
      exact Or.inl hG
  have one := (t.total (fun c => eps (ax false c))).trans (stripeBoard n k hn false)
  change (∑ j, ∑ c ∈ P, eps (t.img j c).1) = (n : ℤ) at one
  simp_rw [row] at one
  rw [Finset.sum_add_distrib, ind, ← Finset.mul_sum] at one
  change (H : ℤ) + n*V = n at one
  have hle : H ≤ n := by
    simpa [H,Hset] using Finset.card_le_card (Finset.filter_subset (fun j => t.dest j = false) Finset.univ)
  by_cases h0 : H = 0
  · refine ⟨true, fun j => ?_⟩
    cases hh : t.dest j
    · have hmem : j ∈ Hset := by simp [Hset,hh]
      have := Finset.card_pos.mpr ⟨j,hmem⟩
      change 0 < H at this
      omega
    · rfl
  · have hx := sign_scale (N := (n:ℤ)) (X := 1-V) (Y := (H:ℤ)) hN
      (by omega) (by omega) (by omega) (by nlinarith only [one])
    have heq : H = n := by
      rcases hx with hh | hh <;> have hv : V = 0 ∨ V = 2 := by omega
      all_goals rcases hv with h | h <;> rw [h] at one <;> omega
    have hu : Hset = Finset.univ := Finset.eq_of_subset_of_card_le (Finset.subset_univ _)
      (by change _ ≤ H; simpa using heq.ge)
    refine ⟨false, fun j => ?_⟩
    have hmem : j ∈ Hset := hu ▸ Finset.mem_univ _
    exact (Finset.mem_filter.mp hmem).2

#print axioms aligned

end OMA.S_oeis_a363381.Span
