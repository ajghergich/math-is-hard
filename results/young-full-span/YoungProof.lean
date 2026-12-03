import YoungStatement

namespace OMA.S_oeis_a363381

private theorem rigid_image_injective (m : Motion) (v : Cell) :
    Function.Injective (fun c : Cell => m.move c + v) := by
  rintro ⟨a, b⟩ ⟨c, d⟩ h
  have heq := add_right_cancel h
  rcases m with ⟨s, x, y⟩
  cases s <;> cases x <;> cases y <;> simp_all [Motion.move]

private theorem board_card (n : ℕ) : (board n).card = n * n := by
  have hinj : Function.Injective
      (fun p : ℕ × ℕ => ((p.1 : ℤ), (p.2 : ℤ))) := by
    rintro ⟨a, b⟩ ⟨c, d⟩ h
    exact Prod.ext (Int.ofNat_inj.mp (congrArg Prod.fst h))
      (Int.ofNat_inj.mp (congrArg Prod.snd h))
  simp [board, Finset.card_image_of_injective _ hinj, Finset.card_product]

theorem jointEquivalence : JointEquivalence := by
  intro n P
  constructor
  · rintro ⟨hcard, hP, m, v, hinside, hdisjoint, _⟩
    refine ⟨hcard, hP, m, v, ?_, ?_⟩
    · intro j c hc
      exact hinside j (Finset.mem_image_of_mem _ hc)
    · intro j k c hc d hd heq
      by_cases hjk : j = k
      · subst k
        exact ⟨rfl, rigid_image_injective (m j) (v j) heq⟩
      · have hj : placed m v j c ∈ copy P (m j) (v j) := Finset.mem_image_of_mem _ hc
        have hk : placed m v k d ∈ copy P (m k) (v k) := Finset.mem_image_of_mem _ hd
        have hcommon := Finset.mem_inter.mpr ⟨heq ▸ hj, hk⟩
        rw [hdisjoint j k hjk] at hcommon
        exact False.elim (Finset.notMem_empty _ hcommon)
  · rintro ⟨hcard, hP, m, v, hinside, hcollision⟩
    let pairs : Finset (Fin n × Cell) := Finset.univ.product P
    let place : Fin n × Cell → Cell := fun p => placed m v p.1 p.2
    have hpair {p : Fin n × Cell} : p ∈ pairs ↔ p.2 ∈ P := by
      simp [pairs]
    have himage : pairs.image place ⊆ board n := by
      intro x hx
      obtain ⟨p, hp, rfl⟩ := Finset.mem_image.mp hx
      exact hinside p.1 p.2 (hpair.mp hp)
    have hinj : Set.InjOn place ↑pairs := by
      intro p hp q hq heq
      obtain ⟨hj, hc⟩ := hcollision p.1 q.1 p.2 (hpair.mp hp) q.2 (hpair.mp hq) heq
      exact Prod.ext hj hc
    have hsize : (pairs.image place).card = n * n := by
      rw [Finset.card_image_of_injOn hinj]
      simp [pairs, Finset.card_product, hcard]
    have filled : pairs.image place = board n :=
      Finset.eq_of_subset_of_card_le himage (by rw [board_card, hsize])
    refine ⟨hcard, hP, m, v, ?_, ?_, ?_⟩
    · intro j x hx
      obtain ⟨c, hc, rfl⟩ := Finset.mem_image.mp hx
      exact hinside j c hc
    · intro j k hjk
      apply Finset.eq_empty_iff_forall_notMem.mpr
      intro x hx
      obtain ⟨hj, hk⟩ := Finset.mem_inter.mp hx
      obtain ⟨c, hc, heq⟩ := Finset.mem_image.mp hj
      obtain ⟨d, hd, heq'⟩ := Finset.mem_image.mp hk
      exact hjk (hcollision j k c hc d hd (heq.trans heq'.symm)).1
    · intro x hx
      rw [← filled] at hx
      obtain ⟨p, hp, heq⟩ := Finset.mem_image.mp hx
      exact ⟨p.1, Finset.mem_image.mpr ⟨p.2, hpair.mp hp, heq⟩⟩

theorem barAllSizes : BarAllSizes := by
  intro n
  apply (jointEquivalence n _).2
  let m : Fin n → Motion := fun _ => ⟨false, false, false⟩
  let v : Fin n → Cell := fun j => (0, (j.val : ℤ))
  have hplace (j : Fin n) (i : ℕ) :
      placed m v j ((i : ℤ), 0) = ((i : ℤ), (j.val : ℤ)) := by
    simp [placed, m, v, Motion.move, Prod.mk_add_mk]
  have embed {i k : ℕ} (hi : i ∈ Finset.range n) (hk : k ∈ Finset.range n) :
      ((i : ℤ), (k : ℤ)) ∈ board n :=
    Finset.mem_image.mpr ⟨(i, k), Finset.mem_product.mpr ⟨hi, hk⟩, rfl⟩
  refine ⟨?_, ?_, m, v, ?_, ?_⟩
  · have hinj : Function.Injective (fun i : ℕ => ((i : ℤ), (0 : ℤ))) := by
      intro i k heq
      exact Int.ofNat_inj.mp (congrArg Prod.fst heq)
    simp [horizontalBar, Finset.card_image_of_injective _ hinj]
  · intro c hc
    obtain ⟨i, hi, rfl⟩ := Finset.mem_image.mp hc
    exact embed hi (Finset.mem_range.mpr (Nat.zero_lt_of_lt (Finset.mem_range.mp hi)))
  · intro j c hc
    obtain ⟨i, hi, rfl⟩ := Finset.mem_image.mp hc
    rw [hplace]
    exact embed hi (Finset.mem_range.mpr j.isLt)
  · intro j k c hc d hd heq
    obtain ⟨i, _, rfl⟩ := Finset.mem_image.mp hc
    obtain ⟨l, _, rfl⟩ := Finset.mem_image.mp hd
    rw [hplace, hplace] at heq
    obtain ⟨hx, hy⟩ := Prod.mk.inj heq
    exact ⟨Fin.ext (Int.ofNat_inj.mp hy), Prod.ext hx rfl⟩

#print axioms jointEquivalence
#print axioms barAllSizes

end OMA.S_oeis_a363381
