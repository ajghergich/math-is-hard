import YoungStatement

namespace OMA.S_oeis_a363381.PartitionReview

/-- The placements below are the thirteen rows, with the identity orientation. -/
theorem bar13Direct : IsPattern 13 (horizontalBar 13) := by
  let row (y : ℤ) := (Finset.range 13).image (fun i : ℕ => ((i : ℤ), y))
  let idMotion : Motion := ⟨false, false, false⟩
  have row_copy (j : Fin 13) :
      copy (horizontalBar 13) idMotion (0, (j.val : ℤ)) = row j.val := by
    simp [copy, horizontalBar, idMotion, Motion.move, Finset.image_image,
      row, Prod.mk_add_mk, Function.comp_def]
  have in_board {i j : ℕ} (hi : i < 13) (hj : j < 13) : ((i : ℤ), (j : ℤ)) ∈ board 13 :=
    Finset.mem_image.mpr ⟨(i,j), Finset.mem_product.mpr
      ⟨Finset.mem_range.mpr hi, Finset.mem_range.mpr hj⟩, rfl⟩
  refine ⟨?_, ?_, (fun _ => idMotion), (fun j => (0, (j.val : ℤ))), ?_, ?_, ?_⟩
  · decide
  · intro c hc
    obtain ⟨i, hi, rfl⟩ := Finset.mem_image.mp hc
    exact in_board (j := 0) (Finset.mem_range.mp hi) (by decide)
  · intro j c hc
    rw [row_copy] at hc
    obtain ⟨i, hi, rfl⟩ := Finset.mem_image.mp hc
    exact in_board (Finset.mem_range.mp hi) j.isLt
  · intro j k hjk
    rw [row_copy, row_copy, Finset.eq_empty_iff_forall_notMem]
    intro c hc
    obtain ⟨hcj, hck⟩ := Finset.mem_inter.mp hc
    obtain ⟨i, _, hi⟩ := Finset.mem_image.mp hcj
    obtain ⟨s, _, hs⟩ := Finset.mem_image.mp hck
    exact hjk (Fin.ext (Int.ofNat_inj.mp (congrArg Prod.snd (hi.trans hs.symm))))
  · intro c hc
    obtain ⟨⟨x,y⟩, hxy, rfl⟩ := Finset.mem_image.mp hc
    obtain ⟨hx,hy⟩ := Finset.mem_product.mp hxy
    refine ⟨⟨y, Finset.mem_range.mp hy⟩, ?_⟩
    rw [row_copy]
    exact Finset.mem_image.mpr ⟨x, hx, rfl⟩

#print axioms bar13Direct

end OMA.S_oeis_a363381.PartitionReview
