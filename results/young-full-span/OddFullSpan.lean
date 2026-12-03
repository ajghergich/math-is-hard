import SpanAlignment
import SpanMoments
import YoungProof

namespace OMA.S_oeis_a363381

open Span

private theorem bar_of_level {n : ℕ} {P : Finset Cell} (pat : IsPattern n P) (a : Bool)
    (row : ℤ) (level : ∀ c ∈ P, ax (!a) c = row) : Congruent (horizontalBar n) P := by
  let m : Motion := ⟨a,false,false⟩
  let v : Cell := if a then (row,0) else (0,row)
  refine ⟨m,v,Finset.eq_of_subset_of_card_le ?_ ?_⟩
  · intro c hc
    let x := ax a c
    have hx : 0 ≤ x ∧ x < (n:ℤ) := board_ax_bound (pat.2.1 hc) a
    have hb : (x,0) ∈ horizontalBar n := Finset.mem_image.mpr
      ⟨x.toNat, Finset.mem_range.mpr (by omega), Prod.ext (Int.toNat_of_nonneg hx.1) rfl⟩
    refine Finset.mem_image.mpr ⟨(x,0),hb,?_⟩
    have hshort := level c hc
    rcases c with ⟨r,s⟩
    cases a <;> simpa [m,v,x,ax,Motion.move,Prod.mk_add_mk] using hshort.symm
  · calc
      (copy (horizontalBar n) m v).card ≤ (horizontalBar n).card := Finset.card_image_le
      _ = n := (barAllSizes n).1
      _ = P.card := pat.1.symm

theorem oddFullSpan : OddFullSpan := by
  intro n ⟨k,hn⟩ P pat span
  obtain ⟨a,ha⟩ : ∃ a, SpansAxis n P a := by
    rcases span with h | h
    · exact ⟨false,h⟩
    · exact ⟨true,h⟩
  obtain ⟨t⟩ := makeLayout a ha pat
  obtain ⟨b,same⟩ := aligned hn pat.1 t
  apply bar_of_level pat a (heightAt P a k)
  intro c hc
  let x := ax a c
  have hx : 0 ≤ x ∧ x < (n:ℤ) := board_ax_bound (pat.2.1 hc) a
  have hf := fiber_pick (fiberCard hn t same x hx)
  have hm : c ∈ fiber P a x := Finset.mem_filter.mpr ⟨hc,rfl⟩
  have hp : c = pick P a x := Finset.mem_singleton.mp (hf.le hm)
  calc
    ax (!a) c = heightAt P a x := congrArg (ax (!a)) hp
    _ = heightAt P a k := heightConstant hn t same x hx

#print axioms oddFullSpan

end OMA.S_oeis_a363381
