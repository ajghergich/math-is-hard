import SpanLayout
import Mathlib.Algebra.Group.Int.Units

namespace OMA.S_oeis_a363381.Span

def eps (z : ℤ) : ℤ := if z % 2 = 0 then 1 else -1

theorem eps_cases (z : ℤ) : eps z = 1 ∨ eps z = -1 := by
  unfold eps
  split <;> simp

theorem eps_add (x y : ℤ) : eps (x+y) = eps x * eps y := by
  unfold eps
  split <;> split <;> split <;> omega

theorem eps_signed (b : Bool) (x : ℤ) : eps (signed b x) = eps x := by
  cases b <;> simp [signed, eps]

theorem eps_reflected (n k : ℕ) (hn : n = 2*k+1) (x : ℤ) :
    eps ((n : ℤ)-1-x) = eps x := by
  unfold eps
  split <;> split <;> omega

theorem eps_interval (k : ℕ) :
    (∑ i ∈ Finset.range (2*k+1), eps (i : ℤ)) = 1 := by
  induction k with
  | zero => simp [eps]
  | succ k ih =>
    rw [show 2*(k+1)+1 = ((2*k+1)+1)+1 by omega,
      Finset.sum_range_succ, Finset.sum_range_succ, ih]
    simp only [eps]
    split <;> split <;> omega

theorem sign_sum {α : Type*} (s : Finset α) (f : α → ℤ)
    (hf : ∀ x ∈ s, f x = 1 ∨ f x = -1) :
    -(s.card : ℤ) ≤ ∑ x ∈ s, f x ∧ (∑ x ∈ s, f x) ≤ (s.card : ℤ) ∧
    (∑ x ∈ s, f x) % 2 = (s.card : ℤ) % 2 ∧
    ((∑ x ∈ s, f x) = (s.card : ℤ) → ∀ x ∈ s, f x = 1) ∧
    ((∑ x ∈ s, f x) = -(s.card : ℤ) → ∀ x ∈ s, f x = -1) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert a s ha ih =>
    have ⟨hlo,hhi,hpar,hpos,hneg⟩ := ih (fun x hx => hf x (Finset.mem_insert_of_mem hx))
    have ca := hf a (Finset.mem_insert_self a s)
    rw [Finset.card_insert_of_notMem ha, Finset.sum_insert ha]
    push_cast
    refine ⟨by omega, by omega, by omega, ?_, ?_⟩
    · intro ht x hx
      obtain rfl | hx := Finset.mem_insert.mp hx
      · omega
      · exact hpos (by omega) x hx
    · intro ht x hx
      obtain rfl | hx := Finset.mem_insert.mp hx
      · omega
      · exact hneg (by omega) x hx

theorem sign_scale {N X Y : ℤ} (hn : 0 < N) (hlo : -N ≤ Y) (hhi : Y ≤ N)
    (hne : Y ≠ 0) (h : N*X = Y) : X = 1 ∨ X = -1 := by
  have h1 : X < 2 := by
    by_contra! hh
    nlinarith [mul_nonneg (show 0 ≤ N by omega) (show 0 ≤ X-2 by omega)]
  have h2 : -2 < X := by
    by_contra! hh
    nlinarith [mul_nonneg (show 0 ≤ N by omega) (show 0 ≤ -2-X by omega)]
  by_cases hx : X = 0
  · simp [hx] at h
    omega
  · omega

theorem stripeBoard (n k : ℕ) (hn : n = 2*k+1) (a : Bool) :
    WSum n (fun c => eps (ax a c)) = (n : ℤ) := by
  have h := hn ▸ eps_interval k
  cases a
  · simp [WSum, ax, ← Finset.mul_sum, h]
  · simp [WSum, ax, h]

theorem twoStripeBoard (n k : ℕ) (hn : n = 2*k+1) :
    WSum n (fun c => eps c.1 + eps c.2) = 2*(n : ℤ) := by
  have h₁ := stripeBoard n k hn false
  have h₂ := stripeBoard n k hn true
  simp only [WSum, ax, Bool.false_eq_true, if_false, if_true] at h₁ h₂
  unfold WSum
  simp only [Finset.sum_add_distrib]
  omega

theorem checkerBoard (n k : ℕ) (hn : n = 2*k+1) :
    WSum n (fun c => eps c.1 * eps c.2) = 1 := by
  have h : (∑ i ∈ Finset.range n, eps (i : ℤ)) = 1 := hn ▸ eps_interval k
  simp [WSum, ← Finset.mul_sum, h]

end OMA.S_oeis_a363381.Span
