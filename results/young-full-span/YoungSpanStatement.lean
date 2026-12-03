import YoungStatement

namespace OMA.S_oeis_a363381

def TouchesOppositeSides (n : ℕ) (P : Finset Cell) : Prop :=
  ((∃ c ∈ P, c.1 = 0) ∧ (∃ d ∈ P, d.1 = (n : ℤ) - 1)) ∨
  ((∃ c ∈ P, c.2 = 0) ∧ (∃ d ∈ P, d.2 = (n : ℤ) - 1))

def OddFullSpan : Prop :=
  ∀ (n : ℕ), (∃ k : ℕ, n = 2*k+1) → ∀ (P : Finset Cell),
    IsPattern n P → TouchesOppositeSides n P →
      Congruent (horizontalBar n) P

end OMA.S_oeis_a363381
