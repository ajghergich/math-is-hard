import YoungStatement

namespace OMA.S_oeis_a363381

def identityMotion : Motion := ⟨false, false, false⟩

def FixedCornerJoint (n : ℕ) (Q : Finset Cell) : Prop :=
  (0, 0) ∈ Q ∧ Q.card = n ∧ Q ⊆ board n ∧
    ∃ (m : Fin n → Motion) (v : Fin n → Cell) (j₀ : Fin n),
      (m j₀ = identityMotion ∧ v j₀ = (0, 0)) ∧
      (∀ j : Fin n, ∀ c ∈ Q, placed m v j c ∈ board n) ∧
      (∀ j k : Fin n, ∀ c ∈ Q, ∀ d ∈ Q,
        placed m v j c = placed m v k d → j = k ∧ c = d)

def CornerNormalization : Prop :=
  ∀ (n : ℕ), 0 < n → ∀ P : Finset Cell, IsPattern n P →
    ∃ Q : Finset Cell, Congruent P Q ∧ FixedCornerJoint n Q

def GridCongruenceEquivalence : Prop := Equivalence Congruent

def gridRectangle (h w : ℕ) : Finset Cell :=
  ((Finset.range h).product (Finset.range w)).image
    (fun p : ℕ × ℕ => ((p.1 : ℤ), (p.2 : ℤ)))

def HasCornerBox (Q : Finset Cell) (h w : ℕ) : Prop :=
  (0, 0) ∈ Q ∧ Q ⊆ gridRectangle h w ∧
    (∃ c ∈ Q, c.1 = (h : ℤ) - 1) ∧
    (∃ c ∈ Q, c.2 = (w : ℤ) - 1)

def CornerBoxFits : Prop :=
  ∀ (n h w : ℕ) (Q : Finset Cell) (m : Motion) (v : Cell),
    HasCornerBox Q h w → copy Q m v ⊆ board n →
      copy (gridRectangle h w) m v ⊆ board n

end OMA.S_oeis_a363381
