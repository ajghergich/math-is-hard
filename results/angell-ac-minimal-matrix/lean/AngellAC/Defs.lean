/-
# Angell's AC: matrices and the five matrices in play

Core Lean 4 only (no Mathlib).  This module holds definitions only, plus a few
`decide` checks that the table literals are well formed.

A *matrix* is a finite set of truth values `Fin size` with binary operations
`meet`, `join`, a unary `neg`, and a set of designated values `des`.
Formulas are built from propositional variables with `neg`, `and`, `or`.
-/

namespace AngellAC

/-- Formulas: variables `p₀, p₁, …` closed under `~`, `&`, `|`. -/
inductive Fml where
  | var : Nat → Fml
  | neg : Fml → Fml
  | and : Fml → Fml → Fml
  | or  : Fml → Fml → Fml
  deriving Repr, DecidableEq

/-- A finite logical matrix with values `Fin size`. -/
structure Matrix where
  size : Nat
  meet : Fin size → Fin size → Fin size
  join : Fin size → Fin size → Fin size
  neg  : Fin size → Fin size
  des  : Fin size → Bool

namespace Matrix

/-- Value of a formula under a valuation `v` of the variables. -/
def eval (M : Matrix) (v : Nat → Fin M.size) : Fml → Fin M.size
  | .var n   => v n
  | .neg A   => M.neg (M.eval v A)
  | .and A B => M.meet (M.eval v A) (M.eval v B)
  | .or  A B => M.join (M.eval v A) (M.eval v B)

/-- Single-premise entailment: every valuation designating `A` designates `B`. -/
def Entails1 (M : Matrix) (A B : Fml) : Prop :=
  ∀ v : Nat → Fin M.size, M.des (M.eval v A) = true → M.des (M.eval v B) = true

/-- Consequence from a finite list of premises: every valuation designating
all members of `Γ` designates `B`. -/
def Entails (M : Matrix) (Γ : List Fml) (B : Fml) : Prop :=
  ∀ v : Nat → Fin M.size,
    (∀ A, A ∈ Γ → M.des (M.eval v A) = true) → M.des (M.eval v B) = true

/-- Consequence from an arbitrary (possibly infinite) premise set, given as a
predicate on formulas.  Core Lean has no `Set`; `Fml → Prop` is the same thing. -/
def EntailsP (M : Matrix) (Γ : Fml → Prop) (B : Fml) : Prop :=
  ∀ v : Nat → Fin M.size,
    (∀ A, Γ A → M.des (M.eval v A) = true) → M.des (M.eval v B) = true

/-- `φ` is a homomorphism of the algebra reducts (`meet`, `join`, `neg`). -/
structure Hom (A B : Matrix) (φ : Fin A.size → Fin B.size) : Prop where
  meet : ∀ x y, φ (A.meet x y) = B.meet (φ x) (φ y)
  join : ∀ x y, φ (A.join x y) = B.join (φ x) (φ y)
  neg  : ∀ x, φ (A.neg x) = B.neg (φ x)

/-- `φ` is strict: `x` is designated in `A` iff `φ x` is designated in `B`. -/
def Strict (A B : Matrix) (φ : Fin A.size → Fin B.size) : Prop :=
  ∀ x, A.des x = B.des (φ x)

/-! ### Building matrices from visible tables -/

/-- The natural number `k` read as an element of `Fin n` (reduced mod `n`).
Every literal below is checked to be `< n` by `decide` (see `Table.WF`), so
the reduction never changes a value. -/
def fin (n : Nat) (h : 0 < n) (k : Nat) : Fin n := ⟨k % n, Nat.mod_lt _ h⟩

theorem pos_of_fin {n : Nat} (i : Fin n) : 0 < n :=
  Nat.lt_of_le_of_lt (Nat.zero_le _) i.isLt

/-- A matrix given by its tables: row `i`, column `j` of `meet` is `i ∧ j`;
entry `i` of `neg` is `¬ i`; `des` lists the designated values. -/
def ofTables (n : Nat) (meet join : List (List Nat)) (neg : List Nat)
    (des : List Nat) : Matrix where
  size := n
  meet i j := fin n (pos_of_fin i) ((meet.getD i.val []).getD j.val 0)
  join i j := fin n (pos_of_fin i) ((join.getD i.val []).getD j.val 0)
  neg i    := fin n (pos_of_fin i) (neg.getD i.val 0)
  des i    := des.contains i.val

/-- A map between matrices given by its list of images. -/
def mapOf (A B : Matrix) (hB : 0 < B.size) (l : List Nat) :
    Fin A.size → Fin B.size :=
  fun i => fin B.size hB (l.getD i.val 0)

theorem lt_mul_comm {a b k : Nat} (h : k < a * b) : k < b * a := Nat.mul_comm a b ▸ h

theorem pos_right_of_lt_mul {a b k : Nat} (h : k < a * b) : 0 < b := by
  cases b with
  | zero => rw [Nat.mul_zero] at h; exact absurd h (Nat.not_lt_zero _)
  | succ b => exact Nat.succ_pos b

/-- Index of the pair `(x, y)` in `A.size * B.size`: it is `x * B.size + y`. -/
def pair (A B : Matrix) (x : Fin A.size) (y : Fin B.size) : Fin (A.size * B.size) :=
  ⟨x.val * B.size + y.val,
    Nat.lt_of_lt_of_le (Nat.add_lt_add_left y.isLt _)
      (by rw [← Nat.succ_mul]; exact Nat.mul_le_mul_right _ x.isLt)⟩

/-- First coordinate of an index: `i / B.size`. -/
def fst (A B : Matrix) (i : Fin (A.size * B.size)) : Fin A.size :=
  ⟨i.val / B.size, Nat.div_lt_of_lt_mul (lt_mul_comm i.isLt)⟩

/-- Second coordinate of an index: `i % B.size`. -/
def snd (A B : Matrix) (i : Fin (A.size * B.size)) : Fin B.size :=
  ⟨i.val % B.size, Nat.mod_lt _ (pos_right_of_lt_mul i.isLt)⟩

/-- Componentwise product, designating a pair iff both coordinates are designated. -/
def prod (A B : Matrix) : Matrix where
  size := A.size * B.size
  meet i j := pair A B (A.meet (fst A B i) (fst A B j)) (B.meet (snd A B i) (snd A B j))
  join i j := pair A B (A.join (fst A B i) (fst A B j)) (B.join (snd A B i) (snd A B j))
  neg i    := pair A B (A.neg (fst A B i)) (B.neg (snd A B i))
  des i    := A.des (fst A B i) && B.des (snd A B i)

end Matrix

/-- Table well-formedness: `rows` is an `n × n` table with entries `< n`. -/
def Table.WF2 (n : Nat) (rows : List (List Nat)) : Bool :=
  rows.length == n && rows.all fun r => r.length == n && r.all (· < n)

/-- `l` is a list of length `m` with entries `< n`. -/
def Table.WF1 (m n : Nat) (l : List Nat) : Bool :=
  l.length == m && l.all (· < n)

open Matrix

/-! ### The tables (index orders are fixed; see each docstring) -/

/-- FDE (Belnap–Dunn), values in order `B T F N` = `0 1 2 3`; designated `{B, T}`. -/
def FDE.meetT : List (List Nat) :=
  --  B  T  F  N
  [ [0, 0, 2, 2],   -- B
    [0, 1, 2, 3],   -- T
    [2, 2, 2, 2],   -- F
    [2, 3, 2, 3] ]  -- N
def FDE.joinT : List (List Nat) :=
  [ [0, 1, 0, 1],
    [1, 1, 1, 1],
    [0, 1, 2, 3],
    [1, 1, 3, 3] ]
def FDE.negT : List Nat := [0, 2, 1, 3]   -- ¬B = B, ¬T = F, ¬F = T, ¬N = N
def FDE.desT : List Nat := [0, 1]

/-- AC2, values in order `t b n f` = `0 1 2 3`; `meet = join`; designated `{n, f}`. -/
def AC2.opT : List (List Nat) :=
  --  t  b  n  f
  [ [0, 1, 0, 1],   -- t
    [1, 1, 1, 1],   -- b
    [0, 1, 2, 3],   -- n
    [1, 1, 3, 3] ]  -- f
def AC2.negT : List Nat := [3, 1, 2, 0]   -- swaps t and f
def AC2.desT : List Nat := [2, 3]

/-- Ferguson's NC for Angell's AC, values in order
`ff fu ft uf uu ut tf tu tt` = `0 … 8`; designated `{tf, tu, tt}`. -/
def AngNC.meetT : List (List Nat) :=
  --  ff fu ft uf uu ut tf tu tt
  [ [0, 1, 2, 3, 4, 5, 0, 1, 2],   -- ff
    [1, 1, 1, 4, 4, 4, 1, 1, 1],   -- fu
    [2, 1, 2, 5, 4, 5, 2, 1, 2],   -- ft
    [3, 4, 5, 3, 4, 5, 3, 4, 5],   -- uf
    [4, 4, 4, 4, 4, 4, 4, 4, 4],   -- uu
    [5, 4, 5, 5, 4, 5, 5, 4, 5],   -- ut
    [0, 1, 2, 3, 4, 5, 6, 7, 8],   -- tf
    [1, 1, 1, 4, 4, 4, 7, 7, 7],   -- tu
    [2, 1, 2, 5, 4, 5, 8, 7, 8] ]  -- tt
def AngNC.joinT : List (List Nat) :=
  [ [0, 1, 0, 3, 4, 3, 6, 7, 6],
    [1, 1, 1, 4, 4, 4, 7, 7, 7],
    [0, 1, 2, 3, 4, 5, 6, 7, 8],
    [3, 4, 3, 3, 4, 3, 3, 4, 3],
    [4, 4, 4, 4, 4, 4, 4, 4, 4],
    [3, 4, 5, 3, 4, 5, 3, 4, 5],
    [6, 7, 6, 3, 4, 3, 6, 7, 6],
    [7, 7, 7, 4, 4, 4, 7, 7, 7],
    [6, 7, 8, 3, 4, 5, 6, 7, 8] ]
def AngNC.negT : List Nat := [0, 3, 6, 1, 4, 7, 2, 5, 8]   -- swaps the two coordinates
def AngNC.desT : List Nat := [6, 7, 8]

/-- The new 7-valued matrix N7, values in order
`Fb Nb Bb Tb Nn Nt Nf` = `0 … 6`; designated `{Bb, Tb, Nn, Nf}`. -/
def N7.meetT : List (List Nat) :=
  --  Fb Nb Bb Tb Nn Nt Nf
  [ [0, 0, 0, 0, 0, 0, 0],   -- Fb
    [0, 1, 0, 1, 1, 1, 1],   -- Nb
    [0, 0, 2, 2, 0, 0, 0],   -- Bb
    [0, 1, 2, 3, 1, 1, 1],   -- Tb
    [0, 1, 0, 1, 4, 5, 6],   -- Nn
    [0, 1, 0, 1, 5, 5, 1],   -- Nt
    [0, 1, 0, 1, 6, 1, 6] ]  -- Nf
def N7.joinT : List (List Nat) :=
  [ [0, 1, 2, 3, 1, 1, 1],
    [1, 1, 3, 3, 1, 1, 1],
    [2, 3, 2, 3, 3, 3, 3],
    [3, 3, 3, 3, 3, 3, 3],
    [1, 1, 3, 3, 4, 5, 6],
    [1, 1, 3, 3, 5, 5, 1],
    [1, 1, 3, 3, 6, 1, 6] ]
def N7.negT : List Nat := [3, 1, 2, 0, 4, 6, 5]
def N7.desT : List Nat := [2, 3, 4, 6]

/-! ### The five matrices -/

def FDE   : Matrix := ofTables 4 FDE.meetT FDE.joinT FDE.negT FDE.desT
def AC2   : Matrix := ofTables 4 AC2.opT AC2.opT AC2.negT AC2.desT
def AngNC : Matrix := ofTables 9 AngNC.meetT AngNC.joinT AngNC.negT AngNC.desT
def N7    : Matrix := ofTables 7 N7.meetT N7.joinT N7.negT N7.desT

/-- Fine's FC = FDE × AC2 (16 values).  Index of `(x, y)` is `4 * x + y`, so the
order is `Bt Bb Bn Bf Tt Tb Tn Tf Ft Fb Fn Ff Nt Nb Nn Nf`. -/
def AngFC : Matrix := prod FDE AC2

/-! ### Well-formedness of the literals (machine-checked) -/

theorem tables_wf :
    Table.WF2 4 FDE.meetT && Table.WF2 4 FDE.joinT && Table.WF1 4 4 FDE.negT &&
    Table.WF2 4 AC2.opT && Table.WF1 4 4 AC2.negT &&
    Table.WF2 9 AngNC.meetT && Table.WF2 9 AngNC.joinT && Table.WF1 9 9 AngNC.negT &&
    Table.WF2 7 N7.meetT && Table.WF2 7 N7.joinT && Table.WF1 7 7 N7.negT = true := by
  decide

end AngellAC
