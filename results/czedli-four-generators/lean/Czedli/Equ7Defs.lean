/-
Equ(7): the generators of NOTE.md section 2.2, the lattice operations, and the
Boolean predicates that the kernel checks in `Czedli.Equ7Checks1..3`.
-/
import Czedli.Core
import Czedli.Equ7Data

namespace Czedli

/-- `μ₁ = {1,3,7} | {2,6} | {4,5}` (NOTE.md §2.2). -/
def blocks1 : List (List Nat) := [[1, 3, 7], [2, 6], [4, 5]]
/-- `μ₂ = {1,2} | {3,6} | {4} | {5,7}`. -/
def blocks2 : List (List Nat) := [[1, 2], [3, 6], [4], [5, 7]]
/-- `μ₃ = {1} | {2,5} | {3,4} | {6} | {7}`. -/
def blocks3 : List (List Nat) := [[1], [2, 5], [3, 4], [6], [7]]
/-- `μ₄ = {1,4} | {2} | {3} | {5} | {6} | {7}`. -/
def blocks4 : List (List Nat) := [[1, 4], [2], [3], [5], [6], [7]]

def mu1 : Nat := ofBlocks 7 blocks1
def mu2 : Nat := ofBlocks 7 blocks2
def mu3 : Nat := ofBlocks 7 blocks3
def mu4 : Nat := ofBlocks 7 blocks4

def G7 : List Nat := [mu1, mu2, mu3, mu4]
def G7_drop1 : List Nat := [mu2, mu3, mu4]
def G7_drop2 : List Nat := [mu1, mu3, mu4]
def G7_drop3 : List Nat := [mu1, mu2, mu4]
def G7_drop4 : List Nat := [mu1, mu2, mu3]

/-- The full relation on 7 points. -/
def top7 : Nat := 2 ^ 49 - 1

/-- Join in `Equ(7)`: intersection of all listed equivalences above `a ∪ b`.
`Czedli.joinE_lub` proves it is the least upper bound among all equivalences. -/
def joinE (a b : Nat) : Nat := joinIn Lat7 top7 a b

/-- One Warshall step through point `k` on 7 points (see `tcStep4`):
`4432676798593 = Σ_{i<7} 2^(7i)` picks column `k`, and `127` a row. -/
def tcStep7 (r k : Nat) : Nat :=
  Nat.lor r (Nat.mul (Nat.land (Nat.shiftRight r k) 4432676798593)
    (Nat.land (Nat.shiftRight r (Nat.mul 7 k)) 127))

/-- Transitive closure of the union (Warshall).  Used only as a cross-check. -/
def joinTC7 (a b : Nat) : Nat :=
  tcStep7 (tcStep7 (tcStep7 (tcStep7 (tcStep7 (tcStep7 (tcStep7 (Nat.lor a b) 0) 1) 2) 3) 4) 5) 6

/-! ### Labellings: the completeness check

A code `t < 5040 = 7!` encodes labels `f 0, ..., f 6` with `f i ≤ i` in mixed
radix.  A labelling is canonical when `f (f i) = f i`; the equivalence of an
equivalence relation `x` is recovered from the labelling `i ↦ least point
related to i` (`Czedli.lab`), which is canonical. -/

def decode (t : Nat) : List Nat :=
  [t % 1, t / 1 % 2, t / 2 % 3, t / 6 % 4, t / 24 % 5, t / 120 % 6, t / 720 % 7]

def labOfCode (t i : Nat) : Nat := nth (decode t) i

def canonB (f : Nat → Nat) : Bool := allRange (fun i => Nat.beq (f (f i)) (f i)) 0 7

/-- The relation "same label" on 7 points. -/
def maskOfLab (f : Nat → Nat) : Nat :=
  (List.range 49).foldl
    (fun acc b => cond (Nat.beq (f (b / 7)) (f (b % 7))) (Nat.lor acc (2 ^ b)) acc) 0

/-- Bit `b = 7i + j` of `m` is set exactly when `f i = f j`. -/
def bitsOK (f : Nat → Nat) (m : Nat) : Bool :=
  allRange (fun b => cond (m.testBit b) (Nat.beq (f (b / 7)) (f (b % 7)))
    (!Nat.beq (f (b / 7)) (f (b % 7)))) 0 49

/-- Completeness of a candidate list `L` at the labelling code `t`. -/
def codeOKL (L : List Nat) (t : Nat) : Bool :=
  !canonB (labOfCode t) ||
  (Nat.blt (maskOfLab (labOfCode t)) (2 ^ 49) &&
   bitsOK (labOfCode t) (maskOfLab (labOfCode t)) &&
   memB (maskOfLab (labOfCode t)) L)
def codeOK (t : Nat) : Bool := codeOKL Lat7 t

/-! Predicates checked in pieces by the kernel. -/

def latEquP (k : Nat) : Bool := !(Nat.blt k Lat7.length) || equB 7 (nth Lat7 k)
def covP7 (k : Nat) : Bool := !(Nat.blt k Lat7.length) || inCert D7 (nth Lat7 k)
def certP7 (k : Nat) : Bool := stepOK meet joinE G7 D7 k
def certTCP7 (k : Nat) : Bool := stepOK meet joinTC7 G7 D7 k

def closedP7_1 (k : Nat) : Bool := closedAt meet joinE S7_drop1 k
def closedP7_2 (k : Nat) : Bool := closedAt meet joinE S7_drop2 k
def closedP7_3 (k : Nat) : Bool := closedAt meet joinE S7_drop3 k
def closedP7_4 (k : Nat) : Bool := closedAt meet joinE S7_drop4 k
def certP7_1 (k : Nat) : Bool := stepOK meet joinE G7_drop1 D7_drop1 k
def certP7_2 (k : Nat) : Bool := stepOK meet joinE G7_drop2 D7_drop2 k
def certP7_3 (k : Nat) : Bool := stepOK meet joinE G7_drop3 D7_drop3 k
def certP7_4 (k : Nat) : Bool := stepOK meet joinE G7_drop4 D7_drop4 k

end Czedli
