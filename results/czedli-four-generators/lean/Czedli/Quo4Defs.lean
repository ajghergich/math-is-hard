/-
Quo(4): the generators of NOTE.md section 3.2, the lattice operations, and the
Boolean predicates that the kernel checks in `Czedli.Quo4Checks`.
-/
import Czedli.Core
import Czedli.Quo4Data

namespace Czedli

/-- `R₁ = {21, 24, 31, 41, 42}` plus loops (NOTE.md §3.2). -/
def R1 : Nat := ofArrows 4 [(2, 1), (2, 4), (3, 1), (4, 1), (4, 2)]
/-- `R₂ = {12, 21, 34, 43}` plus loops. -/
def R2 : Nat := ofArrows 4 [(1, 2), (2, 1), (3, 4), (4, 3)]
/-- `R₃ = {13, 14, 23, 41, 43}` plus loops. -/
def R3 : Nat := ofArrows 4 [(1, 3), (1, 4), (2, 3), (4, 1), (4, 3)]
/-- `R₄ = {12, 13, 14, 32, 34}` plus loops. -/
def R4 : Nat := ofArrows 4 [(1, 2), (1, 3), (1, 4), (3, 2), (3, 4)]

def G4 : List Nat := [R1, R2, R3, R4]
def G4_drop1 : List Nat := [R2, R3, R4]
def G4_drop2 : List Nat := [R1, R3, R4]
def G4_drop3 : List Nat := [R1, R2, R4]
def G4_drop4 : List Nat := [R1, R2, R3]

/-- The full relation on 4 points. -/
def top4 : Nat := 2 ^ 16 - 1

/-- Join in `Quo(4)`: intersection of all listed quasiorders above `a ∪ b`.
`Czedli.joinQ_lub` proves it is the least upper bound among all quasiorders. -/
def joinQ (a b : Nat) : Nat := joinIn Lat4 top4 a b

/-- One Warshall step through point `k` on 4 points: for every `i` with `i -> k`,
add row `k` to row `i`.  `4369 = 2^0 + 2^4 + 2^8 + 2^12` picks column `k`; the
product places row `k` (a 4-bit number) in each such row with no carries. -/
def tcStep4 (r k : Nat) : Nat :=
  Nat.lor r (Nat.mul (Nat.land (Nat.shiftRight r k) 4369)
    (Nat.land (Nat.shiftRight r (Nat.mul 4 k)) 15))

/-- Transitive closure of the union (Warshall).  Used only as a cross-check. -/
def joinTC4 (a b : Nat) : Nat :=
  tcStep4 (tcStep4 (tcStep4 (tcStep4 (Nat.lor a b) 0) 1) 2) 3

/-! Predicates checked in pieces by the kernel. -/

def latQuoP (k : Nat) : Bool := !(Nat.blt k Lat4.length) || quoB 4 (nth Lat4 k)
/-- Completeness of a candidate list `L` at the mask `y`. -/
def quoCompleteL (L : List Nat) (y : Nat) : Bool := !quoB 4 y || memB y L
def quoCompleteP (y : Nat) : Bool := quoCompleteL Lat4 y
def covP4 (k : Nat) : Bool := !(Nat.blt k Lat4.length) || inCert D4 (nth Lat4 k)
def certP4 (k : Nat) : Bool := stepOK meet joinQ G4 D4 k
def certTCP4 (k : Nat) : Bool := stepOK meet joinTC4 G4 D4 k

def closedP4_1 (k : Nat) : Bool := closedAt meet joinQ S4_drop1 k
def closedP4_2 (k : Nat) : Bool := closedAt meet joinQ S4_drop2 k
def closedP4_3 (k : Nat) : Bool := closedAt meet joinQ S4_drop3 k
def closedP4_4 (k : Nat) : Bool := closedAt meet joinQ S4_drop4 k
def certP4_1 (k : Nat) : Bool := stepOK meet joinQ G4_drop1 D4_drop1 k
def certP4_2 (k : Nat) : Bool := stepOK meet joinQ G4_drop2 D4_drop2 k
def certP4_3 (k : Nat) : Bool := stepOK meet joinQ G4_drop3 D4_drop3 k
def certP4_4 (k : Nat) : Bool := stepOK meet joinQ G4_drop4 D4_drop4 k

end Czedli
