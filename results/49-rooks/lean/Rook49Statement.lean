import Std

namespace Rook49

def rows : List Nat :=
  [ 6, 13, 20, 27, 34, 41, 48,
    5, 12, 19, 26, 33, 40, 47,
    4, 11, 18, 25, 32, 39, 46,
    3, 10, 17, 24, 31, 38, 45,
    2,  9, 16, 23, 30, 37, 44,
    1,  8, 15, 22, 29, 36, 43,
    0,  7, 14, 21, 28, 35, 42 ]

def spectrum : List Nat :=
  [50, 200, 450, 800, 1250, 1800, 100, 250, 500, 850, 1300, 1850, 400,
   650, 1000, 1450, 2000, 900, 1700, 2250, 1600, 2050, 2600, 2500, 3050, 3600]

def squaredDistance (p q : Nat × Nat) : Nat :=
  let dx := (p.1 - q.1) + (q.1 - p.1)
  let dy := (p.2 - q.2) + (q.2 - p.2)
  dx * dx + dy * dy

def pairSquares : List (Nat × Nat) → List Nat
  | [] => []
  | p :: ps => ps.map (squaredDistance p) ++ pairSquares ps

def distances (board : List Nat) : List Nat := pairSquares board.zipIdx

def RotatedBoardClaim : Prop :=
  rows.Perm (List.range 49) ∧
  (distances rows).length = 1176 ∧
  (distances rows).eraseDups = spectrum ∧
  spectrum.length = 26 ∧ spectrum.Nodup ∧ (∀ d ∈ spectrum, 0 < d)

end Rook49
