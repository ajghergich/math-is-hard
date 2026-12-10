import VPentomino44

namespace VPentomino44

def AtSize384 (P : List VTile → Prop) : Prop :=
  ∀ p, Legal p → p.length = 384 → P p

def ExcludesProfile (b : Budget) : Prop :=
  AtSize384 (fun p => quadrantHoles p ∉ orbit b)

structure PhysicalCasePremises : Prop where
  cornerFloor : AtSize384 CornerCertificate
  twoHole : AtSize384 TwoHoleCertificate
  case3337 : ExcludesProfile (3, 3, 3, 7)
  case3346 : ExcludesProfile (3, 3, 4, 6)
  case3355 : ExcludesProfile (3, 3, 5, 5)
  case3436 : ExcludesProfile (3, 4, 3, 6)
  case3445 : ExcludesProfile (3, 4, 4, 5)
  case3454 : ExcludesProfile (3, 4, 5, 4)
  case3535 : ExcludesProfile (3, 5, 3, 5)
  balanced : ExcludesProfile (4, 4, 4, 4)

def NoPacking384 : Prop :=
  ¬ ∃ p : List VTile, Legal p ∧ p.length = 384

def UpperBound383 : Prop :=
  ∀ p : List VTile, Legal p → p.length ≤ 383

def CompositionClaim : Prop :=
  PhysicalCasePremises → NoPacking384 ∧ UpperBound383

end VPentomino44
