import Std

namespace VPentomino44

/-- A V in its 3 × 3 bounding square. The two bits select its elbow corner. -/
structure VTile where
  row : Nat
  col : Nat
  bottom : Bool
  right : Bool
  deriving Repr, DecidableEq

def VTile.inBounds (t : VTile) : Prop := t.row + 2 < 44 ∧ t.col + 2 < 44
instance (t : VTile) : Decidable t.inBounds := by
  unfold VTile.inBounds
  infer_instance

def VTile.cells (t : VTile) : List Nat :=
  let dr := if t.bottom then 2 else 0
  let dc := if t.right then 2 else 0
  let pt (r c : Nat) := (t.row + r) * 44 + (t.col + c)
  [pt dr dc, pt 1 dc, pt (2 - dr) dc, pt dr 1, pt dr (2 - dc)]

def occupied (p : List VTile) : List Nat := p.flatMap VTile.cells

/-- Global disjointness, with no constraint on tiles crossing either midline. -/
def Legal (p : List VTile) : Prop :=
  (∀ t ∈ p, t.inBounds) ∧ (occupied p).Nodup

def checkLegal (p : List VTile) : Bool :=
  p.all (fun t => decide t.inBounds) && decide (occupied p).Nodup

theorem checkLegal_correct (p : List VTile) : checkLegal p = true ↔ Legal p := by
  simp [checkLegal, Legal, List.all_eq_true]

theorem cells_bound (t : VTile) (ht : t.inBounds) {i : Nat} (hi : i ∈ t.cells) :
    i < 1936 := by
  rcases t with ⟨r,c,rb,cb⟩
  cases rb <;> cases cb <;>
    simp [VTile.cells, VTile.inBounds] at ht hi <;>
    rcases hi with h | h | h | h | h <;> omega

theorem occupied_length (p : List VTile) : (occupied p).length = 5 * p.length := by
  induction p with
  | nil => rfl
  | cons t p ih =>
    simp [occupied, VTile.cells, Nat.mul_succ, Nat.add_comm] at ih ⊢
    omega

/-- Zero-based row-major cells missing from all tiles. -/
def holes (p : List VTile) : List Nat :=
  (List.range 1936).filter (fun i => !(occupied p).contains i)

theorem holes_plus_occupied (p : List VTile) (legal : Legal p) :
    (holes p).length + 5 * p.length = 1936 := by
  let O := occupied p
  let B := List.range 1936
  let covered : List Nat := B.filter (fun i => O.contains i)
  have hperm : O.Perm covered := by
    apply (List.perm_ext_iff_of_nodup legal.2 (List.filter_sublist.nodup List.nodup_range)).2
    intro i
    constructor
    · intro hi
      obtain ⟨t,ht,hcell⟩ := List.mem_flatMap.mp hi
      exact List.mem_filter.mpr
        ⟨List.mem_range.mpr (cells_bound t (legal.1 t ht) hcell), List.contains_iff_mem.mpr hi⟩
    · intro hi
      exact List.contains_iff_mem.mp (List.mem_filter.mp hi).2
  have hpart := List.length_eq_countP_add_countP (fun i => O.contains i) (l := B)
  rw [List.countP_eq_length_filter, List.countP_eq_length_filter] at hpart
  have hlen : O.length = covered.length := hperm.length_eq
  have ho : O.length = 5 * p.length := occupied_length p
  have hh : (holes p).length = (B.filter (fun i => decide (¬ O.contains i = true))).length := by
    simp [holes, B, O]
  have hb : B.length = 1936 := List.length_range
  change B.length = covered.length + _ at hpart
  omega

inductive Q where
  | tl | tr | br | bl
  deriving DecidableEq, BEq, Repr

def quadrantRC (r c : Nat) : Q :=
  if r < 22 then (if c < 22 then .tl else .tr)
  else (if c < 22 then .bl else .br)

def quadrant (i : Nat) : Q := quadrantRC (i / 44) (i % 44)

theorem quadrant_rowMajor (r c : Nat) (hc : c < 44) :
    quadrant (r * 44 + c) = quadrantRC r c := by
  have hr' : (r * 44 + c) / 44 = r := by omega
  have hc' : (r * 44 + c) % 44 = c := by omega
  simp [quadrant, hr', hc']

def rotateQ : Q → Q
  | .tl => .bl | .tr => .tl | .br => .tr | .bl => .br

def reflectQ : Q → Q
  | .tl => .bl | .tr => .br | .br => .tr | .bl => .tl

-- Counterclockwise turn of every board cell: (r,c) ↦ (43-c,r).
theorem rotate_quadrant (r c : Nat) (hc : c < 44) :
    quadrantRC (43-c) r = rotateQ (quadrantRC r c) := by
  by_cases hr : r < 22 <;> by_cases h : c < 22
  all_goals have h' : 43-c < 22 ↔ ¬ c < 22 := by omega
  all_goals simp [quadrantRC, rotateQ, hr, h, h']

-- Reflection of every board cell: (r,c) ↦ (43-r,c).
theorem reflect_quadrant (r c : Nat) (hr : r < 44) :
    quadrantRC (43-r) c = reflectQ (quadrantRC r c) := by
  by_cases h : r < 22 <;> by_cases hc : c < 22
  all_goals have h' : 43-r < 22 ↔ ¬ r < 22 := by omega
  all_goals simp [quadrantRC, reflectQ, h, hc, h']

abbrev Budget := Nat × Nat × Nat × Nat

def count (q : Q) (l : List Nat) : Nat :=
  (l.filter (fun i => decide (quadrant i = q))).length

/-- The components are clockwise: TL, TR, BR, BL. -/
def quadrantHoles (p : List VTile) : Budget :=
  (count .tl (holes p), count .tr (holes p), count .br (holes p), count .bl (holes p))

def total : Budget → Nat
  | (a,b,c,d) => a+b+c+d

theorem counts_sum (l : List Nat) :
    total (count .tl l, count .tr l, count .br l, count .bl l) = l.length := by
  induction l with
  | nil => rfl
  | cons i l ih =>
    cases h : quadrant i <;>
      simp [total, count, h] at ih ⊢ <;> omega

/-- The eight permutations induced by the square's rotations and reflections. -/
def orbit : Budget → List Budget
  | (a,b,c,d) =>
    [(a,b,c,d),(b,c,d,a),(c,d,a,b),(d,a,b,c),
     (d,c,b,a),(c,b,a,d),(b,a,d,c),(a,d,c,b)]

def rotateBudget : Budget → Budget
  | (a,b,c,d) => (b,c,d,a)

def reflectBudget : Budget → Budget
  | (a,b,c,d) => (d,c,b,a)

theorem orbit_is_dihedral (b : Budget) :
    orbit b =
      [b, rotateBudget b, rotateBudget (rotateBudget b), rotateBudget (rotateBudget (rotateBudget b)),
       reflectBudget b, rotateBudget (reflectBudget b),
       rotateBudget (rotateBudget (reflectBudget b)),
       rotateBudget (rotateBudget (rotateBudget (reflectBudget b)))] := by
  rcases b with ⟨_,_,_,_⟩
  rfl

def six : List Budget := [(3,3,5,5),(3,4,3,6),(3,4,4,5),(3,4,5,4),(3,5,3,5),(4,4,4,4)]

def admissible (b : Budget) : Bool :=
  six.any (fun x => (orbit x).contains b)

def grid : List Budget :=
  [3,4,5,6,7].flatMap fun a => [3,4,5,6,7].flatMap fun b =>
  [3,4,5,6,7].flatMap fun c => [3,4,5,6,7].map fun d => (a,b,c,d)

def gridTest (x : Budget) : Bool :=
  if total x = 16 ∧ x ∉ orbit (3,3,3,7) ∧ x ∉ orbit (3,3,4,6) then admissible x else true

set_option maxRecDepth 10000 in
set_option maxHeartbeats 4000000 in
theorem grid_verified : grid.all gridTest = true := by decide

def minThree : Budget → Prop
  | (a,b,c,d) => 3 ≤ a ∧ 3 ≤ b ∧ 3 ≤ c ∧ 3 ≤ d

theorem budget_coverage (x : Budget) (hmin : minThree x) (hsum : total x = 16)
    (hx : x ∉ orbit (3,3,3,7)) (hy : x ∉ orbit (3,3,4,6)) :
    ∃ b ∈ six, x ∈ orbit b := by
  obtain ⟨a,b,c,d⟩ := x
  obtain ⟨ha,hb,hc,hd⟩ := hmin
  change a + b + c + d = 16 at hsum
  have small : ∀ n : Nat, 3 ≤ n → n ≤ 7 → n ∈ [3,4,5,6,7] := by
    intro n h1 h2
    simp only [List.mem_cons, List.not_mem_nil, or_false]
    omega
  have hg : (a,b,c,d) ∈ grid := by
    unfold grid
    apply List.mem_flatMap.mpr
    refine ⟨a,small a ha (by omega),List.mem_flatMap.mpr ?_⟩
    refine ⟨b,small b hb (by omega),List.mem_flatMap.mpr ?_⟩
    refine ⟨c,small c hc (by omega),List.mem_map.mpr ?_⟩
    exact ⟨d,small d hd (by omega),rfl⟩
  have hcheck := List.all_eq_true.mp grid_verified _ hg
  simp only [gridTest, show total (a,b,c,d) = 16 from hsum, hx, hy,
    and_self, true_and] at hcheck
  simpa [admissible, List.any_eq_true, List.contains_iff_mem] using hcheck

/-- External exhaustive 9×9 open-corner check: the quadrant cannot have 0 or 1 hole. -/
def CornerCertificate (p : List VTile) : Prop :=
  let (a,b,c,d) := quadrantHoles p
  2 ≤ a ∧ 2 ≤ b ∧ 2 ≤ c ∧ 2 ≤ d

/-- External closure of every A/B two-hole budget, including transposed patterns. -/
def TwoHoleCertificate (p : List VTile) : Prop :=
  let (a,b,c,d) := quadrantHoles p
  a ≠ 2 ∧ b ≠ 2 ∧ c ≠ 2 ∧ d ≠ 2

/-- The three external exclusions are hypotheses, not Lean axioms or proved links. -/
theorem packing384_six_cases (p : List VTile) (legal : Legal p) (size : p.length = 384)
    (corner : CornerCertificate p) (two : TwoHoleCertificate p)
    (ex3337 : quadrantHoles p ∉ orbit (3,3,3,7))
    (ex3346 : quadrantHoles p ∉ orbit (3,3,4,6)) :
    ∃ b ∈ six, quadrantHoles p ∈ orbit b := by
  apply budget_coverage _ _ _ ex3337 ex3346
  · rcases corner with ⟨ha,hb,hc,hd⟩
    rcases two with ⟨ha',hb',hc',hd'⟩
    dsimp [minThree, quadrantHoles]
    exact ⟨by omega, by omega, by omega, by omega⟩
  · have h := holes_plus_occupied p legal
    rw [size] at h
    exact (counts_sum (holes p)).trans (by omega)

#print packing384_six_cases
#print axioms checkLegal_correct
#print axioms grid_verified
#print axioms packing384_six_cases

end VPentomino44
