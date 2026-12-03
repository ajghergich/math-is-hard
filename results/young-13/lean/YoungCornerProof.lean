import YoungCornerStatement

namespace OMA.S_oeis_a363381

/-- The outer motion selects which of the inner signs contributes to each output. -/
private def composeMotion (outer inner : Motion) : Motion :=
  if outer.swap then
    ⟨!inner.swap, outer.negx.xor inner.negy, outer.negy.xor inner.negx⟩
  else
    ⟨inner.swap, outer.negx.xor inner.negx, outer.negy.xor inner.negy⟩

private def inverseMotion (m : Motion) : Motion :=
  if m.swap then ⟨true, m.negy, m.negx⟩ else m

private theorem move_compose (a b : Motion) (c : Cell) :
    (composeMotion a b).move c = a.move (b.move c) := by
  rcases a with ⟨s, x, y⟩
  rcases b with ⟨t, z, w⟩
  cases s <;> cases x <;> cases y <;> cases t <;> cases z <;> cases w <;>
    simp [composeMotion, Motion.move, Bool.xor]

private theorem move_inverse (a : Motion) (c : Cell) :
    (inverseMotion a).move (a.move c) = c := by
  rcases a with ⟨s, x, y⟩
  cases s <;> cases x <;> cases y <;> simp [inverseMotion, Motion.move]

private theorem move_add (a : Motion) (c d : Cell) :
    a.move (c + d) = a.move c + a.move d := by
  rcases a with ⟨s, x, y⟩
  rcases c with ⟨cr, cc⟩
  rcases d with ⟨dr, dc⟩
  cases s <;> cases x <;> cases y <;> simp [Motion.move, Prod.mk_add_mk, add_comm]

private structure Pose where
  motion : Motion
  shift : Cell

private def Pose.act (p : Pose) (c : Cell) : Cell := p.motion.move c + p.shift

private def Pose.push (p : Pose) (P : Finset Cell) : Finset Cell := copy P p.motion p.shift

private def Pose.identity : Pose := ⟨identityMotion, (0, 0)⟩

private def Pose.comp (g f : Pose) : Pose :=
  ⟨composeMotion g.motion f.motion, g.motion.move f.shift + g.shift⟩

private def Pose.inv (f : Pose) : Pose :=
  ⟨inverseMotion f.motion, -((inverseMotion f.motion).move f.shift)⟩

private theorem Pose.inverse_act (p : Pose) (c : Cell) : p.inv.act (p.act c) = c := by
  simp [Pose.act, Pose.inv, move_add, move_inverse]

private theorem Pose.act_injective (p : Pose) : Function.Injective p.act := by
  intro c d heq
  simpa only [p.inverse_act] using congrArg p.inv.act heq

private theorem Pose.comp_act (g f : Pose) (c : Cell) :
    (g.comp f).act c = g.act (f.act c) := by
  simp [Pose.act, Pose.comp, move_compose, move_add, add_assoc]

private theorem Pose.push_comp (g f : Pose) (P : Finset Cell) :
    (g.comp f).push P = g.push (f.push P) := by
  change P.image (g.comp f).act = (P.image f.act).image g.act
  rw [Finset.image_image]
  exact congrArg (fun a : Cell → Cell => P.image a) (funext (g.comp_act f))

private theorem Pose.push_inverse (f : Pose) (P : Finset Cell) :
    f.inv.push (f.push P) = P := by
  change (P.image f.act).image f.inv.act = P
  simp [Finset.image_image, Function.comp_def, Pose.inverse_act]

private theorem Pose.push_identity (P : Finset Cell) : Pose.identity.push P = P := by
  change P.image Pose.identity.act = P
  have hact : Pose.identity.act = id := by
    funext c
    change identityMotion.move c + (0 : Cell) = c
    simp [identityMotion, Motion.move]
  rw [hact, Finset.image_id]

theorem gridCongruenceEquivalence : GridCongruenceEquivalence := by
  constructor
  · intro P
    exact ⟨Pose.identity.motion, Pose.identity.shift, (Pose.push_identity P).symm⟩
  · rintro P _ ⟨m, v, rfl⟩
    let f : Pose := ⟨m, v⟩
    exact ⟨f.inv.motion, f.inv.shift, (f.push_inverse P).symm⟩
  · rintro P _ _ ⟨m, v, rfl⟩ ⟨m', v', rfl⟩
    let f : Pose := ⟨m, v⟩
    let g : Pose := ⟨m', v'⟩
    exact ⟨(g.comp f).motion, (g.comp f).shift, (g.push_comp f P).symm⟩

theorem cornerNormalization : CornerNormalization := by
  intro n hn P hP
  obtain ⟨hcard, _, m, v, inside, disjoint, cover⟩ := hP
  have hzero : (0, 0) ∈ board n :=
    Finset.mem_image.mpr ⟨(0, 0), Finset.mem_product.mpr
      ⟨Finset.mem_range.mpr hn, Finset.mem_range.mpr hn⟩, rfl⟩
  obtain ⟨j₀, hcorner⟩ := cover (0, 0) hzero
  let old (j : Fin n) : Pose := ⟨m j, v j⟩
  let Q := (old j₀).push P
  let newPose (j : Fin n) : Pose :=
    if j = j₀ then Pose.identity else (old j).comp (old j₀).inv
  have samePiece (j : Fin n) : (newPose j).push Q = (old j).push P := by
    by_cases hj : j = j₀
    · subst j
      simp [newPose, Pose.push_identity, Q]
    · simp [newPose, hj, Q, Pose.push_comp, Pose.push_inverse]
  have newCard : Q.card = n := by
    change (P.image (old j₀).act).card = n
    rw [Finset.card_image_of_injective _ (old j₀).act_injective, hcard]
  refine ⟨Q, ⟨m j₀, v j₀, rfl⟩, hcorner, newCard, inside j₀,
    fun j => (newPose j).motion, fun j => (newPose j).shift, j₀, ?_, ?_, ?_⟩
  · simp [newPose, Pose.identity]
  · intro j c hc
    have hmem : (newPose j).act c ∈ (newPose j).push Q := Finset.mem_image_of_mem _ hc
    rw [samePiece j] at hmem
    exact inside j hmem
  · intro j k c hc d hd heq
    change (newPose j).act c = (newPose k).act d at heq
    by_cases hjk : j = k
    · subst k
      exact ⟨rfl, (newPose j).act_injective heq⟩
    · have hj : (newPose j).act c ∈ (newPose j).push Q := Finset.mem_image_of_mem _ hc
      have hk : (newPose k).act d ∈ (newPose k).push Q := Finset.mem_image_of_mem _ hd
      rw [samePiece j] at hj
      rw [samePiece k] at hk
      have common := Finset.mem_inter.mpr ⟨heq ▸ hj, hk⟩
      change _ ∈ copy P (m j) (v j) ∩ copy P (m k) (v k) at common
      rw [disjoint j k hjk] at common
      exact False.elim (Finset.notMem_empty _ common)

private theorem in_rectangle {h w : ℕ} (c : Cell) :
    c ∈ gridRectangle h w ↔
      0 ≤ c.1 ∧ c.1 < (h : ℤ) ∧ 0 ≤ c.2 ∧ c.2 < (w : ℤ) := by
  obtain ⟨x, y⟩ := c
  constructor
  · intro hc
    obtain ⟨⟨i, j⟩, hij, heq⟩ := Finset.mem_image.mp hc
    obtain ⟨hi, hj⟩ := Finset.mem_product.mp hij
    obtain ⟨rfl, rfl⟩ := Prod.mk.inj heq
    have hi' := Finset.mem_range.mp hi
    have hj' := Finset.mem_range.mp hj
    dsimp only
    omega
  · rintro ⟨hx, hi, hy, hj⟩
    change 0 ≤ x at hx
    change 0 ≤ y at hy
    change x < (h : ℤ) at hi
    change y < (w : ℤ) at hj
    have hx' := Int.toNat_of_nonneg hx
    have hy' := Int.toNat_of_nonneg hy
    exact Finset.mem_image.mpr ⟨(x.toNat, y.toNat), Finset.mem_product.mpr
      ⟨Finset.mem_range.mpr (by omega), Finset.mem_range.mpr (by omega)⟩,
      Prod.ext hx' hy'⟩

theorem cornerBoxFits : CornerBoxFits := by
  intro n h w Q m v hbox hfits z hz
  obtain ⟨horigin, _, ⟨r, hr, hrow⟩, ⟨s, hs, hcol⟩⟩ := hbox
  obtain ⟨c, hc, rfl⟩ := Finset.mem_image.mp hz
  have bounds (d : Cell) (hd : d ∈ Q) :=
    (in_rectangle (h := n) (w := n) (m.move d + v)).mp
      (hfits (Finset.mem_image_of_mem _ hd))
  have originFits := bounds (0, 0) horigin
  have rowFits := bounds r hr
  have colFits := bounds s hs
  have inputBounds := (in_rectangle c).mp hc
  apply (in_rectangle (h := n) (w := n) _).mpr
  rcases m with ⟨sw, nx, ny⟩
  rcases v with ⟨vr, vc⟩
  cases sw <;> cases nx <;> cases ny <;>
    simp [Motion.move, Prod.mk_add_mk] at originFits rowFits colFits ⊢ <;> omega

#print axioms cornerBoxFits

#print axioms cornerNormalization

#print axioms gridCongruenceEquivalence

end OMA.S_oeis_a363381
