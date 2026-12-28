import Std

/-!
Finite rational identities and inequalities for the two-arm argument.
The discrete bound includes the first jump from the full initial value.
-/
namespace Ramp262

theorem sq (x : Rat) : 0 ≤ x*x := by
  rcases Rat.le_total (a := 0) (b := x) with h | h
  · exact Rat.mul_nonneg h h
  · have h₁ : 0 ≤ -x := by grind
    have := Rat.mul_nonneg h₁ h₁
    grind

theorem sqMono {x y : Rat} (hx : 0 ≤ x) (h : x ≤ y) : x*x ≤ y*y := by
  have := Rat.mul_nonneg (show 0 ≤ y-x by grind) (show 0 ≤ x+y by grind)
  grind

section Ramp

/-- RMP8. q=d*u^2.  A strict radial cut at i+1 satisfies (i+1)y^2=q. -/
theorem radialStep (i q x y : Rat) (hy : 0 ≤ y) (hxy : y ≤ x)
    (hi : i*x*x ≤ q) (hj : y = x ∨ (i+1)*y*y = q) :
    q*((x-y)*(x-y)) ≤ x*x*x*x - y*y*y*y := by
  by_cases he : y = x
  · subst y
    grind
  have hr := hj.resolve_left he
  have hx : 0 ≤ x := by grind
  have hp : 0 < x+y := by grind
  have h₁ := Rat.mul_le_mul_of_nonneg_right hi (sq y)
  have h₂ := congrArg (fun t => t*(x*x)) hr
  have h₄ : q*(x*x-y*y) ≤ x*x*(y*y) := by grind
  have h₅ := Rat.mul_le_mul_of_nonneg_right (sqMono hy hxy) (sq x)
  have h₆ := Rat.mul_nonneg (Rat.mul_nonneg (sq x) hx) hy
  have h₇ : q*(x-y) ≤ x*x*x := by
    apply Rat.le_of_mul_le_mul_left _ hp
    grind
  have h₈ := Rat.mul_le_mul_of_nonneg_right h₇ (show 0 ≤ x-y by grind)
  have h₉ := Rat.mul_le_mul_of_nonneg_right (sqMono hy hxy) (sq y)
  have h₁₀ := Rat.mul_le_mul_of_nonneg_right hxy (Rat.mul_nonneg (sq x) hy)
  grind

/-- The factor d-j is retained. This telescopes after summing over j. -/
theorem taperStep (i d q a x y : Rat) (hi : 0 ≤ i) (hid : i+1 ≤ d)
    (hq : 0 ≤ q) (hy : 0 ≤ y) (hxy : y ≤ x) (ha : x ≤ a)
    (hc : i*x*x ≤ q) (hn : y = x ∨ (i+1)*y*y = q) :
    q * (((d-i)*x-(d-i-1)*y)*((d-i)*x-(d-i-1)*y))
      ≤ 2*q*a*a + 2*d*d*(x*x*x*x-y*y*y*y) := by
  have h₁ := radialStep i q x y hy hxy hc hn
  have h₂ := Rat.mul_le_mul_of_nonneg_left h₁ (sq d)
  have h₃ := Rat.mul_le_mul_of_nonneg_left
    (sqMono (show 0 ≤ d-i-1 by grind) (show d-i-1 ≤ d by grind))
    (Rat.mul_nonneg hq (sq (x-y)))
  have h₄ := Rat.mul_le_mul_of_nonneg_left
    (sqMono (show 0 ≤ x by grind) ha) hq
  have h₅ := Rat.mul_nonneg hq (sq (x-(d-i-1)*(x-y)))
  grind

def jumpCost (f : Nat → Rat) (d q : Rat) (j : Nat) :=
  let x := f j
  let y := f (j+1)
  let z := (d-(j:Rat))*x-(d-(j:Rat)-1)*y
  q * (z*z)

def partSum (g : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n+1 => partSum g n + g n

/-- RMP8. No derivative hypothesis is needed, including at the radial cutoff. -/
theorem taperTotal (f : Nat → Rat) (d q : Rat) (n : Nat) (hq : 0 ≤ q)
    (hd : (n : Rat) ≤ d)
    (h : ∀ j < n, 0 ≤ f (j+1) ∧ f (j+1) ≤ f j ∧ f j ≤ f 0 ∧
      (j:Rat)*f j*f j ≤ q ∧
      (f (j+1) = f j ∨ ((j:Rat)+1)*f (j+1)*f (j+1) = q)) :
    partSum (jumpCost f d q) n ≤ 2*q*n*f 0*f 0 +
       2*d*d*(f 0*f 0*f 0*f 0-f n*f n*f n*f n) := by
  induction n with
  | zero => simp [partSum]; grind
  | succ n ih =>
    have hcast : (((n+1 : Nat)) : Rat) = (n : Rat)+1 := by
      rw [Rat.natCast_add]; rfl
    rw [hcast] at hd
    obtain ⟨hy, hxy, ha, hc, hn⟩ := h n (Nat.lt_succ_self n)
    have h₁ := taperStep n d q (f 0) (f n) (f (n+1))
      Rat.natCast_nonneg hd hq hy hxy ha hc hn
    have h₂ := ih (by grind) (fun j hj => h j (by omega))
    rw [partSum, hcast]
    simp only [jumpCost] at *
    grind

end Ramp

section Quaternion

structure Q where
  w : Rat
  x : Rat
  y : Rat
  z : Rat

def prod (a b : Q) : Q :=
  ⟨a.w*b.w-a.x*b.x-a.y*b.y-a.z*b.z,
   a.w*b.x+a.x*b.w+a.y*b.z-a.z*b.y,
   a.w*b.y+a.y*b.w+a.z*b.x-a.x*b.z,
   a.w*b.z+a.z*b.w+a.x*b.y-a.y*b.x⟩

def minus (a b : Q) : Q := ⟨a.w-b.w, a.x-b.x, a.y-b.y, a.z-b.z⟩
def dot (a b : Q) := a.w*b.w+a.x*b.x+a.y*b.y+a.z*b.z
def norm2 (a : Q) := dot a a
def bracket (a b : Q) := minus (prod a b) (prod b a)

/-- RMP11 from B^2 U - 2 B U A + U A^2 with the actual order of multiplication. -/
theorem realSecond (a b u : Q) (ha : a.w = 0) (hb : b.w = 0) :
    (prod (prod b b) u).w - 2*(prod (prod b u) a).w + (prod u (prod a a)).w =
      -(norm2 (minus b a))*u.w + (prod (bracket (minus b a) a) u).w := by
  simp only [bracket, minus, norm2, dot, prod, ha, hb]
  grind

theorem bracketLength (a b : Q) (ha : a.w = 0) (hb : b.w = 0) :
    (bracket b a).w = 0 ∧
    norm2 (bracket b a) = 4*(norm2 a*norm2 b - dot a b*dot a b) := by
  simp only [bracket, minus, norm2, dot, prod, ha, hb]
  grind

theorem realBound (n a p r : Rat)
    (hp : a ≤ p) :
    n*n+2*a*n*(r+n) ≤ (2+2*p)*n*n + a*a*(r*r) := by
  have := sq (n-a*r)
  have := Rat.mul_le_mul_of_nonneg_right hp (sq n)
  grind

end Quaternion
section Finite
variable {I : Type}

def total (l : List I) (f : I → Rat) := (l.map f).sum

theorem totalCons (i : I) (l : List I) (f : I → Rat) :
    total (i :: l) f = f i + total l f := by simp [total]

theorem totalScale (l : List I) (f : I → Rat) (r : Rat) :
    total l (fun i => r*f i) = r*total l f := by
  induction l with
  | nil => simp [total]
  | cons i l ih => rw [totalCons,totalCons,ih]; grind

theorem totalMono (l : List I) (f g : I → Rat) (h : ∀ i ∈ l, f i ≤ g i) :
    total l f ≤ total l g := by
  induction l with
  | nil => simp [total]
  | cons i l ih =>
    rw [totalCons,totalCons]
    have h₁ := h i (by simp)
    have h₂ := ih (fun j hj => h j (by simp [hj]))
    grind

/-- The projected phased form is a real inner product in the two coordinates. -/
def phaseTerm (u v r s c t : Rat) := u*(r*c-s*t)+v*(r*t+s*c)

theorem phaseSquare (u v r s c t a b : Rat) (h : c*c+t*t=1) :
    2*a*b*phaseTerm u v r s c t ≤
    a*a*(u*u+v*v)+b*b*(r*r+s*s) := by
  have h₁ := sq (a*u-b*(r*c-s*t))
  have h₂ := sq (a*v-b*(r*t+s*c))
  have h₃ := congrArg (fun z => b*b*(r*r+s*s)*z) h
  unfold phaseTerm
  grind

theorem phaseSum (l : List I) (w u v r s c t : I → Rat) (a b : Rat)
    (h : ∀ i ∈ l, 0 ≤ w i ∧ c i*c i + t i*t i = 1) :
    2*a*b*total l (fun i => w i*phaseTerm (u i) (v i) (r i) (s i) (c i) (t i)) ≤
       a*a*total l (fun i => w i*(u i*u i + v i*v i)) +
       b*b*total l (fun i => w i*(r i*r i + s i*s i)) := by
  induction l with
  | nil => simp [total]; grind
  | cons i l ih =>
    simp only [totalCons]
    have h₁ := ih (fun j hj => h j (by simp [hj]))
    obtain ⟨hw, hp⟩ := h i (by simp)
    have h₂ := Rat.mul_le_mul_of_nonneg_left
      (phaseSquare (u i) (v i) (r i) (s i) (c i) (t i) a b hp) hw
    grind

/-- RMP4 on a discrete frequency set for any fixed real projection. -/
theorem phaseBound (l : List I) (w u v r s c t : I → Rat)
    (h : ∀ i ∈ l, 0 ≤ w i ∧ c i*c i + t i*t i = 1)
    (he : 0 < total l (fun i => w i*(r i*r i + s i*s i))) :
    let z := total l (fun i => w i*phaseTerm (u i) (v i) (r i) (s i) (c i) (t i))
    z*z ≤ total l (fun i => w i*(u i*u i + v i*v i)) *
          total l (fun i => w i*(r i*r i + s i*s i)) := by
  let z := total l (fun i => w i*phaseTerm (u i) (v i) (r i) (s i) (c i) (t i))
  let e := total l (fun i => w i*(r i*r i + s i*s i))
  have h₁ := phaseSum l w u v r s c t e z h
  apply Rat.le_of_mul_le_mul_left _ he
  grind

/-- The hidden table on one visible record, with nonzero second marginal mass. -/
theorem marginal (l : List I) (p q : I → Rat) (a b : Rat)
    (ha : 0 ≤ a) (hb : 0 < b)
    (hp : total l (fun i => p i * p i) = a*a)
    (hq : total l (fun i => q i * q i) = b*b) :
    total l (fun i => p i*q i) ≤ a*b := by
  have hzero : ∀ z : Rat, z-0=z := by intro z; grind
  have h := phaseSum l (fun _ => 1) p (fun _ => 0) q (fun _ => 0)
    (fun _ => 1) (fun _ => 0) b a (by intro i _; grind)
  simp only [phaseTerm, Rat.mul_one, Rat.mul_zero, Rat.add_zero,
    hzero, Rat.one_mul, hp, hq] at h
  by_cases hz : a = 0
  · have h₁ := phaseBound l (fun _ => 1) p (fun _ => 0) q (fun _ => 0)
      (fun _ => 1) (fun _ => 0) (by intro i _; grind)
      (by simp only [Rat.add_zero, Rat.zero_mul, Rat.one_mul, hq]
          exact Rat.mul_pos hb hb)
    simp only [phaseTerm, Rat.mul_one, Rat.mul_zero, Rat.zero_mul, Rat.add_zero,
      hzero, Rat.one_mul, hp, hq, hz] at h₁
    have h₂ := sq (total l (fun i => p i*q i))
    have h₃ : total l (fun i => p i*q i) * total l (fun i => p i*q i) = 0 := by grind
    have hz₀ := (Rat.mul_eq_zero.mp h₃).elim id id
    rw [hz, hz₀, Rat.zero_mul]
    grind
  · have hh := Rat.mul_pos (show 0 < a by grind) hb
    apply Rat.le_of_mul_le_mul_left _ hh
    grind

/-- RMP18. One lower estimate on the retained hidden records survives marginalization. -/
theorem midpointAffinity {J : Type} (obs : List I) (hid : List J)
    (p q m : I → J → Rat) (a b : I → Rat) (r : Rat)
    (h : ∀ i ∈ obs, 0 ≤ a i ∧ 0 < b i ∧
      total hid (fun j => p i j*p i j) = a i*a i ∧
      total hid (fun j => q i j*q i j) = b i*b i ∧
      ∀ j ∈ hid, r*m i j ≤ p i j*q i j) :
    r*total obs (fun i => total hid (m i)) ≤ total obs (fun i => a i*b i) := by
  rw [← totalScale]
  apply totalMono
  intro i hi
  obtain ⟨ha,hb,hp,hq,hr⟩ := h i hi
  have h₁ := totalMono hid _ _ hr
  rw [totalScale] at h₁
  exact Rat.le_trans h₁ (marginal hid (p i) (q i) (a i) (b i) ha hb hp hq)

/-- RMP20. A and B are the defect weights assigned to each endpoint.
Their two capacities a,b pay an edge only once. -/
theorem hiddenSum (l : List I) (A B p q : I → Rat) (a b s t : Rat)
    (h : ∀ i ∈ l, 0 ≤ A i ∧ A i ≤ a ∧ 0 ≤ B i ∧ B i ≤ b) :
    2*s*t*total l (fun i => (A i+B i)*p i*q i) ≤
      s*s*total l (fun i => A i*p i*p i+B i*q i*q i) +
      t*t*(a*total l (fun i => q i*q i)+b*total l (fun i => p i*p i)) := by
  induction l with
  | nil => simp [total]; grind
  | cons i l ih =>
    simp only [totalCons]
    have h₁ := ih (fun j hj => h j (by simp [hj]))
    obtain ⟨hA,hAa,hB,hBb⟩ := h i (by simp)
    have h₂ := Rat.mul_nonneg hA (sq (s*p i-t*q i))
    have h₃ := Rat.mul_nonneg hB (sq (s*q i-t*p i))
    have h₄ := Rat.mul_le_mul_of_nonneg_right hAa (sq (t*q i))
    have h₅ := Rat.mul_le_mul_of_nonneg_right hBb (sq (t*p i))
    grind

theorem hiddenCost (l : List I) (A B p q : I → Rat) (a b : Rat)
    (he : 0 < a+b) (hp : total l (fun i => p i*p i) = 1)
    (hq : total l (fun i => q i*q i) = 1)
    (h : ∀ i ∈ l, 0 ≤ A i ∧ A i ≤ a ∧ 0 ≤ B i ∧ B i ≤ b) :
    let z := total l (fun i => (A i+B i)*p i*q i)
    z*z ≤ (a+b)*total l (fun i => A i*p i*p i+B i*q i*q i) := by
  let z := total l (fun i => (A i+B i)*p i*q i)
  have h₁ := hiddenSum l A B p q a b (a+b) z h
  rw [hp,hq] at h₁
  apply Rat.le_of_mul_le_mul_left _ he
  grind

/-- RMP25. h=exp(-chi), z is the defect mass before dividing by h.
When the two visible charges are small, at least half the beta-weight remains. -/
theorem retainedCost (e h z f β : Rat)
    (he : 0 < e) (hh : 0 < h) (hb : 0 ≤ β)
    (hz : z*z ≤ e*f) (hf : 4*f ≤ h*h*e) :
    h*e*(2+β) ≤ 2*(h*e+β*(h*e-z)) := by
  have h₁ := Rat.mul_le_mul_of_nonneg_right hf (show 0 ≤ e by grind)
  have h₂ : 2*z ≤ h*e := by
    by_cases hl : 2*z ≤ h*e
    · exact hl
    · have := Rat.mul_pos hh he
      have := Rat.mul_pos (show 0 < 2*z-h*e by grind)
        (show 0 < 2*z+h*e by grind)
      grind
  have h₃ := Rat.mul_le_mul_of_nonneg_right h₂ hb
  grind

/-- RMP26. Markov's cost for a source report evaluated under a different affinity. -/
theorem reportMass (l : List I) (p q F : I → Rat) (t : Rat)
    (ht : 0 < t) (hq : total l (fun i => q i*q i) = 1)
    (hf : ∀ i ∈ l, 0 ≤ F i) :
    let z := total l (fun i => (if F i ≥ t then p i else 0)*q i)
    t*(z*z) ≤ total l (fun i => F i*(p i*p i)) := by
  let f (i : I) := if F i ≥ t then p i else 0
  have hzero : ∀ z : Rat, z-0=z := by intro z; grind
  have h₁ := phaseBound l (fun _ => 1) f (fun _ => 0) q (fun _ => 0)
    (fun _ => 1) (fun _ => 0) (by intro i _; grind)
    (by simp only [Rat.add_zero,Rat.zero_mul,Rat.one_mul,hq]; grind)
  simp only [phaseTerm,Rat.mul_one,Rat.mul_zero,Rat.add_zero,hzero,Rat.one_mul,hq] at h₁
  have h₂ := Rat.mul_le_mul_of_nonneg_left h₁ (show 0 ≤ t by grind)
  have h₃ := totalMono l (fun i => t*(f i*f i)) (fun i => F i*(p i*p i)) (by
    intro i hi
    unfold f
    split
    · apply Rat.mul_le_mul_of_nonneg_right _ (sq _)
      assumption
    · have := Rat.mul_nonneg (hf i hi) (sq (p i))
      grind)
  rw [totalScale] at h₃
  exact Rat.le_trans h₂ h₃

/-- One side of the centered comparison of two visible densities.
A single signed coefficient t is used so both sides can be combined. -/
theorem centeredEstimate (l : List I) (p q f : I → Rat) (u h t : Rat) :
    4*t*(u*total l (fun i => p i*q i) - total l (fun i => f i*p i*q i) -
      h*(u*total l (fun i => p i*p i) - total l (fun i => f i*p i*p i))) ≤
      t*t*total l (fun i => (u-f i)*(u-f i)*p i*p i) +
      4*(total l (fun i => q i*q i) - 2*h*total l (fun i => p i*q i) +
         h*h*total l (fun i => p i*p i)) := by
  induction l with
  | nil => simp [total]; grind
  | cons i l ih =>
    simp only [totalCons]
    have := sq (t*(u-f i)*p i-2*(q i-h*p i))
    grind

/-- RMP27. u-v is the mean separation after weighting by the covariance majorant. -/
theorem matrixAffinity (l : List I) (p q f : I → Rat) (u v : Rat)
    (hp : total l (fun i => p i*p i) = 1)
    (hq : total l (fun i => q i*q i) = 1)
    (hu : total l (fun i => f i*p i*p i) = u)
    (hv : total l (fun i => f i*q i*q i) = v)
    (sp : total l (fun i => (u-f i)*(u-f i)*p i*p i) ≤ u-v)
    (sq' : total l (fun i => (v-f i)*(v-f i)*q i*q i) ≤ u-v) :
    let h := total l (fun i => p i*q i)
    (4+(u-v))*h*h ≤ 4 := by
  let h := total l (fun i => p i*q i)
  have h₁ := centeredEstimate l p q f u h h
  have h₂ := centeredEstimate l q p f v h (-h)
  have h₃ := Rat.mul_le_mul_of_nonneg_left sp (sq h)
  have h₄ := Rat.mul_le_mul_of_nonneg_left sq' (sq h)
  have h₅ : (fun i => q i*p i) = (fun i => p i*q i) := by funext i; grind
  have h₆ : (fun i => f i*q i*p i) = (fun i => f i*p i*q i) := by funext i; grind
  rw [h₅,h₆] at h₂
  rw [hp,hq,hu] at h₁
  rw [hp,hq,hv] at h₂
  clear h₅ h₆ hp hq hu hv sp sq'
  grind

/-- RMP32. Visible face loss and residual stress force one of two deviations. -/
theorem stressAlternative (m j k x y r e v : Rat)
    (hm : e-v ≤ 2*m) (hr : r = m-j-k) (hd : 8*(x+y) ≤ e) :
    e < 4*v ∨ e ≤ 8*r ∨ e < 16*(j-x) ∨ e < 16*(k-y) := by grind

/-- RMP33. A nonnegative radial loss has the same upper budget under
the geometric mean as under each endpoint. -/
theorem radialBudget (l : List I) (p q z : I → Rat) (d : Rat)
    (hz : ∀ i ∈ l, 0 ≤ z i)
    (hp : total l (fun i => z i*p i*p i) ≤ d)
    (hq : total l (fun i => z i*q i*q i) ≤ d) :
    total l (fun i => z i*p i*q i) ≤ d := by
  have h : 2*total l (fun i => z i*p i*q i) ≤
      total l (fun i => z i*p i*p i) + total l (fun i => z i*q i*q i) := by
    clear hp hq
    induction l with
    | nil => simp [total]; grind
    | cons i l ih =>
      simp only [totalCons]
      have := ih (fun j hj => hz j (by simp [hj]))
      have := Rat.mul_nonneg (hz i (by simp)) (sq (p i-q i))
      grind
  grind

/-- RMP34. The two bounds share one affinity. a may have either sign. -/
theorem mixedMatrix (h k a c x y : Rat) (h₀ : 0 ≤ h) (h₁ : h ≤ 1)
    (hk : 0 ≤ k) (hy : 0 ≤ y) (hc : c ≤ k+a)
    (hm : h*h*k ≤ x) (hs : h*a ≤ k+y) :
    c*h*h*h ≤ 2*x+y := by
  have h₂ := Rat.mul_le_mul_of_nonneg_right hc (Rat.mul_nonneg (sq h) h₀)
  have h₃ := Rat.mul_le_mul_of_nonneg_right hs (sq h)
  have h₄ := Rat.mul_le_mul_of_nonneg_right h₁ (Rat.mul_nonneg (sq h) hk)
  have h₅ := Rat.mul_le_mul_of_nonneg_right (sqMono h₀ h₁) hy
  grind

end Finite
end Ramp262

#print axioms Ramp262.sq
#print axioms Ramp262.sqMono
#print axioms Ramp262.radialStep
#print axioms Ramp262.taperStep
#print axioms Ramp262.taperTotal
#print axioms Ramp262.realSecond
#print axioms Ramp262.bracketLength
#print axioms Ramp262.realBound
#print axioms Ramp262.totalCons
#print axioms Ramp262.totalScale
#print axioms Ramp262.totalMono
#print axioms Ramp262.phaseSquare
#print axioms Ramp262.phaseSum
#print axioms Ramp262.phaseBound
#print axioms Ramp262.marginal
#print axioms Ramp262.midpointAffinity
#print axioms Ramp262.hiddenSum
#print axioms Ramp262.hiddenCost
#print axioms Ramp262.retainedCost
#print axioms Ramp262.reportMass
#print axioms Ramp262.centeredEstimate
#print axioms Ramp262.matrixAffinity
#print axioms Ramp262.stressAlternative
#print axioms Ramp262.radialBudget
#print axioms Ramp262.mixedMatrix
