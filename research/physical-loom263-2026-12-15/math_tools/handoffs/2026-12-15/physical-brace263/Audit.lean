import Std

/-! Finite rational certificates used in BRC. The analytic inputs are in README.md. -/
namespace Brace263

theorem square (x : Rat) : 0 ≤ x*x := by
  rcases Rat.le_total (a := 0) (b := x) with h | h
  · exact Rat.mul_nonneg h h
  · have := Rat.mul_nonneg (show 0 ≤ -x by grind) (show 0 ≤ -x by grind)
    grind

theorem squareMono {x y : Rat} (hx : 0 ≤ x) (h : x ≤ y) : x*x ≤ y*y := by
  have := Rat.mul_nonneg (show 0 ≤ y-x by grind) (show 0 ≤ y+x by grind)
  grind

section Sum
variable {I J : Type}

def mass (l : List I) (p : I → Rat) := (l.map p).sum

theorem headMass (l : List I) (p : I → Rat) (i : I) :
    mass (i::l) p = p i + mass l p := by simp [mass]

theorem sumBound (l : List I) (p q : I → Rat) (z : Rat) :
    2*z*mass l (fun i => p i*q i) ≤
         mass l (fun i => p i*p i)+z*z*mass l (fun i => q i*q i) := by
  induction l with
  | nil => simp [mass]; grind
  | cons i l ih =>
    simp only [headMass]
    have := square (p i-z*q i)
    grind

/-- Cauchy with a normalized endpoint. -/
theorem unitBound (l : List I) (p q : I → Rat)
    (hq : mass l (fun i => q i*q i) = 1) :
    let t := mass l (fun i => p i*q i)
    t*t ≤ mass l (fun i => p i*p i) := by
  have h := sumBound l p q (mass l (fun i => p i*q i))
  rw [hq] at h
  clear hq
  grind

theorem centeredMass (l : List I) (p q f : I → Rat) (h : Rat)
    (hp : mass l (fun i => p i*p i) = 1)
    (hq : mass l (fun i => q i*q i) = 1)
    (hh : mass l (fun i => p i*q i) = h)
    (hf : mass l (fun i => f i*p i*p i) = 0)
    (hs : mass l (fun i => f i*f i*p i*p i) ≤ 1) :
    let t := mass l (fun i => f i*p i*q i)
    t*t ≤ 1-h*h := by
  have ha : ∀ z : Rat,
      2*z*(mass l (fun i => f i*p i*q i)-h*mass l (fun i => f i*p i*p i)) ≤
       z*z*mass l (fun i => f i*f i*p i*p i)+
       mass l (fun i => q i*q i)-2*h*mass l (fun i => p i*q i)+
       h*h*mass l (fun i => p i*p i) := by
    clear hp hq hh hf hs
    intro z
    induction l with
    | nil => simp [mass]; grind
    | cons i l ih =>
      simp only [headMass]
      have := square (z*f i*p i-(q i-h*p i))
      grind
  let t := mass l (fun i => f i*p i*q i)
  have h₁ := ha t
  have h₂ := Rat.mul_le_mul_of_nonneg_left hs (square t)
  rw [hf,hp,hq,hh] at h₁
  clear hp hq hh hf hs ha
  unfold t at h₁ h₂
  grind

/-- Finite mixed moments can be estimated jointly even for dependent flags. -/
def word (x : I → J → Rat) (l : List I) (j : J) := (l.map (fun i => x i j)).prod

theorem wordCons (x : I → J → Rat) (l : List I) (i : I) (j : J) :
    word x (i::l) j = x i j*word x l j := by simp [word]

theorem massSplit (s : List J) (p x y : J → Rat) (v : Rat) :
    mass s (fun j => p j*((1+v*x j)*y j)) =
    mass s (fun j => p j*y j)+v*mass s (fun j => (p j*x j)*y j) := by
  induction s with
  | nil => simp [mass]; grind
  | cons j s ih =>
    simp only [headMass]
    grind

theorem sparseExpand (s : List J) (p : J → Rat) (x : I → J → Rat)
    (l : List I) (v : I → Rat) (c r : Rat) (hv : ∀ i, 0 ≤ v i)
    (hall : ∀ u : List I, u.Sublist l →
      mass s (fun j => p j*word x u j) ≤ c*r^u.length) :
    mass s (fun j => p j*word (fun i t => 1+v i*x i t) l j) ≤
      c*(l.map (fun i => 1+v i*r)).prod := by
  induction l generalizing p c with
  | nil =>
    have h := hall [] (.slnil)
    simpa [word] using h
  | cons i l ih =>
    have h₁ := ih p c (fun u hu => hall u (.cons i hu))
    have h₂ : ∀ u : List I, u.Sublist l →
        mass s (fun j => (p j*x i j)*word x u j) ≤ (c*r)*r^u.length := by
      intro u hu
      have hh := hall (i::u) (.cons_cons i hu)
      have hr : r^(u.length+1) = r^u.length*r := by rw [Rat.pow_succ]
      simp only [wordCons,List.length_cons,hr] at hh
      have he : (fun j => p j*(x i j*word x u j)) =
          (fun j => (p j*x i j)*word x u j) := by funext j; grind
      rw [he] at hh
      grind
    have h₃ := Rat.mul_le_mul_of_nonneg_left (ih (fun j => p j*x i j) (c*r) h₂) (hv i)
    simp only [List.map_cons,List.prod_cons,wordCons]
    rw [massSplit]
    grind

end Sum

/-- BRC4 through BRC7. s controls the radial vector norm. -/
theorem vectorBound (h p q s e : Rat)
    (h₀ : 0 ≤ h) (h₁ : h ≤ 1) (hq : 0 ≤ q) (he : 0 ≤ e)
    (hp : h*h*p*p ≤ 4) (ht : h*q ≤ 2+s) (hs : 2*s*s ≤ 2*p*p+e) :
    h*h*h*h*(p*p+q*q) ≤ 20+e := by
  have h₂ := squareMono h₀ h₁
  have h₃ := Rat.mul_le_mul_of_nonneg_left hp (square h)
  have h₄ := squareMono (Rat.mul_nonneg h₀ hq) ht
  have h₅ := square (s-2)
  have h₆ : h*h*q*q ≤ 8+2*p*p+e := by grind
  have h₇ := Rat.mul_le_mul_of_nonneg_left h₆ (square h)
  have h₈ := Rat.mul_le_mul_of_nonneg_right h₂ he
  grind

theorem gradientThreshold (a e h c : Rat)
    (ha : 0 ≤ a) (hh : 0 ≤ h) (h₁ : a*e ≤ c) (h₂ : 1 ≤ h*e) :
    a ≤ c*h := by
  have := Rat.mul_le_mul_of_nonneg_left h₂ ha
  have := Rat.mul_le_mul_of_nonneg_right h₁ hh
  grind

theorem imaginaryThreshold (b r g y c : Rat) (hb : 0 ≤ b)
    (h₀ : r ≤ g) (h₁ : g ≤ 2*y) (h₂ : b*y ≤ c) :
    b*r ≤ 2*c := by
  have := Rat.mul_le_mul_of_nonneg_left (show r ≤ 2*y by grind) hb
  grind

/-- The endpoint exceptional mass need only be paid before the two heat projections. -/
theorem masking (x y f p q : Rat) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hx : x*x ≤ f*f*p*p) (hy : y*y ≤ f*f*q*q) :
    x*y ≤ f*f*p*q := by
  have h := Rat.mul_le_mul_of_nonneg_right hx (square y)
  have h' := Rat.mul_le_mul_of_nonneg_left hy (Rat.mul_nonneg (square f) (square p))
  have h'' := Rat.mul_nonneg (square f) (Rat.mul_nonneg hp hq)
  by_cases hn : x*y ≤ f*f*p*q
  · exact hn
  have := Rat.mul_pos (show 0 < x*y-f*f*p*q by grind)
                      (show 0 < x*y+f*f*p*q by grind)
  grind

/-- P11 evaluated at the force and the two horizontal staples of one actual link. -/
theorem starPrice (r b t f l cost : Rat)
    (hr : 0 ≤ r) (he : r = b+t+f) (hb : b ≤ 2)
    (hf : 200*f ≤ 1) (ht : 200*t ≤ 1) (hl : b*b ≤ 2*l)
    (hw : 11210-1000*r-326*r*r+191*l ≤ 1000*cost) :
    81 < 10*cost := by
  have h₀ := square b
  by_cases h : 10*r ≤ 19
  · have h₁ := Rat.mul_nonneg (show 0 ≤ 19-10*r by grind)
        (show 0 ≤ 19+10*r by grind)
    grind
  · have h₁ := Rat.mul_nonneg (show 0 ≤ 201-100*r by grind)
        (show 0 ≤ 201+100*r by grind)
    have h₂ := Rat.mul_nonneg (show 0 ≤ 100*b-189 by grind)
        (show 0 ≤ 100*b+189 by grind)
    grind

theorem starIncompatibility (u v : Rat) (hu : 1 < 200*u) (hv : 1 < 200*v) :
    8 < 1000*(u+v) := by grind

/-- Application of P5 twice followed by Jensen over the endpoints. -/
theorem pairedCurve (p q : Rat) : (p+q)*(p+q) ≤ 2*(p*p+q*q) := by
  have := square (p-q)
  grind

theorem dominoPrice (q c : Rat) (hq : 999 ≤ 1000*q)
    (hb : 60000*q+12*(1558*q+230*q*q) ≤ 10000*c) :
    8137 < 1000*c := by
  have := Rat.mul_nonneg (show 0 ≤ 1000*q-999 by grind)
    (show 0 ≤ 1000*q+999 by grind)
  grind

theorem sevenPrice (q c : Rat) (hq : 999 ≤ 1000*q)
    (hb : 91*q ≤ 11*c) : 826 < 100*c := by grind

theorem flagCharge (p q h : Rat)
    (hb : 1 ≤ p+q) (hh : 0 ≤ h) : h ≤ h*p+h*q := by
  have := Rat.mul_le_mul_of_nonneg_left hb hh
  grind

theorem visibleCauchy (p q a b : Rat)
    (ht : 1 ≤ a*b) :
    2*p*q ≤ p*p*a*a+q*q*b*b := by
  have hs := square (p*a-q*b)
  have hp := square (p*a)
  have hq := square (q*b)
  by_cases h : 0 ≤ p*q
  · have := Rat.mul_le_mul_of_nonneg_left ht h
    grind
  · grind


section Projection
variable {I : Type}

/-- Expansion of the residual after subtracting two orthogonal components. -/
theorem residual (l : List I) (w d m : I → Rat) (s t : Rat) :
    0 ≤ mass l (fun i => w i*w i)
      -2*s*mass l (fun i => w i*d i)-2*t*mass l (fun i => w i*m i)
      +s*s*mass l (fun i => d i*d i)+t*t*mass l (fun i => m i*m i)
      +2*s*t*mass l (fun i => d i*m i) := by
  induction l with
  | nil => simp [mass]; grind
  | cons i l ih =>
    have := square (w i-s*d i-t*m i)
    simp only [headMass]
    grind

/-- In BRC23, d is the unit chord and m the midpoint. -/
theorem chordProjection (l : List I) (w d m : I → Rat) (s t : Rat)
    (hw : mass l (fun i => w i*w i) = 1)
    (hd : mass l (fun i => d i*d i) = 1)
    (hm : mass l (fun i => m i*m i) ≤ 1)
    (hp : mass l (fun i => d i*m i) = 0)
    (hs : mass l (fun i => w i*d i) = s)
    (ht : mass l (fun i => w i*m i) = t) :
    t*t ≤ 1-s*s := by
  have h := residual l w d m s t
  rw [hs,ht,hp,hw,hd] at h
  have h₁ := Rat.mul_le_mul_of_nonneg_left hm (square t)
  clear hw hd hm hp hs ht
  grind

/-- The radial contribution is controlled in the norm of the orthogonal complement. -/
theorem lossFromProjection (t s r : Rat) (hr : 0 ≤ r)
    (ht : t*t ≤ 1-s*s) (hs : 1-s*s ≤ r*r) : 1-r ≤ 1-t := by
  by_cases h : t ≤ r
  · grind
  · have := Rat.mul_pos (show 0 < t-r by grind) (show 0 < t+r by grind)
    grind

theorem componentBudget (h e : Rat) (he : 81 ≥ 10*e)
    (hh : 128*h ≥ 127) (hn : 10*h ≤ e) : False := by grind

theorem singletonBudget (t r : Rat) (ht : 1 < 200*t)
    (hr : 4000*r ≤ 1) (hh : t ≤ 4*r) : False := by grind

theorem pointSum (a b p q : Rat) (h : q ≤ a+b) (hp : 0 ≤ p) :
    p*q ≤ p*a+p*b := by
  have := Rat.mul_le_mul_of_nonneg_left h hp
  grind

theorem edgePower (u v x : Rat)
    (hx : 0 ≤ x) (h : x ≤ u+v) :
    x*x ≤ 2*u*u+2*v*v := by
  have := squareMono hx h
  have := square (u-v)
  grind

theorem fourSpeeds (a b c d : Rat) :
    (a+b+c+d)*(a+b+c+d) ≤ 4*(a*a+b*b+c*c+d*d) := by
  have := square (a-b)
  have := square (a-c)
  have := square (a-d)
  have := square (b-c)
  have := square (b-d)
  have := square (c-d)
  grind

/-- BRC24. Each moving edge occurs in six faces. -/
theorem flowBudget (b a d : Rat) (hb : 1 ≤ b) (hd : 0 ≤ d) (h : d ≤ 10*a) :
    (6*5*b+3)*d ≤ 330*b*a := by
  have := Rat.mul_le_mul_of_nonneg_right hb hd
  have := Rat.mul_le_mul_of_nonneg_left h (show 0 ≤ b by grind)
  grind

theorem tiltedCost (k t b a e : Rat) (hk : 5280*k*k*t ≤ 1)
    (ht : 0 ≤ t) (hb : 0 ≤ b) (ha : 0 ≤ a) (he : 2*e ≤ t*b) :
    2640*k*k*t*t*b*a+e*a ≤ t*b*a := by
  have := Rat.mul_le_mul_of_nonneg_right he ha
  have := Rat.mul_le_mul_of_nonneg_right hk
    (Rat.mul_nonneg ht (Rat.mul_nonneg hb ha))
  grind

/-- BRC26. Cauchy for the upper hidden-affinity moment with equal budgets. -/
theorem hiddenUpper (l : List I) (p q : I → Rat) (B : Rat)
    (hp : mass l (fun i => p i*p i) ≤ B)
    (hq : mass l (fun i => q i*q i) ≤ B) :
    mass l (fun i => p i*q i) ≤ B := by
  have := sumBound l p q 1
  grind

theorem tailCut (m c w b : Rat) (hc : 0 < c) (h₁ : c*m ≤ w) (h₂ : w ≤ b*c) :
    m ≤ b := by
  apply Rat.le_of_mul_le_mul_left _ hc
  grind

/-- BRC28 after taking logs of the exponential Markov estimate. -/
theorem thresholdTest (d c r : Rat) (hc : d ≤ c) (hr : 2*r ≤ d) :
    2*d+2*r-4*c ≤ -d := by grind

end Projection

/-- BRC37. Squared one-axis resolvent reduction. -/
theorem resolventBound (a b : Rat) (ha : 0 ≤ a) (hb : a ≤ b) :
    4*a*a ≤ b*b*(b+4) := by
  have := squareMono ha hb
  have := Rat.mul_nonneg (square b) (show 0 ≤ b by grind)
  grind

/-- Centered Hellinger bound in BRC38. -/
theorem shiftTest (h delta v s : Rat)
    (hs : 0 ≤ h*delta) (hd : h*delta ≤ 2*s)
    (hv : s*s ≤ (1-h*h)*v) :
    h*h*(delta*delta+4*v) ≤ 4*v := by
  have := squareMono hs hd
  grind

/-- BRC40. Subtraction of the same cutoff on all four edges. -/
theorem angularCurl (a b c d w x y z k : Rat) (h : a+b-c-d = 0) :
    a*w+b*x-c*y-d*z =
         a*(w-k)+b*(x-k)-c*(y-k)-d*(z-k) := by
  have hk := congrArg (fun q : Rat => q*k) h
  grind

/-- If θ⁴ ≥ u⁴ R/s, the ring cost θ²/s² is covered by θ¹⁰/(u⁸ R²). -/
theorem tenthMoment (t u r s : Rat)
    (h₀ : 0 ≤ u^4*r) (h : u^4*r ≤ t^4*s) :
    t^2*u^8*r^2 ≤ t^10*s^2 := by
  have h₁ := squareMono h₀ h
  have h₂ := Rat.mul_le_mul_of_nonneg_left h₁ (square t)
  grind

/-- The inner dyadic sum of t²/s², in terms of its first term. -/
def dyadic : Nat → Rat
  | 0 => 0
  | n+1 => 1 + dyadic n / 4

theorem dyadicBound (n : Nat) : 3*dyadic n ≤ 4 := by
  induction n with
  | zero => simp [dyadic]; grind
  | succ n ih =>
    rw [dyadic]
    grind

/-- BRC51–52. In the transported sum a commutator costs at most 2xd. -/
theorem faceBound (v a b x d : Rat)
    (h₀ : 0 ≤ v) (h : v ≤ a+2*x*d) (hb : 0 ≤ b) :
    v*v+x*x*b ≤ 2*a*a+8*x*x*(d*d+b) := by
  have := squareMono h₀ h
  have := square (a-2*x*d)
  have := Rat.mul_nonneg (square x) hb
  grind

/-- BRC53. Balance of the annular strip term and the outer curl term,
    in scaled variables R³ ≈ β. -/
theorem balance (d l e b r : Rat) (hl : 0 ≤ l)
    (hd : d ≤ l*b) (he : r^3*e ≤ b) :
    d+r^2*(l*r*e) ≤ 2*l*b := by
  have := Rat.mul_le_mul_of_nonneg_left he hl
  grind

/-- BRC54–55. Remaining mass forces a quadratic displacement scale. -/
theorem quadraticThreshold (a e g c : Rat) (ha : 0 ≤ a) (he : 0 ≤ e)
    (hg : 0 ≤ g) (h : a*e ≤ c) (ht : 1 ≤ g*e^2) :
    a*a ≤ g*c*c := by
  have h₁ := Rat.mul_le_mul_of_nonneg_left ht (square a)
  have h₂ := Rat.mul_le_mul_of_nonneg_left (squareMono (Rat.mul_nonneg ha he) h) hg
  grind

end Brace263

#print axioms Brace263.square
#print axioms Brace263.squareMono
#print axioms Brace263.headMass
#print axioms Brace263.sumBound
#print axioms Brace263.unitBound
#print axioms Brace263.centeredMass
#print axioms Brace263.wordCons
#print axioms Brace263.massSplit
#print axioms Brace263.sparseExpand
#print axioms Brace263.vectorBound
#print axioms Brace263.gradientThreshold
#print axioms Brace263.imaginaryThreshold
#print axioms Brace263.masking
#print axioms Brace263.starPrice
#print axioms Brace263.starIncompatibility
#print axioms Brace263.pairedCurve
#print axioms Brace263.dominoPrice
#print axioms Brace263.sevenPrice
#print axioms Brace263.flagCharge
#print axioms Brace263.visibleCauchy
#print axioms Brace263.residual
#print axioms Brace263.chordProjection
#print axioms Brace263.lossFromProjection
#print axioms Brace263.componentBudget
#print axioms Brace263.singletonBudget
#print axioms Brace263.pointSum
#print axioms Brace263.edgePower
#print axioms Brace263.fourSpeeds
#print axioms Brace263.flowBudget
#print axioms Brace263.tiltedCost
#print axioms Brace263.hiddenUpper
#print axioms Brace263.tailCut
#print axioms Brace263.thresholdTest
#print axioms Brace263.resolventBound
#print axioms Brace263.shiftTest
#print axioms Brace263.angularCurl
#print axioms Brace263.tenthMoment
#print axioms Brace263.dyadicBound
#print axioms Brace263.faceBound
#print axioms Brace263.balance
#print axioms Brace263.quadraticThreshold
