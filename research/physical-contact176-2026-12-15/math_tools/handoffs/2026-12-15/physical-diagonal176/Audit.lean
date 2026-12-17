import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Data.Real.Basic

/- Real and rational scalar steps of XD1–187 only.
   The Wilson kernels and the asymptotic arguments are in the accompanying text. -/
noncomputable section
namespace Diagonal176

-- Physical cuts and the isolated root.
theorem seamLengths (l : ℝ) :
    2*(l/8)=l/4 ∧ l-3*(l/4)=l/4 ∧ 2*(l/2)=l := by
  constructor
  · ring
  constructor <;> ring

theorem gaussianFace (β a b c : ℝ) (ha : a=1) (hb : b=1) :
    β*(a+b+2*c)/2 -2*β = -β*(1-c) := by
  subst a
  subst b
  ring

theorem cutMargins (l r b w : ℝ) (hr : 0 < r)
    (hb : l/8 ≤ r*b) (hw : r*w ≤ l/64) : 8*w ≤ b := by
  apply le_of_mul_le_mul_left _ hr
  linarith

theorem middleWindow (u v x : ℝ)
    (hu : u ≤ x/8) (hv : v ≤ x/16) : u+2*v ≤ x/4 := by linarith

theorem compressedWeight (r : ℝ) (h : r=0 ∨ r=1) :
    (r+(1-r)/8)^2=r+(1-r)/64 := by
  rcases h with h | h <;> subst r <;> norm_num

theorem rayleighRoot (z e : ℝ) (hz : 3/4 ≤ z) (he : e ≤ 1/128) :
    1/2 ≤ z*(1-e) := by nlinarith

theorem otherRoot (z e a t : ℝ) (hz : z ≤ 2) (he : e ≤ 1/128)
    (ha : a ≤ 1/64) (hn : 0 ≤ a+2*e) (ht : t ≤ 1/16) :
    z*(a+2*e)+t ≤ 1/8 := by
  nlinarith [mul_le_mul_of_nonneg_right hz hn]

theorem rootSeparation (u v : ℝ) (hu : 1/2 ≤ u) (hv : v ≤ 1/8) :
    v ≤ u/2 := by linarith

theorem squareMass (x m : ℝ) (hx : 0 ≤ x) (hm : x ≤ m) :
    x^2 ≤ m*x := by nlinarith [mul_le_mul_of_nonneg_right hm hx]

-- Distances and the two-sided tilted kernel.
theorem hellingerLower (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a-b)^2*(a^2+b^2) ≤ (a^2-b^2)^2 := by
  nlinarith [mul_nonneg (mul_nonneg ha hb) (sq_nonneg (a-b))]

theorem hellingerUpper (a b : ℝ) :
    (a^2-b^2)^2 ≤ 2*(a-b)^2*(a^2+b^2) := by
  nlinarith [sq_nonneg ((a-b)^2)]

theorem affinityVariation (a b : ℝ) :
    (a+b)^2 ≤ 2*(a^2+b^2) := by nlinarith [sq_nonneg (a-b)]

theorem contrast (p q : ℝ) (h : 0 < p+q) :
    (p-q)*((p-q)/(p+q))=(p+q)*((p-q)/(p+q))^2 := by
  field_simp

theorem centering (x y p m : ℝ) (h : p*x+(1-p)*y=m) :
    p*(x-m)^2+(1-p)*(y-m)^2=p*x^2+(1-p)*y^2-m^2 := by
  linear_combination (-2*m)*h

theorem principalTest (a b z w : ℝ)
    (ha : a^2+z^2=1) (hb : b^2+w^2=1) :
    a*b ≤ 1-(z^2+w^2)/2 := by nlinarith [sq_nonneg (a-b)]

theorem youngTilt (a z : ℝ) :
    2*a*z ≤ z^2/8+8*a^2 := by nlinarith [sq_nonneg (z-8*a)]

theorem tiltQuadratic (z w a : ℝ) :
    1-(z^2+w^2)/2+a^2+2*a*(z+w)+9*z*w/16 ≤ 1+17*a^2 := by
  nlinarith [youngTilt a z, youngTilt a w, sq_nonneg (z-w),
             sq_nonneg z, sq_nonneg w]

theorem offRootNorm (u : ℝ) (hu : u ≤ 1/64) :
    1/2+4*u ≤ 9/16 := by linarith

theorem logPenalty (a b c d e : ℝ) (h : a+b-c-d ≤ e) :
    b ≤ e-a+c+d := by linarith

theorem scoreExchange (p q f : ℝ) :
    (p*f+q*(-f))/2=(p-q)*f/2 := by ring

theorem scoreAbsorb (x c : ℝ) (h : x ≤ 17/64*x+c) :
    47*x ≤ 64*c := by linarith

theorem posteriorAbsorb (x c : ℝ) (h : x/2 ≤ 17/64*x+c) :
    15*x ≤ 64*c := by linarith

theorem posteriorVariance (a b x y : ℝ) :
    (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2=a*b*(x-y)^2 := by ring

theorem tripleSquare (x y z : ℝ) :
    (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (y-z), sq_nonneg (x-z)]

theorem atomicMove (a b c : ℝ) :
    (a-c)^2 ≤ 2*((a-b)^2+(b-c)^2) := by
  nlinarith [sq_nonneg (a-2*b+c)]

-- Hodge energy, entropy and the two capacity budgets.
theorem hodgePair (a b u v h : ℝ) :
    2*a*b*u*v*h=(a^2+b^2)*u*v*h-(a-b)^2*u*v*h := by ring

theorem hodgeAveraging (a b c : ℝ) :
    16*(a-c)^2 ≤ 32*((a-b)^2+(b-c)^2) := by
  nlinarith [atomicMove a b c]

theorem costConstants :
    (9:ℚ)*2*64=64*18 ∧ 16*4=64 ∧ 16 ≤ (64:ℚ) := by norm_num

theorem semigroupDistance (u v a : ℝ) (h : u=v) :
    u+v-2*a=2*(u-a) := by linarith

theorem informationGain (x y e : ℝ) (he : 0 ≤ e) (hh : e ≤ x+y) :
    e^2/2 ≤ x^2+y^2 := by nlinarith [sq_nonneg (x-y)]

theorem weightedGain (p q t x y : ℝ) (hp : t ≤ p) (hq : t ≤ q) :
    t*(x^2+y^2) ≤ p*x^2+q*y^2 := by
  nlinarith [mul_le_mul_of_nonneg_right hp (sq_nonneg x),
             mul_le_mul_of_nonneg_right hq (sq_nonneg y)]

theorem entropyDepth (n k e x : ℝ) (hx : 0 < x)
    (h : n*(e^2/(2*x)) ≤ k) : n*e^2 ≤ 2*x*k := by
  rw [← mul_div_assoc, div_le_iff₀ (by linarith : 0 < 2*x)] at h
  linarith

theorem squareShell (m : ℝ) :
    (2*m+1)^2-(2*m-1)^2=8*m := by ring

theorem overlapMaximum (u v s t : ℝ) :
    (max u v-max s t)^2 ≤ (u-s)^2+(v-t)^2 := by
  rcases le_total u v with h | h <;> rcases le_total s t with k | k
  · rw [max_eq_right h, max_eq_right k]
    nlinarith [sq_nonneg (u-s)]
  · rw [max_eq_right h, max_eq_left k]
    by_cases hz : s ≤ v
    · nlinarith [sq_nonneg (u-s)]
    · nlinarith [sq_nonneg (v-t)]
  · rw [max_eq_left h, max_eq_right k]
    by_cases hz : t ≤ u
    · nlinarith [sq_nonneg (v-t)]
    · nlinarith [sq_nonneg (u-s)]
  · rw [max_eq_left h, max_eq_left k]
    nlinarith [sq_nonneg (v-t)]

theorem commonBalance (r b l : ℝ) (hr : 0 < r) (h : r^2*b=l) :
    l/r+r*b=2*r*b := by
  field_simp
  nlinarith

theorem adaptiveBalance (r b x l u : ℝ) (hr : 0 < r) (hu : 0 < u)
    (h : l=r*u) (hk : u^2=r*x*l*b) :
    l/r+u+r*x*l*b/u=3*u := by
  rw [h] at hk ⊢
  rw [← hk]
  field_simp
  ring

theorem adaptiveCube (r b x l u : ℝ)
    (h : l=r*u) (hk : u^2=r*x*l*b) : u^3=x*l^2*b := by
  subst l
  linear_combination u*hk

theorem wallBudget (x l k d : ℝ) (hl : 0 < l) (hd : k*x^2*l^4 ≤ d) :
    x*l^2*k*(x*l) ≤ d/l := by
  rw [le_div_iff₀ hl]
  nlinarith

theorem hitCost (p q s t : ℝ) (h : q ≤ s+t) (hl : s ≤ q-p) : p ≤ t := by linarith

-- Center action, exact thresholds and multiple bands.
theorem centerQuotient (m x : ℝ) :
    (x+(x-8*m))/2=x-4*m := by ring

theorem centerFourier (m x : ℝ) :
    (x+3*(x-8*m)-4*(x-8*m))/8=m := by ring

theorem pairPSD (p q j k w : ℝ)
    (hx : 2*w ≤ j+k) (hp : j+w ≤ p) (hq : k+w ≤ q) :
    2*w ≤ (p+q)/2 := by linarith

theorem parityCount (n x m a b : ℝ) (hm : n ≤ m+a)
    (hf : 2*n ≤ x-8*m+b) : n ≤ x/10+(8*a+b)/10 := by linarith

theorem failedDirections (p q r : ℝ) (hq : 0 ≤ q) (hr : 0 ≤ r) :
    p/2+q/2+r ≤ (p+2*q+3*r)/2 := by linarith

theorem insideThreshold (b d e : ℝ)
    (hb : b ≤ 1/10-d) (hh : 1/4 ≤ 1/10+3*b/2+e) :
    3*d/2 ≤ e := by linarith

theorem outsideThreshold (b d e : ℝ)
    (hb : b ≤ 1/6-d) (hh : 1/4 ≤ 3*b/2+e) :
    3*d/2 ≤ e := by linarith

theorem finiteCenter :
    (20:ℚ)-8*2=4 ∧ 4*4+2*2=(20:ℚ) ∧ (4:ℚ)/40=1/10 ∧
      (2:ℚ)/40=1/20 := by norm_num

theorem columnClearance (g u : ℝ) (hg : 0 ≤ g) (hu : u ≤ g/8) :
    g-u ≥ g/2 := by linarith

theorem productHellinger (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    2*(1-(1-a/2)*(1-b/2)) ≤ a+b := by
  nlinarith [mul_nonneg ha hb]

theorem conditionalCorrection (p q t : ℝ) (ht : t ≤ p) (hq : p ≤ q) :
    p-t ≤ p+q-2*t := by linarith

-- Smooth path, conditional collisions and low spectrum.
theorem smoothLoss (x z : ℝ) (hz : 0 ≤ z) (he : (1+x)*z ≤ 1) :
    (1-z)^2+x*z^2 ≤ 1-z := by
  nlinarith [mul_le_mul_of_nonneg_right he hz]

theorem smoothEnergy (x z : ℝ) (hz : 0 ≤ z) (hh : z ≤ 1)
    (he : (1+x)*z ≤ 1) : z^2+x*z^2 ≤ 1 := by
  nlinarith [mul_le_mul_of_nonneg_right he hz]

theorem forwardReverse (x y a : ℝ) :
    ((y-x)+a)-((x-y)+a)=2*(y-x) := by ring

theorem unitRows (p x y : ℝ) :
    p*(2-2*x)+(1-p)*(2-2*y)=2*(1-(p*x+(1-p)*y)) := by ring

theorem conditionalHit (p t e : ℝ) (hp : 0 ≤ p)
    (ht : 0 ≤ t) (he : t ≤ e) : p*t^2 ≤ p*e^2 := by
  apply mul_le_mul_of_nonneg_left _ hp
  nlinarith

theorem componentTrace (n a b p : ℝ) (hn : 1 ≤ n)
    (ht : a+b ≤ p) (h : (a+b)/n ≤ a) :
    b ≤ (1-1/n)*p := by
  have hp : 0 < n := by linarith
  have hn1 : 0 ≤ 1-1/n := by
    rw [sub_nonneg, div_le_iff₀ hp]
    linarith
  have hx : b ≤ (1-1/n)*(a+b) := by
    rw [sub_mul, one_mul, one_div, inv_mul_eq_div]
    linarith
  exact le_trans hx (mul_le_mul_of_nonneg_left ht hn1)

theorem matchingLoss (m x e t : ℝ) (h : x ≥ m*(1/4-e))
    (hh : 2*t ≥ x) : t ≥ m/8-m*e/2 := by linarith

theorem midpointLaw (r s p : ℝ) :
    (p*r^2+(1-p)*s^2)*(p*(1-r)^2+(1-p)*(1-s)^2)
      -(p*r*(1-r)+(1-p)*s*(1-s))^2=p*(1-p)*(r-s)^2 := by ring

theorem gramRank (q g h n u : ℝ)
    (hq : 0 < g) (he : g*(1-h) ≤ q)
    (hh : 0 ≤ h) (hc : h^2 ≤ n*u) :
    (max 0 (1-q/g))^2 ≤ n*u := by
  have hl : 1-q/g ≤ h := by
    rw [sub_le_comm, le_div_iff₀ hq]
    nlinarith
  have hm := max_le hh hl
  nlinarith [le_max_left (0:ℝ) (1-q/g)]

theorem varianceGap (p q g e : ℝ) (h : g*(p-q) ≤ e) :
    g*(2*p-2*q) ≤ 2*e := by nlinarith

-- Countermodels and physical-unit checks.
theorem rankOneTransfer (a b : ℝ) :
    a+b+a*b=(1+a)*(1+b)-1 := by ring

theorem fastTrace (n a b : ℝ) :
    (1+(n-1)*a)*(1+(n-1)*b)-(1+(n-1)*a*b) =
      (n-1)*(a+b+(n-2)*a*b) := by ring

theorem signCorrelation (n a b : ℝ) :
    (a+b+(n-2)*a*b)-a*(1+(n-1)*a*b)=b*(1-a)*(1+(n-1)*a) := by ring

theorem thermalEnvelope (z : ℝ) :
    2*z^3-z^4 ≤ 27/16 := by
  have hp : 0 ≤ (z-3/2)^2 * ((z+1/2)^2 + 1/2) :=
    mul_nonneg (sq_nonneg _) (by nlinarith [sq_nonneg (z+1/2)])
  nlinarith

theorem twoRates (p q x y : ℝ) :
    (p+q)*(p*x^2+q*y^2)-(p*x+q*y)^2=p*q*(x-y)^2 := by ring

theorem thermalConvexity (p q x y : ℝ) :
    (p*x+q*y)*(p*x^3+q*y^3)-(p*x^2+q*y^2)^2 =
      p*q*x*y*(x-y)^2 := by ring

theorem maxwellRatio : ((2:ℚ)^2/3)^3=64/27 ∧ (1:ℚ) < 64/27 := by norm_num

-- The observable, center and DLR tests.
theorem tiltTail :
    (1:ℚ)/128-17/128^2-1/512 ≥ 1/256 := by norm_num

theorem gaussianProjection (a b c : ℝ) (h : a^2+b^2 ≤ c) : a^2 ≤ c := by
  nlinarith [sq_nonneg b]

theorem boundedDirection (u v : ℝ) (hu : 0 ≤ u) (hv : u ≤ v) :
    u^2 ≤ v^2 := by nlinarith

theorem averageCost (u v a : ℝ)
    (hu : 0 ≤ u) (h : u ≤ a+v) :
    u^2 ≤ 2*a^2+2*v^2 := by nlinarith [sq_nonneg (a-v)]

theorem posteriorCost (p : ℝ) :
    p*(1-p)^2+(1-p)*p^2=p-p^2 := by ring

theorem decodedHit (p v e k : ℝ)
    (hp : p ≤ 1/4-k) (he : e^2 ≤ p) (hv : 1/2 ≤ e+v) :
    k ≤ v := by
  nlinarith [sq_nonneg (e-1/2)]

theorem movedMass (r t a b : ℝ)
    (hr : r ≤ t+a) (ht : t ≤ 8*b) : (r-a)/8 ≤ b := by linarith

theorem oddNorm (x y t : ℝ) (hy : y ≤ x) (ht : 0 ≤ t) :
    (x-y)*t ≥ 0 := mul_nonneg (sub_nonneg.mpr hy) ht

theorem sectorDecay (r x b t : ℝ) (hr : 0 < r)
    (ht : t*r/2 ≤ 64*b) (hb : 256*b ≤ r) (hx : x=1-t) :
    1/2 ≤ x := by
  have h : t ≤ 1/2 := by
    apply le_of_mul_le_mul_right _ hr
    linarith
  linarith

theorem tvDiagonal (p a b : ℝ) (h : a+b=p) :
    (p-a+b)/2=b := by linarith

theorem posteriorCollision (p q : ℝ) (h : p+q=1) :
    1-(p^2+q^2)=2*p*q := by
  linear_combination -(p+q+1)*h

theorem collisionLower (p u v a : ℝ)
    (hp : 0 ≤ p) (h : p ≤ u+8*v+a) :
    p^2 ≤ 3*u^2+192*v^2+3*a^2 := by
  nlinarith [tripleSquare u (8*v) a]

theorem rootError (a b e : ℝ) (hb : 0 ≤ b)
    (h : a^2 ≤ b^2+e) (he : b ≤ a) : (a-b)^2 ≤ e := by
  nlinarith [mul_nonneg hb (sub_nonneg.mpr he)]

theorem quotientInside (x a : ℝ)
    (h : 1/4 ≤ 1/10+3*x+a) : 1/20 ≤ x+a/3 := by linarith

theorem quotientOutside (x a : ℝ)
    (h : 1/4 ≤ 3*x+a) : 1/12 ≤ x+a/3 := by linarith

theorem covarianceOrder (x y : ℝ) (hx : 0 ≤ x) (hy : x ≤ y) :
    y^2-x^2=(y-x)*(y+x) ∧ 0 ≤ (y-x)*(y+x) := by
  constructor
  · ring
  · apply mul_nonneg (sub_nonneg.mpr hy)
    linarith

theorem traceCauchy (r e y b t : ℝ)
    (h : r-e ≤ y) (hh : 0 ≤ y) (hc : y^2 ≤ b*t) :
    (max 0 (r-e))^2 ≤ b*t := by
  have hm := max_le hh h
  nlinarith [le_max_left (0:ℝ) (r-e)]

theorem rankHit (r e b t x : ℝ) (hb : 0 < b) (hx : 0 < x)
    (hc : (r-e)^2 ≤ b*t) : (r-e)^2/(x*b) ≤ t/x := by
  rw [div_le_div_iff₀ (mul_pos hx hb) hx]
  nlinarith [mul_le_mul_of_nonneg_left hc hx.le]

theorem balancedProbe (t : ℝ) (h : 3 < 4*t^2) : 3/4 < t^2 := by linarith

theorem mixedProbe (a h t c : ℝ) (ha : a^2 ≤ h*t)
    (hc : t^2 ≤ c) : a^4 ≤ h^2*c := by
  have h1 := boundedDirection (a^2) (h*t) (sq_nonneg _) ha
  nlinarith [mul_le_mul_of_nonneg_left hc (sq_nonneg h)]

theorem fluxProjection (a b t x y : ℝ) :
    b*(a*t+x)-a*(b*t+y)=b*x-a*y := by ring

theorem conditionalFlip (p q r t : ℝ)
    (h : p=q+r) (hx : q=t+r) : p-t=2*r := by linarith

-- Variance-weighted menus, truncation and independent collisions.
theorem menuTriangle (r a b c : ℝ)
    (hr : 0 ≤ r) (h : r ≤ a+b+c) :
    r^2 ≤ 3*a^2+3*b^2+3*c^2 := by
  nlinarith [tripleSquare a b c]

theorem menuVariance (x y p : ℝ) :
    p*x^2+(1-p)*y^2-(p*x+(1-p)*y)^2=p*(1-p)*(x-y)^2 := by ring

theorem nearReports (x y z u : ℝ)
    (hx : x ≤ u/4) (hy : y ≤ u/2) (hz : z ≤ u/4) :
    x+y+z ≤ u := by linarith

theorem trimLoss (x y : ℝ) (hx : x ≤ 1) (hy : y ≤ 1) :
    1-x*y ≤ (1-x)+(1-y) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy)]

theorem trimCell (p x y m : ℝ)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hm : 0 ≤ m) (hp : p*m ≤ 1) :
    p*(m*x)*(m*y) ≤ m*x*y := by
  nlinarith [mul_le_mul_of_nonneg_right hp (mul_nonneg (mul_nonneg hm hx) hy)]

theorem uniformNear (m c d e : ℝ)
    (h : d ≤ m*c-(1-e)^2+2*e) : d ≤ m*c-1+4*e := by
  nlinarith [sq_nonneg e]

theorem closeBudget (p c d e a b : ℝ)
    (hp : p ≤ c+d) (hc : c ≤ e+4*(16*a))
    (hd : d ≤ 4*(6*a+384*b)) :
    p ≤ e+88*a+1536*b := by linarith

theorem collisionThreshold (x c a u k : ℝ)
    (hc : x*c ≤ 5/4-k) (ha : a ≤ k/2)
    (h : 1/4 ≤ x*c-1+a+u) : k/2 ≤ u := by linarith

theorem prefixBound (a b c d : ℝ)
    (h : a ≤ b+c) (hb : b ≤ d/4) (hc : c ≤ d/4) :
    a ≤ d/2 := by linarith

theorem hiddenFlux (n p : ℝ) (hn : 0 < n) (hp : n*p=1) :
    n*p^2=1/n := by
  rw [eq_div_iff (ne_of_gt hn)]
  linear_combination (n*p+1)*hp

theorem splitSpectrum (a b c d : ℝ) :
    (a^2+b^2)*(c^2+d^2)-(a*c+b*d)^2=(a*d-b*c)^2 := by ring

-- Endpoint-specific choices and the weighted squared row estimate.
theorem rowTV (p t a z : ℝ) (h : p*(2*t) ≤ 2*a+8*z) :
    p*t ≤ a+4*z := by linarith

theorem rowSquare (x a z : ℝ)
    (hx : 0 ≤ x) (h : x ≤ a+4*z) : x^2 ≤ 2*a^2+32*z^2 := by
  nlinarith [sq_nonneg (a-4*z)]

theorem rowMass (p t a z b : ℝ) (hp : 0 < p)
    (ha : 0 ≤ a) (ha' : a ≤ 2*p) (hz : z^2 ≤ p*b)
    (h : (p*t)^2 ≤ 2*a^2+32*z^2) : p*t^2 ≤ 4*a+32*b := by
  apply le_of_mul_le_mul_left _ hp
  nlinarith [mul_le_mul_of_nonneg_left ha' ha]

theorem rowHellinger (x a b c : ℝ)
    (h : x ≤ 2*a+8*c) (hc : c^2 ≤ b*x) (ha : 0 ≤ a)
    (hb : 0 ≤ b) : x ≤ 4*a+64*b := by
  by_cases h0 : x ≤ 0
  · linarith
  have h1 : 8*c ≤ x/2+32*b := by
    apply le_of_mul_le_mul_left _ (lt_of_not_ge h0)
    nlinarith [sq_nonneg (x-8*c)]
  linarith

theorem endpointTriangle (a b d : ℝ)
    (hd : 0 ≤ d) (h : d ≤ a+b) :
    d^2 ≤ 2*(a^2+b^2) := by nlinarith [sq_nonneg (a-b)]


-- Single-grid reflection and the conditional line estimates.
theorem reflectedWeight (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem discardedModes (a b x y : ℝ) (ha : a ≤ x) (hb : b ≤ y) :
    a+b ≤ x+y := by linarith

theorem signalTransfer (r f l z b : ℝ) (hr : r ≤ f) (hl : 0 ≤ l)
    (hh : l*f ≤ b*z) : l*r ≤ b*z :=
  le_trans (mul_le_mul_of_nonneg_left hr hl) hh

theorem compressionDirection (a b r d : ℝ) (hr : d ≤ r)
    (hb : 0 ≤ b) (ha : a ≤ b*d) : a ≤ b*r := by
  nlinarith [mul_le_mul_of_nonneg_left hr hb]

theorem thinCapacity (l n s : ℝ) (hn : n ≤ 3*l) (hs : 0 ≤ s) :
    n+18*s*(8*n) ≤ 3*l*(1+144*s) := by
  nlinarith [mul_le_mul_of_nonneg_left hn hs]

theorem stapleTotal (a b c d e f x : ℝ)
    (ha : a ≤ x) (hb : b ≤ x) (hc : c ≤ x)
    (hd : d ≤ x) (he : e ≤ x) (hf : f ≤ x) :
    a+b+c+d+e+f ≤ 6*x := by linarith

theorem packedLength (n h : ℝ) (hh : n ≤ 19*h) :
    n/19-2 ≤ h-2 := by linarith

theorem convolutionLoss (p q x y : ℝ) (h : p+q=1) :
    (p*x^2+q*y^2)-(p*x+q*y)^2=p*q*(x-y)^2 := by
  linear_combination -(p*x^2+q*y^2)*h

theorem twoSmallSteps (f g h : ℝ) :
    (f-h)^2 ≤ 2*(f-g)^2+2*(g-h)^2 := by
  nlinarith [sq_nonneg (f-2*g+h)]

theorem gapFromLocal (a b d c : ℝ)
    (ha : a-b ≥ d) (hd : c*a ≤ d) : b ≤ (1-c)*a := by linarith

theorem productLower (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    1-(1-a)*(1-b) ≤ (1+a)*(1+b)-1 := by
  nlinarith [mul_nonneg ha hb]

theorem densityError (p q z : ℝ) (hp : 1-z ≤ p) (hq : q ≤ 1+z) :
    q-p ≤ 2*z := by linarith

theorem conditionalMean (e z t m : ℝ) (he : e^2 ≤ z^2*t)
    (ht : (1-z)*t ≤ m) (hz : z < 1) :
    e^2 ≤ z^2*m/(1-z) := by
  rw [le_div_iff₀ (by linarith : 0 < 1-z)]
  nlinarith [mul_le_mul_of_nonneg_left ht (sq_nonneg z),
             mul_le_mul_of_nonneg_right he (by linarith : 0 ≤ 1-z)]

theorem graphTV (a b c d z : ℝ)
    (h : a ≤ b+c+d) (hb : b ≤ z/2) (hd : d ≤ z/2) :
    a-c ≤ z := by linarith

theorem mergePosterior (p q : ℝ) :
    (p+q)^2 ≤ 2*p^2+2*q^2 := by nlinarith [sq_nonneg (p-q)]

-- Online chain choices and the reverse likelihood cost.
theorem reverseDensity (z : ℝ) (hz : 0 < z) :
    1/z=2-z+(z-1)^2/z := by field_simp; ring

theorem reverseBudget (z d : ℝ) (hz : 1/2 ≤ z)
    (hd : (z-1)^2 ≤ d^2) : (z-1)^2/z ≤ 2*d^2 := by
  rw [div_le_iff₀ (by linarith : 0 < z)]
  nlinarith [mul_le_mul_of_nonneg_left hz (sq_nonneg d)]

theorem conditionalRisk (a b r : ℝ) (hr : 0 < r)
    (h : a ≤ (r-1)*(b-a)) : a ≤ (1-1/r)*b := by
  rw [sub_mul, one_mul, one_div, inv_mul_eq_div, le_sub_comm, div_le_iff₀ hr]
  nlinarith

theorem chiPair (x y z : ℝ) (hx : x^2 ≤ z) (hy : y^2 ≤ z) :
    (x+y)^2 ≤ 4*z := by nlinarith [sq_nonneg (x-y)]

theorem budgetDepth (c k p x : ℝ) (hk : 0 < k)
    (hc : p ≤ c/(k*c)*x) (hn : 0 < c) :
    k*p ≤ x := by
  rw [div_mul_eq_mul_div, le_div_iff₀ (mul_pos hk hn)] at hc
  apply le_of_mul_le_mul_left _ hn
  nlinarith

end Diagonal176

#print axioms Diagonal176.seamLengths
#print axioms Diagonal176.gaussianFace
#print axioms Diagonal176.cutMargins
#print axioms Diagonal176.middleWindow
#print axioms Diagonal176.compressedWeight
#print axioms Diagonal176.rayleighRoot
#print axioms Diagonal176.otherRoot
#print axioms Diagonal176.rootSeparation
#print axioms Diagonal176.squareMass
#print axioms Diagonal176.hellingerLower
#print axioms Diagonal176.hellingerUpper
#print axioms Diagonal176.affinityVariation
#print axioms Diagonal176.contrast
#print axioms Diagonal176.centering
#print axioms Diagonal176.principalTest
#print axioms Diagonal176.youngTilt
#print axioms Diagonal176.tiltQuadratic
#print axioms Diagonal176.offRootNorm
#print axioms Diagonal176.logPenalty
#print axioms Diagonal176.scoreExchange
#print axioms Diagonal176.scoreAbsorb
#print axioms Diagonal176.posteriorAbsorb
#print axioms Diagonal176.posteriorVariance
#print axioms Diagonal176.tripleSquare
#print axioms Diagonal176.atomicMove
#print axioms Diagonal176.hodgePair
#print axioms Diagonal176.hodgeAveraging
#print axioms Diagonal176.costConstants
#print axioms Diagonal176.semigroupDistance
#print axioms Diagonal176.informationGain
#print axioms Diagonal176.weightedGain
#print axioms Diagonal176.entropyDepth
#print axioms Diagonal176.squareShell
#print axioms Diagonal176.overlapMaximum
#print axioms Diagonal176.commonBalance
#print axioms Diagonal176.adaptiveBalance
#print axioms Diagonal176.adaptiveCube
#print axioms Diagonal176.wallBudget
#print axioms Diagonal176.hitCost
#print axioms Diagonal176.centerQuotient
#print axioms Diagonal176.centerFourier
#print axioms Diagonal176.pairPSD
#print axioms Diagonal176.parityCount
#print axioms Diagonal176.failedDirections
#print axioms Diagonal176.insideThreshold
#print axioms Diagonal176.outsideThreshold
#print axioms Diagonal176.finiteCenter
#print axioms Diagonal176.columnClearance
#print axioms Diagonal176.productHellinger
#print axioms Diagonal176.conditionalCorrection
#print axioms Diagonal176.smoothLoss
#print axioms Diagonal176.smoothEnergy
#print axioms Diagonal176.forwardReverse
#print axioms Diagonal176.unitRows
#print axioms Diagonal176.conditionalHit
#print axioms Diagonal176.componentTrace
#print axioms Diagonal176.matchingLoss
#print axioms Diagonal176.midpointLaw
#print axioms Diagonal176.gramRank
#print axioms Diagonal176.varianceGap
#print axioms Diagonal176.rankOneTransfer
#print axioms Diagonal176.fastTrace
#print axioms Diagonal176.signCorrelation
#print axioms Diagonal176.thermalEnvelope
#print axioms Diagonal176.twoRates
#print axioms Diagonal176.thermalConvexity
#print axioms Diagonal176.maxwellRatio
#print axioms Diagonal176.tiltTail
#print axioms Diagonal176.gaussianProjection
#print axioms Diagonal176.boundedDirection
#print axioms Diagonal176.averageCost
#print axioms Diagonal176.posteriorCost
#print axioms Diagonal176.decodedHit
#print axioms Diagonal176.movedMass
#print axioms Diagonal176.oddNorm
#print axioms Diagonal176.sectorDecay
#print axioms Diagonal176.tvDiagonal
#print axioms Diagonal176.posteriorCollision
#print axioms Diagonal176.collisionLower
#print axioms Diagonal176.rootError
#print axioms Diagonal176.quotientInside
#print axioms Diagonal176.quotientOutside
#print axioms Diagonal176.covarianceOrder
#print axioms Diagonal176.traceCauchy
#print axioms Diagonal176.rankHit
#print axioms Diagonal176.balancedProbe
#print axioms Diagonal176.mixedProbe
#print axioms Diagonal176.fluxProjection
#print axioms Diagonal176.conditionalFlip
#print axioms Diagonal176.menuTriangle
#print axioms Diagonal176.menuVariance
#print axioms Diagonal176.nearReports
#print axioms Diagonal176.trimLoss
#print axioms Diagonal176.trimCell
#print axioms Diagonal176.uniformNear
#print axioms Diagonal176.closeBudget
#print axioms Diagonal176.collisionThreshold
#print axioms Diagonal176.prefixBound
#print axioms Diagonal176.hiddenFlux
#print axioms Diagonal176.splitSpectrum
#print axioms Diagonal176.rowTV
#print axioms Diagonal176.rowSquare
#print axioms Diagonal176.rowMass
#print axioms Diagonal176.rowHellinger
#print axioms Diagonal176.endpointTriangle
#print axioms Diagonal176.reflectedWeight
#print axioms Diagonal176.discardedModes
#print axioms Diagonal176.signalTransfer
#print axioms Diagonal176.compressionDirection
#print axioms Diagonal176.thinCapacity
#print axioms Diagonal176.stapleTotal
#print axioms Diagonal176.packedLength
#print axioms Diagonal176.convolutionLoss
#print axioms Diagonal176.twoSmallSteps
#print axioms Diagonal176.gapFromLocal
#print axioms Diagonal176.productLower
#print axioms Diagonal176.densityError
#print axioms Diagonal176.conditionalMean
#print axioms Diagonal176.graphTV
#print axioms Diagonal176.mergePosterior
#print axioms Diagonal176.reverseDensity
#print axioms Diagonal176.reverseBudget
#print axioms Diagonal176.conditionalRisk
#print axioms Diagonal176.chiPair
#print axioms Diagonal176.budgetDepth
