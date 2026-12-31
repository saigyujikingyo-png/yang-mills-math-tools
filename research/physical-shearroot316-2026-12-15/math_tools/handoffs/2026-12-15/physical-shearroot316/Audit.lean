import Mathlib.Order.Interval.Finset.Nat
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

noncomputable section
namespace ShearRoot316
open Real


/- Only real polynomial steps are asserted in this file. W3 and W4. -/
theorem twoRectangleArea (a c d e : ℝ) :
    (a+c)*e-(e-d)*c = a*e+c*d := by ring

theorem layerArea (a c d e : ℝ) :
    (a+c)*e-(e-d)*a = a*d+c*e := by ring

theorem oddPeriod (k s L b : ℝ) :
    k * ((s*L+b)/2) - ((k-1)/2)*b = (k*s*L+b)/2 := by ring

theorem verticalLattice (q s b : ℝ) :
    q*(s*(1-b^2)+b) = q*s+(q-q*s*b)*b := by ring

theorem verticalLatticeFirst (q s b : ℝ) :
    q = q*s*b+(q-q*s*b) := by ring

theorem tiltedArea (b t u : ℝ) :
    (1+b)*((2*t-u)*(1-b)) - (-(1-b))*(u*(1+b)) = 2*t*(1-b^2) := by ring

theorem columnWidth (x a v p d : ℝ) (bez : a*d+v*p=1) :
    (a*x*d + v*p*x) = x := by linear_combination x*bez

theorem columnShift (t a v p d : ℝ) (bez : a*d+v*p=1) :
    -a*d + v*(2*t*d-p) = 2*t*d*v-1 := by linear_combination -bez

theorem insertedShift (u t : ℝ) : 2*t-(2*t-u)=u := by ring

/- Real and imaginary weights for M9, W2, W8. -/
theorem squareDifference (x y : ℝ) :
    x^2+y^2-(x^2-y^2) = 2*y^2 := by ring

theorem angularLoss (x y r : ℝ) (hr : r^2=x^2+y^2) :
    y^2 ≤ 2*r*(r-x) := by nlinarith [sq_nonneg (r-x)]

theorem noTraceLoss (a b c d : ℝ)
    (h : a ≤ b-c) (hc : 0 ≤ c) (hb : b ≤ d) :
    a ≤ d := by linarith

theorem kernelDefect (a b c d : ℝ) (ha : 0 ≤ a)
    (hd : d=a+b/2) (hc : c ≤ b) :
    c ≤ 2*d := by linarith

theorem roundProjection (u : ℝ) (l : 0 ≤ u) (h : u ≤ 1) :
    (if 1/2 ≤ u then (1-u)^2 else u^2) ≤ u-u^2 := by
  split <;> nlinarith

theorem squareCompression (x q : ℝ) (hq : 0 ≤ q) (h : q^2 ≤ x*q) :
    q ≤ x ∨ q = 0 := by
  by_cases hp : q = 0
  · exact Or.inr hp
  · left
    have hpos := lt_of_le_of_ne hq (Ne.symm hp)
    exact le_of_mul_le_mul_right (by nlinarith : q*q ≤ x*q) hpos

theorem distanceExpansion (a b c : ℝ) :
    (a-b)^2 + 2*(a*b-c) = a^2+b^2-2*c := by ring

theorem firstMomentGap (z₁ z₂ g v : ℝ)
    (h : v = g + z₂-z₁) (hc : z₂-z₁ ≤ 2) :
    v ≤ g+2 := by linarith

theorem rootMomentGap (g z₁ z₂ zm gm x : ℝ)
    (h : x=g-2*gm+z₂-2*zm+z₁) (hp : 0 ≤ gm)
    (hz : z₂-2*zm+z₁ ≤ 3) : x ≤ g+3 := by linarith

theorem productCross (u v : ℝ) : 2*u*v ≤ u^2+v^2 := by nlinarith [sq_nonneg (u-v)]


/- S3. The concavity input is the weighted tangent on the positive half-line. -/
theorem tangentPower (x e : ℝ) (hx : 0 ≤ x) (he : 0 < e) (he' : e ≤ 1) :
    x ^ e ≤ 1+e*(x-1) := by
  have hy := Real.geom_mean_le_arith_mean2_weighted
    (sub_nonneg.mpr he') he.le zero_le_one hx (by ring : 1-e+e = 1)
  rw [Real.one_rpow, one_mul] at hy
  convert hy using 1
  ring

theorem heightBounds (s b : ℝ) (hs : 0 < s) (hb : 0 ≤ b)
    (hbs : b ≤ s / 8) (hl : s ≤ 1) :
    s/4 ≤ (s*(1-b^2)-b)/2 ∧ (s*(1-b^2)+b)/2 ≤ s := by
  have h : b^2 ≤ 1/8 := by nlinarith
  constructor <;> nlinarith [mul_nonneg hs.le (sq_nonneg b)]

theorem quadraticBound (u v G E w : ℝ)
    (hu : u^2 ≤ E) (hv : v^2 ≤ G+1) (hw : w ≤ G+1+2*u*v+E) :
    w ≤ 2*G+2+2*E := by linarith [productCross u v]

theorem shortComparison (U h e s G E : ℝ)
    (hg : 0 ≤ G) (hE : 0 ≤ E) (he : e ≤ s) (hs : s ≤ 1)
    (hu : U ≤ h+E+e*(2*G+2+2*E)) :
    U ≤ h+2*s*G+3*E+2 := by
  have h1 := mul_le_mul_of_nonneg_right he (by positivity : 0 ≤ 2*G+2+2*E)
  nlinarith [mul_le_mul_of_nonneg_right hs hE]

theorem orders (s : ℝ) : (4/3)*(s/2) = 2*s/3 ∧ s-2*s/3=s/3 := by
  constructor <;> ring

theorem fullWindow (G A R₀ R : ℝ)
    (h₁ : G ≤ A) (h₂ : R₀ ≤ R) :
    G ≤ A+R-R₀ := by linarith

theorem truncatedSquare (D x : ℝ) (h : 0 < D) :
    (D-x)^2 = D^2*(1-x/D)^2 := by
  field_simp

theorem circleBudget (T D W W₀ C : ℝ) (hD : 0 < D)
    (h : 7*T ≤ T+C/D^3*(W-W₀)) :
    6*T*D^3 ≤ C*(W-W₀) := by
  have a : 6*T ≤ (C*(W-W₀))/D^3 := by
    rw [div_mul_eq_mul_div] at h
    linarith
  exact (le_div_iff₀ (by positivity)).mp a

theorem scaledBand (s D : ℝ) (hs : 0 < s) (hd : 1/s ≤ D) :
    1 ≤ s^3*D^3 := by
  have h := (div_le_iff₀ hs).mp hd
  rw [← mul_pow]
  exact one_le_pow₀ (by linarith)

theorem bandLength (s : ℝ) : 2/s-1/s = 1/s := by ring

theorem laplacePrimitive (s x : ℝ) :
    s*(s^2*x^2+2*s*x+2)-(2*s^2*x+2*s) = s^3*x^2 := by ring

theorem laplaceEndpoint (s x : ℝ) (hs : s ≠ 0) :
    s^3/2*(2/s^3*x) = x := by field_simp

theorem realGain (A R E z : ℝ)
    (h : z ≤ A-R) (ha : A ≤ E+R+z/2) :
    z/2 ≤ E := by linarith

theorem seamCharge (U h E s T g : ℝ) (hs : 0 < s)
    (ha : h+T/s ≤ U) (hb : U ≤ h+2*s*g+E)
    (he : E ≤ T/(2*s)) : T ≤ 4*s^2*g := by
  have hz : T/2/s ≤ 2*s*g := by
    rw [div_div]
    have ht : T/(2*s) = (T/s) / 2 := by rw [div_div,mul_comm]
    linarith
  have h := (div_le_iff₀ hs).mp hz
  linarith

theorem gammaPower (s T g q : ℝ) (hs : s*q=1) (hq : T ≤ 4*s^2*g) :
    T*q^2 ≤ 4*g := by
  calc
    T*q^2 ≤ 4*s^2*g*q^2 := mul_le_mul_of_nonneg_right hq (sq_nonneg q)
    _ = 4*g := by rw [show 4*s^2*g*q^2 = 4*g*(s*q)^2 by ring, hs];ring


/- Mirror (5)–(7) and End (E2)–(E11). -/
theorem balancePair (r p q : ℝ) (hr : 0 < r) (hpq : r*p*r=q) :
    (1/r)*q*(1/r)=p := by rw [← hpq]; field_simp

theorem coneRegularization (k v u w e : ℝ)
    (hp : v ≤ u+e*w) (hq : u=k-1) (he : e*w ≤ 1) :
    v ≤ k := by linarith

theorem gramBound (g h x L : ℝ) (hx : x^2 ≤ g*h) (hg : g ≤ L) (hh : h ≤ L)
    (hpos : 0 ≤ h) (hp : 0 ≤ L) : x ≤ L := by
  have hab := mul_le_mul hg hh hpos hp
  nlinarith

theorem dualSeam (s b : ℝ) : s*(1-b^2)-b+b = s*(1-b^2) := by ring

theorem signedLoss (x y t C a : ℝ)
    (h : 2*x ≤ y-t) (hu : y ≤ a+C) (hl : a-C ≤ t) : x ≤ C := by
  linarith

theorem budgetAtOrigin (C u H : ℝ) (hc : 0 ≤ C) (hh : 0 < H)
    (h : u ≤ 1/H) : C*(1+u*H) ≤ 2*C := by
  have := (le_div_iff₀ hh).mp h
  nlinarith

theorem poleStep (N q l : ℝ) (hN : 5 ≤ N) (hq : 0 < q) (hl : l ≤ q/4) :
    4*q ≤ q*N-l := by nlinarith

theorem filterThree (r z : ℝ) (h : z ≠ 1) :
    1-z^3/(z-1)*(r^2*(1-r)) =
      (1-z*r)*(1+z*r-z^2*r^2/(z-1)) := by
  have hn : z-1 ≠ 0 := sub_ne_zero.mpr h
  field_simp
  ring

theorem shapeCoordinates (N w b : ℝ) :
    N*b+(1-b)*w-N = -(N-w)*(1-b) ∧
    N*(1+b)-(N*b+(1-b)*w)-N*b = (N-w)*(1-b) := by constructor <;> ring

theorem pressureCancellation (N A V D R : ℝ) :
    N^2*D-V+2*N*(R-N*D)+N^2*(D-A) =
        -V+2*N*R-N^2*A := by ring

theorem mixedRate (N A D R L : ℝ) :
    (R-N*D)+N*(D-A)+L = R-N*A+L := by ring

theorem recoverMoment (N A R V L g z : ℝ)
    (h : g = -V+2*N*R-N^2*A) (hd : z = R-N*A+L) :
    V = 2*N*z+N^2*A-2*N*L-g := by
  linear_combination -2*N*hd + h

theorem endpointWindow (N A V L g z C : ℝ)
    (hN : 0 < N) (h : V = 2*N*z+N^2*A-2*N*L-g)
    (hz : z ≤ C) (hl : -C ≤ L) (ha : N*A ≤ C) (hg : -C*N ≤ g) :
    V ≤ 6*C*N := by
  nlinarith [mul_le_mul_of_nonneg_left ha hN.le]

theorem cubicConversion (N C V : ℝ) (hv : V ≤ C*N) :
    N^2*V ≤ C*N^3 := by
  nlinarith [mul_le_mul_of_nonneg_left hv (sq_nonneg N)]

theorem endpointSublinear (x E t a : ℝ)
    (hx : x ≤ E) (ht : x ≤ t) (ha : 0 ≤ a) (ha1 : a ≤ 1) :
    x ≤ (1-a)*E + a*t := by
  nlinarith [mul_le_mul_of_nonneg_left hx (sub_nonneg.mpr ha1)]

theorem adjacentTimes (T u v : ℝ) :
    v*(T-u)+u*(T+v) = (v+u)*T := by ring

theorem platformCover (H Z C T : ℝ) (h : H-C*T ≤ Z) (hu : 2*C*T ≤ H) :
    H/2 ≤ Z := by linarith

#print axioms twoRectangleArea
#print axioms layerArea
#print axioms oddPeriod
#print axioms verticalLattice
#print axioms verticalLatticeFirst
#print axioms tiltedArea
#print axioms columnWidth
#print axioms columnShift
#print axioms insertedShift
#print axioms squareDifference
#print axioms angularLoss
#print axioms noTraceLoss
#print axioms kernelDefect
#print axioms roundProjection
#print axioms squareCompression
#print axioms distanceExpansion
#print axioms firstMomentGap
#print axioms rootMomentGap
#print axioms productCross
#print axioms tangentPower
#print axioms heightBounds
#print axioms quadraticBound
#print axioms shortComparison
#print axioms orders
#print axioms fullWindow
#print axioms truncatedSquare
#print axioms circleBudget
#print axioms scaledBand
#print axioms bandLength
#print axioms laplacePrimitive
#print axioms laplaceEndpoint
#print axioms realGain
#print axioms seamCharge
#print axioms gammaPower
#print axioms balancePair
#print axioms coneRegularization
#print axioms gramBound
#print axioms dualSeam
#print axioms signedLoss
#print axioms budgetAtOrigin
#print axioms poleStep
#print axioms filterThree
#print axioms shapeCoordinates
#print axioms pressureCancellation
#print axioms mixedRate
#print axioms recoverMoment
#print axioms endpointWindow
#print axioms cubicConversion
#print axioms endpointSublinear
#print axioms adjacentTimes
#print axioms platformCover

end ShearRoot316
