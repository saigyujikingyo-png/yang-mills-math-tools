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
namespace Peakturn302
open Real

/- OB1-6. Scale, entropy and the removed half mass. -/
theorem crossing (u v z : ℝ) (h : u+3*v ≤ z) :
    -2*v ≥ 2*(u-z)/3 := by linarith

theorem entropy (l d a h δ : ℝ) (hl : 0 < l)
    (hd : 1/3 - a/(3*l) - δ ≤ d)
    (hh : h = l + d*l/2) : 7*l/6-a/6-δ*l/2 ≤ h := by
  have hc := mul_le_mul_of_nonneg_right hd hl.le
  have hi : a/(3*l)*l = a/3 := by field_simp
  linarith

theorem excess (u v w : ℝ) (h : 2*w = v+(2*u)^2) :
    w-u^2 = u^2+v/2 := by linarith

theorem sixth (v : ℝ) (h : v ≤ -(1:ℝ)/6) : 1/36 ≤ v^2 := by
  nlinarith [sq_nonneg (v+1/6)]

theorem plateau (p x z : ℝ) (h : p*x ≤ z) :
    p*(x-z) ≤ (1-p)*z := by linarith

theorem twoAtoms (p q a : ℝ) :
    p + q*a^2 - (p+q*a)^2 = p*q*(a-1)^2+(1-p-q)*(p+q*a^2) := by ring

theorem affinityDerivative (p q b : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hb : 1 ≤ b) :
    q*(p+q*b^2)-q*b*(p+q*b) ≤ 0 := by
  nlinarith [mul_nonneg (mul_nonneg hp hq) (sub_nonneg.mpr hb)]

theorem inverseMoment (u : ℝ) (h : 0 ≤ u) : u/(1+u) ≤ 1-exp (-u) := by
  have g : 1+u ≤ exp u := by linarith [Real.add_one_le_exp u]
  rw [exp_neg, div_le_iff₀ (by positivity : 0 < 1+u)]
  have k := mul_le_mul_of_nonneg_left g (inv_nonneg.mpr (exp_pos u).le)
  rw [inv_mul_cancel₀ (exp_pos u).ne'] at k
  linarith

theorem heatRemainder (r s k : ℝ) :
    ((r + s + k) / 2 - (r / 2)^2) - (r / 2)^2 =
    (r+s+k-r^2)/2 := by ring

theorem projectionSignal (p q t : ℝ) (h : q-p ≥ t) :
    2*q-2*p ≥ 2*t := by linarith

theorem peakVariance (t w k m e : ℝ)
    (h : e = t*k/2 + t^2*w/2 + (m/2)^2) :
    e - (m/2)^2 = t*(k+t*w)/2 := by linarith

/- Windows (5)--(12), A1 and L9. -/
theorem removePlateau (a b c : ℝ) (ha : 0 ≤ a) (hb : b ≤ c) :
    a*b-a*c ≤ 0 := by nlinarith

theorem awayMean (b p : ℝ) (hp : 1/2 ≤ p) :
    b^2/2 ≤ p*b^2 := by nlinarith [mul_nonneg (sq_nonneg b) (sub_nonneg.mpr hp)]

theorem quadraticGain (b s R L : ℝ) (hb : 0 ≤ b) (hs : 0 ≤ s)
    (hr : R ≤ s) (hl : 0 < L) :
    2*b*s*R/L - 4*b*s^2/L ≤ -2*b*s^2/L := by
  rw [← sub_div, div_le_div_iff_of_pos_right hl]
  nlinarith [mul_nonneg (mul_nonneg hb hs) (sub_nonneg.mpr hr)]

theorem tiltedWindow (v η h : ℝ) (h1 : v ≤ η/2) (h2 : η ≤ h) :
    v-h ≤ -η/2 := by linarith

theorem keepExponent (s L b R : ℝ) (hs : s ≤ L/4)
    (hb : 0 ≤ b) (hr : 0 ≤ R) (hl : 0 < L) :
    3*b*R/4 ≤ (L-s)*(b*R/L) := by
  rw [← mul_div_assoc, le_div_iff₀ hl]
  nlinarith [mul_nonneg (sub_nonneg.mpr hs) (mul_nonneg hb hr)]

theorem exponentSplit (s a b l v : ℝ) :
    s*a+(l-s)*(a+b)+v=l*a+(l-s)*b+v := by ring

theorem tangentGain (t r c q : ℝ) (h : q*r ≤ 0) :
    q*r-c*(t-r)^2 ≤ -c*(t-r)^2 := by linarith

theorem harmonicTop (x r : ℝ) (hr : 0 < r) :
    2*r + (x^2-r^2)/r ≥ r := by
  have h : (x^2-r^2)/r ≥ -r := by
    rw [ge_iff_le, le_div_iff₀ hr]
    nlinarith [sq_nonneg x]
  linarith

theorem harmonicSide (y r : ℝ) (hy : 0 ≤ y) (hr : y ≤ r) (hp : 0 < r) :
    2*y+(r^2-y^2)/r ≥ r := by
  have h : (r^2-y^2)/r ≥ r-2*y := by
    rw [ge_iff_le,le_div_iff₀ hp]
    nlinarith
  linarith

theorem harmonicAxis (y r : ℝ) (hr : 0 < r) :
    2*y+(0-y^2)/r ≤ 2*y := by
  have h : (0-y^2)/r ≤ 0 := div_nonpos_of_nonpos_of_nonneg (by nlinarith) hr.le
  linarith


/- Score. DS4, DS6--7. -/
theorem scoreTangent (q d : ℝ) :
    d^2*q^2 - 2*d*(d*q)*q + (d*q)^2 = 0 := by ring

theorem scoreDecomposition (q f g d : ℝ) :
    (g-d*f)^2 = (g^2-d^2*q^2) -2*d*(g*f-d*q^2) + d^2*(f^2-q^2) := by ring

theorem scoreMixed (d : ℝ) : |2*d| ≤ 1+d^2 := by
  rw [abs_le]
  constructor <;> nlinarith [sq_nonneg (d+1),sq_nonneg (d-1)]

theorem scoreWeight (d : ℝ) : d^2/(1+d^2) ≤ 1 := by
  exact (div_le_iff₀ (by positivity : 0 < 1+d^2)).mpr (by linarith)

theorem angleSum (d r g f : ℝ) :
    ((r-d)*f)^2 ≤ 2*(g-d*f)^2 + 2*(g-r*f)^2 := by
  nlinarith only [sq_nonneg (2*g-(r+d)*f)]

theorem scoreTail (b x : ℝ) (hb : 1 ≤ b) (hx : b ≤ x) :
    1+x^2 ≤ (1+b^2)*(x-(b-1))^2 := by
  have h₁ : 0 ≤ (2+2*b*(b-1))*(x-b) := by
    have : 0 ≤ b-1 := by linarith
    have hb0 : 0 ≤ b := by linarith
    exact mul_nonneg (by positivity) (sub_nonneg.mpr hx)
  nlinarith only [h₁,sq_nonneg (b*(x-b))]

theorem scoreTailMass (e d g a c : ℝ)
    (h₁ : d ≤ g + c) (h₂ : g ≤ 2*a+2*e) :
    d ≤ 2*a+2*e+c := by linarith

theorem projectedCost (x y u v : ℝ) :
    (x+y+u+v)^2 ≤ 4*(x^2+y^2+u^2+v^2) := by
  nlinarith only [sq_nonneg (x-y),sq_nonneg (x-u),sq_nonneg (x-v),
    sq_nonneg (y-u),sq_nonneg (y-v),sq_nonneg (u-v)]

theorem derivativeVariance (p d z a : ℝ) :
    p*(d-a)^2-p*(z-a)^2=p*(d^2-z^2)-2*a*p*(d-z) := by ring

theorem negativePart (b x : ℝ) :
    -x-b ≤ max (-x-b) 0 := le_max_left _ _

/- W6--10. -/
theorem removedMass (p a q : ℝ) (hp : a ≤ p) (hq : q ≤ a/2) :
    a/2 ≤ p-q := by linarith

theorem pigeonMass (s f h m : ℝ) (h₁ : h ≤ s*f) (h₂ : s ≤ m)
    (h₃ : 0 ≤ f) : h ≤ m*f := h₁.trans (mul_le_mul_of_nonneg_right h₂ h₃)

theorem interpolationThreshold (g k p : ℝ)
    (hk : g ≤ k) (hp : 0 ≤ p) :
    g*p ≤ k*p := mul_le_mul_of_nonneg_right hk hp

theorem intervalRemainder (s h d : ℝ) (hs : h/2 ≤ s) (hd : d ≤ h/6) :
    h/3 ≤ s-d := by linarith

theorem localDyadic (v f g e : ℝ) (hv : v ≤ f+e) (he : 4*e ≤ v)
    (hg : g ≤ 2*v+e) : g ≤ 3*f := by linarith

theorem restoreBin (v f g : ℝ) (hv : v/2 ≤ g) (hg : g ≤ 3*f) :
    v ≤ 6*f := by linarith

theorem restoreWindow (w f t r : ℝ) (hw : f ≤ w+t+r)
    (ht : t ≤ f/4) (hr : r ≤ f/4) : f/2 ≤ w := by linarith

theorem countBins (n p w : ℝ) (hp : 0 < p) (hw : w ≤ n*p) :
    w/p ≤ n := (div_le_iff₀ hp).mpr hw


/- S1, S5--7, E1--5. Scalar identities only. -/
theorem clipTail (q x y c : ℝ) (hq : 0 ≤ q) (hx : q*x ≤ c) (hy : y ≤ x) :
    q*y ≤ c := (mul_le_mul_of_nonneg_left hy hq).trans hx

theorem fourRadius (j b z : ℝ) (t : j ≤ b) (s : 0 ≤ z) :
    j*z ≤ b*z := mul_le_mul_of_nonneg_right t s

theorem squareDenominator (b t : ℝ) :
    (1 + b*t)^2 ≤ 2 + 2*b^2*t^2 := by nlinarith only [sq_nonneg (1-b*t)]

theorem quantileSegment (x y : ℝ) :
    ((x+y)/2-x)^2/2+(y-(x+y)/2)^2/2=(y-x)^2/4 := by ring

theorem normalizePosterior (x y z w d : ℝ)
    (hx : |x-y| ≤ d) (hz : |z-w| ≤ d) : |(x-z)-(y-w)| ≤ 2*d := by
  rw [abs_le] at hx hz ⊢
  constructor <;> linarith

theorem posteriorBound (x y : ℝ) (hy : 0 ≤ y) :
    min 1 ((x+y)^2) ≤ 2*x^2+2*y := by
  by_cases h : 1 ≤ y
  · exact (min_le_left _ _).trans (by nlinarith [sq_nonneg x])
  · exact (min_le_right _ _).trans (by nlinarith [sq_nonneg (x-y)])

theorem liftRight (x b q c : ℝ) :
    c*(x*b/q) = x*b*(c/q) := by ring

theorem liftedMass (u v c : ℝ) (hc : 0 ≤ c) :
    (√(c*u)-√(c*v))^2 = c*(√u-√v)^2 := by
  rw [Real.sqrt_mul hc, Real.sqrt_mul hc, ← mul_sub, mul_pow, Real.sq_sqrt hc]

theorem mixedLoss (x y b : ℝ) (hx : x ≤ b) (hy : y ≤ b) :
    x+y ≤ 2*b := by linarith

theorem repeatPair (x y : ℝ) :
    2-2*(1-x/2)*(1-y/2) = x+y-x*y/2 := by ring

theorem repeatLoss (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    2-2*(1-x/2)*(1-y/2) ≤ x+y := by nlinarith

theorem energySlope (w v d s : ℝ) (h : d = 2*v) :
    s*d + w = w + 2*v*s := by rw [h]; ring

theorem halfExponent (v c h d κ : ℝ) (h₁ : κ = v*d/2) (h₂ : 2*v*c = h) :
    4*κ*c = h*d := by rw [h₁, ← h₂]; ring

theorem posteriorVariance (x y z : ℝ) :
    (x-z)^2 = (x-y)^2 + 2*(x-y)*(y-z) + (y-z)^2 := by ring

theorem binaryAffinityBound (x y : ℝ) (h : x ≤ y) (a : 0 ≤ x) :
    min (x*x) (y*y) = x*x := min_eq_left (by nlinarith)

#print axioms crossing
#print axioms entropy
#print axioms excess
#print axioms sixth
#print axioms plateau
#print axioms twoAtoms
#print axioms affinityDerivative
#print axioms inverseMoment
#print axioms heatRemainder
#print axioms projectionSignal
#print axioms peakVariance
#print axioms removePlateau
#print axioms awayMean
#print axioms quadraticGain
#print axioms tiltedWindow
#print axioms keepExponent
#print axioms exponentSplit
#print axioms tangentGain
#print axioms harmonicTop
#print axioms harmonicSide
#print axioms harmonicAxis
#print axioms scoreTangent
#print axioms scoreDecomposition
#print axioms scoreMixed
#print axioms scoreWeight
#print axioms angleSum
#print axioms scoreTail
#print axioms scoreTailMass
#print axioms projectedCost
#print axioms derivativeVariance
#print axioms negativePart
#print axioms removedMass
#print axioms pigeonMass
#print axioms interpolationThreshold
#print axioms intervalRemainder
#print axioms localDyadic
#print axioms restoreBin
#print axioms restoreWindow
#print axioms countBins
#print axioms clipTail
#print axioms fourRadius
#print axioms squareDenominator
#print axioms quantileSegment
#print axioms normalizePosterior
#print axioms posteriorBound
#print axioms liftRight
#print axioms liftedMass
#print axioms mixedLoss
#print axioms repeatPair
#print axioms repeatLoss
#print axioms energySlope
#print axioms halfExponent
#print axioms posteriorVariance
#print axioms binaryAffinityBound

end Peakturn302
