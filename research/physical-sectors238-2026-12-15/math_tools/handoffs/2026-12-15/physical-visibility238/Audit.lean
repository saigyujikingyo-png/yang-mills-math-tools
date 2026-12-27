import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Scalar identities only. See README.md for the measure and Wilson arguments. -/
noncomputable section
namespace Visibility238

theorem orientationComplement (r a b : ℝ) (hr : 0 < r) :
    (1 - (a-r*b)/(1+r))/2 + (1 - (b-r⁻¹*a)/(1+r⁻¹))/2 = 1 := by
  have h₁ : 0 < 1 + r := by positivity
  have h₂ : 0 < 1 + r⁻¹ := by positivity
  field_simp
  ring

theorem reverseDefect (a : ℝ) :
    1 - a^2 = 4*((1-a)/2)*(1-(1-a)/2) := by ring

theorem twoReturns (p : ℝ) : 2*(p*(1-p)+(1-p)*p) = 4*p*(1-p) := by ring

theorem signedDisagreement (p a : ℝ) (hm : a ≤ 1 - p) :
    p ≤ 1 - a := by linarith

theorem reverseBound (p : ℝ) : 4*p*(1-p) ≤ 4*p := by nlinarith [sq_nonneg p]

theorem doobTriangle (a b m : ℝ) (ha : a^2 ≤ 4*m) (hb : b^2 ≤ m) :
    (a+b)^2 ≤ 9*m := by nlinarith [sq_nonneg (a-2*b)]

theorem scoreBudget (m d b : ℝ) (hd : d ≤ 9*m) (hb : b ≤ (5/4)*m)
    : 4^2*d+b ≤ (581/4)*m := by linarith

theorem jointDeficit (a b c : ℝ) (ha : a ≤ 1) (hb : b ≤ 1) (hc : c ≤ 1)
    (ha' : 0 ≤ a) (hb' : 0 ≤ b) (hc' : 0 ≤ c) :
    c ≤ (1-a)*(1-b) + (a+b)*c := by
  nlinarith [mul_nonneg (mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb))
     (sub_nonneg.mpr hc), mul_nonneg (mul_nonneg ha' hb') hc']

theorem cornerTail (p u r : ℝ) (hp : 0 < p) (h : p^4 / 2 ≤ r^2*u*p) :
    p^3 ≤ 2*r^2*u := by
  apply (mul_le_mul_iff_left₀ hp).mp
  nlinarith

theorem firstStep (g p a : ℝ) (h : a = (g+p)/5) (hp : p ≤ 4) :
    (1-g)/10 ≤ (1-a)/2 := by linarith

theorem moments (D : ℝ) : D/25 - (D/5)^2 = D*(1-D)/25 := by ring

theorem endpointZero (x t : ℝ) (hx : 0 ≤ x) (ht : x ≤ t) :
    x*(x-t) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos hx (by linarith)

theorem endpointOne (x t : ℝ) (hx : x ≤ 1) (ht : t ≤ x) :
    x*(x-t) ≤ 1-t := by nlinarith

theorem quadraticMinorant (x t b : ℝ) (hx : x ≤ t) (hb : t ≤ b) :
    (b-t)^2 - (x-b)^2 ≤ 0 := by nlinarith

theorem cantelliCertificate (m v t b : ℝ) (hb : b*(m-t) = v-t*m) :
    ((b-t)^2 - (v-2*b*m+b^2)) * (v-2*m*t+t^2) = (m-t)^2*(b-t)^2 := by
  linear_combination -(b*(m-t)-(v-t*m)) * hb

theorem crossing (D t : ℝ) :
    D/25 - t*D/5 - (D/5-t) = (25*t-D*(4+5*t))/25 := by ring

theorem firstAtom (m v t : ℝ) (h : t ≠ 0) (h' : 1-t ≠ 0) :
    ((m-v)/(t*(1-t)))*t + (v-m*t)/(1-t) = m ∧
    ((m-v)/(t*(1-t)))*t^2 + (v-m*t)/(1-t) = v := by
  constructor <;> field_simp <;> ring

theorem secondAtom (m v t b : ℝ) (h : b-t ≠ 0) (hb : b*(m-t) = v-t*m) :
    t + (m-t)/(b-t)*(b-t) = m ∧
    t^2 + (m-t)/(b-t)*(b^2-t^2) = v := by
  constructor
  · field_simp
    ring
  · field_simp
    linear_combination (b-t) * hb

theorem highTemperature (D : ℝ) :
    D/25 - 2*(D/5)/5 + (1/5)^2 = (1-D)/25 := by ring

theorem integratedCost (x y z w a : ℝ) (h : a = w-z-y+x) :
    (y+z)-(x+w) = -a := by linarith

theorem logistic (r a : ℝ) (h : 0 < r) (ha : 1 ≤ a) (hr : 1 ≤ a*r) :
    1/(1+a) ≤ r/(1+r) := by
  have hp : 0 < 1+a := by linarith
  have hq : 0 < 1+r := by linarith
  apply (div_le_div_iff₀ hp hq).mpr
  linarith

theorem constantResidual (q a : ℝ) (h : a = (4+q)/5) :
    (a - 4/5)^2 = q^2/25 := by rw [h]; ring

theorem weightedSecondPower (D : ℝ) :
    (1 - 2*(D/5)+D/25) = (1-D/5) - (D/5-D/25) := by ring

theorem thirdMoment (m v w : ℝ) :
    m-10*v+25*w = 25*(w-2*v/5+m/25) := by ring

theorem sweepBound (b l e : ℝ) (h : l^2 + e ≤ 2*b*l) :
    e ≤ b^2 := by nlinarith [sq_nonneg (b-l)]

theorem sweepHit (b l e : ℝ) (he : 0 ≤ e) (h : l^2 + e ≤ 2*b*l) :
    l^2 + e ≤ 4*b^2 := by nlinarith [sq_nonneg (l-2*b)]

theorem deficitSquare (v : ℝ) :
    1 - v^2 ≤ 2*(1-v) := by nlinarith [sq_nonneg (v-1)]

theorem projectionNorm (a b c : ℝ) (h : a-b = c) :
    a^2-b^2+c^2 = 2*a*c := by rw [← h]; ring

end Visibility238

#print axioms Visibility238.orientationComplement
#print axioms Visibility238.reverseDefect
#print axioms Visibility238.twoReturns
#print axioms Visibility238.signedDisagreement
#print axioms Visibility238.reverseBound
#print axioms Visibility238.doobTriangle
#print axioms Visibility238.scoreBudget
#print axioms Visibility238.jointDeficit
#print axioms Visibility238.cornerTail
#print axioms Visibility238.firstStep
#print axioms Visibility238.moments
#print axioms Visibility238.endpointZero
#print axioms Visibility238.endpointOne
#print axioms Visibility238.quadraticMinorant
#print axioms Visibility238.cantelliCertificate
#print axioms Visibility238.crossing
#print axioms Visibility238.firstAtom
#print axioms Visibility238.secondAtom
#print axioms Visibility238.highTemperature
#print axioms Visibility238.integratedCost
#print axioms Visibility238.logistic
#print axioms Visibility238.constantResidual
#print axioms Visibility238.weightedSecondPower
#print axioms Visibility238.thirdMoment
#print axioms Visibility238.sweepBound
#print axioms Visibility238.sweepHit
#print axioms Visibility238.deficitSquare
#print axioms Visibility238.projectionNorm
