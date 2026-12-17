import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Elementary finite identities for OR1–42. -/
noncomputable section
namespace Orbit173

theorem duplicate (s h g w : ℝ) (hs : 0 < s)
    (hb : g ≤ h + w) (hw : s*w ≤ 2*h) :
    s*g ≤ s*h + 2*h := by nlinarith

theorem outerBudget (z b : ℝ) (h : 1 ≤ b)
    (ht : b^6*z ≤ 1) : b^6*z + 1/b ≤ 2 := by
  have h1 : 1/b ≤ 1 := by
    apply (div_le_iff₀ (by linarith : 0 < b)).mpr
    linarith
  linarith

theorem growth (r c v w : ℝ) (h : w ≤ (1+c)*r+c*v) :
    w+v ≤ (1+c)*(r+v) := by linarith

theorem nearUnit (b : ℝ) (hb : 0 ≤ b) (ht : b ≤ 1) :
    (1+b/8)^3 ≤ 1+b := by
  have h1 : b^2 ≤ b := by nlinarith
  have h2 : b^3 ≤ b^2 := by nlinarith [mul_nonneg (sq_nonneg b) (sub_nonneg.mpr ht)]
  linarith

theorem gridCharge : 48+8+2+1+48 = (107 : ℕ) := by decide
theorem denseCharge : 48+8+2+1+4 = (63 : ℕ) := by decide
theorem gridLoss : 96 + 1/4 + (3:ℚ)/4 *107 +5 ≤ 185 := by norm_num
theorem denseLoss : 8 + 1/4 + (3:ℚ)/4 *63 +5 ≤ 61 := by norm_num
theorem rawLoss : 61 + (3:ℚ)/4*160001 ≤ 120062 := by norm_num

theorem quadDrop (x y p q : ℝ) (h : p + q = y) :
    (x+y)^2 - (x+p)^2 = 2*(x+p)*q+q^2 := by rw [← h]; ring

theorem planeUnit (c s f g : ℝ) (h : c*c+s*s=1) :
    (c*f-s*g)^2+(s*f+c*g)^2=f^2+g^2 := by
  linear_combination (f^2+g^2) * h

theorem jointMass (x y a b : ℝ) :
    (x*a+y*b)^2+(y*a-x*b)^2=(a^2+b^2)*(x^2+y^2) := by ring

theorem reverseCap (d p z : ℝ) (hd : d ≤ 2) (hp : 0 ≤ p) (hz : z ≤ d*p) :
    z ≤ 2*p := by nlinarith

theorem dividedFlow (y s u v f j d : ℝ)
    (h : y = (v-u)*s + d*j) :
    (v-u)*s*f+d*j*f=y*f := by rw [h]; ring

theorem jumpInterior (a b x : ℝ) :
    a*x-b*x=(a-b)*x := by ring

theorem timeSlope (a d p q j y : ℝ) (h : y = q-p+d*j) :
    q-p+(d*a-y) = d*(a-j) := by rw [h]; ring

theorem endpointHalf (a b r c : ℝ) (h : b-c ≤ r) (g : c-a ≤ r) :
    b-a ≤ 2*r := by linarith

theorem interpolation (x y r t : ℝ) (hx : x ≤ r) (hy : y ≤ r)
    (ht : 0 ≤ t) (hf : t ≤ 1) : (1-t)*x+t*y ≤ r := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hf) (sub_nonneg.mpr hx),
    mul_nonneg ht (sub_nonneg.mpr hy)]

theorem normCost (a b : ℝ) : (a+b)^2 ≤ 2*(a^2+b^2) := by
  nlinarith [sq_nonneg (a-b)]

theorem normLower (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    a^2+b^2 ≤ (a+b)^2 := by nlinarith

theorem signGain (d t k : ℝ) (ht : 4*t ≤ d) (hk : 4*k ≤ d) :
    d/2 ≤ d-t-k := by linarith

theorem pulse (x y : ℝ) :
    (x-y)^2 + 4*x*y = (x+y)^2 := by ring

theorem energyToSum (a c s j : ℝ) (h : c ≤ j*s) (hv : a ≤ c) :
    a ≤ j*s := by linarith

theorem gram2 (a b r s : ℝ) :
    (a^2*s^2+b^2*r^2)*(r^2+s^2)-(a+b)^2*r^2*s^2 =
      (a*s^2-b*r^2)^2 := by ring

theorem variationalUpper (x b d y : ℝ) (h : y = d*x) (hd : 0 ≤ d) :
    2*b*y-b^2*d ≤ x*y := by
  rw [h]
  nlinarith [mul_nonneg hd (sq_nonneg (b-x))]

theorem equalPrices (x y s : ℝ) (h : (x+y)*s = x) :
    (x+y)^2*s*(1-s)=x*y := by
  linear_combination (y-s*(x+y)) * h

end Orbit173

#print axioms Orbit173.duplicate
#print axioms Orbit173.outerBudget
#print axioms Orbit173.growth
#print axioms Orbit173.nearUnit
#print axioms Orbit173.gridCharge
#print axioms Orbit173.denseCharge
#print axioms Orbit173.gridLoss
#print axioms Orbit173.denseLoss
#print axioms Orbit173.rawLoss
#print axioms Orbit173.quadDrop
#print axioms Orbit173.planeUnit
#print axioms Orbit173.jointMass
#print axioms Orbit173.reverseCap
#print axioms Orbit173.dividedFlow
#print axioms Orbit173.jumpInterior
#print axioms Orbit173.timeSlope
#print axioms Orbit173.endpointHalf
#print axioms Orbit173.interpolation
#print axioms Orbit173.normCost
#print axioms Orbit173.normLower
#print axioms Orbit173.signGain
#print axioms Orbit173.pulse
#print axioms Orbit173.energyToSum
#print axioms Orbit173.gram2
#print axioms Orbit173.variationalUpper
#print axioms Orbit173.equalPrices
