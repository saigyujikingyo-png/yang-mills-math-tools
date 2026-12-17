import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Finite scalar audits for PU1–22. No physical hypotheses are axioms. -/
noncomputable section
namespace Pivot180

theorem scoreRate :
    (1:ℝ) / 192 - 17 / 4096 = 13 / 12288 := by norm_num

theorem scoreGap (t e : ℝ) (h : e^2/4 ≤ t) (he : 0 < e) :
    t/3 + e^2/64 < t/2 := by nlinarith [sq_pos_of_pos he]

theorem opposite (x y t : ℝ) (h : x + y = t) (hx : x < t/2) :
    t/2 < y := by linarith

theorem rateBeatsLabels (D u : ℝ) (h : 10^6 < D*u) :
    1 < 13*D*u/49152 := by linarith

theorem crowdCharge (h : ℝ) (h0 : 0 ≤ h) :
    (1+h)/(2+h) ≤ 1 := by
  rw [div_le_iff₀ (by positivity : 0 < 2+h)]
  linarith

theorem centerLoss (l e d : ℝ) (hl : 0 ≤ l) (hd : d ≤ e) :
    l*d ≤ l*e := by exact mul_le_mul_of_nonneg_left hd hl

theorem oneReport (a b s t : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h1 : a^2 ≤ s) (h2 : b^2 ≤ t) :
    (a-b)^2 ≤ s+t := by nlinarith [mul_nonneg ha hb]

theorem groupSum (x b a c : ℝ)
    (h : x^2 ≤ a+x*(b+c)) : x^2 ≤ 2*a+2*b^2+2*c^2 := by
  nlinarith [sq_nonneg (x-b-c), sq_nonneg (b-c)]

theorem taper (x y t : ℝ) (hy : -1 ≤ y) (ht : t ≤ 1) :
    x-y ≤ x-t*y+(1-t) := by nlinarith [mul_nonneg (sub_nonneg.mpr ht) (show 0 ≤ y+1 by linarith)]

theorem massRatio (p q a : ℝ) (h : 0 < q) (h1 : a*q ≤ p) :
    a ≤ p/q := by rwa [le_div_iff₀ h]

theorem sphereInside (x y z a : ℝ) (h : z ≤ x+y)
    (h1 : x ≤ a/4) (h2 : y ≤ 3*a/4) : z ≤ a := by linarith

theorem sphereOutside (x y z a : ℝ) (h : z ≤ x+y)
    (h1 : x ≤ a/4) (h2 : y ≤ a) : z ≤ 5*a/4 := by linarith

theorem medianSecond (m s : ℝ) (h : 2*m^2 ≤ s) :
    m^2 ≤ s-m^2 := by linarith

theorem signPair (x y : ℝ) :
    ((x+y)^2 + (x-y)^2)/2 = x^2+y^2 := by ring

end Pivot180

#print axioms Pivot180.scoreRate
#print axioms Pivot180.scoreGap
#print axioms Pivot180.opposite
#print axioms Pivot180.rateBeatsLabels
#print axioms Pivot180.crowdCharge
#print axioms Pivot180.centerLoss
#print axioms Pivot180.oneReport
#print axioms Pivot180.groupSum
#print axioms Pivot180.taper
#print axioms Pivot180.massRatio
#print axioms Pivot180.sphereInside
#print axioms Pivot180.sphereOutside
#print axioms Pivot180.medianSecond
#print axioms Pivot180.signPair
