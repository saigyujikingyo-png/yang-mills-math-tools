import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Window195

/- Wilson wall tests. -/



theorem erasePair (x y z w t s : ℝ) (h : t - s ≤ x + y + z - w)
    (hw : -s ≤ w) : (t-2*s)/3 ≤ x ∨ (t-2*s)/3 ≤ y ∨ (t-2*s)/3 ≤ z := by
  by_cases hx : (t-2*s)/3 ≤ x
  · exact Or.inl hx
  by_cases hy : (t-2*s)/3 ≤ y
  · exact Or.inr (Or.inl hy)
  exact Or.inr (Or.inr (by linarith))

theorem lowPart (k m r : ℝ) (hm : 0 < m) (hk : 0 < k)
    (hh : m ≤ r * k) : k ≤ r * k^2 / m := by
  rw [le_div_iff₀ hm]
  nlinarith [mul_le_mul_of_nonneg_left hh hk.le]

theorem hsCut (s t q p : ℝ) (hs : 0 ≤ s) (h : s ≤ t+q)
    (hp : p ≤ s^2) : p ≤ (t+q)^2 := by
  nlinarith [mul_le_mul_of_nonneg_left h hs]

theorem endsOnly (e x y a : ℝ) (hx : x^2 ≤ e) (hy : y^2 ≤ e)
    (h : a ≤ x*y) : a ≤ e := by nlinarith [sq_nonneg (x-y)]

theorem poissonBound (x m y z : ℝ) (hx : 0 ≤ x) (hz : z ≤ 1)
    (hm : x ≤ m) (h : y = z+(1-z)*x) :
    z ≤ y ∧ y ≤ z+(1-z)*m := by constructor <;> nlinarith

theorem rateTail (p z c q : ℝ) (hc : 0 < c) (hz : 0 < z)
    (h : p*(z*c) ≤ q*c) : p ≤ q/z := by
  rw [le_div_iff₀ hz]
  exact le_of_mul_le_mul_right (by linarith) hc

theorem variational (x y r : ℝ) (h : r ≥ x^2) :
    2*x*y-y^2 ≤ r := by nlinarith [sq_nonneg (x-y)]

theorem binaryGap (x y : ℝ) (h : 1 ≤ y) (hx : 0 ≤ x) :
    x / (x + y) ≤ x := by
  rw [div_le_iff₀ (by linarith : 0 < x+y)]
  nlinarith

theorem twoTicket (x y z w r : ℝ) (hx : 0 < x) (hy : 0 < y)
    (hz : 0 < z) (hw : 0 < w) (hr : 0 < r) :
    (r*x*y)/(r*x*y+z*w) = (r*(x*y/(z*w)))/(1+r*(x*y/(z*w))) := by
  field_simp
  ring

theorem crossLog (aa av va vv f g : ℝ) (he : f = aa - va)
    (hg : g = av - vv) : aa + vv - av - va = f - g := by linarith

theorem realShift (d b m : ℝ) (hd : 0 ≤ d) (hb : 0 < b)
    (hm : d ≤ (1+b)*m) (hn : 0 ≤ m) : d/(1+b+d) ≤ m := by
  rw [div_le_iff₀ (by linarith : 0 < 1+b+d)]
  nlinarith

theorem middleMass (a : ℝ) (ha : 0 ≤ a) (hh : a ≤ 1/128) :
    2*a/(1-a) ≤ 3*a := by
  rw [div_le_iff₀ (by linarith : 0 < 1-a)]
  nlinarith

theorem topVariance (d p : ℝ) (hd : 0 ≤ d) (hp : (2+d)*p=1)
    (hn : 0 < p) : p ≤ 1/2 ∧ p/2 ≤ p*(1-p) := by
  have h : p ≤ 1/2 := by nlinarith
  constructor <;> nlinarith

theorem flowBound (a p u b : ℝ) (ha : a < 1) (hp : 0 < p) (hp' : p ≤ 1/2)
    (hu : 0 ≤ u) (hb : b ≤ p*(2*u/(1-a))) :
    b/(p*(1-p)) ≤ 4*u/(1-a) := by
  have h1 : 0 < 1-a := by linarith
  have h2 : 0 < 1-p := by linarith
  rw [div_le_iff₀ (mul_pos hp h2)]
  apply le_trans hb
  rw [← mul_div_assoc,div_mul_eq_mul_div,div_le_div_iff_of_pos_right h1]
  nlinarith [mul_nonneg (mul_nonneg hp.le hu) (show 0 ≤ 1/2-p by linarith)]

theorem disks (a : ℝ) (ha : 0 ≤ a) (hh : a ≤ 1/128) :
    16*a - (16*a)^2/2*(8/7) ≥ 12*a ∧ 2*(8/7)*a/(1-a) ≤ 4*a := by
  constructor
  · nlinarith
  · rw [div_le_iff₀ (by linarith : 0 < 1-a)]
    nlinarith

#print axioms erasePair
#print axioms lowPart
#print axioms hsCut
#print axioms endsOnly
#print axioms poissonBound
#print axioms rateTail
#print axioms variational
#print axioms binaryGap
#print axioms twoTicket
#print axioms crossLog
#print axioms realShift
#print axioms middleMass
#print axioms topVariance
#print axioms flowBound
#print axioms disks

end Window195
