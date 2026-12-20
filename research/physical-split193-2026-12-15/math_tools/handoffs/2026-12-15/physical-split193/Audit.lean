import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Window193

/- A stepped cut, four local walls and the loss of a common predictor. -/

theorem bayes (a b c d x : ℝ) :
    a - d = (a-x) + (x-b) + (b-c) + (c-d) := by ring

theorem normalized (a b k q j x y z : ℝ)
    (pa : 0 < a) (pb : 0 < b) (pk : 0 < k)
    (pq : 0 < q) (pj : 0 < j)
    (hx : x = j / (a/b)) (hy : y = a/k) (hz : z = q/b) :
    k/q * (x*y*z) = j := by
  rw [hx,hy,hz]
  field_simp

theorem loss (z l₁ l₂ l₃ j d u : ℝ)
    (h : z = j - l₁ - l₂ - l₃)
    (h₁ : l₁ ≤ u) (h₂ : l₂ ≤ u) (h₃ : l₃ ≤ u) (hj : j ≥ d) :
    z ≥ d - 3*u := by linarith

theorem common_loss (z₁ z₂ z₃ z₄ m : ℝ)
    (h₁ : m ≤ 1/8 - z₁) (h₂ : m ≤ 1/8 - z₂)
    (h₃ : m ≤ 1/8 - z₃) (h₄ : m ≤ 1/8 - z₄) :
    4*m ≤ 1/2 - (z₁+z₂+z₃+z₄) := by linarith

theorem fourth_jensen (x y : ℝ) :
    4*x^3*y - 3*x^4 ≤ y^4 := by
  have h := mul_nonneg (sq_nonneg (y-x)) (add_nonneg (sq_nonneg (y+x)) (mul_nonneg (by norm_num : (0:ℝ) ≤ 2) (sq_nonneg x)))
  linarith

theorem fourth_jensen_2 (x y : ℝ) :
    ((x+y)/2)^4 ≤ (x^4+y^4)/2 := by
  linarith [fourth_jensen ((x+y)/2) x, fourth_jensen ((x+y)/2) y]

theorem bounded_tail (p c m : ℝ) (hm : 0 < m)
    (h : 4*(p^4) ≤ c/m) : m*p^4 ≤ c/4 := by
  have h' := (le_div_iff₀ hm).mp h
  linarith

theorem moving (k q z l : ℝ) (hk : k ≥ -l) (hq : q ≤ z) :
    k-q+z ≥ -l := by linarith

theorem envelope (x y z w c : ℝ)
    (h : x-y ≥ c) (h' : z ≥ x-w) : z-(y+w) ≥ c-2*w := by linarith

theorem doob (m e h : ℝ) (he : 1 < e) (hm : m ≤ 1+h+m/e) :
    m ≤ e/(e-1)*(1+h) := by
  have hp : 0 < e := by linarith
  have hp' : 0 < e-1 := by linarith
  field_simp at hm ⊢
  linarith

theorem short_target (v c u b : ℝ)
    (h : 0 < b) (hk : v ≥ u*(1/8-c)) (h' : b = u/16)
    (hc : c < 1/16) : b < v := by
  have hu : 0 < u := by linarith
  nlinarith

theorem scale (h c t d : ℝ) (ht : h^3 * t = c^3)
    (h' : d ≥ t/16) (hp : 0 < h) : h^3 * d ≥ c^3/16 := by
  have f := mul_le_mul_of_nonneg_left h' (show 0 ≤ h^3 by positivity)
  linarith

theorem rank (z e p r : ℝ) (hz : 0 < z) (h : 1-p ≤ e+r/z) :
    (1-p-e)*z ≤ r := by
  apply (le_div_iff₀ hz).mp
  linarith

#print axioms bayes
#print axioms normalized
#print axioms loss
#print axioms common_loss
#print axioms fourth_jensen
#print axioms fourth_jensen_2
#print axioms bounded_tail
#print axioms moving
#print axioms envelope
#print axioms doob
#print axioms short_target
#print axioms scale
#print axioms rank

end Window193
