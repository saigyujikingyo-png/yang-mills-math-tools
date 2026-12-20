import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Window197

/- Wilson link tests. -/





theorem crossed (x y u v t : ℝ)
    (h : x - u < t) (g : y - v < t) : x - v < t ∨ y - u < t := by
  by_cases a : x - v < t
  · exact Or.inl a
  · exact Or.inr (by linarith)

theorem crossedSquare (e x y w : ℝ)
    (a : e^2 ≤ 2*x) (b : x ≤ y+w) : e^2 ≤ 2*y+2*w := by linarith

theorem etaLoss (c η : ℝ) (l : η < c/2) :
    η-c < -c/2 := by linarith

theorem twoRootJensen (x y p : ℝ) (h : 0 ≤ p) (hp : p ≤ 1) :
    (p*x+(1-p)*y)^2 ≤ p*x^2+(1-p)*y^2 := by
  nlinarith only [mul_nonneg (mul_nonneg h (sub_nonneg.mpr hp)) (sq_nonneg (x-y))]

theorem priorGap (v h : ℝ) (hv : 0 < v) (hh : 0 < h) :
    0 < h/(40*v) := by positivity

theorem logTest (k q a b c d t z : ℝ)
    (l : k - q ≥ t) (g : k-a ≤ z) (w : b-c ≥ -z)
    (eq : a-q = d-b) : d-c ≥ t-2*z := by linarith

theorem bayesSwap (joint m n base : ℝ)
    (a : 0 < joint) (b : 0 < m) (c : 0 < n) (d : 0 < base) :
    (joint/m)/(n/base) = (joint/n)/(m/base) := by
  field_simp

theorem trueLogScore (a b c d t z : ℝ)
    (a1 : a-b ≥ t) (a2 : c-d ≥ -z) :
    a-b+(c-d) ≥ t-z := by linarith

theorem countAtOnce (j x y t z M : ℝ)
    (a : x ≥ M*(t-2*z)) (b : x ≤ j+y+M*z) :
    j+y ≥ M*(t-3*z) := by linarith

theorem tailThreshold (j y t z M : ℝ)
    (a : j ≥ M*(t-3*z)) (b : j ≤ y+z) :
    y ≥ M*(t-3*z)-z := by linarith

theorem absoluteEnvelope (x e r t : ℝ)
    (a : 1 ≤ x+e) (b : x ≤ r*t) :
    1 ≤ e+r*t := by linarith

theorem reverseBayes (π l m n : ℝ) (p : 0 < π) (q : 0 < l)
    (r : 0 < m) (s : 0 < n) :
    (π*l/m) / (π*l/n) = n/m := by field_simp

theorem replacementRatio (π l m f g : ℝ) (p : 0 < π) (q : 0 < l)
    (r : 0 < m) (z : 0 < f) (w : 0 < g) :
    (π*l/m) / (π*l*f/(m*g)) = g/f := by field_simp

theorem posteriorStep (a b c : ℝ) (g : 0 < b) (h : 0 < c) :
    a / b * (b/c) = a/c := by field_simp

theorem posteriorEnd (a b : ℝ) (g : 0 ≤ a) (h : 0 < b) (k : b ≤ 1) :
    a ≤ a/b := by
  rw [le_div_iff₀ h]
  nlinarith

theorem weightedSquare (x y : ℝ) :
    x^2 + y^2 ≥ 2*x*y := by nlinarith [sq_nonneg (x-y)]

theorem renormalization (p r s w : ℝ)
    (t : w^2 = p*s^2) :
    (w/r)^2 = p*(s/r)^2 := by
  rw [div_pow, div_pow, t]
  ring

theorem geometricMeanTwo (a b u v : ℝ) (ha : 0 ≤ a)
    (hu : u^2 ≤ a) (hv : v^2 ≤ b) :
    (u*v)^2 ≤ a*b := by
  rw [mul_pow]
  exact mul_le_mul hu hv (sq_nonneg _) ha

theorem lossWithMixtures (a b p : ℝ) (hp : 0 < p) (hp' : p < 1) :
    (a+b)^2 ≤ a^2/p+b^2/(1-p) := by
  have hl : 0 < 1-p := by linarith
  field_simp
  nlinarith only [sq_nonneg ((1-p)*a-p*b)]

theorem heavyTail (ξ a e : ℝ) (h : 1 ≤ 1-ξ+e+ξ*a)
    (g : a ≤ 1/2) (hξ : 0 ≤ ξ) : ξ ≤ 2*e := by nlinarith

theorem parityCost (m T v : ℝ) (h : v = m*T) :
    v-T = (m-1)*T := by rw [h]; ring

theorem widthConversion (d h v : ℝ)
    (ha : 0 < d) (hb : 0 < h) (he : h = v) :
    (1 + d/v)/(h*(d+h)) = 1/h^2 := by
  rw [← he]
  field_simp
  ring

#print axioms crossed
#print axioms crossedSquare
#print axioms etaLoss
#print axioms twoRootJensen
#print axioms priorGap
#print axioms logTest
#print axioms bayesSwap
#print axioms trueLogScore
#print axioms countAtOnce
#print axioms tailThreshold
#print axioms absoluteEnvelope
#print axioms reverseBayes
#print axioms replacementRatio
#print axioms posteriorStep
#print axioms posteriorEnd
#print axioms weightedSquare
#print axioms renormalization
#print axioms geometricMeanTwo
#print axioms lossWithMixtures
#print axioms heavyTail
#print axioms parityCost
#print axioms widthConversion

end Window197
