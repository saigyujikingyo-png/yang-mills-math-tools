import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Data.Real.Basic

/- Finite algebra used in EC3, EC7–9, EC19–24, EC31–32, EC40, EC43–48.
   No assertion here about infinite-dimensional transfer operators. -/
noncomputable section
namespace Echo174

theorem bridgeCost (w v : ℝ) : w^2 ≤ 2*w*v+(w-v)^2 := by
  nlinarith [sq_nonneg v]

theorem threePowers (x : ℝ) :
    (x^2-x)^2 = x^4-2*x^3+x^2 := by ring

theorem smallRoot (x e : ℝ) (h : x ≤ 1/2) (he : |x^2-x| ≤ e) :
    |x| ≤ 2*e := by
  rw [abs_le] at he ⊢
  constructor
  · nlinarith [sq_nonneg x]
  · by_cases hp : 0 ≤ x
    · nlinarith [mul_nonneg hp (sub_nonneg.mpr h)]
    · linarith

theorem highRoot (x e : ℝ) (h : 1/2 ≤ x) (he : |x^2-x| ≤ e) :
    |x-1| ≤ 2*e := by
  rw [abs_le] at he ⊢
  by_cases hp : x ≤ 1
  · constructor
    · nlinarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hp)]
    · linarith
  · constructor
    · linarith
    · nlinarith [mul_nonneg (sub_nonneg.mpr h)
        (sub_nonneg.mpr (le_of_not_ge hp))]

theorem weightedSquare (w r : ℝ) (h : 0 ≤ w) (k : w ≤ 1) :
    w^2*r^2 ≤ w*r^2 := by
  have h1 : w^2 ≤ w := by nlinarith
  exact mul_le_mul_of_nonneg_right h1 (sq_nonneg r)

theorem productStep (a b x y : ℝ) :
    a*b-x*y = a*(b-y)+(a-x)*y := by ring

theorem splitArm (x y : ℝ) : 2*x*y ≤ x^2+y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem moment (p q x y : ℝ) :
    (p+q)*(p*x^2+q*y^2)-(p*x+q*y)^2=p*q*(x-y)^2 := by ring

theorem rankTrim (r t u : ℝ) (hu : 0 ≤ u) (ht : 4*r*t ≤ u) :
    4*r*(t*u) ≤ u^2 := by
  nlinarith [mul_le_mul_of_nonneg_right ht hu]

theorem rankAbsorb (u a b : ℝ) (h : u ≤ a+u/2+b) :
    u ≤ 2*a+2*b := by linarith

theorem graphCost (x y : ℝ) : x^2 ≤ (x-y)^2+2*x*y := by
  nlinarith [sq_nonneg y]

theorem graphExponent : (1:ℚ)/6-1/16 = 5/48 := by norm_num

theorem times (k n d t r : ℝ)
    (ht : t = 1/2-n*d) (hr : r = 1/2-k*d/2) :
    (n+k/2)*d+t+r=1 := by rw [ht,hr]; ring

theorem halfGram (t u v a : ℝ) :
    v*(t-2*a*u+a^2*v) = (t*v-u^2)+(u-a*v)^2 := by ring

theorem armCovariance (x y : ℝ) :
    (1-2*x+y)-(1-x)^2 = y-x^2 := by ring

theorem scaledCovariance (t u v : ℝ) (ht : 0 < t) (hv : 0 < v) :
    t-u^2/v = t*(v/t-(u/t)^2)/(v/t) := by
  field_simp

theorem entropySlope (x y : ℝ) (h : x ≤ (1+x)*y) :
    0 ≤ (1+x)*y/2 + (1+x/2) - (1+x) := by linarith

theorem entropyHalf (u a z : ℝ) (h : u ≤ (a+u/2)*z) :
    u*z/2 ≤ (a+u)*z-u := by linarith

theorem additionalLog (q d : ℝ) (h : 1 ≤ d*(q-1)) :
    2*q-1 ≤ (2+d)*(q-1) := by linarith

end Echo174
#print axioms Echo174.bridgeCost
#print axioms Echo174.threePowers
#print axioms Echo174.smallRoot
#print axioms Echo174.highRoot
#print axioms Echo174.weightedSquare
#print axioms Echo174.productStep
#print axioms Echo174.splitArm
#print axioms Echo174.moment
#print axioms Echo174.rankTrim
#print axioms Echo174.rankAbsorb
#print axioms Echo174.graphCost
#print axioms Echo174.graphExponent
#print axioms Echo174.times
#print axioms Echo174.halfGram
#print axioms Echo174.armCovariance
#print axioms Echo174.scaledCovariance
#print axioms Echo174.entropySlope
#print axioms Echo174.entropyHalf
#print axioms Echo174.additionalLog
