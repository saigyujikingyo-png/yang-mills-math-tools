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

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Walls233

/- No model of the Wilson integrals in this file. -/

open Finset
variable {ι κ : Type*}



theorem signOrbitNormal (a b p q : ℝ) (h : p+q ≠ 0) :
    p*(a-(p*a-q*b)/(p+q))=q*(b+(p*a-q*b)/(p+q)) := by
  field_simp
  ring

theorem orbitLoss (p q : ℝ) (h : p+q ≠ 0) :
    p*(1-(p-q)/(p+q))^2+q*(1+(p-q)/(p+q))^2=4*p*q/(p+q) := by
  field_simp
  ring

theorem orbitOdd (p q : ℝ) : (p-q)/(p+q) = -(q-p)/(q+p) := by
  rw [add_comm q p, neg_sub]

theorem twoEvent (u v : ℝ) :
    (1-(u-v))^2 ≤ 2*(1-u)^2+2*v^2 := by
  nlinarith [sq_nonneg (1-u-v)]

theorem weightedMark (m x : ℝ) (a : 0 ≤ m) (b : m ≤ 1)
    (c : -1 ≤ x) (e : x ≤ 1) :
    m^2*(1-x)^2 ≤ (1-x)^2 ∧ m^2*(1-x)^2 ≤ 4*m^2 := by
  constructor
  · simpa using mul_le_mul_of_nonneg_right
      (show m^2 ≤ 1 by nlinarith) (sq_nonneg (1-x))
  · rw [mul_comm 4]
    exact mul_le_mul_of_nonneg_left (by nlinarith) (sq_nonneg _)

theorem productChange (m n p q : ℝ) :
    m*p-n*q=(m-n)*q+m*(p-q) := by ring

theorem twoSquare (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem orProduct (x y : ℝ) : 1-(1-x)*(1-y)=x+y-x*y := by ring

theorem orProductSelf (x : ℝ) (a : 0 ≤ x) (b : x ≤ 1) :
    x ≤ 2*x-x^2 ∧ 2*x-x^2 ≤ 1 := by
  constructor <;> nlinarith [sq_nonneg (1-x)]

theorem orChange (m n x y : ℝ) :
    (1-(1-m)*(1-n))-(1-(1-x)*(1-y))=(m-x)*(1-n)+(n-y)*(1-x) := by ring

theorem coverage (s : ℝ) (hs : 0 < s) :
    s*(2*s+1)/(s+1) < 2*s := by
  rw [div_lt_iff₀ (by linarith : 0 < s+1)]
  nlinarith

theorem compressedTest (a b h δ : ℝ) (ha : h-δ ≤ a)
    (hcmp : 2*a ≤ b+h) : h-2*δ ≤ b := by linarith

theorem clippedLeak (x t δ : ℝ) (ht : 0 < t) (hx : t*x ≤ δ) :
    x ≤ δ/t := by
  rw [le_div_iff₀ ht, mul_comm]
  exact hx

theorem projectionPowers (x : ℝ) (h : 0 ≤ x) (hle : x ≤ 1) (n : ℕ) :
    1-x^n ≤ n*(1-x) := by
  induction n with
  | zero => simp
  | succ n ih =>
    have a : 0 ≤ (1-x^n)*(1-x) :=
      mul_nonneg (sub_nonneg.mpr (pow_le_one₀ h hle)) (sub_nonneg.mpr hle)
    rw [pow_succ, Nat.cast_succ]
    nlinarith

theorem signProbability (q r : ℝ) (h : r ≤ 1-2*q) : q ≤ (1-r)/2 := by
  linarith

theorem twoWayStep (g₀ g₁ t₀ t₁ : ℝ) :
    (g₁-t₀)-(g₀-t₁)=(g₁+t₁)-(g₀+t₀) := by ring

theorem oneStepVar (x : ℝ) (hx : 0 ≤ x) (h : x ≤ 1) :
    (1-x^2)/(1+x)^2=(1-x)/(1+x) ∧ (1-x)/(1+x) ≤ 1-x := by
  constructor
  · field_simp
    ring
  · rw [div_le_iff₀ (by linarith : 0 < 1+x)]
    nlinarith

theorem backwardsPrefix (x t s : ℝ)
    (a : |x| ≤ s) (b : |t| ≤ s) : (x-t)^2 ≤ 4*s^2 := by
  obtain ⟨ax,bx⟩ := abs_le.mp a
  obtain ⟨at',bt⟩ := abs_le.mp b
  nlinarith [mul_nonneg (show 0 ≤ 2*s-(x-t) by linarith)
     (show 0 ≤ 2*s+(x-t) by linarith)]

theorem maximalConstant (x t s : ℝ) (a : x ≤ 4*s) (b : t ≤ 16*s) :
    2*x+2*t ≤ 40*s := by linarith

theorem smoothCost (x t s : ℝ) (a : x ≤ 4*s) (b : t ≤ 72*x) :
    t ≤ 288*s := by linarith

theorem dualResidual (p a r t c : ℝ) (h : p ≤ a+r+t*c) :
    p-a-t*c ≤ r := by linarith

theorem partitionProduct (x y s t p q r u : ℝ)
    (a : x*y*s*t ≠ 0) :
    ((x*t*r)*(y*s*u))/((x*s*p)*(y*t*q))=(r*u)/(p*q) := by
  have e : x*y*s*t*r*u=(x*t*r)*(y*s*u) := by ring
  have f : (x*y*s*t)*(p*q)=(x*s*p)*(y*t*q) := by ring
  rw [← e, ← f, mul_assoc (x*y*s*t) r u, mul_div_mul_left _ _ a]

theorem sizeBias (p q a b : ℝ) (h : p*a+q*b ≠ 0) :
    (p*a+q*b)*(p*a/(p*a+q*b))=p*a := by
  field_simp

theorem posteriorPair (p a : ℝ) :
    a^2-p^2=(a-p)^2+2*p*(a-p) := by ring

theorem pairOff (p a : ℝ) :
    a*(1-a)-p*(1-p)= -(a-p)^2+(1-2*p)*(a-p) := by ring

theorem branchChange (v x y : ℝ) :
    v*x^2-2*v*x*y+v*y^2=v*(x-y)^2 := by ring

theorem bernoulliVariance (p a : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1) :
    (a-p)^2 ≤ (1-2*p)*(a-p)+p*(1-p) := by
  nlinarith

theorem rootLoss (x : ℝ) (h : 0 ≤ x) :
    (x-1)^2 ≤ (x^2-1)^2 := by
  nlinarith [mul_nonneg (sq_nonneg (x-1)) (show 0 ≤ x^2+2*x by positivity)]

theorem rootMean (s b : ℝ) (a : 0 ≤ b) (c : b ≤ s) :
    2*s^2-2*s*b ≤ 2*(s^2+1-2*b) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr c) a, sq_nonneg (b-1)]

theorem rootProduct (x y : ℝ) (a : x ≤ 1) (b : y ≤ 1) :
    1-x*y ≤ (1-x)+(1-y) := by nlinarith

theorem composedCost (v x y n C : ℝ) (a : v*n ≤ 2*(x+y))
    (b : x ≤ C-1) (c : y ≤ C-1) :
    2*v*n ≤ 8*(C-1) := by linarith

theorem wrongRefresh : (1/2:ℝ)*(1/(1+1/2)+1/(1+3/2)) ≠ 1/2 := by
  norm_num


theorem exactAffinity (t x y : ℝ) :
    t*x^2+(1-t)*y^2-(t*x+(1-t)*y)^2=t*(1-t)*(x-y)^2 := by ring

theorem affinitySlack (t x y : ℝ) :
    t*x^2+(1-t)*y^2-t*(1-t)*(x+y)^2=(t*x-(1-t)*y)^2 := by ring

theorem varianceBudget (t x y : ℝ) :
    t*(x-1)^2+(1-t)*(y-1)^2-t*(1-t)*(x-y)^2=(1-t*x-(1-t)*y)^2 := by ring

theorem sharperCost (v x y n C : ℝ) (a : v*n ≤ x+y)
    (b : x ≤ C-1) (c : y ≤ C-1) : 2*v*n ≤ 4*(C-1) := by linarith

#print axioms signOrbitNormal
#print axioms orbitLoss
#print axioms orbitOdd
#print axioms twoEvent
#print axioms weightedMark
#print axioms productChange
#print axioms twoSquare
#print axioms orProduct
#print axioms orProductSelf
#print axioms orChange
#print axioms coverage
#print axioms compressedTest
#print axioms clippedLeak
#print axioms projectionPowers
#print axioms signProbability
#print axioms twoWayStep
#print axioms oneStepVar
#print axioms backwardsPrefix
#print axioms maximalConstant
#print axioms smoothCost
#print axioms dualResidual
#print axioms partitionProduct
#print axioms sizeBias
#print axioms posteriorPair
#print axioms pairOff
#print axioms branchChange
#print axioms bernoulliVariance
#print axioms rootLoss
#print axioms rootMean
#print axioms rootProduct
#print axioms composedCost
#print axioms wrongRefresh
#print axioms exactAffinity
#print axioms affinitySlack
#print axioms varianceBudget
#print axioms sharperCost

end Walls233
