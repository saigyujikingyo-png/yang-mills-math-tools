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
namespace Flow205

open Finset

theorem centerCancel (dp dm p m x y : ℝ)
    (hp : dp = x + p/2) (hm : dm = y + m/2) :
    (dp - p/2) - (dm - m/2) = x-y := by rw [hp, hm]; ring

theorem branch (a b c : ℝ) :
    (a-c)*(b-c) = a*b-c*(a+b)+c^2 := by ring

theorem separateCross (a b c : ℝ) :
    2*(a-c)*(b-c) = ((a+b-2*c)^2 - (a-b)^2)/2 := by ring

theorem squareGram (x y : ℝ) : (x+y)^2 ≤ 2*x^2 + 2*y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem forceBound (x y z : ℝ) :
    (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (x-z), sq_nonneg (y-z)]

theorem graphBound (x y : ℝ) (hx : x ≤ 6*y) : 3*x ≤ 18*y := by linarith

theorem simplexStep (n : ℕ) (t : ℝ) :
    ((n+2:ℕ):ℝ) * ((n+1:ℕ):ℝ) *
      (t^(n+2) / ((n+2).factorial : ℝ)) =
    t^2 * (t^n / (n.factorial : ℝ)) := by
  rw [Nat.factorial_succ, Nat.factorial_succ, pow_add]
  push_cast
  have h : (n.factorial:ℝ) ≠ 0 := by positivity
  field_simp
  ring

theorem waveBase (e : ℝ) (he : e ≤ 3) : e*Real.sqrt 18 / 32 ≤ 1/2 := by
  have h : Real.sqrt 18 ≤ 5 := by
    nlinarith [Real.sq_sqrt (show (18:ℝ) ≥ 0 by norm_num)]
  nlinarith [Real.sqrt_nonneg 18]

theorem adjointBudget (p x a h : ℝ) (hx : 0 ≤ x) (ha : 0 ≤ a)
    (hp : p ≤ x^2 + 18*a^2) (hh : Real.sqrt 18 ≤ h) :
    p ≤ (x + h*a)^2 := by
  have hn := Real.sqrt_nonneg 18
  have hs : (18:ℝ) ≤ h^2 := by
    nlinarith [Real.sq_sqrt (show (18:ℝ) ≥ 0 by norm_num)]
  have ht : 0 ≤ h := hn.trans hh
  nlinarith [mul_nonneg (mul_nonneg hx ht) ha, mul_le_mul_of_nonneg_right hs (sq_nonneg a)]

theorem timeReach (n j : ℝ) (h : j = n/2-1) : 2*(j/16) = (n-2)/16 := by
  linarith

theorem timeLower (n j : ℝ) (h : j = n/2-1) (hn : 4 ≤ n) : n/4 ≤ j := by
  linarith

theorem frequencyThreshold (x j m n : ℝ) (hx : 0 ≤ x)
    (hm : 0 < m) (hj : n/4 ≤ j) (hw : 128*m ≤ n*x) :
    2 ≤ j*x/(16*m) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right hj hx]

theorem outsideWindow (w b : ℝ) (hn : 0 ≤ w) (hb : 2 ≤ b) (hw : w*b ≤ 1) :
    w ≤ 1/2 := by nlinarith

theorem dyadicTail {w : ℝ} (m : ℕ) (hw : 0 ≤ w) (h : w ≤ 1/2) :
    (w^m)^2 ≤ (1/4:ℝ)^m := by
  have h' : w^2 ≤ 1/4 := by nlinarith
  rw [← pow_mul, Nat.mul_comm, pow_mul]
  exact pow_le_pow_left₀ (sq_nonneg w) h' _

theorem energyTail (w mass a cutoff : ℝ) (hm : 0 ≤ mass) (h : w ≤ a)
    (hc : 0 < cutoff) (ha : 0 ≤ a) (hb : mass * cutoff ≤ 18) :
    w * mass ≤ 18*a/cutoff := by
  rw [le_div_iff₀ hc]
  nlinarith [mul_le_mul_of_nonneg_right h (mul_nonneg hm hc.le),
    mul_le_mul_of_nonneg_left hb ha]

theorem waveMass (b a y e : ℝ) (hy : 0 ≤ y) (he : 0 ≤ e)
    (ha : a ≤ y+e) (hl : 0 ≤ a) (hb : b ≤ a^2) :
    b ≤ 2*y^2 + 2*e^2 := by
  nlinarith [squareGram y e]

theorem timeCutGauss (n : ℝ) (hn : 4 ≤ n) :
    n^2/4096 ≤ (n-2)^2/1024 := by nlinarith

theorem degreeBudget (d : ℝ) :
    -(4096*(d+10))/4096 + 2 + 3 + 1 ≤ -d - 3 := by linarith

theorem outputCompression (f z m : ℝ) (hf : z ≤ f) (hm : f ≤ m) : z ≤ m :=
  hf.trans hm

theorem sumUpper {ι : Type*} (S : Finset ι) (f : ι → ℝ) (a : ℝ)
    (hf : ∀ i ∈ S, f i ≤ a) :
    ∑ i ∈ S, f i ≤ (S.card:ℝ)*a := by
  simpa using (Finset.sum_le_sum hf : (∑ i ∈ S, f i) ≤ ∑ _i ∈ S, a)

theorem heatDefect (y z t b loss : ℝ) (h : loss ≤ 2*(y+z)^2)
    (hy : y^2 ≤ t) (hz : z^2 ≤ b) : loss ≤ 4*t + 4*b := by
  linarith [squareGram y z]

theorem endTest (d e s g ell x eta : ℝ) (hs : 0 < s) (hg : 0 < g)
    (hl : 0 < ell) (h : d ≤ 4*e + 4*s*g*(2*ell*x+2*ell*eta)) :
    (d-4*e)/(8*s*g*ell)-eta ≤ x := by
  rw [sub_le_iff_le_add, div_le_iff₀ (by positivity)]
  linarith

theorem lowCount (prob a b c d : ℝ)
    (h : prob - a - b ≤ c+d) : prob ≤ a+b+c+d := by linarith

theorem residual (v x b : ℝ) :
    (1+b^2)*((v-b*x)^2+x^2)-v^2 = ((1+b^2)*x-b*v)^2 := by ring

theorem residualOpt (v x b : ℝ) :
    v^2/(1+b^2) ≤ (v-b*x)^2+x^2 := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith [residual v x b, sq_nonneg ((1+b^2)*x-b*v)]

theorem attain (v b : ℝ) :
    (v-b*(b*v/(1+b^2)))^2 + (b*v/(1+b^2))^2 = v^2/(1+b^2) := by
  field_simp
  ring

theorem resolvent (c a m x : ℝ) (ha : 0 ≤ a) (hm : 0 < m) :
    c / (1+m*a) = (c-a*x)/(1+m*a) + (m*a)/(1+m*a)*(x/m) := by
  field_simp
  ring

theorem oscillatorBound (x u : ℝ) :
    4*x^2*(1-x^2) ≤ u^2+4*x^2 := by nlinarith [sq_nonneg (x^2), sq_nonneg u]

theorem externalZero (n : ℕ) (x : ℝ) (h : 1 ≤ x) :
    1 ≤ x^n := one_le_pow₀ h

theorem slabWidth (a t b : ℝ) (hb : 0 ≤ b) (h : a ≤ 1/t) :
    a*b ≤ b/t := by
  calc
    _ ≤ (1/t)*b := mul_le_mul_of_nonneg_right h hb
    _ = _ := by ring

theorem slowOpt (a b e : ℝ) (h : a ≤ b+e) :
    a-b ≤ e := by linarith

#print axioms centerCancel
#print axioms branch
#print axioms separateCross
#print axioms squareGram
#print axioms forceBound
#print axioms graphBound
#print axioms simplexStep
#print axioms waveBase
#print axioms adjointBudget
#print axioms timeReach
#print axioms timeLower
#print axioms frequencyThreshold
#print axioms outsideWindow
#print axioms dyadicTail
#print axioms energyTail
#print axioms waveMass
#print axioms timeCutGauss
#print axioms degreeBudget
#print axioms outputCompression
#print axioms sumUpper
#print axioms heatDefect
#print axioms endTest
#print axioms lowCount
#print axioms residual
#print axioms residualOpt
#print axioms attain
#print axioms resolvent
#print axioms oscillatorBound
#print axioms externalZero
#print axioms slabWidth
#print axioms slowOpt

end Flow205
