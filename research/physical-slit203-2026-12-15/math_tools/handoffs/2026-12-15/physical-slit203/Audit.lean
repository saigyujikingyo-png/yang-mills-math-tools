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
namespace Slit203



open Finset
variable {ι : Type*}


section Conditional

theorem predictionSplit (u f z : ℝ) :
    (u - f)^2 = (u-z)^2 + (z-f)^2 + 2*(u-z)*(z-f) := by ring

theorem spread (T N q z : ℝ) (hn : 0 < N)
    (h : q ≤ 12*z) (h₁ : N*z ≤ T) : N*q ≤ 12*T := by
  linarith [mul_le_mul_of_nonneg_left h hn.le]

theorem traceCut (m x e t : ℝ) (ht : 0 < t) (h : t * (m - x) ≤ e) :
    m ≤ x + e / t := by
  have h' : m-x ≤ e/t := (le_div_iff₀ ht).2 (by linarith)
  linarith

theorem badMass (q miss c e r h : ℝ)
    (hq : q ≤ miss+c+e) (hx : c ≤ r+h) : q ≤ r+h+miss+e := by linarith

theorem rankMass (ε q x : ℝ) (he : 0 ≤ ε)
    (hx : q^2 ≤ x) (hb : x ≤ ε^2/16) : q ≤ ε/4 := by
  nlinarith

theorem productWarning (n : ℕ) (p : ℝ) :
    (∑ _i ∈ range n, p) = n*p := by simp

theorem fourthByParts (d b z y : ℝ) (hb : 0 ≤ b) (hd : 0 ≤ d)
    (hy : y ≤ b*d) (hz : z ≤ (d+2)*b*y) :
    z ≤ b^2*d*(d+2) := by
  calc
    z ≤ _ := hz
    _ ≤ (d+2)*b*(b*d) := mul_le_mul_of_nonneg_left hy (by positivity)
    _ = _ := by ring

theorem weightedTrace (b d x y z : ℝ)
    (hb : 2 ≤ b) (hd : 0 ≤ d) (hx : x ≤ 2*b^2*d+2*y)
    (hy : y ≤ b*d) (hz : z ≤ x) :
    z ≤ 3*b^2*d := by
  have h := mul_nonneg (sub_nonneg.mpr hb) (mul_nonneg (by linarith : 0 ≤ b) hd)
  linarith

theorem marginalSplit (a b c j e : ℝ)
    (h : j = a+2*b-c) (he : e = -2*c) :
    a = j-2*b-e/2 := by linarith

theorem fourthPowerBound (b d x : ℝ) (hd : 1 ≤ d)
    (h : x ≤ b^2*d*(d+2)) : x ≤ 3*b^2*d^2 := by
  have h₁ := mul_nonneg (sub_nonneg.mpr hd) (mul_nonneg (sq_nonneg b) (by linarith : 0 ≤ d))
  nlinarith

theorem mixedSquare (b d z : ℝ) (h : z^2 ≤ 3*b^2*d*(3*b^2*d^2)) :
    z^2 ≤ 9*b^4*d^3 := by linarith

theorem mixedRoot (a z : ℝ) (ha : 0 ≤ a) (hz : z^2 ≤ 9*a^2) :
    -z ≤ 3*a := by nlinarith [sq_nonneg (z + 3*a)]

theorem marginalHess (a b w j z : ℝ)
    (hb : 0 ≤ b) (hj : j ≤ 3*w) (hz : -z ≤ 3*w)
    (h : a = j-2*b-z/2) : a ≤ 9*w/2 := by linarith

theorem differenceSquare (x y : ℝ) : (x-y)^2 ≤ 2*x^2+2*y^2 := by
  nlinarith [sq_nonneg (x+y)]

theorem covarianceSquare (x y z w : ℝ)
    (hx : x ≤ 9*w/2) (hy : y ≤ w) (h : z ≤ 2*x+2*y) :
    z ≤ 11*w := by linarith

theorem adaptiveSupport (x y z j : ℝ) (hj : 0 ≤ j)
    (hx : x^2 ≤ j*y) (hy : y ≤ 11*z) : x^2 ≤ 11*j*z := by
  linarith [mul_le_mul_of_nonneg_left hy hj]

theorem ridgeSchur (a ε b c : ℝ) (he : 0 < ε) (ha : 0 ≤ a) (hc : 0 ≤ c)
    (h : b^2 ≤ a*c) : b^2/(a+ε) ≤ c := by
  apply (div_le_iff₀ (by positivity : 0 < a+ε)).2
  nlinarith

theorem inverseBound (x a : ℝ) (hx : 0 ≤ x) (ha : 0 < a) :
    x/(1+x/a) ≤ a := by
  have h : 0 < 1+x/a := by positivity
  apply (div_le_iff₀ h).2
  field_simp
  nlinarith

theorem metricTrace (d h q : ℝ) (hd : 0 < d) (hh : 0 < h) :
    ((d+q/h)-d)/d = q/(h*d) := by field_simp; ring

theorem inverseBlock (a d u : ℝ) (ha : 0 < a)
    (hs : 0 < a*d-u^2) : 1/a ≤ d/(a*d-u^2) := by
  apply (div_le_div_iff₀ ha hs).2
  nlinarith

theorem tail (s : Finset ι) (p w : ι → ℝ) (R L : ℝ)
    (h : ∀ i ∈ s, 0 ≤ p i) (hw : ∀ i ∈ s, L ≤ w i)
    (hm : ∑ i ∈ s, p i*w i ≤ R) :
    (∑ i ∈ s, p i)*L ≤ R := by
  rw [sum_mul]
  exact le_trans (sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hw i hi) (h i hi)) hm

theorem conditionalMean (f y z : ℝ) : (f-y)^2 - (f-z)^2 - (z-y)^2 =
    2*(f-z)*(z-y) := by ring

theorem massLeft (z v d t : ℝ) (h : z+v = 1-t) (he : v ≤ d) :
    1-t-d ≤ z := by linarith

theorem weightedCharge (t x N h : ℝ) (hN : 0 < N)
    (hh : 0 ≤ h) (hx : x ≤ 12*t) : N*h*(x+1/N) ≤ h*(12*N*t+1) := by
  have e : N*h*(x+1/N) = N*h*x+h := by field_simp
  rw [e]
  linarith [mul_le_mul_of_nonneg_left hx (mul_nonneg hN.le hh)]

theorem chooseSpeed (T g v : ℝ) (ht : 0 < T) : g/T*(T*v) = g*v := by
  field_simp

end Conditional

section Information

theorem resolventQuarter (x : ℝ) (hx : 0 ≤ x) :
    x/(1+x)^2 ≤ 1/4 := by
  apply (div_le_iff₀ (by positivity : 0 < (1+x)^2)).2
  nlinarith [sq_nonneg (1-x)]

theorem aggregateVariance (s : Finset ι) (a : ι → ℝ)
    (h : ∀ i ∈ s, a i ≤ 1/4) : ∑ i ∈ s, a i ≤ (s.card : ℝ)/4 := by
  calc
    _ ≤ ∑ _i ∈ s, (1:ℝ)/4 := sum_le_sum h
    _ = _ := by simp; ring

theorem resolventIdentity (x : ℝ) (hx : 0 ≤ x) :
    1-1/(1+x) = x/(1+x) := by
  have h : 0 < 1+x := by positivity
  field_simp
  ring

theorem mixedTest (q η s n v β M δ : ℝ) (hs : 0 < s) (hn : 0 < n) (hb : 0 < β)
    (hd : 0 ≤ δ) (hm : 0 ≤ M) (hv : v ≤ 12*δ+1/n)
    (h : (q*η)^2 ≤ (s*n/β)*v*M) :
    q^2*η^2/(s*(12*n*δ+1)) ≤ M/β := by
  have h₁ : (s*n/β)*v*M ≤ (s*n/β)*(12*δ+1/n)*M :=
    mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hv (by positivity)) hm
  have h₂ : (s*n/β)*(12*δ+1/n)*M = (M/β)*(s*(12*n*δ+1)) := by
    field_simp
  rw [h₂] at h₁
  apply (div_le_iff₀ (by positivity : 0 < s*(12*n*δ+1))).2
  linarith

theorem mismatch (a t x d : ℝ)
    (h : a ≤ 2*x+t) (ht : t ≤ 2*d) :
    a ≤ 2*d+2*x := by linarith

theorem tailParameter : (2:ℝ)/(192/48-1)+1 = 5/3 := by norm_num

theorem gaussianTail (x : ℝ) :
    (-x/24)*x + 12*(-x/24)^2 = -x^2/48 := by ring

theorem tiltJensen (x y : ℝ) : x*y ≤ (x^2+y^2)/2 := by
  nlinarith [sq_nonneg (x-y)]

theorem directionExpansion (x y : ℝ) :
    (x-y)^2 + 2*x*y = x^2+y^2 := by ring

theorem integratedCertificate (cost mass info c bound : ℝ)
    (h₁ : bound ≤ cost) (h₂ : cost ≤ 192*mass*(info+c)) :
    bound/192 ≤ mass*(info+c) := by linarith

theorem conditionalEntropy (a b c mass : ℝ) :
    mass*(a+b+c) = mass*a+mass*(b+c) := by ring

theorem weightSplit (d i c l p q e : ℝ)
    (h₁ : l*d ≤ p) (h₂ : l*(i+c) ≤ q*e) :
    l*(d+i+c) ≤ p+q*e := by linarith

theorem jointUpper (bound v q a c κ : ℝ)
    (h₁ : bound ≤ v) (h₂ : v ≤ q*a+q*c*κ) :
    bound ≤ q*(a+c*κ) := by linarith

theorem countPrice (q a c l g h : ℝ) (hq : 0 < q) (hc : 0 < c)
    (h₁ : q*h/g ≤ q*(a+c*l)) :
    (h/g-a)/c ≤ l := by
  apply (div_le_iff₀ hc).2
  have h₂ : h/g ≤ a+c*l := by
    apply le_of_mul_le_mul_left _ hq
    rw [← mul_div_assoc]
    exact h₁
  linarith

end Information

#print axioms predictionSplit
#print axioms spread
#print axioms traceCut
#print axioms badMass
#print axioms rankMass
#print axioms productWarning
#print axioms fourthByParts
#print axioms weightedTrace
#print axioms marginalSplit
#print axioms fourthPowerBound
#print axioms mixedSquare
#print axioms mixedRoot
#print axioms marginalHess
#print axioms differenceSquare
#print axioms covarianceSquare
#print axioms adaptiveSupport
#print axioms ridgeSchur
#print axioms inverseBound
#print axioms metricTrace
#print axioms inverseBlock
#print axioms tail
#print axioms conditionalMean
#print axioms massLeft
#print axioms weightedCharge
#print axioms chooseSpeed
#print axioms resolventQuarter
#print axioms aggregateVariance
#print axioms resolventIdentity
#print axioms mixedTest
#print axioms mismatch
#print axioms tailParameter
#print axioms gaussianTail
#print axioms tiltJensen
#print axioms directionExpansion
#print axioms integratedCertificate
#print axioms conditionalEntropy
#print axioms weightSplit
#print axioms jointUpper
#print axioms countPrice

end Slit203
