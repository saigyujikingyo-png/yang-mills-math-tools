import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalar and finite-sum checks only. No model of the gauge law. -/
noncomputable section
namespace Overlap237

open Finset
variable {ι : Type*}

theorem cut (a z : ℝ) : a ≤ z + max (a-z) 0 := by
  linarith [le_max_left (a-z) (0 : ℝ)]

theorem weight (a z w B : ℝ) (h : 0 ≤ w) (j : w ≤ B)
    (k : w*z ≤ 1) : w*a ≤ 1+B*max (a-z) 0 := by
  linarith [mul_le_mul_of_nonneg_left (cut a z) h,
    mul_le_mul_of_nonneg_right j (le_max_right (a-z) (0 : ℝ))]

theorem cappedFactor (x c : ℝ) : x ≤ max x c := le_max_left _ _

theorem clipped (z d : ℝ) (h : 0 < d) :
    z / max z d ≤ 1 := by
  rw [div_le_iff₀ (lt_of_lt_of_le h (le_max_right z d))]
  simp

theorem combine (a b c d : ℝ) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (l : a ≤ c) (r : b ≤ d) : a*b ≤ c*d :=
  mul_le_mul l r hb hc

theorem stoppedSum (s : Finset ι) (u v e : ι → ℝ)
    (h : ∀ i ∈ s, u i ≤ v i + e i) :
    ∑ i ∈ s, u i ≤ ∑ i ∈ s, v i + ∑ i ∈ s, e i := by
  rw [← Finset.sum_add_distrib]
  exact Finset.sum_le_sum h

theorem hitFactor (z u l : ℝ) (h : z ≤ Real.exp (-u*l)) :
    Real.exp (u*l)*z ≤ 1 := by
  have h' := mul_le_mul_of_nonneg_left h (Real.exp_pos (u*l)).le
  rw [← Real.exp_add, show u*l + -u*l = 0 by ring, Real.exp_zero] at h'
  exact h'

theorem defectHit (z u l : ℝ) (h : u*l ≤ 1-z) :
    z ≤ Real.exp (-u*l) := by
  linarith [Real.add_one_le_exp (-u*l)]

theorem tangent (x y : ℝ) :
    Real.exp x * (1 + y - x) ≤ Real.exp y := by
  have h := mul_le_mul_of_nonneg_left (Real.add_one_le_exp (y-x)) (Real.exp_pos x).le
  rw [← Real.exp_add, show x+(y-x) = y by ring] at h
  linarith

theorem expAverage (s : Finset ι) (w x : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ w i) (n : ∑ i ∈ s, w i = 1) :
    Real.exp (∑ i ∈ s, w i*x i) ≤ ∑ i ∈ s, w i*Real.exp (x i) := by
  let a := ∑ i ∈ s, w i*x i
  calc
    _ = Real.exp a * ((∑ i ∈ s, w i) + (∑ i ∈ s, w i*x i) -
        (∑ i ∈ s, w i)*a) := by rw [n]; dsimp [a]; ring
    _ = ∑ i ∈ s, w i * (Real.exp a * (1+x i-a)) := by
      rw [Finset.sum_mul, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib,
        Finset.mul_sum]
      exact Finset.sum_congr rfl fun _ _ => by ring
    _ ≤ _ := Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left
      (tangent a (x i)) (h i hi)

theorem tailCost (p q a : ℝ) :
    p-q + q*Real.exp a = p + (Real.exp a-1)*q := by ring

theorem tail (p q a : ℝ) (h : 0 < a)
    (k : p + (Real.exp a-1)*q ≤ 1) :
    q ≤ (1-p)/(Real.exp a-1) := by
  rw [le_div_iff₀ (sub_pos.mpr (Real.one_lt_exp_iff.mpr h))]
  linarith

theorem noHit (p v w : ℝ) (h : p ≤ 1-v+w) :
    v-w ≤ 1-p := by linarith

theorem countRoom (l n : ℝ) (q : 0 < l) (h : l ≤ 1/2)
    (k : n ≤ 1/(6*l)+1) : n*l < 1 := by
  have b := mul_le_mul_of_nonneg_right k q.le
  rw [add_mul, one_mul, show 1/(6*l)*l = 1/6 by field_simp] at b
  linarith

theorem proposal (l n M : ℝ) (q : 0 < l) (h : 0 < n) (k : 0 < M) :
    n / M * (1/(6*l*n)) = 1 / (6*M*l) := by
  field_simp

theorem attend (l M : ℝ) (q : 0 < l) (k : 0 < M) :
    l * (1 / (6*M*l)) = 1/(6*M) := by
  field_simp

theorem halfStep (x y z : ℝ) (a : 0 < x) (h : 0 ≤ z)
    (k : 2*y ≤ x) (j : x*z ≤ 1) :
    y*(z+1/x) ≤ 1 := by
  have k1 : y*z ≤ 1/2 := by nlinarith [mul_le_mul_of_nonneg_right k h]
  have k2 : y/x ≤ 1/2 := (div_le_iff₀ a).mpr (by linarith)
  rw [mul_add, mul_one_div]
  linarith

theorem blocked (l L δ M : ℝ) (h : 0 < L)
    (m : 0 < M) (f : 1 ≤ δ*l*M) :
    3*(M*l+1)/(6*M*L) ≤ ((1+δ)/2)*(l/L) := by
  field_simp
  linarith

theorem unionBound (r δ : ℝ) (d : 0 ≤ δ) (h : r ≤ 1) :
    (1+δ)/2*r ≤ (1+δ)/2 := by
  simpa using mul_le_mul_of_nonneg_left h (show 0 ≤ (1+δ)/2 by positivity)

theorem unblocked (a δ : ℝ) (h : a ≤ (1+δ)/2) :
    (1-δ)/2 ≤ 1-a := by linarith

theorem hitRadius (l L : ℝ) (h : 2*l ≤ L) :
    (L+l)/2 ≤ 3*L/4 := by linarith

theorem haloCount (M L δ : ℝ) (h : 1 ≤ δ*L*M) :
    3*M*L/2 + 1 ≤ (3/2+δ)*M*L := by linarith

theorem balance (V L δ : ℝ) (d : 0 ≤ δ)
    (k : (1-δ)/12*V ≤ L + (3/2+δ)/6*L) :
    (1-δ)/(15+2*δ)*V ≤ L := by
  rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity : 0 < 15+2*δ)]
  linarith

theorem exactConstant : (1-0)/(15+2*0 : ℝ) = 1/15 := by norm_num

theorem gridConstant (δ : ℝ) (h : 0 ≤ δ) :
    1/15 - (1-δ)/(15+2*δ) = 17*δ/(15*(15+2*δ)) := by
  field_simp
  ring

theorem capAverage (a u p t : ℝ) (h : 0 < p) (k : 0 < u)
    (r : u*a/15 ≤ p*t) : a / p ≤ 15*t/u := by
  rw [div_le_div_iff₀ h k]
  linarith

theorem selector (p x : ℝ) (b : 0 < p) (q : x ≤ p) :
    x/p ≤ 1 := by simpa [div_le_iff₀ b] using q

theorem dyadicPiece (l p : ℝ) (h : 0 < l) :
    (l-l/2)*((1-p)/l) = (1-p)/2 := by
  field_simp
  ring

theorem sharpTail (l p : ℝ) (h : 0 < l) :
    l*((1-p)/l) = 1-p := by field_simp

theorem meanMaximum (p j : ℝ) :
    (1-p)+(j-1)*((1-p)/2) = (j+1)*(1-p)/2 := by ring

theorem coincidentFailure (p : ℝ) (h : 0 < p) (k : p < 1) :
    p^2 < p := by nlinarith

theorem twoStateEnergy (x y a : ℝ) :
    (1-a)*x^2 + 2*a*x*y + (1-a)*y^2 =
      ((x+y)^2 + (1-2*a)*(x-y)^2)/2 := by ring

theorem twoStateRoots (a q : ℝ) :
    (1-a+a*q = 1-(1-q)*a) ∧ (1-a-a*q = 1-(1+q)*a) := by
  constructor <;> ring

theorem singleFlipProbability (N l : ℝ) (h : 1 < N) :
    2*(N*l)*(N-N*l)/(N*(N-1)) = 2*l*(1-l)*N/(N-1) := by
  have n : 0 < N := by linarith
  have a : 0 < N-1 := by linarith
  field_simp

theorem flipLower (N l : ℝ) (h : 1 < N) (q : 0 ≤ l) (r : 2*l ≤ 1) :
    l ≤ 2*l*(1-l)*N/(N-1) := by
  rw [le_div_iff₀ (show 0 < N-1 by linarith)]
  have z := mul_le_mul_of_nonneg_right r (mul_nonneg q (by linarith : 0 ≤ N))
  nlinarith

theorem singleRing (N l : ℝ) (h : 1 < N) :
    2*(N*(l-l/2))*(N/2)/(N*(N-1)) = (l/2)*N/(N-1) := by
  have n : 0 < N := by linarith
  have a : 0 < N-1 := by linarith
  field_simp
  ring

theorem weakDual (h w : ℝ) (p : 0 ≤ h) (q : h ≤ 1) :
    h ≤ h*w + max (1-w) 0 := by
  rcases le_total w 1 with k | k
  · rw [max_eq_left (sub_nonneg.mpr k)]
    nlinarith [mul_nonneg (sub_nonneg.mpr q) (sub_nonneg.mpr k)]
  · rw [max_eq_right (sub_nonpos.mpr k)]
    nlinarith [mul_le_mul_of_nonneg_left k p]

theorem twoReports (x y : ℝ) (a : x+3*y ≤ 2) (b : 3*x+y ≤ 2) :
    (x+y)/2 ≤ 1/2 := by linarith

theorem singleReport (x y : ℝ) (a : x+3*y ≤ 2) (b : x ≤ 1) :
    (x+y)/2 ≤ 2/3 := by linarith

theorem thresholdNet (u v a b s C : ℝ) (p : 0 ≤ v) (q : u ≤ v+s)
    (h : 0 ≤ a) (g : a ≤ b) (j : a ≤ 1) (k : 0 ≤ s) (c : 0 < C) :
    Real.exp (u*a/C) ≤ Real.exp (s/C)*Real.exp (v*b/C) := by
  rw [← Real.exp_add, ← add_div, Real.exp_le_exp]
  apply div_le_div_of_nonneg_right _ c.le
  nlinarith [mul_le_mul_of_nonneg_right q h, mul_le_mul_of_nonneg_left g p,
    mul_le_mul_of_nonneg_left j k]

#print axioms cut
#print axioms weight
#print axioms cappedFactor
#print axioms clipped
#print axioms combine
#print axioms stoppedSum
#print axioms hitFactor
#print axioms defectHit
#print axioms tangent
#print axioms expAverage
#print axioms tailCost
#print axioms tail
#print axioms noHit
#print axioms countRoom
#print axioms proposal
#print axioms attend
#print axioms halfStep
#print axioms blocked
#print axioms unionBound
#print axioms unblocked
#print axioms hitRadius
#print axioms haloCount
#print axioms balance
#print axioms exactConstant
#print axioms gridConstant
#print axioms capAverage
#print axioms selector
#print axioms dyadicPiece
#print axioms sharpTail
#print axioms meanMaximum
#print axioms coincidentFailure
#print axioms twoStateEnergy
#print axioms twoStateRoots
#print axioms singleFlipProbability
#print axioms flipLower
#print axioms singleRing
#print axioms weakDual
#print axioms twoReports
#print axioms singleReport
#print axioms thresholdNet

end Overlap237
