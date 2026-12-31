import Mathlib.Analysis.SpecialFunctions.ExpDeriv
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

noncomputable section
namespace Spectrum301

open Real




/- SC13--18. e₋ and e₊ account for removed and excessive mass separately. -/
theorem realMeasureCore (p m : ℝ) (h : 0 ≤ p) :
    |p - abs m| ≤ |p - m| := by
  have hz := abs_abs_sub_abs_le_abs_sub p m
  rw [abs_of_nonneg h] at hz
  exact hz

theorem smallerRow (a t : ℝ) (ha : 0 ≤ a) (ht : 0 ≤ t) :
    min a t ≤ a ∧ min a t ≤ t ∧ 0 ≤ min a t :=
  ⟨min_le_left _ _,min_le_right _ _,le_min ha ht⟩

theorem truncationDependsOnRow (p m : ℝ) (hm : 0 < m) :
    min p m / m ≤ 1 := by
  rw [div_le_iff₀ hm]
  simp

theorem clipDensity (p m : ℝ) (hp : 0 < p) (hm : 0 < m) :
    min p m / m * (m / p) ≤ 1 := by
  rw [div_mul_div_comm,div_le_iff₀ (by positivity : (0:ℝ) < m*p)]
  simpa [mul_comm] using mul_le_mul_of_nonneg_left (min_le_left p m) hm.le

theorem harmonicClip (x : ℝ) (hx : 0 < x) :
    1 - 1/x ≤ x - 1 := by
  have h : (x-1)^2 / x ≥ 0 := by positivity
  field_simp at *
  nlinarith

theorem twoClips (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    1 - 1/√(a*b) ≤ (a+b)/2-1 := by
  have hc := harmonicClip (√(a*b)) (by positivity)
  have hd : 0 ≤ √(a*b) := Real.sqrt_nonneg _
  have he : (√(a*b))^2 = a*b := Real.sq_sqrt (by positivity)
  have hf : √(a*b) ≤ (a+b)/2 := by nlinarith [sq_nonneg (a-b)]
  linarith

theorem schurTest (z w d r ε : ℝ) (hd : 0 ≤ d) (hr : 0 ≤ r)
    (h : z ≤ w+ε) (h2 : w^2 ≤ r*d) : z ≤ √(r*d)+ε := by
  have h3 := Real.sq_sqrt (show 0 ≤ r*d by positivity)
  nlinarith [Real.sqrt_nonneg (r*d)]

theorem residualDen (x y : ℝ) (hx : 0 ≤ x) (hy : 0 < y) :
    x - y ≤ x^2/(x+y) := by
  rw [le_div_iff₀ (by positivity : 0 < x+y)]
  nlinarith

theorem excessMono (a b v : ℝ) (ha : 0 < a) (hab : a ≤ b)
    (hv : 0 ≤ v) : a^2/(a+v) ≤ b^2/(b+v) := by
  have hb := ha.trans_le hab
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have h : 0 ≤ (b-a)*(a*b+v*(a+b)) :=
    mul_nonneg (sub_nonneg.mpr hab) (by positivity)
  nlinarith

theorem rowJensen (y t a : ℝ) (hy : 0 < y) (ht : 0 < t) (ha : 0 ≤ a) :
    a*(2/t-y/t^2) ≤ a/y := by
  field_simp
  nlinarith [mul_nonneg ha (sq_nonneg (t-y))]

theorem testLoss (w d e a : ℝ) (he : w^2 ≤ d*a)
    (h : d ≤ w+e) (ha : 0 ≤ a) :
    w^2 ≤ (w+e)*a := he.trans (mul_le_mul_of_nonneg_right h ha)

theorem rareCut (d r z u ε : ℝ) (hz : 0 ≤ z) (hu : 0 ≤ u)
    (ht : r*d ≤ z*u) (h : z ≤ √(r*d)+ε) :
    z ≤ u+2*ε := by
  have a := Real.sqrt_le_sqrt ht
  nlinarith [Real.sq_sqrt (mul_nonneg hz hu),Real.sqrt_nonneg (z*u),
    sq_nonneg (z-u)]

theorem labelSquaring (R d : ℝ) (hR : 0 ≤ R) :
    √(R^2*d)=R*√d := by rw [Real.sqrt_mul (sq_nonneg R),Real.sqrt_sq hR]

theorem listSpend (x y z d : ℝ) (h : x ≤ y + z) (k : y ≤ d) :
    x ≤ d + z := by linarith

/- near-zero seams, common state labels and finite errors -/
theorem fixedSignSum (x : ℝ) :
    2*(x-1) = x^2-1-(x-1)^2 := by ring

theorem missedRho (x : ℝ) (h : |x-1| ≤ (1:ℝ)/4) : 3/4 ≤ x := by
  linarith [(abs_le.mp h).1]

theorem expSlope (x : ℝ) :
    1-exp (-x) ≤ x := by linarith [Real.add_one_le_exp (-x)]

theorem diagonalEmission (x h s : ℝ) (hx : 0 ≤ x) (hh : h ≤ s) :
    exp (-(x*s)) ≤ exp (-(x*h)) := by
  apply Real.exp_le_exp.mpr
  nlinarith

theorem pathMass (x h : ℝ) :
    1-exp (-(x*h)) ≤ x*h := expSlope _

theorem prodSeparation {ι : Type*} (s : Finset ι) (x f : ι → ℝ)
    (hf : ∀ i ∈ s, exp (-x i) ≤ f i) :
    exp (-∑ i ∈ s, x i) ≤ ∏ i ∈ s, f i := by
  rw [← Finset.sum_neg_distrib,Real.exp_sum]
  exact Finset.prod_le_prod (fun i _ => (Real.exp_pos _).le) hf

theorem fixedMass (f z s : ℝ) (hf : 0 ≤ f) (hz : 0 < z)
    (h : z ≤ s) : f/s ≤ f/z :=
  div_le_div_of_nonneg_left hf hz h

theorem widthProduct (n m : ℝ) (hn : 0 < n) (hm : 0 < m) :
    m*exp (-Real.log (n*m)) = 1/n := by
  rw [Real.exp_neg,Real.exp_log (by positivity)]
  field_simp

theorem subtractEvent (a b c r : ℝ)
   (h3 : |c-b| ≤ a) :
    r - b ≤ |r-c| + a := by linarith [le_abs_self (r-c),le_abs_self (c-b)]

theorem cutoffTerm (x δ : ℝ) (h : 1-x ≤ δ) :
    x ≥ 1-δ := by linarith

theorem projectedLoss (x y z : ℝ) (h : x^2+y^2=z) :
    z-x^2 = y^2 := by linarith


/- PH, A4. Scalar part, after the spectral expansion. -/
theorem hypCoeff {k : ℕ} (hk : 1 ≤ k) {x : ℝ} (hx : 0 ≤ x) (h : x ≤ 1) :
    x ^ (2*k) ≤ x^2 := by
  exact pow_le_pow_of_le_one hx h (by omega)

theorem qSplit (a p v u q z : ℝ) 
    (hu : u ≥ q) (hv : v ≤ (1-a)*p+a*z) :
    u-v ≥ (1-a)*(q-p)+a*(q-z) := by
  linarith

theorem squareSplit (a s h j : ℝ) (hh : s^2 ≤ h) (hj : j ≤ 2*s-s^2) :
    2*a^2*(s^2-s) ≤ a^2*(h-j) := by
  nlinarith [mul_nonneg (sq_nonneg a) (sub_nonneg.mpr hh),
    mul_nonneg (sq_nonneg a) (sub_nonneg.mpr hj)]

theorem maxLoss (s : ℝ) : -(1:ℝ)/2 ≤ 2*(s^2-s) := by
  nlinarith [sq_nonneg (s-1/2)]

theorem residueAtPair (g x s t : ℝ)
    (h : 4*g ≥ 4*(1-(1-2*t)^2)*x+2*(1-2*t)^2*(s^2-s)) :
    g ≥ 4*t*(1-t)*x-(1-2*t)^2/8 := by
  linarith [mul_nonneg (sq_nonneg (1-2*t)) (sub_nonneg.mpr (maxLoss s))]

theorem multiplyRemainder (u g x t : ℝ) (hu : 0 ≤ u)
    (h : g ≥ 4*t*(1-t)*x-(1-2*t)^2/8) :
    u*g ≥ 4*t*(1-t)*(u*x)-u*(1-2*t)^2/8 := by
  linarith [mul_le_mul_of_nonneg_left h hu]

/- SC22-24. Inputs are the finite mutual informations in the chain rules. -/
theorem oneArm (ac sc ab bc e : ℝ)
    (hdp : ab ≤ ac-bc) (hinc : sc ≤ bc)
    (hd : ac-sc ≤ e) : ab ≤ e := by
  linarith

theorem manyArms {ι : Type*} (v : Finset ι) (z h : ι → ℝ)
    (e : ℝ) (hdp : ∀ i ∈ v, z i ≤ h i)
    (hcap : ∀ i ∈ v, h i ≤ e) :
    ∑ i ∈ v, z i ≤ (v.card:ℝ)*e := by
  calc
    _ ≤ ∑ _i ∈ v, e := Finset.sum_le_sum fun i hi => (hdp i hi).trans (hcap i hi)
    _ = _ := by simp

theorem binaryLoss (kl h z d q e : ℝ)
    (hdecomp : kl = z*d + q - h) (hq : 0 ≤ q) (hh : h ≤ log 2)
    (hk : kl ≤ e) : z*d ≤ e + log 2 := by
  linarith

#print axioms realMeasureCore
#print axioms smallerRow
#print axioms truncationDependsOnRow
#print axioms clipDensity
#print axioms harmonicClip
#print axioms twoClips
#print axioms schurTest
#print axioms residualDen
#print axioms excessMono
#print axioms rowJensen
#print axioms testLoss
#print axioms rareCut
#print axioms labelSquaring
#print axioms listSpend
#print axioms fixedSignSum
#print axioms missedRho
#print axioms expSlope
#print axioms diagonalEmission
#print axioms pathMass
#print axioms prodSeparation
#print axioms fixedMass
#print axioms widthProduct
#print axioms subtractEvent
#print axioms cutoffTerm
#print axioms projectedLoss
#print axioms hypCoeff
#print axioms qSplit
#print axioms squareSplit
#print axioms maxLoss
#print axioms residueAtPair
#print axioms multiplyRemainder
#print axioms oneArm
#print axioms manyArms
#print axioms binaryLoss

end Spectrum301
