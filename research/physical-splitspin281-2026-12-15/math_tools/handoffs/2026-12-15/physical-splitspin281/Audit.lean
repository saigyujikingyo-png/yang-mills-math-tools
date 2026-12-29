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
namespace Splitspin281
open Finset
variable {ι : Type} {a b c d e f g l m n p q r t u v x y z : ℝ}


/- The angle and forest estimates. -/
theorem h3 (hv : a/3 ≤ b) (hb : b ≤ 2*c+2*d) (hz : z = a+d) :
    z ≤ 7*d+6*c := by linarith

theorem h8 (hv : v ≤ 7*c+6*x) (hx : x = a/4) :
    v ≤ 7*c+3*a/2 := by linarith

theorem h10 (hv : v = a+b) (h : a ≤ v/4) : v ≤ 4*b/3 := by linarith

theorem h11 (hv : v ≤ 4*b/3) (h : b ≤ 2*x+2*c) :
    v ≤ 8*x/3+8*c/3 := by linarith

theorem h4 (hp : 0<p) (h : p*a ≤ 2*b+2*c) (hv : v = a+c) :
    v ≤ (2*b+(2+p)*c)/p := by
  apply (le_div_iff₀ hp).2
  rw [hv]
  linarith

theorem adjacent (h : 2*t ≤ a+b) : t ≤ a ∨ t ≤ b := by
  by_cases ha : t ≤ a
  · exact Or.inl ha
  · right; linarith

theorem projectionSq (h : 2*x*y ≤ x^2+y^2) :
    (x+y)^2 ≤ 2*x^2+2*y^2 := by linarith

theorem oneHalf (x y : ℝ) : x^2/2-y^2 ≤ (x-y)^2 := by
  nlinarith [sq_nonneg (x-2*y)]

theorem oneThirdOdd (d : ℕ) (h : 1 ≤ d) : 2*d+1 ≤ 3*d := by omega

theorem peakCost (x y z : ℝ) (hp : 0 ≤ z) (ht : 0 ≤ y) (h : b ≤ y)
    (hb : 0 ≤ b) : z*(b*x)^2 ≤ z*(y*x)^2 := by
  have he : b^2 ≤ y^2 := by nlinarith
  rw [mul_pow,mul_pow]
  exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right he (sq_nonneg x)) hp

theorem lazy (ha : 0 ≤ a) (hb : a ≤ 4) (hc : b ≤ a) :
    0 ≤ 1-a/4 ∧ 1-a/4 ≤ 1-b/4 ∧ 1-a/4 ≤ 1 := by
  constructor
  · linarith
  · constructor <;> linarith

theorem liftPower (x : ℝ) (hx : x ≤ 1) (hp : 0 ≤ x) (n : ℕ) :
    1-x^n ≤ (n : ℝ)*(1-x) := by
  induction n with
  | zero => simp
  | succ n h =>
    have h1 := mul_le_mul_of_nonneg_left h hp
    have h2 : x*(n*(1-x)) ≤ n*(1-x) := by
      have hu : 0 ≤ (n : ℝ)*(1-x) := mul_nonneg (by positivity) (by linarith)
      exact mul_le_of_le_one_left hu hx
    rw [pow_succ, Nat.cast_succ]
    linarith

theorem det2 (a b : ℝ) : a*b^2-b*a^2 = a*b*(b-a) := by ring

theorem det3 (x y z : ℝ) :
    x*(y^2*z^3-z^2*y^3)-y*(x^2*z^3-z^2*x^3)+z*(x^2*y^3-y^2*x^3)
      = x*y*z*(y-x)*(z-x)*(z-y) := by ring

def detThree (x y z : ℝ) : ℝ :=
  x^2*(y^3*z^4-z^3*y^4)-y^2*(x^3*z^4-z^3*x^4)+z^2*(x^3*y^4-y^3*x^4)

theorem det4 (a b c d : ℝ) :
    a*detThree b c d-b*detThree a c d+c*detThree a b d-d*detThree a b c
      = a*b*c*d*(b-a)*(c-a)*(d-a)*(c-b)*(d-b)*(d-c) := by
  unfold detThree
  ring

theorem eliminate (h : x ≠ 0) (hp : y ≠ 0) (hd : x ≠ y)
    (h1 : x*a+y*b=0) (h2 : x^2*a+y^2*b=0) : a=0 ∧ b=0 := by
  have hh : x*(x-y)*a=0 := by linear_combination h2-y*h1
  have ha : a=0 := (mul_eq_zero.mp hh).resolve_left
    (mul_ne_zero h (sub_ne_zero.mpr hd))
  rw [ha,mul_zero,zero_add] at h1
  exact ⟨ha,(mul_eq_zero.mp h1).resolve_left hp⟩

theorem sphere (l : ℝ) : 4*l*(l+1)-4*l^2=4*l := by ring

theorem transverse (h : a+b+c = 4*l*(l+1)) (hc : c ≤ 4*l^2) :
    4*l ≤ a+b := by linarith

theorem rotate (x y a b c d : ℝ) :
    (x*a-y*b)*(x*c-y*d)+(y*a+x*b)*(y*c+x*d)
    = (x^2+y^2)*(a*c+b*d) := by ring

theorem unitRotate (x y a b : ℝ) (h : x^2+y^2=1) :
    (x*a-y*b)^2+(y*a+x*b)^2=a^2+b^2 := by
  linear_combination (a^2+b^2)*h

theorem hessianResid (d p c : ℝ) (hd : 0<d) (hp : 0<p)
    (h : c*d^2*p^2 ≤ 1/5) : 0 < 2*d^2/(5*p^2)-c*d^4 := by
  apply sub_pos.mpr
  apply (lt_div_iff₀ (by positivity : 0<5*p^2)).2
  nlinarith [mul_le_mul_of_nonneg_right h (sq_nonneg d)]

theorem fiberVar (x y z : ℝ) :
    ((x-z)^2+(y-z)^2)/2 = (x-y)^2/4+((x+y)/2-z)^2 := by ring

theorem oddGap (x y : ℝ) (h : a ≤ (x-y)^2) :
    a/4 ≤ (x^2+y^2)/2 := by nlinarith [sq_nonneg (x+y)]

theorem shiftedAverage (x y u v : ℝ) :
    (x-u)^2+(y-v)^2 = (x^2+y^2)+(u^2+v^2)-2*(x*u+y*v) := by ring

theorem ratioPower (h : 1 ≤ b) (hl : b ≤ n) (hu : n ≤ b+1) :
    1 ≤ n/b ∧ n/b ≤ 2 := by
  have hb : 0 < b := by linarith
  exact ⟨(le_div_iff₀ hb).2 (by linarith), (div_le_iff₀ hb).2 (by linarith)⟩

theorem conjugateBound (hl : 4*p ≤ b*r) (hu : b*r ≤ 4*p+1) (hp : 0<p) :
    p/(4*p+1) ≤ p/(b*r) ∧ p/(b*r) ≤ 1/4 := by
  have h : 0 < b*r := by linarith
  exact ⟨div_le_div_of_nonneg_left hp.le h hu, (div_le_iff₀ h).2 (by linarith)⟩


theorem centralAverage (h : m ≤ 1-a/6) (hm : 0 ≤ m) (hu : c ≤ 1) :
    a/3 ≤ 2*(1-m*c) := by
  linarith [mul_le_of_le_one_right hm hu]

theorem pathSum (x y : ℝ) : (2*x+y)^2 ≤ 8*x^2+2*y^2 := by
  nlinarith [sq_nonneg (2*x-y)]

theorem rescale (h : n ≤ 2*b) (hn : 0 ≤ n) (hc : 0 ≤ c) :
    2*n^2*c ≤ 8*b^2*c := by
  have hs : 2*n^2 ≤ 8*b^2 := by nlinarith
  exact mul_le_mul_of_nonneg_right hs hc

theorem gapOne :
    r/2 ≤ r - 16*(2*(r/64)) := by linarith

theorem badBound (h : 0 ≤ r) (ha : a ≤ r/64) :
    r/2 ≤ 2*r/3 - a := by linarith

theorem maskBound :
    r/2 ≤ r-81*(r/162) := by linarith

theorem parity (hp : 0 ≤ p) (ha : 2/3 ≤ a) :
    2*p/3 ≤ p*a := by nlinarith

theorem fixedBranch (h : a+b ≤ c) (hg : x+y ≤ a) (ht : v ≤ 2*b+6*a) :
    x+y+v ≤ 7*c-5*b := by linarith

theorem normalizeAx (h : 0 ≤ a) :
    0 ≤ a/(1+a) ∧ a/(1+a) ≤ 1 := by
  constructor
  · positivity
  · apply (div_le_iff₀ (by positivity : 0<1+a)).2
    linarith

theorem normalizeAxTail (h : 0 < x) :
    (x/(1+x)) * (1+1/x)=1 := by
  have ht : 0 < 1+x := by linarith
  field_simp; ring

theorem normCrossTerms (a b c d x y : ℝ) :
    (a*x-b*y)*(c*x-d*y) + (a*y+b*x)*(c*y+d*x)
     = (a*c+b*d)*(x^2+y^2) := by ring

theorem varianceHaar (h : l = (1-a)/2) (h2 : a^2+b^2=1) :
    b^2/4 ≤ l := by nlinarith [sq_nonneg (1-a)]

theorem equalSlots (h : x^2+y^2=1) (a b c d : ℝ) :
    (x*a-y*b)*(x*c-y*d)+(y*a+x*b)*(y*c+x*d)=a*c+b*d := by
  rw [rotate, h, one_mul]

theorem signHalf (x y : ℝ) :
    (x+y)^2 + (x-y)^2=2*(x^2+y^2) := by ring

theorem linearMain (h : x ≥ 4*a) (hp : 0 < p) :
    2*d^2*a/(5*p^2)-c*d^4 ≤ d^2*x/(10*p^2)-c*d^4 := by
  have h2 := mul_le_mul_of_nonneg_left h (sq_nonneg d)
  have hu : 2*d^2*a/(5*p^2) ≤ d^2*x/(10*p^2) := by
    field_simp
    nlinarith
  linarith

theorem sphereSum (s : Finset ι) (A B D C : ι → ℝ)
    (hf : ∀ i ∈ s, A i + B i + D i = 4*C i*(C i+1))
    (hc : ∀ i ∈ s, D i ≤ 4*(C i)^2) :
    4 * (∑ i ∈ s, C i) ≤ (∑ i ∈ s, A i) + (∑ i ∈ s, B i) := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_le_sum (fun i hi => transverse (hf i hi) (hc i hi))

#print axioms h3
#print axioms h8
#print axioms h10
#print axioms h11
#print axioms h4
#print axioms adjacent
#print axioms projectionSq
#print axioms oneHalf
#print axioms oneThirdOdd
#print axioms peakCost
#print axioms lazy
#print axioms liftPower
#print axioms det2
#print axioms det3
#print axioms det4
#print axioms eliminate
#print axioms sphere
#print axioms transverse
#print axioms rotate
#print axioms unitRotate
#print axioms hessianResid
#print axioms fiberVar
#print axioms oddGap
#print axioms shiftedAverage
#print axioms ratioPower
#print axioms conjugateBound
#print axioms centralAverage
#print axioms pathSum
#print axioms rescale
#print axioms gapOne
#print axioms badBound
#print axioms maskBound
#print axioms parity
#print axioms fixedBranch
#print axioms normalizeAx
#print axioms normalizeAxTail
#print axioms normCrossTerms
#print axioms varianceHaar
#print axioms equalSlots
#print axioms signHalf
#print axioms linearMain
#print axioms sphereSum

end Splitspin281
