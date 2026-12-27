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
namespace Closure220

open Finset


def mass {α : Type*} [Fintype α] (μ f : α → ℝ) : ℝ := ∑ x, μ x * f x


theorem diag_budget (p w ξ : ℝ) (hp : 0 ≤ p) (hξ : 0 < ξ) (h : ξ ≤ 3*w) :
    p / w ≤ 3 * (p / ξ) := by
  have hw : 0 < w := by linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left h hp]

theorem row_sym (p q w : ℝ) (h : p+q ≤ 3*w) : (p+q)/2 ≤ 3/2*w := by
  linarith

theorem mass_mono {α : Type*} [Fintype α] (μ f g : α → ℝ)
    (hp : ∀ x, 0 ≤ μ x) (h : ∀ x, f x ≤ g x) :
    mass μ f ≤ mass μ g := by
  exact Finset.sum_le_sum fun x _ => mul_le_mul_of_nonneg_left (h x) (hp x)

theorem constant_bound {α : Type*} [Fintype α] (μ f : α → ℝ) (u : ℝ)
    (hp : ∀ i, 0 ≤ μ i) (h : ∀ i, f i ≤ u) :
    mass μ f ≤ (∑ i, μ i) * u := by
  unfold mass
  rw [Finset.sum_mul]
  exact Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (h i) (hp i)

theorem pair_eps (a b : ℝ) : (a-b)^2 ≤ 2*(a^2+b^2) := by
  nlinarith [sq_nonneg (a+b)]

theorem pair_price (x y p q r s : ℝ) (hx : 0 < x) (hy : 0 < y) :
    - (x*y/2) * (p/x^2 + q/y^2 - (r+s)/(x*y)) =
     (r+s)/2 - (p/x*y+q/y*x)/2 := by
  field_simp
  ring

theorem cancel_same (x a : ℝ) (hx : 0 < x) : a - a/x*x = 0 := by
  rw [div_mul_cancel₀ _ hx.ne', sub_self]

theorem graph_charge {α : Type*} [Fintype α] (d w : α → ℝ) (f : α → α → ℝ)
    (t : ℝ) (hd : ∀ i, 0 ≤ d i) (hf : ∀ i, ∑ j, w j * f i j ≤ t) :
    (∑ i, d i * ∑ j, w j * f i j) ≤ t * ∑ i, d i := by
  rw [mul_comm]
  exact constant_bound d (fun i => ∑ j, w j * f i j) t hd hf

theorem row_cap {α : Type*} [Fintype α] (v w f : α → ℝ) (d t : ℝ)
    (hd : 0 ≤ d) (hv : ∀ i, v i ≤ d * w i) (hf : ∀ i, 0 ≤ f i)
    (h : mass w f ≤ t) : mass v f ≤ d*t := by
  refine le_trans ?_ (mul_le_mul_of_nonneg_left h hd)
  unfold mass
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum fun i _ => by
    rw [← mul_assoc]
    exact mul_le_mul_of_nonneg_right (hv i) (hf i)

theorem reserve (p q a b t d w : ℝ) (hd : 0 < d) (hw : 0 < w)
    (ht : 0 ≤ t) (h : p+q ≤ d*w) (ha : d*w*a ≤ p*t)
    (hb : d*w*b ≤ q*t) : a+b ≤ t := by
  apply le_of_mul_le_mul_left _ (mul_pos hd hw)
  rw [mul_add]
  nlinarith [mul_le_mul_of_nonneg_right h ht]

theorem split_event (p q R ε v : ℝ) (h : p ≤ q+ε) (h' : q ≤ R+v) :
    p-ε-v ≤ R := by linarith

theorem diff_bound (x y b : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h : x ≤ b) (k : y ≤ b) : |x-y| ≤ b :=
  abs_le.mpr ⟨by linarith, by linarith⟩

theorem neg_mass (a t m : ℝ) (ht : 0 < t) (h : a/2 ≤ 2*t*m) :
    a/(4*t) ≤ m := by
  apply (div_le_iff₀ (by positivity : (0:ℝ) < 4*t)).mpr
  linarith

theorem neg_rank (a t m n : ℝ) (ht : 0 < t) (h : a/2 ≤ 2*t*m)
    (k : m ≤ 3*n/2) : a/(6*t) ≤ n := by
  apply (div_le_iff₀ (by positivity : (0:ℝ) < 6*t)).mpr
  nlinarith [mul_le_mul_of_nonneg_left k ht.le]

theorem subset_prob (a p : ℝ) (ha : a ≤ 1) (h : a ≤ p+(1-p)*a/2) :
    a/(2-a) ≤ p := by
  apply (div_le_iff₀ (by linarith : 0 < 2-a)).mpr
  linarith

theorem one_drop (a c d b : ℝ) : (a-b)-(c-d) = a-c-b+d := by ring

theorem ordered_drop (a b c d e f : ℝ) :
    (a-b)*(c-d)*(e-f) =
    a*c*e - (a*c*f + a*d*e + b*c*e) + (a*d*f + b*c*f + b*d*e) - b*d*f := by
  ring

theorem tensor_factor (a b c d : ℝ) : a*b - c*d = (a-c)*b + c*(b-d) := by ring

theorem same_base (a b c d : ℝ) (hp : 0 < a) :
    a*(b*c/a*d) = b*c*d := by field_simp

theorem paired_drop (m n p q : ℝ) (h : m ≤ p) (k : n ≤ q) :
    m+n ≤ p+q := add_le_add h k

theorem transfer (a b v d u : ℝ) (h : a ≤ b + v) (k : b ≤ d+u) :
    a-v-u ≤ d := by linarith

theorem neg_witness (T s u v d r : ℝ) (hs : 0 ≤ s)
    (hu : u ≤ T/4) (hv : v ≤ T/4) (hd : d ≤ T/4)
    (h : T+s-u-v-d ≤ 2*r) : T/8 ≤ r := by linarith

theorem two_sided (T s u v d r : ℝ) (hs : 0 ≤ s)
    (h : T+s-u-v-d ≤ 2*r) : T ≤ 2*r+u+v+d := by linarith

theorem div_one (T u r : ℝ) (hr : 0 ≤ r) (hu : 0 ≤ u) (h : T ≤ 2*r+u) :
    T/(1+r) ≤ 2+u := by
  apply (div_le_iff₀ (by positivity : 0 < 1+r)).mpr
  nlinarith

theorem bilinear_drift (a b d : ℝ) (h : a ≤ d) (hb : 0 ≤ b) :
    a*b ≤ d*b := mul_le_mul_of_nonneg_right h hb

theorem cost_three (u v t b : ℝ) (h : u ≤ b*v) (g : t ≤ 2+u+2*b*v) :
    t ≤ 2+3*b*v := by linarith

theorem first_moment (p a b : ℝ) (hp : 0 < p) (ha : 0 < a) (hb : 0 < b) :
    p/(p/(a*b)) = a*b := by field_simp

theorem root_split (I T V : ℝ) (hT : 0 < T) (hV : 0 ≤ V) :
    (I/T)*(T/(1+V)) = I/(1+V) := by field_simp

theorem ordered_three (a b c q t : ℝ) (ha : a ≤ t) (hb : b ≤ t) (hc : c ≤ t)
    (h : 3*t+q < a+b+c+q) : False := by linarith

#print axioms diag_budget
#print axioms row_sym
#print axioms mass_mono
#print axioms constant_bound
#print axioms pair_eps
#print axioms pair_price
#print axioms cancel_same
#print axioms graph_charge
#print axioms row_cap
#print axioms reserve
#print axioms split_event
#print axioms diff_bound
#print axioms neg_mass
#print axioms neg_rank
#print axioms subset_prob
#print axioms one_drop
#print axioms ordered_drop
#print axioms tensor_factor
#print axioms same_base
#print axioms paired_drop
#print axioms transfer
#print axioms neg_witness
#print axioms two_sided
#print axioms div_one
#print axioms bilinear_drift
#print axioms cost_three
#print axioms first_moment
#print axioms root_split
#print axioms ordered_three

end Closure220
