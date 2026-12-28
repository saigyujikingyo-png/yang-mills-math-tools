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
namespace Shutter256

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}


/- Menu estimates, disjointness tests and signed densities. -/






/- The common denominator, support and two reflected copies. -/

/- Weights, Markov powers and orbit comparisons. -/

theorem random_product_bound (hc : 0 ≤ c)
    (h₂ : 0 ≤ b) (h₃ : 0 ≤ d) (h₄ : 0 ≤ e)
    (ha : a ≤ c) (hb : b ≤ c) (hd : d ≤ c) (he : e ≤ c) :
    a*b*d*e ≤ c^4 := by
  rw [show c^4=c*c*c*c by ring]
  exact mul_le_mul (mul_le_mul (mul_le_mul ha hb h₂ hc) hd h₃
    (by positivity)) he h₄ (by positivity)

theorem fourfold_reflection (h₁ : x^2 ≤ y) (h₂ : y^2 ≤ z) :
    x^4 ≤ z := by nlinarith [sq_nonneg x, mul_nonneg (sub_nonneg.mpr h₁) (show 0 ≤ y+x^2 by nlinarith [sq_nonneg x])]

theorem posterior_small (l : 0 ≤ a)
    (h₁ : x ≤ b) : x ≤ a+b*(if a ≤ x then 1 else 0) := by
  split <;> linarith

theorem cut_Hellinger (h : x ≤ a) :
    Real.sqrt x ≤ Real.sqrt a := by exact Real.sqrt_le_sqrt h

theorem squared_overlap (h : x^2 ≤ y) (h' : y ≤ x) :
    0 ≤ y ∧ y ≤ 1 := by
  constructor <;> nlinarith [sq_nonneg x, sq_nonneg (x-1)]

theorem mean_root_square {ι : Type*} (S : Finset ι) (w u : ι → ℝ)
    (hw : ∀ i ∈ S, 0 ≤ w i) (hs : (∑ i ∈ S, w i) = 1) :
    (∑ i ∈ S, w i * u i)^2 ≤ ∑ i ∈ S, w i * u i ^ 2 := by
  let t := ∑ i ∈ S, w i * u i
  have v : 0 ≤ ∑ i ∈ S, (w i * (u i ^ 2) - 2*t*(w i*u i) + t^2*w i) := by
    exact Finset.sum_nonneg fun i hi => by
      rw [show w i * (u i ^ 2) - 2*t*(w i*u i) + t^2*w i =
        w i*(u i-t)^2 by ring]
      exact mul_nonneg (hw i hi) (sq_nonneg _)
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
    ← Finset.mul_sum, hs] at v
  change t^2 ≤ _
  change 0 ≤ _ - 2*t*t + t^2*1 at v
  linarith

theorem recognition (h : x ≤ p+(n-1)/b) (hb : 0 < b) :
    (x-p)*b ≤ n-1 := by
  apply (le_div_iff₀ hb).mp
  linarith

theorem cut_ratio (hk : k ≠ 0) (hf : f ≠ 0) (hg : g ≠ 0)
    (ht : t ≠ 0) (hz : z ≠ 0) (hh : h ≠ 0) :
    (p/(h*f*g))/k = (t/(z*f*g)) * (p/(k*t*h/z)) := by
  field_simp

theorem two_mirror_event (ha : p^2 ≤ a) (hb : a ≤ 1-q+2*h*e+c)
    (hq : d ≤ q) : p^2 ≤ 1-d+2*h*e+c := by linarith

theorem one_wall_limit (hd : 0 ≤ 1-d) (h : p^2 ≤ 1-d) :
    1-Real.sqrt (1-d) ≤ 1-p := by
  have hr := Real.sq_sqrt hd
  nlinarith [Real.sqrt_nonneg (1-d)]

theorem conv_exchange (h₁ : a ≤ b) (h₂ : d ≤ c) :
    a*c+b*d ≤ b*c+a*d := by nlinarith [mul_nonneg (sub_nonneg.mpr h₁) (sub_nonneg.mpr h₂)]

theorem off_main_sum {ι : Type*} (S : Finset ι) (x y : ι → ℝ)
    (hx : ∀ i ∈ S, 0 ≤ x i) (hy : ∀ i ∈ S, 0 ≤ y i) :
    (∑ i ∈ S, x i*y i) ≤ (∑ i ∈ S, x i)*(∑ i ∈ S, y i) := by
  rw [Finset.sum_mul]
  apply Finset.sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_left (Finset.single_le_sum hy hi) (hx i hi)

theorem convolution_bound (h : z ≤ a*b+(1-a)*(1-b)) :
    2*z-1 ≤ (2*a-1)*(2*b-1) := by linarith

theorem two_varying_factors (ha : 1/2 ≤ a) (hb : 1/2 ≤ b)
    (h₁ : 2*a-1 ≤ x) (h₂ : 2*b-1 ≤ y) (h : z ≤ a*b+(1-a)*(1-b)) :
    2*z-1 ≤ x*y := by
  apply le_trans (convolution_bound h)
  exact mul_le_mul h₁ h₂ (by linarith) (by linarith)

theorem correct_product {ι : Type*} (S : Finset ι) (e : ι → ℝ)
    (he : ∀ i ∈ S, e i ≤ 1/2) :
    (∏ i ∈ S, (1-2*e i)) ≤ (∏ i ∈ S, (1-e i))^2 := by
  rw [← Finset.prod_pow]
  apply Finset.prod_le_prod
  · exact fun i hi => by linarith [he i hi]
  · exact fun i _ => by nlinarith [sq_nonneg (e i)]

theorem prod_bias {ι : Type*} (S : Finset ι) (e : ι → ℝ)
    (he : ∀ i ∈ S, 0 ≤ e i) (hf : ∀ i ∈ S, e i ≤ 1/2) :
    1 - 2 * (∑ i ∈ S, e i) ≤ ∏ i ∈ S, (1-2*e i) := by
  classical
  induction S using Finset.induction_on with
  | empty => simp
  | @insert i S hi ih =>
    rw [Finset.sum_insert hi, Finset.prod_insert hi]
    have i₁ := he i (Finset.mem_insert_self i S)
    have i₂ := hf i (Finset.mem_insert_self i S)
    have hS : ∀ j ∈ S, 0 ≤ e j := fun j hj => he j (Finset.mem_insert_of_mem hj)
    have iS := ih hS (fun j hj => hf j (Finset.mem_insert_of_mem hj))
    nlinarith [mul_le_mul_of_nonneg_left iS (show 0 ≤ 1-2*e i by linarith),
      mul_nonneg i₁ (Finset.sum_nonneg hS)]

theorem product_inverse {ι : Type*} (S : Finset ι) (e : ι → ℝ)
    (he : ∀ i ∈ S, 0 ≤ e i) (hf : ∀ i ∈ S, e i ≤ 1/2) :
    (∏ i ∈ S, (1-2*e i)) * (1 + 2 * ∑ i ∈ S, e i) ≤ 1 := by
  classical
  induction S using Finset.induction_on with
  | empty => simp
  | @insert i S hi ih =>
    rw [Finset.sum_insert hi, Finset.prod_insert hi]
    have i₁ := he i (Finset.mem_insert_self i S)
    have i₂ := hf i (Finset.mem_insert_self i S)
    have hS : ∀ j ∈ S, 0 ≤ e j := fun j hj => he j (Finset.mem_insert_of_mem hj)
    have fS : ∀ j ∈ S, e j ≤ 1/2 := fun j hj => hf j (Finset.mem_insert_of_mem hj)
    have iS := ih hS fS
    have hn : 0 ≤ ∏ j ∈ S, (1-2*e j) :=
      Finset.prod_nonneg fun j hj => by linarith [fS j hj]
    have h : (1-2*e i) * (1+2*(e i+∑ j ∈ S, e j)) ≤ 1+2*∑ j ∈ S, e j := by
      nlinarith [mul_nonneg i₁ (Finset.sum_nonneg hS), sq_nonneg (e i)]
    exact le_trans (by rw [mul_comm (1-2*e i), mul_assoc]; exact
      mul_le_mul_of_nonneg_left h hn) iS

theorem unrestricted_to_bridge (hp : 0 < p) (h : a^2 = 2*p-1) (h₀ : 0 ≤ a) :
    1-a/p = (1-p)^2/(p*(p+a)) := by
  field_simp
  nlinarith

theorem modal_forced (hp : 3/4 < p) (h : 2*p-1 ≤ a^2) (h₀ : 0 ≤ a) :
    1/2 < a := by nlinarith

theorem mode_error (hp : 3/4 ≤ p) (h : a^2 = 2*p-1) (h₀ : 0 ≤ a) :
    1-a/p ≤ 2*(1-p)^2 := by
  rw [unrestricted_to_bridge (by linarith : 0 < p) h h₀]
  apply (div_le_iff₀ (by positivity : 0 < p*(p+a))).mpr
  nlinarith [mul_le_mul_of_nonneg_left
    (show 1 ≤ 2*(p*(p+a)) by nlinarith) (sq_nonneg (1-p))]

theorem odds_limit (he : 0 ≤ e) (hu : e ≤ 1/2) : e/(1-e) ≤ 2*e := by
  apply (div_le_iff₀ (by linarith : 0 < 1-e)).mpr
  nlinarith

theorem odds_change (hp : 0 < p) (h : p ≤ 1-a) (ha : 0 < a) :
    a ≤ (1-p)/p := by
  apply (le_div_iff₀ hp).mpr
  nlinarith

theorem two_point_cancel (hp : 0 < p) (hq : 0 < q) :
    (1-p)*(1-q) < (1-p)*(1-q) + p*q := by nlinarith [mul_pos hp hq]

theorem first_hit (ha : 0 < a)
    (h : x*a ≤ y) : x ≤ y/a := (le_div_iff₀ ha).mpr h

#print axioms random_product_bound
#print axioms fourfold_reflection
#print axioms posterior_small
#print axioms cut_Hellinger
#print axioms squared_overlap
#print axioms mean_root_square
#print axioms recognition
#print axioms cut_ratio
#print axioms two_mirror_event
#print axioms one_wall_limit
#print axioms conv_exchange
#print axioms off_main_sum
#print axioms convolution_bound
#print axioms two_varying_factors
#print axioms correct_product
#print axioms prod_bias
#print axioms product_inverse
#print axioms unrestricted_to_bridge
#print axioms modal_forced
#print axioms mode_error
#print axioms odds_limit
#print axioms odds_change
#print axioms two_point_cancel
#print axioms first_hit

end Shutter256
