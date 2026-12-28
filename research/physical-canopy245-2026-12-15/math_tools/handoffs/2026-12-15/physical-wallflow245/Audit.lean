import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset

/- Finite scalar consequences. No measure or continuum claims. -/
namespace WallFlow245
noncomputable section
open Finset
variable {ι : Type*}

theorem forest_count (g N : ℝ) :
    2*N*(g+2*(g-1)-(g-1)) = (4*g-2)*N := by ring

theorem restart {d h i j c e m : ℝ}
    (hd : d ≤ h+c) (hh : h ≤ i+j) (hi : i ≤ e) (hj : j ≤ m) :
    d ≤ c+e+m := by linarith

theorem tail_half (s : Finset ι) (p d : ι → ℝ) {b : ℝ}
    (hp : ∀ i ∈ s, 0 ≤ p i) (hh : ∀ i ∈ s, b ≤ d i) :
    b * ∑ i ∈ s, p i ≤ ∑ i ∈ s, p i * d i := by
  rw [mul_comm, sum_mul]
  exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (hh i hi) (hp i hi))

theorem hole_score {i j r g u v x y : ℝ}
    (ha : i-x-2*v ≤ j) (hb : r ≤ y+2*v)
    (hc : -v ≤ g) (hd : u = j-r+g) :
    i-x-y-5*v ≤ u := by linarith

theorem split_square (a b : ℝ) : (a+b)^2 ≤ 2*a^2+2*b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem projection_bound {a b c d : ℝ} (h : a ≤ b)
    (k : b ≤ (c+d)^2) : a ≤ 2*c^2+2*d^2 :=
  h.trans (k.trans (split_square c d))

theorem adaptive_weight (s : Finset ι) (p w f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hw : ∀ i ∈ s, w i ≤ 1)
    (hf : ∀ i ∈ s, 0 ≤ f i) :
    (∑ i ∈ s, p i * w i * f i) ≤ ∑ i ∈ s, p i * f i := by
  apply sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_right
    (mul_le_of_le_one_right (hp i hi) (hw i hi)) (hf i hi)

theorem long_word {a b c d : ℝ} (ha : a ≤ b*c)
    (hb : b^2 ≤ d) (hc : c^2 ≤ d) : a ≤ d := by
  nlinarith [sq_nonneg (b-c)]

theorem triangular (g : ℝ) (hg : 0 < g) :
    (g-1)^2/(2*(1+g)) = (g+1)/2-2*g/(1+g) := by
  field_simp
  ring

theorem triangle_gap (g h : ℝ) (hg : 0 < g) (hh : 0 < h) :
    2/(1+g)-2/(1+h)+2*(g-h)/(1+h)^2 =
    2*(g-h)^2/((1+g)*(1+h)^2) := by
  field_simp
  ring

theorem score_sign (g h : ℝ) (hg : 0 < g) (hh : 0 < h) :
    (1+g)/2*((g-1)/(g+1)-(h-1)/(h+1))^2 =
    2*(g-h)^2/((1+g)*(1+h)^2) := by
  field_simp
  ring

theorem triangle_floor {g : ℝ} (hg : 0 ≤ g) :
    0 ≤ 2*g/(1+g) ∧ 2*g/(1+g) ≤ 2 := by
  constructor
  · positivity
  · apply (div_le_iff₀ (by positivity : 0 < 1+g)).mpr
    linarith

theorem ratio_loss {a d l : ℝ} (ha : 0 ≤ a) (hd : 1/2 ≤ d)
    (hl : a*d ≤ l) : a ≤ 2*l := by
  nlinarith [mul_le_mul_of_nonneg_left hd ha]

theorem path_loss (d l : ℕ → ℝ) (h : ∀ i, l i ≤ d i-d (i+1))
    (n : ℕ) : (∑ i ∈ range n, l i) ≤ d 0-d n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ]
    linarith [h n]

theorem high_state {a d : ℝ} (h : a ≤ d) (hd : d < 1/2) :
    1 ≤ 2*(1-a) := by linarith

theorem overlap_square {a : ℝ} (ha : 0 ≤ a) (hb : a ≤ 1) :
    a^2 ≤ a := by nlinarith

theorem min_overlap {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (min a b)^2 ≤ a*b := by
  rcases le_total a b with h | h
  · rw [min_eq_left h, sq]
    exact mul_le_mul_of_nonneg_left h ha
  · rw [min_eq_right h, sq]
    exact mul_le_mul_of_nonneg_right h hb

theorem parity_step (a b c d : ℝ) :
    (a*c+b*d)-(a*d+b*c) = (a-b)*(c-d) := by ring

theorem parity_sum (a b c d : ℝ) :
    (a*c+b*d)+(a*d+b*c) = (a+b)*(c+d) := by ring

theorem crossing (a b : ℝ) : a+b-|a-b| = 2*min a b := by
  rcases le_total a b with h | h
  · rw [min_eq_left h, abs_of_nonpos (sub_nonpos.mpr h)]
    ring
  · rw [min_eq_right h, abs_of_nonneg (sub_nonneg.mpr h)]
    ring

theorem raw_mass (s : Finset ι) (a b : ι → ℝ) :
    (∑ i ∈ s, min (a i) (b i)) ≤ min (∑ i ∈ s, a i) (∑ i ∈ s, b i) := by
  exact le_min (sum_le_sum fun _ _ => min_le_left _ _)
    (sum_le_sum fun _ _ => min_le_right _ _)

theorem raw_accept {a b c : ℝ} (hs : 0 < a+b) (h : c ≤ min a b) :
    2*c/(a+b) ≤ 1-|a-b|/(a+b) := by
  rw [le_sub_iff_add_le, ← add_div, div_le_iff₀ hs]
  linarith [crossing a b]

theorem product_escape (s : Finset ι) (a b : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, a i ≤ 1-b i) :
    1-(∏ i ∈ s, (1-b i)) ≤ 1-∏ i ∈ s, a i := by
  exact sub_le_sub_left (prod_le_prod ha hb) 1

theorem cut_discount {x g : ℝ} (hx : x ≤ 1) (hg : 0 ≤ g) :
    1-g ≤ 1-x*g := by nlinarith

theorem loss_threshold {m a : ℝ} (hm : 0 ≤ m) (ha : 0 ≤ a) :
    (1+m+a)*(1-m) ≤ 1+a := by nlinarith

#print axioms forest_count
#print axioms restart
#print axioms tail_half
#print axioms hole_score
#print axioms split_square
#print axioms projection_bound
#print axioms adaptive_weight
#print axioms long_word
#print axioms triangular
#print axioms triangle_gap
#print axioms score_sign
#print axioms triangle_floor
#print axioms ratio_loss
#print axioms path_loss
#print axioms high_state
#print axioms overlap_square
#print axioms min_overlap
#print axioms parity_step
#print axioms parity_sum
#print axioms crossing
#print axioms raw_mass
#print axioms raw_accept
#print axioms product_escape
#print axioms cut_discount
#print axioms loss_threshold
end
end WallFlow245
