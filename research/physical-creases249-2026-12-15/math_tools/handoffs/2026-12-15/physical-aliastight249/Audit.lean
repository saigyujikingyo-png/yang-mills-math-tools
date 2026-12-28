import Mathlib.Data.Fintype.Pigeonhole
import Mathlib.Data.Fintype.Card
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite parts of ALS. No assumptions about the limiting Wilson measure are encoded. -/
noncomputable section
namespace AliasTight249

variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}

/- The two comparison geometries and the simultaneous return. -/
theorem diagonal_inverse (ht : t = m+h) :
    m+(m+2*h)=2*t := by linarith

theorem diagonal_left (ht : t = m+h) :
    t-h=m ∧ -h-t-m=-(2*t) := by constructor <;> linarith

theorem diagonal_right (ht : t = m+h) :
    t+h=m+2*h ∧ h-t-(m+2*h)=-(2*t) := by constructor <;> linarith

theorem swap_one_step (hb : b = q*g) :
    b+q=q*(g+1) ∧ q*(b+q) = q*b + q^2 := by constructor <;> nlinarith

theorem character_step (hres : d^2 = 2*(1-x)) (hc : y^2 ≤ d^2) (hd : 0 ≤ d) :
    -d ≤ y ∧ y ≤ d ∧ 0 ≤ 1-x := by
  refine ⟨?_, ?_, ?_⟩ <;> nlinarith [sq_nonneg d]

theorem return_bins {N : ℕ} (f : Fin (N+1) → Fin N) :
    ∃ i j, i ≠ j ∧ f i = f j := by
  apply Fintype.exists_ne_map_eq_of_card_lt f
  simp

theorem return_budget (ha : x ≤ a^2) (hb : y ≤ 4*b) :
    x+y ≤ a^2+4*b := by linarith

theorem shift_transfer (ha : 2*(1-x) ≤ a^2) (hb : x-y ≤ e) :
    2*(1-y) ≤ a^2+2*e := by linarith

/- Independent integer checks of the mesh construction. Here L = a*d, r = L*v. -/
theorem common_multiple (A L j t : ℕ) (he : L = j*t) :
    2*L*(A*L*j)^2*t^2 = 2*A^2*L^5 := by
  rw [he]; ring

theorem origin_offset (L r v g : ℕ) (he : r=L*v) :
    2*L*r^2*(g+v) = 2*L*r^2*g + 2*r^3 := by
  rw [he]; ring

theorem left_return_steps (r : ℤ) :
    2*r^3+2=2*(r+1)*(r^2-r+1) := by ring

theorem right_reference (L r g : ℕ) :
    2*L*r^2*g*(r+1)=r*(2*L*r*(r+1)*g) := by ring

theorem right_angle (a d r g : ℕ) :
    2*(a*d)*r*(r+1)*g + 2*d*r*(r+1) = 2*d*r*(r+1)*(a*g+1) := by ring

theorem diagonal_walk (a d r g : ℕ) :
    2*(a*d)*r^2*g + 2*(d*r)*(a*g+r+1) =
     2*(a*d)*r*(r+1)*g + 2*d*r*(r+1) := by ring

theorem remove_two_returns (a r g : ℕ) :
    a*g+r+1=(r+1)+a*g ∧ a*g+r+1=r+(a*g+1) := by
  constructor <;> ring

theorem right_return_steps (L d r g : ℤ) :
    2*L*r*(r+1)*g+2*d*r*(r+1) - (2*L*r^2*g+2*r^3) =
      2*r*(L*g+d*(r+1)-r^2) := by ring

theorem walk_payment (hm : m = n-2*r^3)
    (hp : p = n+x-2*r^2*(r+1)+q) :
    (n+2-t)+(n+2-m)+(p-m)+(p-n)=n-t+4+2*x-4*r^2+2*q := by
  rw [hm,hp]; ring

theorem walk_cost_bound (hu : n-t ≤ h) (hq : q ≤ 3*s) :
    n-t+4+2*x-4*r^2+2*q ≤ h+4+2*x+6*s := by nlinarith

theorem sum_route (h₁ : b-a ≤ w) (h₂ : c-b ≤ e) (h₃ : d-c ≤ x)
    (h₄ : f-d ≤ e) (h₅ : g-f ≤ y) (h₆ : i-g ≤ v)
    (h₇ : j-i ≤ z) (h₈ : 1-j ≤ e) :
    1-a ≤ w+x+y+z+3*e+v := by linarith

/- Rank-independent band exclusion. -/
theorem square_phase :
    4*(1-x)-(1-(2*x^2-1))=2*(1-x)^2 := by ring

theorem phase_cost (h₁ : c ≤ 1) (h₂ : 1-b ≤ 4*(1-a)-3*(1-c)) :
    4*a-3 ≤ b := by linarith

theorem cutoff (ha : (16:ℝ)/21 < a) (hb : 4*a-3 ≤ b) :
    (1:ℝ)/21 < b := by linarith

theorem band_factor :
    x*(1-x)^2-400/9261=(x-1/21)*(16/21-x)*(25/21-x) := by ring

theorem band_exclusion (h₁ : 1/21 ≤ x) (h₂ : x ≤ 16/21) :
    400/9261 ≤ x*(1-x)^2 := by
  have ha : 0 ≤ x-1/21 := by linarith
  have hb : 0 ≤ 16/21-x := by linarith
  have hc : 0 ≤ 25/21-x := by linarith
  have ht := mul_nonneg (mul_nonneg ha hb) hc
  linarith [band_factor (x:=x)]

theorem squared_defect : 1-(2*(1-x)^2-1)=4*x-2*x^2 := by ring

theorem max_defect (hx : 0 < x) (hm : 4*x-2*x^2 ≤ x) :
    3/2 ≤ x := by
  by_contra! h
  nlinarith [mul_pos hx (show 0 < 3/2-x by linarith)]

theorem real_defect (hx : 16/21 < x) : 32/21 < 2*x := by linarith

theorem conjugate_pair (hx : 16/21 < x) (hy : 3/2 ≤ y) :
    32/21 < 2*x*y := by
  nlinarith [mul_nonneg (show 0 ≤ x by linarith) (show 0 ≤ y-3/2 by linarith)]

theorem trace_nonnegative (hx : 0 ≤ x) (hy : y ≤ 1) :
    0 ≤ x*(1-y) := mul_nonneg hx (by linarith)

theorem tail_estimate (hx : 0 ≤ x) (ha : -1 ≤ y) :
    x*(1-y) ≤ 2*x := by nlinarith

/- Recover the exact finite integer ranks from two more heat combinations. -/
theorem smoothing_error :
    1-(3*x^2-2*x^3)=(1+2*x)*(1-x)^2 := by ring

theorem smoothing_low (ha : 0 ≤ x) (hb : x ≤ 1/21) :
    0 ≤ 3*x^2-2*x^3 ∧ 3*x^2-2*x^3 ≤ (53/16)*x*(1-x)^2 := by
  have h₁ : 0 ≤ x^3 := by positivity
  have h₂ := mul_nonneg (sq_nonneg x) (show 0 ≤ 3-2*x by linarith)
  have h₃ := mul_nonneg ha (show 0 ≤ 1-5*x by linarith)
  constructor <;> nlinarith

theorem smoothing_high (ha : 16/21 ≤ x) :
    0 ≤ 1-(3*x^2-2*x^3) ∧ 1-(3*x^2-2*x^3) ≤ (53/16)*x*(1-x)^2 := by
  rw [smoothing_error]
  constructor
  · exact mul_nonneg (by linarith) (sq_nonneg _)
  have h₁ := mul_nonneg (show 0 ≤ 53/16*x-(1+2*x) by linarith) (sq_nonneg (1-x))
  linarith

theorem rounding_bound (he : e < 400/9261) :
    53/16*e < 1325/9261 ∧ 53/16*e < 1/2 := by constructor <;> linarith

theorem rounding_unique {i j : ℤ} (hi : |x-i| < 1/2) (hj : |x-j| < 1/2) :
    i = j := by
  rcases abs_lt.mp hi with ⟨ha,hb⟩
  rcases abs_lt.mp hj with ⟨hc,hd⟩
  have h₁ : (i : ℝ) < (j : ℝ)+1 := by linarith
  have h₂ : (j : ℝ) < (i : ℝ)+1 := by linarith
  have h₃ : i < j+1 := by exact_mod_cast h₁
  have h₄ : j < i+1 := by exact_mod_cast h₂
  exact le_antisymm (Int.lt_add_one_iff.mp h₃) (Int.lt_add_one_iff.mp h₄)

theorem sum_error {ι : Type*} [Fintype ι] (f g : ι → ℝ)
    (hf : ∀ i, |f i| ≤ 53/16*g i) :
    |∑ i, f i| ≤ 53/16*∑ i, g i := by
  apply le_trans (Finset.abs_sum_le_sum_abs _ _)
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum fun i _ => hf i

/- Parity-separated and paired seams. -/
theorem parity_cost (hc : |c| ≤ b) (hd : 2*b ≤ d) :
    |(a+c)-(a-c)| ≤ d := by
  rw [show (a+c)-(a-c)=2*c by ring, abs_mul, abs_of_pos (by norm_num : (0:ℝ)<2)]
  linarith

theorem seam_reweight (hb : 0 < y) (hc : |x-y| ≤ e)
    (hd : a ≤ e) (ht : 0 ≤ b) (hu : b ≤ y) :
    a*y+b*|x-y| ≤ 2*e*y := by
  have he := (abs_nonneg (x-y)).trans hc
  linarith [mul_le_mul_of_nonneg_left hc ht, mul_le_mul_of_nonneg_right hd hb.le,
    mul_le_mul_of_nonneg_right hu he]

theorem seam_minorant (h₁ : c ≤ d) (h₂ : c ≤ b) (h₃ : 0 ≤ x)
    (h₄ : 0 ≤ y) : x*c+y*c ≤ x*d+y*b := by nlinarith

#print axioms diagonal_inverse
#print axioms diagonal_left
#print axioms diagonal_right
#print axioms swap_one_step
#print axioms character_step
#print axioms return_bins
#print axioms return_budget
#print axioms shift_transfer
#print axioms common_multiple
#print axioms origin_offset
#print axioms left_return_steps
#print axioms right_reference
#print axioms right_angle
#print axioms diagonal_walk
#print axioms remove_two_returns
#print axioms right_return_steps
#print axioms walk_payment
#print axioms walk_cost_bound
#print axioms sum_route
#print axioms square_phase
#print axioms phase_cost
#print axioms cutoff
#print axioms band_factor
#print axioms band_exclusion
#print axioms squared_defect
#print axioms max_defect
#print axioms real_defect
#print axioms conjugate_pair
#print axioms trace_nonnegative
#print axioms tail_estimate
#print axioms smoothing_error
#print axioms smoothing_low
#print axioms smoothing_high
#print axioms rounding_bound
#print axioms rounding_unique
#print axioms sum_error
#print axioms parity_cost
#print axioms seam_reweight
#print axioms seam_minorant

end AliasTight249
