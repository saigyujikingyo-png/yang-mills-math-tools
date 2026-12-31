import Mathlib.Order.Interval.Finset.Nat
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
namespace PeakLaw318
open Real

/- Window transfer, recurrence on a geometric scale, B2--B4. -/
theorem move_window {z y c x x' : ℝ}
    (hxy : |x| ≤ 1) (hδ : |x-x'| ≤ c * y + z)
    (h : c * y + z ≤ 1 + 4*c) : |x'| ≤ 2+4*c := by
  rw [abs_le] at hxy hδ ⊢
  constructor <;> nlinarith

theorem ratio_shift {Y : ℝ} (h : 1 < Y) :
    (Y-(Y-1)/2) / (Y-1-(Y-1)/2) = 1+2/(Y-1) := by
  have hy : 0 < Y-1 := by linarith
  have hd : 0 < Y-1-(Y-1)/2 := by linarith
  field_simp
  ring

theorem strip_bound {n n' v v' h e : ℝ}
    (a : n + v ≤ n' + v') (b : |v-h| ≤ e) (c : |v'-h| ≤ e) :
    n ≤ n' + 2 * e := by
  rw [abs_le] at b c
  linarith

theorem iterate_loss {u v e κ a : ℝ} (he : 0 ≤ e)
    (h : u ≤ v + e) (g : v ≤ κ*a*e) (l : κ*a+1 ≤ a) :
    u ≤ a * e := by
  nlinarith [mul_le_mul_of_nonneg_right l he]

theorem geom_price {κ : ℝ} (hk : κ < 1) :
    κ * (1/(1-κ)) + 1 = 1 / (1-κ) := by
  have : 0 < 1-κ := by linarith
  field_simp
  ring

theorem center_removal {z h e u d : ℝ} (hd : 0 ≤ d)
    (a : |z-h| ≤ e) (b : 0 ≤ u) (c : u ≤ d) :
    |(z-u)-h| ≤ e+d := by
  rw [abs_le] at a ⊢
  constructor <;> linarith

theorem common_platform (z₀ z₁ z₂ h : ℝ) :
    (z₀+h) - 2*(z₁+h) + (z₂+h) = z₀-2*z₁+z₂ := by ring

theorem even_convolution_gap {a b u v : ℝ}
    (h : 0 ≤ a) (g : 0 ≤ b) (c : |v| ≤ u) :
    0 ≤ (a+b)*u - (a-b)*v := by
  rw [abs_le] at c
  nlinarith [mul_nonneg h (show 0 ≤ u-v by linarith),
    mul_nonneg g (show 0 ≤ u+v by linarith)]

/- Scaling of real exponential sums and the repeated-root eliminator. -/
theorem pass_to_left {b t m : ℝ} (h : 0 ≤ b) (ht : t ≤ 3) :
    b * t - m ≤ 3*b - m := by nlinarith

theorem eliminate_price {b t h a : ℝ}
    (hb : 0 ≤ b) (ht : t+h ≤ a) : exp (b*t)*exp (b*h) ≤ exp (b*a) := by
  rw [← exp_add, exp_le_exp]
  nlinarith

theorem target_factor (b t s r u v : ℝ) :
    exp (-b*(t+s)) * u - r * exp (-b*t) * v =
      exp (-b*t) * (exp (-b*s) * u - r*v) := by
  rw [mul_add, exp_add]
  ring

theorem top_fraction {x y : ℝ} (hx : 0 < x) :
    x / max x y ≤ 1 ∧ y / max x y ≤ 1 := by
  have h : 0 < max x y := lt_of_lt_of_le hx (le_max_left _ _)
  constructor
  · rw [div_le_iff₀ h, one_mul]
    exact le_max_left _ _
  · rw [div_le_iff₀ h, one_mul]
    exact le_max_right _ _

theorem order_squeeze {x y k G : ℝ}
    (hk : 0 < k) (h : k*x ≤ y + 3*G) :
    x ≤ y/k + 3*G/k := by
  rw [← add_div, le_div_iff₀ hk]
  linarith

theorem peel_bound {x y a b : ℝ}
    (h : x ≤ y + a*b/2) (g : y ≤ a*b/4) :
    x - a*b ≤ -(a*b/4) := by linarith

theorem peel_exp {x y a b : ℝ}
    (h : x ≤ y + a*b/2) (g : y ≤ a*b/4) :
    exp x * exp (-a*b) ≤ exp (-(a*b/4)) := by
  rw [← exp_add, exp_le_exp]
  linarith [peel_bound h g]

theorem normalize_forward (a b x t : ℝ) :
    exp (-a*t)*exp (b*t)*exp ((a-x)*t) = exp ((b-x)*t) := by
  rw [← exp_add, ← exp_add]
  congr 1
  ring

theorem collision_factor (x y z t : ℝ) :
    (x*y)^2 - 2*z*x*y*t + z^2*t^2 = (x*y-z*t)^2 := by ring

theorem second_backward (x y a b : ℝ) :
    (a*x^2+b*y^2) - (x+y)*(a*x+b*y) + x*y*(a+b) = 0 := by ring

theorem quadratic_peel (x y a b : ℝ) :
    (x^2*(a*x+b) - 2*y*x*(a*x+b) + y^2*(a*x+b)) =
      (x-y)^2 * (a*x+b) := by ring

theorem elimination_id (A B U V Z : ℝ) (h : B*U + A*V = Z-A) :
    B*U - Z = -A*(V+1) := by linarith

theorem resonance_obs (x y u v : ℝ) :
    (x*u+y*v)^2 + (x*v-y*u)^2 = (x^2+y^2)*(u^2+v^2) := by ring

/- Highest-degree constraints and the two off-diagonal switches. -/
theorem bounded_imag {a b C : ℝ} (ha : 0 < a)
    (h : ∀ x y : ℝ, -a*x^2 + 2*b*x*y + a*y^2 ≤ C*y^2) :
    a^2+b^2 ≤ C*a := by
  have e := h b a
  apply le_of_mul_le_mul_left _ ha
  linarith

theorem zero_imag {b C : ℝ} (h : ∀ x : ℝ, 2*b*x ≤ C) : b = 0 := by
  by_contra hb
  have hv := h ((C+1)/(2*b))
  rw [mul_div_cancel₀ _ (by positivity : (2:ℝ) * b ≠ 0)] at hv
  linarith

theorem parabolic_pair (s t d e U W z : ℝ) :
    (z-s*W-d*U)*(z-t*W-e*U) =
     z^2-((s+t)*W+(d+e)*U)*z+s*t*W^2+(s*e+t*d)*W*U+d*e*U^2 := by ring

theorem offdiag_trace (a b c : ℝ) :
    (a^2+b^2+2*c^2)/2-(a^2+b^2)/2=c^2 := by ring

theorem offdiag_minor (x y c ε : ℝ) :
    (x*y-(ε*c)^2)-x*y= -(ε^2*c^2) := by ring

theorem vanishing_defect {X Y d : ℝ}
    (h : X ≤ Y + d) (g : Y ≤ X + d) : |X-Y| ≤ d := by
  rw [abs_le]
  exact ⟨by linarith, by linarith⟩

theorem second_power (p a b : ℝ) :
    (p-a-b)^2-(a+b)^2+2*a*b=p^2-2*p*(a+b)+2*a*b := by ring

theorem paired_moment {a b r : ℝ} (hr : 0 ≤ r) :
    (a+b)^2*r ≤ 2*(a^2+b^2)*r := by
  exact mul_le_mul_of_nonneg_right (by nlinarith [sq_nonneg (a-b)]) hr


/- Repeated-root residue degrees. -/
theorem cubic_pole (b t : ℝ) :
    (3:ℝ) * (-b^2) * t^3 / 6 = -b^2*t^3/2 := by ring

theorem cubic_newton {p q r : ℝ} (h₁ : p+q+r=0) :
    p^3+q^3+r^3 = 3*p*q*r := by
  linear_combination (p^2+q^2+r^2-p*q-q*r-r*p) * h₁

theorem degree_spread {p d n : ℕ} (h : n ≤ (2*p)*d+1) : n-1 ≤ (2*p)*d := by
  omega

theorem exp_reweight (w V e : ℝ) :
    exp (w * V) * exp e = exp (e+w*V) := by rw [← exp_add, add_comm]

theorem atom_transfer {p d e a : ℝ} (h : |p-d| ≤ a) (t : |e| ≤ a) :
    |p+e-d| ≤ 2*a := by
  rw [abs_le] at h t ⊢
  constructor <;> linarith

theorem split_bracket (a b c d : ℝ) :
   a*c + b*d - (a+b)*(c+d)/2 = (a-b)*(c-d)/2 := by ring

theorem one_sided_tail {x y b c : ℝ} (h₁ : x ≤ b) (h₂ : y ≤ c)
    (h : 0 ≤ b) (g : 0 ≤ y) : x*y ≤ b*c := by
  exact mul_le_mul h₁ h₂ g h

theorem signed_gap {a b c d : ℝ} (h : a ≤ b) (g : c ≤ d) :
    a-d ≤ b-c := by linarith

#print axioms move_window
#print axioms ratio_shift
#print axioms strip_bound
#print axioms iterate_loss
#print axioms geom_price
#print axioms center_removal
#print axioms common_platform
#print axioms even_convolution_gap
#print axioms pass_to_left
#print axioms eliminate_price
#print axioms target_factor
#print axioms top_fraction
#print axioms order_squeeze
#print axioms peel_bound
#print axioms peel_exp
#print axioms normalize_forward
#print axioms collision_factor
#print axioms second_backward
#print axioms quadratic_peel
#print axioms elimination_id
#print axioms resonance_obs
#print axioms bounded_imag
#print axioms zero_imag
#print axioms parabolic_pair
#print axioms offdiag_trace
#print axioms offdiag_minor
#print axioms vanishing_defect
#print axioms second_power
#print axioms paired_moment
#print axioms cubic_pole
#print axioms cubic_newton
#print axioms degree_spread
#print axioms exp_reweight
#print axioms atom_transfer
#print axioms split_bracket
#print axioms one_sided_tail
#print axioms signed_gap

end PeakLaw318
