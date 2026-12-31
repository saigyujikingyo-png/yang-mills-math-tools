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
namespace Cylinder296

open Real


open Finset

/- Real scalar and finite-sum checks. Probability, gauges and limits are not encoded. -/

theorem cylinder_bridge (p q a b h z : ℝ) (ha : p = a*h) (hb : q = b*h)
    (hq : q ≠ 0) (hr : a*z ≠ 0) (hs : b*z ≠ 0) :
    p^2 / (q*(a*z)) = p/(b*z) := by
  apply (div_eq_div_iff (mul_ne_zero hq hr) hs).2
  rw [ha, hb]
  ring

theorem bridge_aff (a b h z : ℝ) :
    (a*h)*(b*z) = (b*h)*(a*z) := by ring

theorem information_chain (xyz xy xz yz x y z : ℝ) :
    (xyz - xy - z) - (xy - x - y) =
    (xyz + y - xy - yz) + (xyz + x - xy - xz) - (xyz + z - xz - yz) := by
  ring

theorem conditional_price (b c d x y L : ℝ) :
    L + 2*b + x+y - (b-c-d) = L+b+c+d+x+y := by ring

theorem conditional_mean {v c b e f i j x : ℝ} (h : -2*c*v ≤ b)
    (he : -c*v ≤ e) (hf : -c*v ≤ f) (hi : 0 ≤ i) (hj : 0 ≤ j) :
    x-4*c*v ≤ x+b+e+f+i+j := by linarith

theorem short_charge (w l a b x y : ℝ) :
    (2*(w+l-a) - (2*w-b) - (x+y-2*a)) = b+2*(l-(x+y)/2) := by ring

theorem two_sided_moment {a b c x : ℝ}
    (hs : x ≤ a + b - 2) (ha : a ≤ 1) (hb : b ≤ c) :
    4*x ≤ 4*(c-1) := by linarith

theorem stationary_interval {a b t z : ℝ} (ha : a ≤ 0) (hb : -t ≤ b)
    (h : b ≤ a) : z-2*t ≤ z+2*b ∧ z+2*b ≤ z := by
  constructor <;> linarith

theorem target_mass {D L d c s : ℝ} (h : 0 < D) (hx : d = D*s)
    (hl : L-c ≤ d) (hu : d ≤ L) :
    (L-c)/D ≤ s ∧ s ≤ L/D := by
  constructor
  · apply (div_le_iff₀ h).2
    linarith
  · apply (le_div_iff₀ h).2
    linarith

theorem clipped_sum {n : ℕ} (v : Fin n → ℝ) {b L : ℝ}
    (h : (∑ i, v i) = b) (hL : 0 ≤ L) :
    |(∑ i, min L (max 0 (v i))) - L| ≤
        |b-L| + ∑ i, max 0 (-v i) := by
  rw [abs_le]
  let w := fun i : Fin n => min L (max 0 (v i))
  have hn : 0 ≤ ∑ i, max 0 (-v i) := sum_nonneg fun i _ => le_max_left _ _
  constructor
  · by_cases hu : ∀ i, v i ≤ L
    · have s : b ≤ ∑ i, w i := by
        rw [← h]
        exact sum_le_sum fun i _ => le_min (hu i) (le_max_right _ _)
      change _ ≤ (∑ i, w i) - L
      linarith [neg_abs_le (b-L)]
    · obtain ⟨j,hj⟩ := not_forall.mp hu
      have t : L ≤ w j := le_min le_rfl (le_trans (le_of_not_ge hj) (le_max_right _ _))
      have s : w j ≤ ∑ i, w i :=
        single_le_sum (f := w) (fun _ _ => le_min hL (le_max_left _ _)) (mem_univ j)
      change _ ≤ (∑ i, w i) - L
      linarith [abs_nonneg (b-L)]
  · have s : (∑ i, w i) ≤ ∑ i, (v i + max 0 (-v i)) := by
      apply sum_le_sum
      intro i _
      exact le_trans (min_le_right _ _) (max_le
        (by linarith [le_max_right 0 (-v i)]) (by linarith [le_max_left 0 (-v i)]))
    rw [sum_add_distrib, h] at s
    change (∑ i, w i) - L ≤ _
    linarith [le_abs_self (b-L)]

theorem template_variation {d a b c : ℝ} (ha : a ≤ 1) (hb : b ≤ 1)
    (hc : c ≤ a+b) (hd : d ≤ 2*c) : d ≤ 4 := by linarith

theorem clock_weight {g d y t s : ℝ} (hg : 0 ≤ g)
    (hd : 0 ≤ d) (hw : |y| ≤ Real.sqrt (g*d))
    (ht : 0 ≤ t) (hs : s ≤ t*y^2) : s ≤ t*g*d := by
  have h := pow_le_pow_left₀ (abs_nonneg _) hw 2
  rw [sq_abs, sq_sqrt (mul_nonneg hg hd)] at h
  rw [mul_assoc]
  exact le_trans hs (mul_le_mul_of_nonneg_left h ht)

/- Innovation clocks, preserving both mixed terms. -/
theorem variance_identity (p q r : ℝ) :
    ((p-q)^2+(p-r)^2)/2 = (q-r)^2/4 + (p-(q+r)/2)^2 := by ring

theorem variance_bound (p q r : ℝ) :
    (2*p-q-r)^2 ≤ 2*((p-q)^2+(p-r)^2) := by
  nlinarith [sq_nonneg (q-r)]

theorem mixed_law (p q r : ℝ) :
    (2*p-q-r)^2 = 4*(p-(q+r)/2)^2 := by ring

theorem innovation_charge (p q r : ℝ) :
    (2*p-q-r)*p - (2*p^2-q^2-r^2)/2 = ((p-q)^2+(p-r)^2)/2 := by ring

theorem one_clock (p q : ℝ) :
    (p-q)*p - (p^2-q^2)/2 = (p-q)^2/2 := by ring

theorem mid_drift (q r : ℝ) : (q-r)*((q+r)/2)-(q^2-r^2)/2 = 0 := by ring

theorem compression_factor (q r : ℝ) :
    (q^2+r^2)/4 - (q+r)^2/8 = (q-r)^2/8 := by ring

theorem single_prediction (p q r : ℝ) (h : p=q ∨ p=r) :
    (p-q)^2+(p-r)^2=(q-r)^2 ∧ (2*p-q-r)^2=(q-r)^2 := by
  rcases h with h|h <;> rw [h] <;> constructor <;> ring

theorem terminal_tail {l c h t e N : ℝ}
    (he : 0 < e) (h₁ : l-c-2*h ≤ t+N) (h₂ : N ≤ e*t+h/e) :
    (l-c-2*h-h/e)/(1+e) ≤ t := by
  apply (div_le_iff₀ (by positivity : 0 < 1+e)).2
  linarith

theorem bad_observation {b a s : ℝ} (h : 24*b ≤ s) (ha : s/2 ≤ a) :
    s/4 ≤ a-6*b := by linarith

theorem two_link_slope {d b s : ℝ} (hs : 0 < s) (hd : d ≤ 12*b*(12/s)) :
    d ≤ 144*b/s := by
  apply le_trans hd
  exact le_of_eq (by field_simp; ring)


/- CT1--7 -/
theorem bridge_ratio (u v w x y z : ℝ) :
    u+v+w-2*x-y = (u-(z+y)/2)+(v-(z+y)/2)-2*(x-z)+(w-z) := by ring

theorem local_entropy_bounds {g h i : ℝ} (h₁ : h ≤ g) (h₂ : 0 ≤ i) :
    0 ≤ 2*(g-h)+i := by linarith

theorem doubling_sum (g b : ℕ → ℝ) (n : ℕ) :
    (∑ i ∈ range n, (2*(g i-g (i+1))+b i)) =
    2*(g 0-g n)+∑ i ∈ range n, b i := by
  rw [sum_add_distrib, ← mul_sum, sum_range_sub']

theorem hybrid_loss {g G v t : ℝ} (h₁ : 0 < t) (hv : v ≤ t/2)
    (hg : 0 ≤ G) (h₂ : g ≤ 2*v/t*G) :
    g ≤ G := by
  apply le_trans h₂
  exact mul_le_of_le_one_left hg ((div_le_one h₁).2 (by linarith))

theorem total_defect {g h e b : ℝ} (h₁ : g ≤ b) (hh : 0 ≤ h) (he : e ≤ 2*b) :
    2*g-2*h+e ≤ 4*b := by linarith

theorem short_hs (x y : ℝ) : (x-y)^2=x^2-2*x*y+y^2 := by ring

theorem signed_tail {p q x y z g : ℝ} (h : |x-y| ≤ g) (hx : |z-x| ≤ p) (hy : |y| ≤ q) :
    |z| ≤ p+g+q := by
  rw [abs_le] at h hx hy ⊢
  constructor <;> linarith

theorem long_arm {s t u a b : ℝ} (h₁ : |s-t| ≤ a-1)
    (h₂ : |t-u| ≤ 1-b) : |s-u| ≤ a-b := by
  rw [abs_le] at h₁ h₂ ⊢
  constructor <;> linarith

theorem clock_tail {a b c x : ℝ} (h₁ : a ≤ c) (h₂ : 1-b ≤ c-1) :
    x+(a-1+1-b+c-1) ≤ x+3*(c-1) := by linarith

theorem volume_clip (g b : ℝ) : (g-b)^2+2*g*b = g^2+b^2 := by ring

/- Conditional-cell estimates: orientations and density changes -/
theorem normal_chord {x y d : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h₁ : x ≤ d^2) (h₂ : y ≤ d^2) : |(x-y)/2| ≤ d^2/2 := by
  rw [abs_le]
  constructor <;> linarith

theorem six_staples {a b d F : ℝ} (h : a ≤ d*F+3*b*d^2+18*b*d^2) :
    a ≤ d*F+21*b*d^2 := by linarith

theorem log_range_charge (d a b t : ℝ) :
    (d*(a+b)+42*t*d^2)^2/8 ≤ d^2/2*(a^2+b^2)+441*t^2*d^4 := by
  have h : d^2/2*(a^2+b^2)+441*t^2*d^4 - (d*(a+b)+42*t*d^2)^2/8 =
      (d*(a+b)-42*t*d^2)^2/8 + (d*(a-b))^2/4 := by ring
  exact sub_nonneg.mp (h.symm ▸ (by positivity : 0 ≤
      (d*(a+b)-42*t*d^2)^2/8 + (d*(a-b))^2/4))

theorem batch_entropy {n k t d p q b r l : ℝ}
    (hp : p ≤ 18*n*t) (hq : q ≤ 24*k*t*b+36*t*n*l)
    (hr : r ≤ d^2/2*(p+q)+441*n*t^2*d^4) :
    r ≤ t*d^2*((9+18*l)*n+12*k*b) +441*n*t^2*d^4 := by
  have h := mul_le_mul_of_nonneg_left (add_le_add hp hq)
                                  (by positivity : (0 : ℝ) ≤ d^2/2)
  linarith

theorem reverse_code {n z k A d c L : ℝ} (h₁ : L ≤ d)
    (h₂ : d-c ≤ z*(A*n+12*k*c)+441*n*z^2) :
    L ≤ (1+12*k*z)*c+n*(A*z+441*z^2) := by linarith

theorem mark_shift {a b x s : ℝ} (ha : |a| ≤ x) (hb : |b| ≤ s) :
    |a-b| ≤ x+s := by
  rw [abs_le] at ha hb ⊢
  constructor <;> linarith

theorem average_angle {m c d : ℝ} (hc : 0 ≤ 1-c) (hd : 1-c ≤ d^2/2)
    (hm : m ≤ 6) : (1-c)*m ≤ 3*d^2 := by
  nlinarith [mul_le_mul_of_nonneg_left hm hc]

theorem real_square_gap {m q : ℝ}  :
    2*m*q ≤ m^2+q^2 := by nlinarith [sq_nonneg (m-q)]

theorem extrapolate_sides (k : ℝ) : 2*(3+(2*k-1)+2*k)+(2*k-1)=10*k+3 := by ring

theorem extrapolate_full (k : ℝ) :
    4*((3+(k+1)+k)/2)+2*((1+(k+1)+k)/2)=6*k+10 := by ring

theorem extrapolate_order2 (k : ℝ) :
    4*(3+(2*k-1)+2*k)+2*(1+(2*k-1)+2*k)=24*k+8 := by ring

theorem match_even (s : ℝ) : 3*(9*s)+(10*6+3)*(6*s)=45*(9*s) := by ring

theorem match_odd (s : ℝ) : 3*(9*s)+(10*9+3)*(6*s)=65*(9*s) := by ring

theorem matching_tail {x h a b l : ℝ}
    (h₁ : x ≤ a+b) (h₂ : a ≤ h+2*l) (h₃ : b ≤ l) : x ≤ h+3*l := by linarith

theorem matched_range (g h q r p L : ℝ) (hg : L ≤ p) (hp : p ≤ q + h)
    (hh : h ≤ g+r) : L ≤ q+g+r := by linarith

#print axioms cylinder_bridge
#print axioms bridge_aff
#print axioms information_chain
#print axioms conditional_price
#print axioms conditional_mean
#print axioms short_charge
#print axioms two_sided_moment
#print axioms stationary_interval
#print axioms target_mass
#print axioms clipped_sum
#print axioms template_variation
#print axioms clock_weight
#print axioms variance_identity
#print axioms variance_bound
#print axioms mixed_law
#print axioms innovation_charge
#print axioms one_clock
#print axioms mid_drift
#print axioms compression_factor
#print axioms single_prediction
#print axioms terminal_tail
#print axioms bad_observation
#print axioms two_link_slope
#print axioms bridge_ratio
#print axioms local_entropy_bounds
#print axioms doubling_sum
#print axioms hybrid_loss
#print axioms total_defect
#print axioms short_hs
#print axioms signed_tail
#print axioms long_arm
#print axioms clock_tail
#print axioms volume_clip
#print axioms normal_chord
#print axioms six_staples
#print axioms log_range_charge
#print axioms batch_entropy
#print axioms reverse_code
#print axioms mark_shift
#print axioms average_angle
#print axioms real_square_gap
#print axioms extrapolate_sides
#print axioms extrapolate_full
#print axioms extrapolate_order2
#print axioms match_even
#print axioms match_odd
#print axioms matching_tail
#print axioms matched_range

end Cylinder296
