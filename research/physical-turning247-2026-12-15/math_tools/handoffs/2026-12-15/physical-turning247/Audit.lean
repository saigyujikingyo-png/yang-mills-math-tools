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
namespace Turning247

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}


/- Reflection, strip budgets, and moving finite bases. -/
theorem diagonal_bound (hn : 1 < n) (hh : 0 ≤ 4/n - (1-1/n)*x) :
    x ≤ 4/(n-1) := by
  have h0 : 0 < n := by linarith
  have h1 : 0 < n-1 := by linarith
  rw [le_div_iff₀ h1]
  field_simp at hh
  linarith

theorem group_lengths (ha : a ≤ 2*k) (hb : b ≤ 2*k)
    (hy : 0 ≤ y) (hz : y ≤ 4*k-a-b) :
    0 ≤ min (2*k-a) y ∧ min (2*k-a) y ≤ 2*k-a ∧
    0 ≤ y-min (2*k-a) y ∧ y-min (2*k-a) y ≤ 2*k-b := by
  rcases le_total (2*k-a) y with h|h
  · rw [min_eq_left h]
    constructor
    · linarith
    exact ⟨le_rfl, by linarith, by linarith⟩
  rw [min_eq_right h]
  exact ⟨hy, h, by linarith, by linarith⟩

theorem overlap_cuts (hl : l < 2) : 0 < 2*(4-l)-4 := by linarith
theorem merge_room (hl : l < 2) (hg : 0 < g) :
    0 < min ((2-l)/2) (g/2) ∧ l+min ((2-l)/2) (g/2) < 2 ∧
    min ((2-l)/2) (g/2) < g :=
  ⟨lt_min (by linarith) (by linarith),
   by linarith [min_le_left ((2-l)/2) (g/2)],
   by linarith [min_le_right ((2-l)/2) (g/2)]⟩

theorem trim_sum (ha : 0 ≤ a) (hh : a ≤ b) :
    a^2 ≤ b*a := by nlinarith

theorem two_views (hs : x^2 ≤ r*e*v) (hc : r*e = 4*c^2)
    (hn : 0 ≤ c) (hv : 0 ≤ v) : x ≤ c + c*v := by
  have hi : 0 ≤ c+c*v := by positivity
  have he : x^2 ≤ (c+c*v)^2 := by
    rw [hc] at hs
    nlinarith [sq_nonneg (c-c*v)]
  nlinarith

theorem scaled_slice (hd : 0 ≤ d) (ha : 0 < a) :
    d/(d+a) ≤ 1 := (div_le_one (by linarith : 0 < d+a)).mpr (by linarith)

theorem opposite_mixture :
    ((1+d*x)*(1+d*y)+(1-d*x)*(1-d*y))/2-1=d^2*x*y := by ring

theorem signed_partition (he : x ≤ e+2*b) (hd : b ≤ d+e)
    (hi : d ≤ u*e+v*w) : x ≤ (3+2*u)*e+2*v*w := by linarith

theorem net_bound (hu : 2 ≤ u) : 3+2*u ≤ 4*u := by linarith

/- Sharp loss for a masked decision, and no assumptions on within-box dependence. -/
theorem two_prices :
    min x p + min y p - p ≤ min x y := by
  apply le_min
  · linarith [min_le_left x p, min_le_right y p]
  linarith [min_le_right x p, min_le_left y p]

theorem minimum_product (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (min x y)^2 ≤ x*y := by
  rcases le_total x y with h|h
  · rw [min_eq_left h]
    nlinarith
  rw [min_eq_right h]
  nlinarith

theorem conditional_price (hy : y ≤ 2*min x p - p)
    (hz : z ≤ 2*min a p - p) : (y+z)/2 ≤ min x a := by
  linarith [two_prices (x:=x) (y:=a) (p:=p)]

theorem penalty (hb : 0 < b)
    (hc : 0 ≤ c) (hp : s ≤ c) (hw : c^2 ≤ f + a*e/b)
    (hs : 0 ≤ s) : (s^2-f)*b ≤ a*e := by
  apply (le_div_iff₀ hb).mp
  nlinarith

theorem binary_loss (hx : x = 0 ∨ x = 1) (hp : 0 ≤ p) (hq : p ≤ 1) :
    |x-p| = x-(2*x-1)*p := by
  rcases hx with hx|hx
  · rw [hx, abs_of_nonpos (by linarith : 0-p ≤ 0)]
    ring
  rw [hx, abs_of_nonneg (by linarith : 0 ≤ 1-p)]
  ring

theorem many_windows (hc : x ≤ n) : x*q ≤ n*q + |n-x| * |q| := by
  rw [abs_of_nonneg (sub_nonneg.mpr hc)]
  have := mul_le_mul_of_nonneg_left (neg_le_abs q) (sub_nonneg.mpr hc)
  linarith

theorem variance_balance :
    (x-h)^2 = d^2 + 2*d*(x-d)-2*d*h+(x-d-h)^2 := by ring

theorem hidden_residual (hn : 0 ≤ t)
    (he : x = v+2*d-2*g+t) (hs : -s ≤ d) (hw : g ≤ w) :
    v-2*s-2*w ≤ x := by linarith

theorem projected_variance (he : x = v+2*d-2*g+t)
    (hx : y = v+2*d+e) (hn : 0 ≤ t) (hw : g ≤ w) :
    y-x ≤ e+2*w := by linarith

theorem orbit_identity : ((x-y)^2+(y-x)^2)/2=x^2+y^2-2*x*y := by ring
theorem sharp_abstention : ((2*(1/2:ℝ)-1)*p=0) := by ring

/- Finite partition estimate, independent of the number of latent components. -/
theorem sum_masked {ι : Type*} [Fintype ι] (f p : ι → ℝ)
    (σ : ι ≃ ι) (hp : ∀ j, p (σ j) = p j) :
    ∑ j, (2 * min (f j) (p j) - p j) ≤ ∑ j, min (f j) (f (σ j)) := by
  have H := Equiv.sum_comp σ (fun j => 2 * min (f j) (p j) - p j)
  have hh : (∑ j, (2 * min (f j) (p j) - p j)) +
      (∑ j, (2 * min (f (σ j)) (p (σ j)) - p (σ j))) ≤
        2 * ∑ j, min (f j) (f (σ j)) := by
    rw [← Finset.sum_add_distrib, Finset.mul_sum]
    apply Finset.sum_le_sum
    intro j _
    rw [hp]
    linarith [two_prices (x := f j) (y := f (σ j)) (p := p j)]
  linarith

#print axioms diagonal_bound
#print axioms group_lengths
#print axioms overlap_cuts
#print axioms merge_room
#print axioms trim_sum
#print axioms two_views
#print axioms scaled_slice
#print axioms opposite_mixture
#print axioms signed_partition
#print axioms net_bound
#print axioms two_prices
#print axioms minimum_product
#print axioms conditional_price
#print axioms penalty
#print axioms binary_loss
#print axioms many_windows
#print axioms variance_balance
#print axioms hidden_residual
#print axioms projected_variance
#print axioms orbit_identity
#print axioms sharp_abstention
#print axioms sum_masked

end Turning247
