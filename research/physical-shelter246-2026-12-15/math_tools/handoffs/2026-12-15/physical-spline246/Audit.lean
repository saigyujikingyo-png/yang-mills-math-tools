import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite sums and scalar steps of SPL. Conditional independence and the
ordinary Wilson kernels are proved or specified in the accompanying text. -/
noncomputable section
namespace Spline246

theorem finite_slope_sum {ι : Type*} (s : Finset ι) (f : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, a ≤ f i) : (s.card : ℝ) * a ≤ ∑ i ∈ s, f i := by
  simpa using Finset.sum_le_sum (s := s) (f := fun _ => a) (g := f) h

theorem return_chord (u v w cap m : ℝ) (hm : 0 < m)
    (h : m * u ≤ v - w) (hv : v - w ≤ cap) : u ≤ cap / m := by
  rw [le_div_iff₀ hm, mul_comm]
  exact h.trans hv

theorem three_walls (g₁ g₂ g₃ g₄ c : ℝ) (h : g₁ - g₂ ≤ c) (hh : g₃ ≤ g₄) :
    g₁ - g₂ + g₃ - g₄ ≤ c := by linarith

theorem corners_circle (full row col center f₀ f₁ a b c d u v w : ℝ)
    (h : full = f₀ + a + b) (hr : row = f₁ + c) (hc : col = f₁ + d)
    (hl : c - b = -u) (hd : d - a = w - v) :
    f₀ + center - 2*f₁ = full - row - col + center + w - u - v := by
  linarith

theorem corrected_slope (f₀ f₁ f₂ k z g₀ g₁ : ℝ)
    (hk : 0 ≤ k) (hz : 0 ≤ z)
    (h : f₀ + f₂ - 2*f₁ = k + z - 2*(g₁-g₀)) :
    f₁ - f₀ + 2*g₀ ≤ f₂ - f₁ + 2*g₁ := by linarith

theorem local_slope {ι : Type*} (s : Finset ι) (d g : ι → ℝ)
    (f₀ f₁ slope l : ℝ) (hs : 0 < (s.card : ℝ)) (hf : 0 ≤ f₁)
    (h : ∀ i ∈ s, d i + 2*g i ≤ slope + 2*l)
    (hg : ∀ i ∈ s, 0 ≤ g i) (hd : ∑ i ∈ s, d i = f₁ - f₀) :
    -slope ≤ f₀ / (s.card : ℝ) + 2*l := by
  have hsum : ∑ i ∈ s, d i ≤ (s.card : ℝ) * (slope + 2*l) := by
    have aux : ∀ i ∈ s, d i ≤ slope + 2*l := by
      intro i hi
      linarith [h i hi, hg i hi]
    simpa [mul_add] using Finset.sum_le_sum (s := s) (f := d) (g := fun _ => slope + 2*l) aux
  rw [hd] at hsum
  rw [← sub_le_iff_le_add, le_div_iff₀ hs]
  nlinarith

theorem open_cost (g g' a b d ℓ Λ : ℝ)
    (h : d = g - g' + a + b) (ha : a ≤ 0) (hb : b ≤ 0)
    (hc : g - g' ≤ ℓ*Λ) : d ≤ ℓ*Λ := by linarith

theorem core_entropy (x y e d j l r c : ℝ)
    (hd : d = x + e) (hy : y = j + c - l - r) :
    x - y + e = d - j + l + r - c := by linarith

theorem entropy_left (d j l r c h x : ℝ)
    (hb : h = d - j + l + r - c) (hx : x ≤ l + d - j)
    (hc : c ≤ r) : x ≤ h := by linarith

theorem entropy_all (d j l r c h : ℝ)
    (hb : h = d - j + l + r - c) (hd : j ≤ d)
    (hl : c ≤ l) (hr : c ≤ r) (hc : 0 ≤ c) :
    0 ≤ h ∧ d-j ≤ h ∧ c ≤ h := by
  constructor
  · linarith
  constructor <;> linarith

theorem cost_window (y a b H L F : ℝ) (h : H = a - b + y)
    (hg : y ≤ L) (hf : a - b ≤ F + 2*L) : H ≤ F + 3*L := by
  linarith

theorem hellinger_event (x : ℝ) : x^2 ≤ 2 + 2*(x-1)^2 := by
  nlinarith [sq_nonneg (x-2)]

theorem first_hit {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (d : ℝ)
    (h : ∀ i ∈ s, p i ≤ q i * d) :
    ∑ i ∈ s, p i ≤ (∑ i ∈ s, q i) * d := by
  rw [Finset.sum_mul]
  exact Finset.sum_le_sum h

theorem weighted_hit (p mass d K t : ℝ) (hK : 0 ≤ K) (ht : 0 < t)
    (hp : p ≤ K * mass) (hm : t * mass ≤ d) : p ≤ K*d/t := by
  rw [le_div_iff₀ ht]
  calc
    p * t ≤ (K * mass) * t := mul_le_mul_of_nonneg_right hp ht.le
    _ = K * (t * mass) := by ring
    _ ≤ K * d := mul_le_mul_of_nonneg_left hm hK

theorem second_projection (p K t d : ℝ) (ht : 0 < t) (he : K*d = t^2)
    (h : p ≤ t + K*d/t) : p ≤ 2*t := by
  rw [he, sq, mul_div_cancel_right₀ _ ht.ne'] at h
  linarith

theorem double_tail (s x d t : ℝ) (hs : 0 < s)
    (h : s * x ≤ t) (h' : t ≤ d/s) : x ≤ d/s^2 := by
  have he := ((le_div_iff₀ hs).mp (h.trans h'))
  rw [le_div_iff₀ (sq_pos_of_pos hs)]
  nlinarith

theorem joint_projection (a b c h : ℝ) (ha : a ≠ 0) (hc : c ≠ 0) :
    (a*h) * ((b/c)/(a/c)) = b*h := by field_simp

theorem joint_score (m d q s x y z r : ℝ)
    (h : m = d + q - r) (h' : s = z - r) :
    (m + x - y) - s = d - z + q + x - y := by linarith

theorem sign_budget (x₁ x₂ x₃ x₄ x₅ h : ℝ)
    (h₁ : x₁ ≤ h) (h₂ : x₂ ≤ h) (h₃ : x₃ ≤ h)
    (h₄ : -h ≤ x₄) (h₅ : -h ≤ x₅) : x₁+x₂+x₃-x₄-x₅ ≤ 5*h := by linarith

theorem four_log_exchange (a b c d v l : ℝ)
    (ha : -2*v-l ≤ a ∧ a ≤ l) (hb : -2*v-l ≤ b ∧ b ≤ l)
    (hc : -2*v-l ≤ c ∧ c ≤ l) (hd : -2*v-l ≤ d ∧ d ≤ l) :
    |a+b-c-d| ≤ 4*(v+l) := by
  rw [abs_le]
  constructor <;> linarith [ha.1,ha.2,hb.1,hb.2,hc.1,hc.2,hd.1,hd.2]

theorem one_end_threshold (u x y a c v : ℝ)
    (h₁ : u ≤ x + 4*v) (h₂ : x ≤ c + 4*v + 2*v)
    (h₃ : a ≤ c) (h₄ : y ≤ a + 4*v) : u ≤ c + 10*v ∧ y ≤ c + 4*v := by
  constructor <;> linarith

theorem anchor_cap (x p l c r t : ℝ)
    (h : x = p + l) (hp : p ≤ c + 2*t + 2*r) (hl : l ≤ r) :
    x ≤ c + 2*t + 3*r := by linarith

theorem two_end_threshold (a b d e j c v l : ℝ)
    (ha : a ≤ j + l + v) (hb : b ≤ j + v)
    (hd : -3*v-2*j ≤ d) (he : -3*v-2*j ≤ e)
    (hj : j = c + 2*v + 3*l) (hl : 0 ≤ l) :
    a + b - d - e ≤ 6*c + 20*(v+l) := by linarith

theorem forest_count (q M g : ℝ) :
    q*M*(g + 2*(g-1)) - q*M*(g-1) = q*(2*g-1)*M := by ring

theorem faces_count (q M g : ℝ) :
    q*(2*(g-1)*M + (M-1)) = q*(2*g-1)*M - q := by ring

theorem face_cauchy {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (A B : ℝ) (hp : ∑ i ∈ s, (p i)^2 ≤ A) (hq : ∑ i ∈ s, (q i)^2 ≤ B) :
    (∑ i ∈ s, p i * q i)^2 ≤ A*B := by
  have hp0 : 0 ≤ ∑ i ∈ s, (p i)^2 := Finset.sum_nonneg fun _ _ => sq_nonneg _
  have hq0 : 0 ≤ ∑ i ∈ s, (q i)^2 := Finset.sum_nonneg fun _ _ => sq_nonneg _
  exact (Finset.sum_mul_sq_le_sq_mul_sq s p q).trans
    (mul_le_mul hp hq hq0 (hp0.trans hp))

theorem heat_charge (A b k v l r : ℝ)
    (h : b ≤ A + 2*l + 2*v) (g : k ≤ b + 10*(v+r)) :
    k ≤ A + 2*l + 10*r + 12*v := by linarith

theorem gap_chain (x y g c d : ℝ) (h : x = y + g - d) (hd : 0 ≤ d)
    (hy : y ≤ c) : x ≤ c + g := by linarith

theorem two_string_increment (x y f g xy fg xf xg yf yg xyf xyg xfg yfg xyfg : ℝ) :
    xyfg + fg - xfg - yfg =
      (xyf + f - xf - yf) + (xyg + g - xg - yg) + (xyfg + xy - xyf - xyg) +
      (fg - f - g) - (xy - x - y) - (xfg + x - xf - xg) - (yfg + y - yf - yg) := by ring

theorem two_string_budget (w w₁ w₂ x y z a b m n p q h v : ℝ)
    (hw : w = w₁+w₂+x+y-z-a-b) (hy : y ≤ h+2*v)
    (hz : -v ≤ z) (ha : -v ≤ a) (hb : -v ≤ b)
    (hm : m = w - n - p - q) (hn : -v ≤ n) (hp : -v ≤ p) (hq : -v ≤ q) :
    m ≤ w₁+w₂+x+h+8*v := by linarith

theorem six_step_bounds (a : ℝ) (lo : -1 ≤ a) (hi : a ≤ 1/2) :
    1/2 ≤ 3/4 + a/4 ∧ 3/4 + a/4 ≤ 7/8 := by constructor <;> linarith

theorem binary_mixture (r : ℝ) :
    ((1+r)/2)^2 + ((1-r)/2)^2 = (1+r^2)/2 := by ring

theorem hidden_parity (x y : ℝ) :
    (1+x)/2*((1+y)/2) + (1-x)/2*((1-y)/2) = (1+x*y)/2 := by ring

theorem triangle_square (u v w : ℝ) (hu : 0 ≤ u) (h : u ≤ v + w) :
    u^2 ≤ 2*(v^2+w^2) := by nlinarith [sq_nonneg (v-w)]

theorem hellinger_shift (a b c d e f : ℝ)
    (ha : a ≤ 4*b) (hb : b ≤ 2*c + 2*d) (hd : d ≤ e) (he : e ≤ f) :
    a ≤ 8*(c+f) := by linarith

theorem square_root_charge (p x y r : ℝ)
    (hp : p = 2 * (1 - r)) (hr : y = x * r) :
    x*p = 2*(x-y) := by rw [hp, hr]; ring

theorem posterior_total {ι : Type*} (s : Finset ι) (u v : ι → ℝ)
    (z p : ℝ) (hz : 0 ≤ z) (hv : ∑ i ∈ s, v i ≤ 2)
    (hu : ∀ i ∈ s, u i ≤ z*v i + 2*p) :
    ∑ i ∈ s, u i ≤ 2*z + (s.card : ℝ)*(2*p) := by
  have h := Finset.sum_le_sum hu
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_const, nsmul_eq_mul] at h
  nlinarith [mul_le_mul_of_nonneg_left hv hz]

theorem threshold_split (t a c b r z : ℝ) (h : t + r = a + c - b)
    (ha : a ≤ z/4) (hc : c ≤ z/4) (hb : -b ≤ z/4) (hr : -r ≤ z/4) :
    t ≤ z := by linarith

theorem threshold_choice (z r : ℝ) :
    z/8 + 10*((z/80-r)+r) = z/4 := by ring

theorem marked_shift (x y u : ℝ) (hx : 0 ≤ x) (h : x ≤ y + u) :
    x^2 ≤ 2*y^2 + 2*u^2 := by
  nlinarith [triangle_square x y u hx h]

theorem polynomial_gradient (d beta : ℝ) (hd : 0 ≤ d) (h : 1440*beta ≤ d) :
    d/6 ≤ d/5 - 6*beta := by linarith

theorem radius_ratio (d s : ℝ) (hs : 0 < s) (h : d/6 ≤ s) :
    1 + d / (9*s) ≤ 5/3 := by
  have h' : 0 < 9*s := by positivity
  rw [← le_sub_iff_add_le', div_le_iff₀ h']
  linarith

theorem covariance_constant : (18:ℚ)^2 * (5/3)^3 ≤ 40^2 := by norm_num

theorem influence_bound (d beta : ℝ) (hd : 0 < d) (h : 1440*beta ≤ d) :
    18*40*beta/d ≤ 1/2 := by
  rw [div_le_iff₀ hd]
  linarith

theorem collar_upper (w x y v a b t r : ℝ)
    (h : w + x + y = v + a + b)
    (ha : a ≤ r) (hb : b ≤ r) (hx : -t ≤ x) (hy : -t ≤ y) :
    w ≤ v + 2*r + 2*t := by linarith

theorem collar_budget (w x y v e g a b c d t z : ℝ)
    (h : w + x + y = v + e + g)
    (h' : t + z = v + a + b + c + d) :
    x+y+a+b+c+d = t - w + z + e + g := by linarith

theorem public_prediction (h u v a : ℝ) (ha : v = a * u) :
    h*(u-a*v) = (1-a^2)*(h*u) := by rw [ha]; ring

theorem squared_kernel (a t : ℝ) (ht : 0 ≤ t) (ha : a^2 ≤ 1) :
    1-((1-t)*a)^2 ≤ (1-a^2)+2*t := by
  nlinarith [mul_nonneg ht (sub_nonneg.mpr ha), sq_nonneg (t*a)]

theorem public_cost (x b n a : ℝ) (hx : x ≤ 6*b*n*(1-a^2))
    (hb : 0 ≤ b) (hn : 0 ≤ n)
    (d : ℝ) (hd : 0 < d) (ha : 1-a^2 ≤ 12/d^2) :
    x ≤ 72*b*n/d^2 := by
  calc
    x ≤ 6*b*n*(1-a^2) := hx
    _ ≤ 6*b*n*(12/d^2) := mul_le_mul_of_nonneg_left ha (by positivity)
    _ = 72*b*n/d^2 := by field_simp; ring

theorem public_boundary (w v u d t e : ℝ) (h : w ≤ v+2*d+2*t)
    (h' : v-u ≤ e) (he : e ≤ t) : w ≤ u+2*d+3*t := by linarith

end Spline246

#print axioms Spline246.finite_slope_sum
#print axioms Spline246.return_chord
#print axioms Spline246.three_walls
#print axioms Spline246.corners_circle
#print axioms Spline246.corrected_slope
#print axioms Spline246.local_slope
#print axioms Spline246.open_cost
#print axioms Spline246.core_entropy
#print axioms Spline246.entropy_left
#print axioms Spline246.entropy_all
#print axioms Spline246.cost_window
#print axioms Spline246.hellinger_event
#print axioms Spline246.first_hit
#print axioms Spline246.weighted_hit
#print axioms Spline246.second_projection
#print axioms Spline246.double_tail
#print axioms Spline246.joint_projection
#print axioms Spline246.joint_score
#print axioms Spline246.sign_budget
#print axioms Spline246.four_log_exchange
#print axioms Spline246.one_end_threshold
#print axioms Spline246.anchor_cap
#print axioms Spline246.two_end_threshold
#print axioms Spline246.forest_count
#print axioms Spline246.faces_count
#print axioms Spline246.face_cauchy
#print axioms Spline246.heat_charge
#print axioms Spline246.gap_chain
#print axioms Spline246.two_string_increment
#print axioms Spline246.two_string_budget
#print axioms Spline246.six_step_bounds
#print axioms Spline246.binary_mixture
#print axioms Spline246.hidden_parity
#print axioms Spline246.triangle_square
#print axioms Spline246.hellinger_shift
#print axioms Spline246.square_root_charge
#print axioms Spline246.posterior_total
#print axioms Spline246.threshold_split
#print axioms Spline246.threshold_choice
#print axioms Spline246.marked_shift
#print axioms Spline246.polynomial_gradient
#print axioms Spline246.radius_ratio
#print axioms Spline246.covariance_constant
#print axioms Spline246.influence_bound
#print axioms Spline246.collar_upper
#print axioms Spline246.collar_budget
#print axioms Spline246.public_prediction
#print axioms Spline246.squared_kernel
#print axioms Spline246.public_cost
#print axioms Spline246.public_boundary
