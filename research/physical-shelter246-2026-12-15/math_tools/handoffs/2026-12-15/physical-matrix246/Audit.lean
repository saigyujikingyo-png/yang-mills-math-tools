import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite stopping, clipping, marker counts and transfer estimates for MAT.
   The conditional probability construction and all limits are in README.md. -/
noncomputable section
namespace Matrix246

/- First-hit blocks have total reference mass at most one. -/
theorem first_hit {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (t : ℝ)
    (h : 0 ≤ t) (h1 : ∀ i ∈ s, p i ≤ t * q i) (h2 : ∑ i ∈ s, q i ≤ 1) :
    ∑ i ∈ s, p i ≤ t := by
  calc
    ∑ i ∈ s, p i ≤ ∑ i ∈ s, t * q i := Finset.sum_le_sum h1
    _ = t * ∑ i ∈ s, q i := (Finset.mul_sum _ _ _).symm
    _ ≤ t * 1 := mul_le_mul_of_nonneg_left h2 h
    _ = t := mul_one t

theorem clipping {ι : Type*} (s : Finset ι) (f w : ι → ℝ) (k : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hf : ∀ i ∈ s, f i ≤ k) :
    ∑ i ∈ s, w i * f i ≤ k * ∑ i ∈ s, w i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  rw [mul_comm k]
  exact mul_le_mul_of_nonneg_left (hf i hi) (hw i hi)

theorem small_cell (e f d t : ℝ) (ht : 0 < t)
    (h : t * (1-e) ≤ f) (hf : f ≤ d) : 1-d/t ≤ e := by
  rw [sub_le_comm, le_div_iff₀ ht]
  nlinarith

theorem halo (e g a : ℝ) (ha : 0 ≤ a) (hg : g ≤ 1)
    (h : (1-a)*g ≤ e) : g-e ≤ a := by nlinarith

theorem lower_bound (p e z a k t : ℝ) (hk : 0 ≤ k)
    (h1 : p ≤ e + k*z) (h2 : e ≤ t) (h3 : z ≤ a) :
    p ≤ t + k*a := by nlinarith

theorem balanced_threshold (k d : ℝ) (hk : 0 < k) (hd : 0 < d) :
    Real.sqrt (k*d) + k * (d / Real.sqrt (k*d)) = 2 * Real.sqrt (k*d) := by
  have h0 : 0 < Real.sqrt (k*d) := by positivity
  have h := Real.sq_sqrt (show 0 ≤ k*d by positivity)
  field_simp
  nlinarith

theorem cost_square (k d : ℝ) (hk : 0 ≤ k) (hd : k ≤ d) :
    k ≤ 2 * Real.sqrt (k*d) := by
  have g : k ≤ Real.sqrt (k*d) := Real.le_sqrt_of_sq_le (by nlinarith)
  linarith

theorem sliced_budget (x y w d v s : ℝ) (h : w ≤ d)
    (h1 : d+s < 2*x-y) (h2 : v-1 ≤ y-x) :
    v-1+s < x-w := by linarith

/- Last-one markers. -/
theorem unique_cut (N s r : ℕ)
    (a : s ≤ r) (b : N-s ≤ N-r) (c : r ≤ N) : r = s := by omega

theorem prefix_counts (N s : ℝ) : 2 + (N-1-s) = N+1-s ∧
    2+(N-1-(N-s)) = s+1 := by constructor <;> ring

theorem marker_ratio (u v q n a b : ℝ)
    (hu : 0 < u) (hv : 0 < v) (hq : 0 < q) (hn : 0 < n)
    (ha : 0 < a) (hb : 0 < b) :
    (4*u*v/(n*q)) / ((a*u/(n*q))*(b*v/(n*q))) = q*4*n/(a*b) := by
  field_simp

theorem bulk_product (s n : ℝ) (a : n/4 ≤ s) (b : s ≤ 3*n/4) :
    n^2/16 ≤ (s+1)*(n+1-s) := by
  nlinarith [mul_nonneg (show 0 ≤ s-n/4 by linarith)
    (show 0 ≤ 3*n/4-s by linarith)]

theorem drift_sum (k : ℝ) (hk : 0 < k) :
    k^2/(k+1)^2 + 1/(k+1)^2 + 2*k/(k+1)^2 = 1 := by
  field_simp
  ring

theorem drift_balance (k : ℝ) :
    k^2/(k+1)^2 = k^2 * (1/(k+1)^2) := by ring

theorem drift_psd (k x y : ℝ) (hk : 0 ≤ k) :
    2*(k/(k+1)^2)*x*y ≤ (2*k/(k+1)^2)/2 * (x^2+y^2) := by
  have h : 0 ≤ k/(k+1)^2 := by positivity
  rw [show 2*k/(k+1)^2/2 = k/(k+1)^2 by ring]
  nlinarith [mul_nonneg h (sq_nonneg (x-y))]

theorem clone_trace (p z r h a : ℝ) (hp : p ≤ 1) (hz : 0 ≤ z)
    (ha : a ≤ h) : r*h + z*a + p ≤ 1 + (r+z)*h := by nlinarith

theorem mixture_trace (t e : ℝ) (ht : 1 ≤ t) (he : 0 ≤ e) :
    (1-e)*t+e ≤ t := by nlinarith

/- Exact quadratic form for the proposal and hold construction. -/
theorem sym_pair {ι : Type*} (s : Finset ι) (a : ι → ι → ℝ) (v : ι → ℝ)
    (h : ∀ x y, a x y = a y x) :
    (∑ x ∈ s, ∑ y ∈ s, a x y * (v x * v y + v x^2)/2) =
    ∑ x ∈ s, ∑ y ∈ s, a x y * (v x + v y)^2/4 := by
  let b (x y : ι) := a x y * (v x * v y + v x^2)/2
  have e : (∑ x ∈ s, ∑ y ∈ s, b x y) = ∑ x ∈ s, ∑ y ∈ s, b y x :=
    Finset.sum_comm
  change (∑ x ∈ s, ∑ y ∈ s, b x y) = _
  have g : (∑ x ∈ s, ∑ y ∈ s, a x y * (v x + v y)^2/4) =
           ∑ x ∈ s, ∑ y ∈ s, (b x y + b y x) * (1/2) := by
    apply Finset.sum_congr rfl
    intro x _
    apply Finset.sum_congr rfl
    intro y _
    dsimp [b]
    rw [h y x]
    ring
  rw [g]
  simp only [← Finset.sum_mul, Finset.sum_add_distrib]
  linarith

theorem proposal_psd {ι : Type*} (s : Finset ι) (a : ι → ι → ℝ) (v : ι → ℝ)
    (h : ∀ x y, a x y = a y x) (hp : ∀ x y, 0 ≤ a x y) :
    0 ≤ ∑ x ∈ s, ∑ y ∈ s, a x y * (v x * v y + v x^2)/2 := by
  rw [sym_pair s a v h]
  apply Finset.sum_nonneg
  intro x _
  apply Finset.sum_nonneg
  intro y _
  have := hp x y
  positivity

theorem reverse_noise (s : ℝ) : (s-1)/2-s = (-s-1)/2 := by ring

theorem left_coordinate (u s : ℤ) (hs : s = 1 ∨ s = -1) :
    u+(s-1)/2 = min u (u+s) := by rcases hs with h | h <;> omega

theorem right_coordinate (u s : ℤ) (hs : s = 1 ∨ s = -1) :
    u-(s+1)/2 = min u (u-s) := by rcases hs with h | h <;> omega

theorem erasure_counts (n s r : ℤ) :
    (n-r < n-s ↔ s < r) ∧ (-s ≤ r-1-n ↔ n-s < r) := by omega

theorem ruin_probability (a b p : ℝ) (h : p * a + (1-p)*(-b) = 0) :
    (a+b)*p = b := by linarith

theorem ruin_mean (a b p : ℝ) (h : (a+b)*p = b) :
    p*a^2+(1-p)*b^2 = a*b := by
  linear_combination (a-b)*h

theorem ruin_time (a b : ℝ) : a*b ≤ (a+b)^2/4 := by nlinarith [sq_nonneg (a-b)]

theorem early_exit (d n p : ℝ) (hn : 0 < n) (hd : d = n^2/1024)
    (h : p*(n/4)^2 ≤ 2*d) : p ≤ 1/32 := by
  apply le_of_mul_le_mul_right _ (sq_pos_of_pos hn)
  linarith

theorem exit_success (p a b c : ℝ) (ha : 1/4 ≤ a) (hb : b ≤ 1/16)
    (hc : c ≤ 1/32) (h : a-b-c ≤ p) : 5/32 ≤ p := by linarith

theorem uniform_mask (t q n : ℝ) (ht : 0 < t) (hn : 0 < n) :
    q * t^2 * ((1/t) * (4/t/n)) = 4*q/n := by
  field_simp

theorem local_report (w u a b : ℝ) (h : w-u = a+b) :
    u = w-a-b := by linarith

theorem full_tail (u : ℝ) : (5*u/7-u)/2 = -u/7 := by ring

theorem mixed_expansion (f h d u v : ℝ) :
    f - (h+d-u-v) = (f-h)+(u-d)+v := by ring

theorem entropy_split (a b c d e : ℝ) (h : e = (a-b)+(c-d))
    (hab : 0 ≤ a-b) : c-d ≤ e := by linarith

theorem mixed_scan (h k d l u x v y t : ℝ)
    (a : h-k ≤ 3*t) (b : d ≤ t) (c : -3*t ≤ l)
    (e : u ≤ 2*t) (f : -t ≤ x) (g : v ≤ 2*t) (j : -t ≤ y) :
    (h+d-x-y)-(k+l-u-v) ≤ 13*t := by linarith

theorem mixed_errors (m : ℝ) : 2*2 + 2*(4+2*m)+2 = 14+4*m := by ring


/- Factoring a nonnegative return and integrating a single common midpoint. -/
theorem shared_midpoint {ι : Type*} (s : Finset ι) (u a b x y : ι → ℝ)
    (hu : ∀ z ∈ s, 0 ≤ u z)
    (ha : ∀ z ∈ s, 0 ≤ a z ∧ a z ≤ x z)
    (hb : ∀ z ∈ s, 0 ≤ b z ∧ b z ≤ y z) :
    ∑ z ∈ s, u z * (a z * b z) ≤ ∑ z ∈ s, u z * (x z * y z) := by
  apply Finset.sum_le_sum
  intro z hz
  apply mul_le_mul_of_nonneg_left _ (hu z hz)
  exact mul_le_mul (ha z hz).2 (hb z hz).2 (hb z hz).1
      (le_trans (ha z hz).1 (ha z hz).2)

theorem two_good_sides (x y a b t : ℝ) (hx : 0 ≤ x) (hx' : x ≤ 1) (hy : y ≤ 1)
    (ht : 0 < t) (ha : t ≤ a) (hb : t ≤ b) : x*y ≤ a*b/t^2 := by
  have h : x*y ≤ 1 := by nlinarith
  rw [le_div_iff₀ (sq_pos_of_pos ht)]
  calc
    x*y*t^2 ≤ 1*t^2 := mul_le_mul_of_nonneg_right h (sq_nonneg _)
    _ = t*t := by ring
    _ ≤ a*b := mul_le_mul ha hb ht.le (le_trans ht.le ha)

theorem cost_balance (c t r : ℝ) (hr : 0 < r) (he : t = c*r^3) :
    2*c*r + t/r^2 = 3*c*r := by
  rw [he]
  field_simp
  ring

theorem return_error (x y z v l h : ℝ)
    (hx : l ≤ x ∧ x ≤ h) (hy : l ≤ y ∧ y ≤ h)
    (hz : l ≤ z ∧ z ≤ h) (hv : l ≤ v ∧ v ≤ h) :
    |x+y-z-v| ≤ 2*(h-l) := by rw [abs_le]; constructor <;> linarith

theorem full_transfer (x y z a b c u v t : ℝ)
    (hx : |x-a| ≤ t) (hy : |y-b| ≤ t) (hz : |z-c| ≤ t)
    (h : u+2*t ≤ x-y) (g : z-x ≤ v-2*t) :
    u ≤ a-b ∧ c-a ≤ v := by
  rw [abs_le] at hx hy hz
  constructor <;> linarith

theorem modulus_sum (u v w z t : ℝ) (h : u ≤ 130*t) (g : v ≤ 130*t)
    (hw : w ≤ 130*t) (hz : z ≤ 130*t) :
    u + 2*v + 2*w + 2*z ≤ 910*t := by linarith

theorem interval_transfer (w a b h i j : ℝ) :
    (w-a-b)-(h-i-j) = (w-h)-(a-i)-(b-j) := by ring

theorem cp_product_diff (p q a b : ℝ) (hp : |p| ≤ 1) (hb : |b| ≤ 1) :
    |p*q-a*b| ≤ |q-b| + |p-a| := by
  rw [show p*q-a*b = p*(q-b)+(p-a)*b by ring]
  calc
    _ ≤ |p*(q-b)| + |(p-a)*b| := abs_add_le _ _
    _ ≤ 1 * |q-b| + |p-a| * 1 := by
      rw [abs_mul, abs_mul]
      exact add_le_add (mul_le_mul_of_nonneg_right hp (abs_nonneg _))
        (mul_le_mul_of_nonneg_left hb (abs_nonneg _))
    _ = _ := by ring

theorem truncated_square (x y : ℝ) :
    2*x*max (y-x) 0 ≤ max (y^2-x^2) 0 := by
  rcases le_total x y with h|h
  · rw [max_eq_left (sub_nonneg.mpr h)]
    exact le_trans (by nlinarith [sq_nonneg (y-x)] : 2*x*(y-x) ≤ y^2-x^2) (le_max_left _ _)
  · rw [max_eq_right (sub_nonpos.mpr h), mul_zero]
    exact le_max_right _ _

theorem energy_slope (f g a b c d u v : ℝ)
    (h1 : a-b ≤ u) (h2 : c-d ≤ v) (h3 : f ≤ g + (a-b) + (c-d)) :
    f ≤ g+u+v := by linarith

theorem short_window (w f s q c : ℝ) (hw : w ≤ f+s*c)
    (hf : f ≤ s*(q+2*c)) : w ≤ s*(q+3*c) := by linarith

#print axioms first_hit
#print axioms clipping
#print axioms small_cell
#print axioms halo
#print axioms lower_bound
#print axioms balanced_threshold
#print axioms cost_square
#print axioms sliced_budget
#print axioms unique_cut
#print axioms prefix_counts
#print axioms marker_ratio
#print axioms bulk_product
#print axioms drift_sum
#print axioms drift_balance
#print axioms drift_psd
#print axioms clone_trace
#print axioms mixture_trace
#print axioms sym_pair
#print axioms proposal_psd
#print axioms reverse_noise
#print axioms left_coordinate
#print axioms right_coordinate
#print axioms erasure_counts
#print axioms ruin_probability
#print axioms ruin_mean
#print axioms ruin_time
#print axioms early_exit
#print axioms exit_success
#print axioms uniform_mask
#print axioms local_report
#print axioms full_tail
#print axioms mixed_expansion
#print axioms entropy_split
#print axioms mixed_scan
#print axioms mixed_errors
#print axioms shared_midpoint
#print axioms two_good_sides
#print axioms cost_balance
#print axioms return_error
#print axioms full_transfer
#print axioms modulus_sum
#print axioms interval_transfer
#print axioms cp_product_diff
#print axioms truncated_square
#print axioms energy_slope
#print axioms short_window

end Matrix246
