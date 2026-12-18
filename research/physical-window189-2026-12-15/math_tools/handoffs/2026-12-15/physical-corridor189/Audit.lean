import Mathlib.Data.Real.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- NC finite identities and inequalities. The bridge and continuum arguments
   are given separately in README.md. -/
noncomputable section
namespace Corridor189
open Finset

theorem first_gap (t s w : ℝ) (ht : 96 ≤ t) (hs : s ≤ w + 8/128)
    (hw : w < 1) : 5 + w < t/4-s-t/6 := by linarith

theorem mirror_gap (t s w : ℝ) (ht : 96 ≤ t) (hs : -8/128 ≤ s)
    (hw : w < 1) : 5 + w < -t/12+s+t/6 := by linarith

theorem diagonal_gap (r w d : ℝ) (hr : 8 ≤ r) (hw : w < 1)
    (hd : d = r/1024) : 16*d < r-2*w-16*d := by linarith

theorem two_shifts (s t v h : ℝ) :
    (s+h/2+h/2, t-h/2-h/2, v+h/2-h/2) = (s+h,t-h,v) := by
  congr 1
  · ring
  · congr 1 <;> ring

theorem opposite_movement (s t z : ℝ) :
    (s+z)+(t-z) = s+t := by ring

theorem time_extension (t v r : ℝ) :
    (v-t)/6+(t/6-r/2)+r+(t/3-r/2)+(v-t)/3 = v/2 := by ring

theorem constant_cancels {ι : Type*} (s : Finset ι) (b : ι → ℝ)
    (h : ∑ i ∈ s, b i = 0) (c : ℝ) :
    ∑ i ∈ s, ∑ j ∈ s, b i * (b j * c) = 0 := by
  simp only [← mul_sum, ← sum_mul, h, zero_mul, mul_zero, sum_const_zero]

theorem square_form {ι : Type*} (s : Finset ι) (a b : ι → ℝ) :
    (∑ i ∈ s, b i*a i)^2 =
      ∑ i ∈ s, ∑ j ∈ s, b i*b j*(a i*a j) := by
  rw [sq, sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  apply sum_congr rfl
  intro j _
  ring

theorem midpoint (s q p : ℝ) (h : q*p=1) :
    (s*q-1)*(s*p-1) = (s-1)^2 - s*(q+p-2) := by
  linear_combination s^2*h

theorem even_difference (a b c : ℝ) :
    (a-b)^2 + (b-c)^2 - (a-c)^2 = 2*(a-b)*(c-b) := by ring

theorem finite_difference_cost (t d : ℝ) (h : t^2 ≤ 4*d) :
    t^2+32*d ≤ 36*d := by linarith

theorem center_weight (u v e c k : ℝ) (hu : 0 ≤ u) (hk : 0 ≤ k)
    (h1 : 1 ≤ k*v) (h2 : v*u ≤ e) (he : e ≤ c) : u ≤ k*c := by
  have h3 := mul_le_mul_of_nonneg_right h1 hu
  have h4 := mul_le_mul_of_nonneg_left (h2.trans he) hk
  nlinarith

theorem grid_width (d h m : ℝ) (he : d = 2*m*h) :
    m*(2*h) = d := by rw [he]; ring

theorem harmonic_low (x : ℝ) (h : 0 ≤ x) :
    x/16 ≤ ((2/7)*x - x/10)/2 := by linarith

theorem harmonic_high (x : ℝ) (h : 0 ≤ x) :
    ((7/2)*x / (17/4)^2)/4 - x/10 ≤ 0 := by linear_combination (149/2890)*h

theorem attenuation (r g n m : ℝ) (hr : 0 < r) (h : 4096*r*m ≤ n*g) :
    2048*m ≤ n*g/(2*r) := by
  rw [le_div_iff₀ (by positivity : (0:ℝ) < 2*r)]
  nlinarith

theorem cutoff_exponents :
    (4:ℝ)/2^14 = 1/2^12 ∧ (2:ℝ)^17*(6/2^71) < 1/2^40 := by norm_num

theorem normalize_cost (a b c x : ℝ) (ha : 0 ≤ a)
    (hb : b ≤ c) (hx : x ≤ a*b) : x ≤ a*c :=
  hx.trans (mul_le_mul_of_nonneg_left hb ha)

theorem unit_pair {ι : Type*} (s : Finset ι) (f k : ι → ℝ)
    (h : ∑ j ∈ s, (f j)^2 = 1) :
    (∑ j ∈ s, f j*k j)^2 ≤ ∑ j ∈ s, (k j)^2 := by
  simpa only [h, one_mul] using sum_mul_sq_le_sq_mul_sq s f k

theorem missing_mass (m c e : ℝ) (hc : 1-c ≤ e) :
    m-c ≤ |m-1|+e := by linarith [le_abs_self (m-1)]

theorem gap_defect (inside outside uncovered d a : ℝ)
    (hi : inside ≤ d) (ho : outside ≤ a+d)
    (hu : uncovered ≤ d^2) :
    inside + outside + uncovered ≤ 2*d+d^2+a := by linarith

theorem outer_transport (a b u v : ℝ) :
    a*b-u*v = (a-u)*b + u*(b-v) := by ring

theorem outer_bounds (x y a b k : ℝ) (ha : |a| ≤ k) (hb : |b| ≤ k) :
    |x*a+y*b| ≤ k*(|x|+|y|) := by
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_mul]
  nlinarith [mul_le_mul_of_nonneg_left ha (abs_nonneg x),
    mul_le_mul_of_nonneg_left hb (abs_nonneg y)]

theorem twice_square (a b : ℝ) : (a+b)^2 ≤ 2*a^2+2*b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem three_square (a b c : ℝ) :
    (a+b+c)^2 ≤ 3*(a^2+b^2+c^2) := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (b-c), sq_nonneg (a-c)]

theorem square_budget {ι : Type*} (s : Finset ι) (u : ι → ℝ)
    (k : ℝ) (h : ∑ i ∈ s, (u i)^2 ≤ k) :
    (∑ i ∈ s, u i)^2 ≤ s.card*k := by
  have h1 := sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) u
  have h2 := mul_le_mul_of_nonneg_left h (Nat.cast_nonneg (α := ℝ) s.card)
  simpa using (show (∑ i ∈ s, u i)^2 ≤ (s.card:ℝ)*k from
    (by simpa using h1 : (∑ i ∈ s, u i)^2 ≤ (s.card:ℝ)*(∑ i ∈ s, (u i)^2)).trans h2)

theorem count_lower {ι : Type*} (s : Finset ι) (u : ι → ℝ)
    (t : ℝ) (h : ∀ i ∈ s, t ≤ u i) :
    (s.card:ℝ)*t ≤ ∑ i ∈ s, u i := by
  simpa using (sum_le_sum h : (∑ _i ∈ s, t) ≤ ∑ i ∈ s, u i)

theorem threshold_budget {ι : Type*} (s : Finset ι) (u : ι → ℝ)
    (r c : ℝ) (hr : (s.card:ℝ) ≤ r) (hc : 0 ≤ c)
    (h : ∑ i ∈ s, (u i)^2 ≤ c) :
    (∑ i ∈ s, u i)^2 ≤ r*c :=
  (square_budget s u c h).trans (mul_le_mul_of_nonneg_right hr hc)

theorem nodes_inside (x u t k m d : ℝ)
    (h : u ≤ x+k*t) (h' : x+(k-1)*t < u) (ht : d=m*t) :
    u ≤ x+k*t ∧ x+(k+m-1)*t < u+d := by
  rw [ht]
  constructor
  · exact h
  · nlinarith

theorem reverse_second (v a b : ℝ) : v-(2*a-b) = b-2*a+v := by ring

theorem reverse_third (v a b c : ℝ) :
    v-(3*a-3*b+c) = -(c-3*b+3*a-v) := by ring

theorem amplifiers (m : ℝ) :
    2*m-11*m ≤ -8*m ↔ 0 ≤ m := by constructor <;> intro h <;> linarith

theorem balance_train (m s : ℝ) (h : m ≤ 2+s/13) :
    5*m-s ≤ 10-(8/13)*s := by linarith

theorem balance_error (m s : ℝ) (h : 1+s/13 ≤ m) :
    -8*m ≤ -8-(8/13)*s := by linarith

theorem next_bound (a b c x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h1 : z ≤ x*a+y*b) (h2 : a ≤ c) (h3 : b ≤ c) :
    z ≤ (x+y)*c := by
  nlinarith [mul_le_mul_of_nonneg_left h2 hx, mul_le_mul_of_nonneg_left h3 hy]

theorem weight_split (a d b : ℝ) (ha : 0 ≤ a) (hd : d ≤ b) :
    a*d ≤ a*b := mul_le_mul_of_nonneg_left hd ha

theorem tail_scaling (a : ℝ) (ha : 0 < a) :
    (2*a)*(1/(2*a)-1) = 1-2*a := by field_simp

theorem strict_exponent (a : ℝ) (ha : 0 < a) (hb : a ≤ 1/2) :
    0 < a*(8/13) ∧ a*(8/13) < 1/2 := by constructor <;> linarith

theorem parity (x y t : ℝ) :
    (1+t*x)*(1+t*y) = 1+t*(x+y)+t^2*x*y := by ring

theorem alias_failure (x : ℝ) (h : x^2=1) :
    (x-(-x))^2 = 4 ∧ (x-x)^2 = 0 := by constructor <;> nlinarith

theorem thermal_test (q : ℝ) :
    (1+3*q)*(1+3*q^3)-(1+3*q^2)^2 = 3*q*(1-q)^2 := by ring

theorem chosen_bound (a d e x y m n : ℝ)
    (hx : x ≤ e) (hy : y ≤ e) (hd : d ≤ m) (he : e ≤ n)
    (h : a ≤ d+e+x+y) : a ≤ m+3*n := by linarith

theorem local_reveal (a b c d : ℝ)
    (hb : b ≤ d) (hc : c ≤ d+b) (ha : a ≤ 3*c) : a ≤ 6*d := by linarith

theorem mixed_row (a b p : ℝ) :
    p*a + (1-p)*b - a = (1-p)*(b-a) := by ring

theorem agreement (a b p : ℝ) (hp : p ≤ 1) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (ha' : a ≤ 1) (hb' : b ≤ 1) :
    |p*a + (1-p)*b - a| ≤ 1-p := by
  rw [mixed_row, abs_mul, abs_of_nonneg (sub_nonneg.mpr hp)]
  have h : |b-a| ≤ 1 := by rw [abs_le]; constructor <;> linarith
  simpa using mul_le_mul_of_nonneg_left h (sub_nonneg.mpr hp)

theorem sum_local_reveal {ι : Type*} (s : Finset ι) (p d e : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hd : ∀ i ∈ s, d i ≤ 3*e i) (c : ℝ)
    (hc : ∑ i ∈ s, p i*e i ≤ 2*c) : ∑ i ∈ s, p i*d i ≤ 6*c := by
  calc
    _ ≤ ∑ i ∈ s, 3*(p i*e i) := by
      apply sum_le_sum
      intro i hi
      nlinarith [mul_le_mul_of_nonneg_left (hd i hi) (hp i hi)]
    _ ≤ 6*c := by rw [← mul_sum]; linarith

theorem binary_det (a b c d : ℝ) :
    (a+b+c+d)*a-(a+b)*(a+c) = a*d-b*c := by ring

theorem interval_cost (x y z a b : ℝ) (hx : x^2 ≤ y+x*a)
    (hz : z ≤ y+x*b) : x^2 ≤ 2*y+a^2 ∧ z ≤ 2*y+a^2+b^2 := by
  constructor <;> nlinarith [sq_nonneg (x-a), sq_nonneg (x-b), sq_nonneg a, sq_nonneg b]

theorem rounding_room (g w : ℝ) (hg : g ≤ 1/2) :
    min g (1-w) ≤ max w g ∧ min g (1-w) ≤ 1-max w g := by
  rcases le_total w g with h | h
  · rw [max_eq_right h]
    have hm : min g (1-w) ≤ g := min_le_left _ _
    constructor <;> linarith
  · rw [max_eq_left h]
    exact ⟨(min_le_left _ _).trans h, min_le_right _ _⟩

theorem short_steps (g w u k : ℝ) (hw : w ≤ 1) (hu : u ≤ g)
    (hk : 0 ≤ k) (h : k*g ≤ 5*g+2^180*w) (hg : g ≤ 1) :
    k*u ≤ 5+2^180 := by
  linarith [mul_le_mul_of_nonneg_left hu hk]

theorem head_scale (a : ℝ) (ha : a ≤ 1/4) :
    1/2 ≤ 1-2*a ∧ 2*(1/2-a) = 1-2*a := by constructor <;> linarith

theorem tail_scale (x t r b : ℝ) (hx : x ≤ r) (ht : 0 ≤ t)
    (h : b ≤ x*t) : b ≤ r*t :=
  h.trans (mul_le_mul_of_nonneg_right hx ht)

theorem half_rate (k a n : ℝ) (h : 2*k ≤ a*n) :
    k-a*n ≤ -(a/2)*n := by linarith

theorem net_slack (w g v b : ℝ) (hv : 0 ≤ v) (hg : v ≤ g)
    (hw : v ≤ 1-w) (hb : b ≤ v/64) :
    g/2 ≤ g-2*b ∧ w+2*b ≤ w+v/4 ∧ v/2 ≤ 1-(w+v/4) := by
  constructor
  · linarith
  · constructor <;> linarith

theorem single_tree {ι : Type*} (s : Finset ι) (d : ι → ℝ) (t k : ℝ)
    (ht : 0 ≤ t) (hk : (s.card:ℝ) ≤ k) (h : ∀ i ∈ s, d i ≤ t) :
    ∑ i ∈ s, d i ≤ k*t := by
  have h1 := sum_le_sum h
  have h2 := mul_le_mul_of_nonneg_right hk ht
  simpa using (show ∑ i ∈ s, d i ≤ k*t from
    (by simpa using h1 : ∑ i ∈ s, d i ≤ (s.card:ℝ)*t).trans h2)

end Corridor189

#print axioms Corridor189.first_gap
#print axioms Corridor189.mirror_gap
#print axioms Corridor189.diagonal_gap
#print axioms Corridor189.two_shifts
#print axioms Corridor189.opposite_movement
#print axioms Corridor189.time_extension
#print axioms Corridor189.constant_cancels
#print axioms Corridor189.square_form
#print axioms Corridor189.midpoint
#print axioms Corridor189.even_difference
#print axioms Corridor189.finite_difference_cost
#print axioms Corridor189.center_weight
#print axioms Corridor189.grid_width
#print axioms Corridor189.harmonic_low
#print axioms Corridor189.harmonic_high
#print axioms Corridor189.attenuation
#print axioms Corridor189.cutoff_exponents
#print axioms Corridor189.normalize_cost
#print axioms Corridor189.unit_pair
#print axioms Corridor189.missing_mass
#print axioms Corridor189.gap_defect
#print axioms Corridor189.outer_transport
#print axioms Corridor189.outer_bounds
#print axioms Corridor189.twice_square
#print axioms Corridor189.three_square
#print axioms Corridor189.square_budget
#print axioms Corridor189.count_lower
#print axioms Corridor189.threshold_budget
#print axioms Corridor189.nodes_inside
#print axioms Corridor189.reverse_second
#print axioms Corridor189.reverse_third
#print axioms Corridor189.amplifiers
#print axioms Corridor189.balance_train
#print axioms Corridor189.balance_error
#print axioms Corridor189.next_bound
#print axioms Corridor189.weight_split
#print axioms Corridor189.tail_scaling
#print axioms Corridor189.strict_exponent
#print axioms Corridor189.parity
#print axioms Corridor189.alias_failure
#print axioms Corridor189.thermal_test
#print axioms Corridor189.chosen_bound
#print axioms Corridor189.local_reveal
#print axioms Corridor189.mixed_row
#print axioms Corridor189.agreement
#print axioms Corridor189.sum_local_reveal
#print axioms Corridor189.binary_det
#print axioms Corridor189.interval_cost
#print axioms Corridor189.rounding_room
#print axioms Corridor189.short_steps
#print axioms Corridor189.head_scale
#print axioms Corridor189.tail_scale
#print axioms Corridor189.half_rate
#print axioms Corridor189.net_slack
#print axioms Corridor189.single_tree
