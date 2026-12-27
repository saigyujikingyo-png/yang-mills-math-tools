import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite sums, algebra and scalar inequalities used in RSV. -/
noncomputable section
namespace Resolvent241

open Finset
variable {ι : Type*}

theorem point_cauchy (a b t : ℝ) :
    2*t*(a*b) ≤ (a*t)^2+b^2 := by nlinarith [sq_nonneg (a*t-b)]

theorem weighted_cauchy (s : Finset ι) (w a b : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, w i * (a i * b i))^2 ≤
      (∑ i ∈ s, w i * (a i)^2) * (∑ i ∈ s, w i * (b i)^2) := by
  let A := ∑ i ∈ s, w i * a i ^ 2
  let B := ∑ i ∈ s, w i * b i ^ 2
  let C := ∑ i ∈ s, w i * (a i * b i)
  change C^2 ≤ A * B
  have h (u v : ℝ) : 0 ≤ A * u^2 + B * v^2 - 2*C*(u*v) := by
    have hsum : 0 ≤ ∑ i ∈ s, w i * (a i * u - b i * v)^2 :=
      Finset.sum_nonneg (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))
    convert hsum using 1
    dsimp [A, B, C]
    rw [Finset.mul_sum, Finset.sum_mul, Finset.sum_mul, Finset.sum_mul,
        ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl (fun _ _ => by ring)
  have ha : 0 ≤ A :=
    Finset.sum_nonneg (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))
  by_cases he : A = 0
  · have hf := h (C * (B + 1)) (C^2)
    have hb : 0 ≤ B :=
      Finset.sum_nonneg (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))
    rw [he] at hf ⊢
    have ht : C^4 ≤ 0 := by nlinarith [mul_nonneg hb (show 0 ≤ C^4 by positivity)]
    have hh : C^2 * C^2 ≤ 0 := by linarith
    nlinarith [sq_nonneg (C^2)]
  · have hp := lt_of_le_of_ne ha (Ne.symm he)
    have hf := h C A
    apply le_of_mul_le_mul_left _ hp
    nlinarith

theorem endpoint_bound (s : Finset ι) (p a b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (ha : ∑ i ∈ s, p i * (a i)^2 = 1)
    (hb : ∑ i ∈ s, p i * (b i)^2 = 1) :
    ∑ i ∈ s, p i * (a i * b i) ≤ 1 := by
  have h := weighted_cauchy s p a b hp
  rw [ha, hb] at h
  nlinarith

theorem envelope (x y e : ℝ) (he : 0 ≤ e) (h : (x-y)^2 ≤ e^2) :
    x ≤ y+e ∧ y+e ≤ x+2*e := by
  constructor <;> nlinarith

theorem scale_back (x y e a : ℝ) (ha : 0 < a)
    (h : a*x ≤ y ∧ y ≤ a*x+2*e) :
    x ≤ y/a ∧ y/a ≤ x+2*(e/a) := by
  constructor
  · exact (le_div_iff₀ ha).mpr (by linarith [h.1])
  · rw [div_le_iff₀ ha]
    field_simp
    linarith [h.2]

theorem two_lifts (g h a b e f : ℝ) (hg : 0 ≤ g) (hh : 0 ≤ h)
    (ha : g ≤ a) (hb : h ≤ b)
    (he : a ≤ g+2*e) (hf : b ≤ h+2*f) :
    g*h ≤ a*b ∧ a*b ≤ (g+2*e)*(h+2*f) := by
  constructor
  · exact mul_le_mul ha hb hh (hg.trans ha)
  · exact mul_le_mul he hf (hh.trans hb) (hg.trans (ha.trans he))

theorem reflected_expansion (g h e f : ℝ) :
    (g+2*e)*(h+2*f) = g*h+2*(e*h+g*f)+4*e*f := by ring

theorem hilbert_triangle (m z t c : ℝ) (hz : 0 ≤ z) (ht : 0 ≤ t)
    (hm : m ≤ z^2+4*c+4*t^2) (hc : c^2 ≤ z^2*t^2) :
    m ≤ (z+2*t)^2 := by nlinarith [mul_nonneg hz ht]

theorem rank_bound (s : Finset ι) (x : ι → ℝ)
    (h : ∀ i ∈ s, x i ≤ 1) :
    ∑ i ∈ s, x i ≤ (s.card : ℝ) := by
  simpa using Finset.sum_le_sum h

theorem product_mass (a b k m : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (m*a*b) * (k / (a*b)) = m*k := by field_simp

theorem markov_half (s : Finset ι) (p w : ι → ℝ)
    (a : ℝ) (hp : ∀ i ∈ s, 0 ≤ p i)
    (h : ∀ i ∈ s, a ≤ w i) :
    a * (∑ i ∈ s, p i) ≤ ∑ i ∈ s, p i * w i := by
  rw [mul_comm, Finset.sum_mul]
  exact Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi))

theorem log_compare (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x-y ≤ x*Real.log (x/y) := by
  have h := Real.log_le_sub_one_of_pos (show 0 < y/x by positivity)
  rw [Real.log_div hy.ne' hx.ne'] at h
  have h' := mul_le_mul_of_nonneg_left h hx.le
  rw [mul_sub, mul_sub, mul_div_cancel₀ _ hx.ne', mul_one] at h'
  rw [Real.log_div hx.ne' hy.ne']
  linarith

theorem kl_nonneg (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∀ i ∈ s, 0 < q i)
    (h : ∑ i ∈ s, p i = ∑ i ∈ s, q i) :
    0 ≤ ∑ i ∈ s, p i * Real.log (p i / q i) := by
  have ht := Finset.sum_le_sum (fun i hi => log_compare (p i) (q i) (hp i hi) (hq i hi))
  rw [Finset.sum_sub_distrib, h, sub_self] at ht
  exact ht

theorem rank_kl (info tilt mass rank marginal err : ℝ)
    (h : info + marginal ≤ tilt + mass + rank - err)
    (hm : 0 ≤ marginal) (he : 0 ≤ err) :
    info ≤ tilt + mass + rank := by linarith

theorem conditional_cost (z n d c : ℝ) (hz : 0 < z) (hn : 0 < n)
    (hd : 0 < d) (hc : 0 < c) :
    Real.log ((z / n) / (d / c)) = Real.log z - Real.log n -
      Real.log d + Real.log c := by
  rw [Real.log_div (by positivity) (by positivity), Real.log_div hz.ne' hn.ne',
      Real.log_div hd.ne' hc.ne']
  ring

theorem block_deflation (x y p q : ℝ) :
    x*y - (p*y + (x-p)*q) = (x-p)*(y-q) := by ring

theorem resolvent_nonneg (x t : ℝ) : 0 ≤ x^2/(x^2+t^2) := by positivity

theorem resolvent_one (x t : ℝ) (ht : 0 < t) : x^2/(x^2+t^2) ≤ 1 := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith

theorem resolvent_count (x t : ℝ) (ht : 0 < t) (hx : t ≤ x) :
    1 ≤ 2 * (x^2/(x^2+t^2)) := by
  rw [← mul_div_assoc, le_div_iff₀ (by positivity)]
  nlinarith

theorem resolvent_threshold (n j r : ℝ) (h : n ≤ 2*j) :
    max (n-2*r) 0 ≤ 2 * max (j-r) 0 := by
  have u := le_max_left (j-r) (0:ℝ)
  have v := le_max_right (j-r) (0:ℝ)
  exact max_le (by linarith) (by linarith)

theorem resolvent_tail (a b r : ℝ) (ha : a ≤ r) (hb : 0 ≤ b) :
    max (a+b-r) 0 ≤ b := max_le (by linarith) hb

theorem bipartite_dtc (h x y : ℝ) :
    h - ((h-x)+(h-y)) = x+y-h := by ring

theorem separated_log (n cost m z : ℝ) (hn : 0 < n) :
    (n*cost + m-z)/n = cost + (m-z)/n := by field_simp; ring

theorem holder_exponents (s : Finset ι) (a : ι → ℝ) (d : ℝ)
    (h : ∑ i ∈ s, a i = d) (hd : 0 < d) :
    ∑ i ∈ s, a i/d = 1 := by
  simp only [div_eq_mul_inv, ← Finset.sum_mul, h, mul_inv_cancel₀ hd.ne']

theorem shifted_rank (n q d r a b u : ℝ) (hn : 0 < n) (hq : 0 < q)
    (hh : d ≤ r*n*q + a*n*q + b-u) :
    d/(n*q) ≤ r+a+(b-u)/(n*q) := by
  rw [div_le_iff₀ (by positivity)]
  rw [add_mul, div_mul_cancel₀ _ (by positivity : n*q ≠ 0)]
  linarith

theorem monotone_return (s : Finset ι) (b w v : ι → ℝ)
    (hb : ∀ i ∈ s, 0 ≤ b i) (h : ∀ i ∈ s, v i ≤ w i) :
    ∑ i ∈ s, b i * v i ≤ ∑ i ∈ s, b i * w i :=
  Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hb i hi))

theorem change_length (p q x y : ℝ) (hq : 0 < q)
    (h : q*x ≤ p*y) : x ≤ p/q*y := by
  rw [div_mul_eq_mul_div, le_div_iff₀ hq]
  linarith

theorem common_factor (u v b : ℝ) (hb : 1 ≤ b) (h : v ≤ b*u) :
    1+2*v ≤ b*(1+2*u) := by linarith

theorem tune_length (c a n m : ℝ) (hc : 0 ≤ c) (ha : 0 < a)
    (hn : 0 < n) (hm : 0 ≤ m) (h : a*m ≤ n) :
    c*(m^2/n) ≤ c/a*m := by
  rw [← mul_div_assoc, div_mul_eq_mul_div]
  rw [div_le_div_iff₀ hn ha]
  nlinarith [mul_le_mul_of_nonneg_left h (mul_nonneg hc hm)]

theorem two_columns (n m gamma c x : ℝ) (he : 1 ≤ n)
    (h : (gamma-c)*m ≤ x) (hnm : m ≤ n)
    (hc : 0 ≤ gamma-c) :
    (gamma-c)*m - (gamma-c) ≤ (1-1/n)*x := by
  have hmn := mul_le_mul_of_nonneg_left hnm hc
  have hn : 0 < n := by linarith
  · have hh := mul_le_mul_of_nonneg_left h (show 0 ≤ 1-1/n by
      rw [le_sub_iff_add_le, zero_add, div_le_iff₀ hn]; linarith)
    have ht : (gamma-c)*m/n ≤ gamma-c := (div_le_iff₀ hn).mpr hmn
    field_simp at hh ht ⊢
    linarith

theorem factor_four (n a t : ℝ) (ha : 0 < a) (h : 4*a*t ≤ n) :
    4*t ≤ n / a := (le_div_iff₀ ha).mpr (by linarith)

theorem sector_product (a b : ℝ) :
    ((1+a)*(1+b) + (1-a)*(1-b))/2 = 1 + a*b := by ring

theorem sector_difference (a b : ℝ) :
    ((1+a)*(1+b) - (1-a)*(1-b))/2 = a+b := by ring

theorem sector_mean (a b : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 1) (hb : 0 ≤ b) :
    a ≤ (a+b)/(1+a*b) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_left (show a^2 ≤ 1 by nlinarith) hb]

theorem finite_geometric (q s : ℝ) (hq : q ≠ 1)
    (hs : s-q*s=q) : s=q/(1-q) := by
  rw [eq_div_iff (by intro h; exact hq (by linarith) : 1-q ≠ 0)]
  linarith

theorem middle_rank (s : Finset ι) (l r : ℝ) (a b : ι → ℝ) :
    ∑ i ∈ s, (l*a i)*(r*b i) = (l*r)*(∑ i ∈ s, a i*b i) := by
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl (fun _ _ => by ring)

theorem both_lengths (s t : Finset ι) (u v w z : ι → ℝ) (a : ι → ι → ℝ)
    (hu : ∀ i ∈ s, 0 ≤ u i) (hw : ∀ j ∈ t, 0 ≤ w j)
    (hv : ∀ i ∈ s, u i ≤ v i) (hz : ∀ j ∈ t, w j ≤ z j) :
    (∑ i ∈ s, ∑ j ∈ t, u i*w j*(a i j)^2) ≤
      ∑ i ∈ s, ∑ j ∈ t, v i*z j*(a i j)^2 := by
  apply Finset.sum_le_sum
  intro i hi
  apply Finset.sum_le_sum
  intro j hj
  have h := mul_le_mul (hv i hi) (hz j hj) (hw j hj) ((hu i hi).trans (hv i hi))
  exact mul_le_mul_of_nonneg_right h (sq_nonneg _)

theorem weighted_row (s : Finset ι) (a w : ι → ℝ) (u : ℝ)
    (hw : ∀ i ∈ s, w i ≤ 1) (ha : ∑ i ∈ s, (a i)^2 ≤ u^2) :
    ∑ i ∈ s, w i*(a i)^2 ≤ u^2 := by
  refine le_trans (Finset.sum_le_sum ?_) ha
  intro i hi
  exact mul_le_of_le_one_left (sq_nonneg _) (hw i hi)

theorem energy_tail (L e cutoff : ℝ) (hL : 1 ≤ L) (he : cutoff ≤ e) :
    Real.exp (-L*e) ≤ Real.exp (-cutoff*(L-1)) * Real.exp (-e) := by
  rw [← Real.exp_add, Real.exp_le_exp]
  nlinarith

theorem energy_window (s : Finset ι) (e : ι → ℝ) (cutoff : ℝ)
    (he : ∀ i ∈ s, e i ≤ cutoff) :
    (s.card : ℝ) ≤ Real.exp cutoff * (∑ i ∈ s, Real.exp (-e i)) := by
  rw [Finset.mul_sum]
  have hh (i : ι) (hi : i ∈ s) : 1 ≤ Real.exp cutoff * Real.exp (-e i) := by
    rw [← Real.exp_add, Real.one_le_exp_iff]
    linarith [he i hi]
  simpa using Finset.sum_le_sum hh

theorem energy_two_sides (m a b x z t r : ℝ)
    (hm : m ≤ x+a+b) (ha : a ≤ z*t*r^2) (hb : b ≤ z*t*r^2) :
    m ≤ x+2*z*t*r^2 := by linarith

theorem extra_length (L T g a : ℝ) (ht : 2*T ≤ L) (h : 2*g+a < T) :
    2*(2*g+a) < L := by linarith

theorem quarter_length (L T g : ℝ) (ht : 4*T ≤ L) (h : 2*g < T) :
    2*(2*g+L/4) < L ∧ L/2 < L-2*g-L/4 := by constructor <;> linarith

theorem projection_gap (d x y z : ℝ) (hd : d = x+y+z)
    (hy : 0 ≤ y) (hz : 0 ≤ z) : x ≤ d := by linarith

theorem sector_bias (x : ℝ) (hx : 0 ≤ x) :
    2*x / (1+x^2) ≤ 2*x := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith [show 0 ≤ x^3 by positivity]

theorem diagonal_product (x y a b : ℝ) (hy : 0 ≤ y)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (h : x^2 ≤ a^2) (g : y^2 ≤ b^2) :
    x*y ≤ a*b :=
  mul_le_mul (by nlinarith) (by nlinarith) hy ha

theorem density_cancellation (a b k d n : ℝ) (hk : 0 < k) :
    (a*k*b/n)*(d/k) = a*d*b/n := by
  rw [div_mul_eq_mul_div]
  congr 1
  field_simp

theorem dual_upper (e w t z x : ℝ) (ht : t ≤ w)
    (h : w-e-z ≤ x) : t-e-z ≤ x := by linarith

theorem potential_extension (c b a u : ℝ)
    (h : a + u*b ≥ 0) (hu : 0 ≤ u) (hc : b ≤ c) :
    0 ≤ a+u*c := by nlinarith

theorem negative_extension (c a u : ℝ)
    (h : c ≤ a/(-u)) (hu : u < 0) :
    0 ≤ a+u*c := by
  have hh := (le_div_iff₀ (show 0 < -u by linarith)).mp h
  linarith

theorem extremal_weight (x y e z v : ℝ)
    (h : 0 ≤ y-x) (g : x-e-z = v) : v ≤ y-e-z := by linarith

theorem swap_cost (a b c d x y z w m : ℝ) :
    (x+m)*a+(y-m)*b+(z-m)*c+(w+m)*d -
      (x*a+y*b+z*c+w*d) = m*(a+d-b-c) := by ring

theorem swap_marginals (x y z w m : ℝ) :
    (x+m)+(y-m)=x+y ∧ (z-m)+(w+m)=z+w ∧
    (x+m)+(z-m)=x+z ∧ (y-m)+(w+m)=y+w := by
  constructor
  · ring
  constructor
  · ring
  constructor <;> ring

/- RSE4. The weights at a fixed outer pair can be arbitrary. Only their
   sum is bounded by the actual joint density of the two complete slices. -/
theorem coupled_end_cap {κ : Type*} (labels : Finset κ) (rows : Finset ι)
    (w : κ → ℝ) (f : κ → ι → ℝ) (q : ι → ℝ) (c y : ℝ)
    (hw : ∀ j ∈ labels, 0 ≤ w j) (hy : ∑ j ∈ labels, w j ≤ y)
    (hc : 0 ≤ c) (hq : ∀ i ∈ rows, 0 ≤ q i)
    (hf : ∀ j ∈ labels, ∀ i ∈ rows, 0 ≤ f j i)
    (hcap : ∀ j ∈ labels, ∀ i ∈ rows, f j i ≤ c * q i) :
    ∑ j ∈ labels, w j * (∏ i ∈ rows, f j i) ≤
      y * (c ^ rows.card * ∏ i ∈ rows, q i) := by
  have hnonneg : 0 ≤ ∏ i ∈ rows, c * q i :=
    Finset.prod_nonneg (fun i hi => mul_nonneg hc (hq i hi))
  calc
    _ ≤ ∑ j ∈ labels, w j * (∏ i ∈ rows, c * q i) := by
      apply Finset.sum_le_sum
      intro j hj
      exact mul_le_mul_of_nonneg_left
        (Finset.prod_le_prod (hf j hj) (hcap j hj)) (hw j hj)
    _ = (∑ j ∈ labels, w j) * (∏ i ∈ rows, c * q i) :=
      (Finset.sum_mul _ _ _).symm
    _ ≤ y * (∏ i ∈ rows, c * q i) := mul_le_mul_of_nonneg_right hy hnonneg
    _ = _ := by rw [Finset.prod_mul_distrib, Finset.prod_const]

/- RSE6–7. Integrate the interior from the right. The right outer endpoint
   has no additional transition factor. -/
def inward (s : Finset ι) (p : ι → ℝ) (f : ι → ι → ℝ) : ℕ → ι → ℝ
  | 0, _ => 1
  | n+1, i => ∑ j ∈ s, p j * f i j * inward s p f n j

theorem inward_le_one (s : Finset ι) (p : ι → ℝ) (f : ι → ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hf : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ f i j)
    (hrow : ∀ i ∈ s, ∑ j ∈ s, p j * f i j ≤ 1) (n : ℕ) :
    ∀ i ∈ s, inward s p f n i ≤ 1 := by
  induction n with
  | zero => intro i hi; exact le_rfl
  | succ n ih =>
    intro i hi
    rw [inward]
    refine le_trans (Finset.sum_le_sum ?_) (hrow i hi)
    intro j hj
    exact mul_le_of_le_one_right (mul_nonneg (hp j hj) (hf i hi j hj)) (ih j hj)

theorem anchored_pair (s : Finset ι) (p : ι → ℝ) (f joint : ι → ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hf : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ f i j)
    (hrow : ∀ i ∈ s, ∑ j ∈ s, p j * f i j ≤ 1)
    (hj : ∀ i ∈ s, ∀ k ∈ s, 0 ≤ joint i k)
    (hm : ∑ i ∈ s, ∑ k ∈ s, joint i k = 1) (n : ℕ) :
    ∑ i ∈ s, ∑ k ∈ s, joint i k * inward s p f n i ≤ 1 := by
  refine le_trans ?_ hm.le
  refine Finset.sum_le_sum (fun i hi => Finset.sum_le_sum (fun k hk => ?_))
  exact mul_le_of_le_one_right (hj i hi k hk) (inward_le_one s p f hp hf hrow n i hi)

theorem split_heat_length (s : Finset ι) (gap : ι → ℝ) (L T g a z : ℝ)
    (h : ∑ i ∈ s, gap i = L - s.card * g) (ht : T = 2*g+a+z) :
    ∑ i ∈ s, (gap i - (a+z)/2) = L - s.card * T/2 := by
  rw [Finset.sum_sub_distrib, h, Finset.sum_const, nsmul_eq_mul, ht]
  ring

#print axioms point_cauchy
#print axioms weighted_cauchy
#print axioms endpoint_bound
#print axioms envelope
#print axioms scale_back
#print axioms two_lifts
#print axioms reflected_expansion
#print axioms hilbert_triangle
#print axioms rank_bound
#print axioms product_mass
#print axioms markov_half
#print axioms log_compare
#print axioms kl_nonneg
#print axioms rank_kl
#print axioms conditional_cost
#print axioms block_deflation
#print axioms resolvent_nonneg
#print axioms resolvent_one
#print axioms resolvent_count
#print axioms resolvent_threshold
#print axioms resolvent_tail
#print axioms bipartite_dtc
#print axioms separated_log
#print axioms holder_exponents
#print axioms shifted_rank
#print axioms monotone_return
#print axioms change_length
#print axioms common_factor
#print axioms tune_length
#print axioms two_columns
#print axioms factor_four
#print axioms sector_product
#print axioms sector_difference
#print axioms sector_mean
#print axioms finite_geometric
#print axioms middle_rank
#print axioms both_lengths
#print axioms weighted_row
#print axioms energy_tail
#print axioms energy_window
#print axioms energy_two_sides
#print axioms extra_length
#print axioms quarter_length
#print axioms projection_gap
#print axioms sector_bias
#print axioms diagonal_product
#print axioms density_cancellation
#print axioms dual_upper
#print axioms potential_extension
#print axioms negative_extension
#print axioms extremal_weight
#print axioms swap_cost
#print axioms swap_marginals
#print axioms coupled_end_cap
#print axioms inward_le_one
#print axioms anchored_pair
#print axioms split_heat_length

end Resolvent241
