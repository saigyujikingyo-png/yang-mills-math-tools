import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Finite sums and scalar inequalities only. No measure or transfer axioms. -/
noncomputable section
namespace HalfLink248
open Finset

variable {a b c d e f g h i j l m n p q r s t u v w x y z : ℝ}

/- HLF2--8. -/
theorem anti_mean (x y : ℝ) :
    (x-y)*(y-x) = -(x-y)^2 := by ring

theorem half_budget (hpos : 0 ≤ a)
    (h : a ≤ 4/n - (n-1)/(n*r)*b + c) :
    (n-1)/(n*r)*b ≤ 4/n + c := by linarith

theorem cut_complement (hx : x < 2) : x+x < 4 := by linarith

theorem cut_interval (hu : u < 2) (hv : v < 2) (hs : 0 < s)
    (hl : s < 4-u-v) :
    max u (u+s+v-2) < min (u+s) 2 := by
  rw [max_lt_iff, lt_min_iff, lt_min_iff]
  exact ⟨⟨by linarith, hu⟩, ⟨by linarith, by linarith⟩⟩

theorem cut_padding (hl : max u (u+s+v-2) < r)
    (hr : r < min (u+s) 2) :
    r-2 < 0 ∧ u < r ∧ r < u+s ∧ u+s+v < r+2 ∧ r+2 < 4 := by
  rw [max_lt_iff] at hl
  rw [lt_min_iff] at hr
  exact ⟨by linarith, hl.1, hr.1, by linarith, by linarith⟩

theorem folded_inside (hl : r < x) (hr : x < r+2) :
    r-2 < 2*r-x ∧ 2*r-x < r := by constructor <;> linarith

theorem folded_other (hl : r-2 < x) (hr : x < r) :
    r < 2*r-x ∧ 2*r-x < r+2 := by constructor <;> linarith

theorem moving_cut (r x s : ℝ) :
    2*(r+s/2)-(x+s)=2*r-x ∧ 2*(r+s/2)-x=(2*r-x)+s := by
  constructor <;> ring

theorem fill_one_gap (hs : s < min l (2-x)) :
    s < l ∧ x+s < 2 := by
  rw [lt_min_iff] at hs
  exact ⟨hs.1, by linarith⟩

theorem mixed_pair (a b : ℝ) :
    a^2+b^2-(a*b+b*a)=(a-b)^2 := by ring

theorem mixed_sum {α : Type*} (S : Finset α) (x y : α → ℝ)
    (h : ∑ i ∈ S, x i ^ 2 = ∑ i ∈ S, y i ^ 2) :
    ∑ i ∈ S, (x i-y i)^2 =
      2*((∑ i ∈ S, x i ^ 2) - ∑ i ∈ S, x i*y i) := by
  have hstep (i : α) : (x i-y i)^2 = x i^2+y i^2-2*(x i*y i) := by ring
  simp_rw [hstep, sum_sub_distrib, sum_add_distrib, ← mul_sum, h]
  ring

theorem interp_bound (hx : x ≤ z) (hy : y ≤ z) (ht : 0 ≤ t) (ht' : t ≤ 1) :
    t*x+(1-t)*y ≤ z := by
  nlinarith [mul_le_mul_of_nonneg_left hx ht,
    mul_le_mul_of_nonneg_left hy (sub_nonneg.mpr ht')]

theorem hs_bound (hx : 0 ≤ x) (hy : 0 ≤ y) (ha : x ≤ z) (hb : y ≤ z)
    (h : w^2 ≤ x*y) : w ≤ z := by
  have hm := mul_le_mul ha hb hy (hx.trans ha)
  nlinarith

/- HLF9--17. -/
theorem marginal_thin (hn : 0 < n) (hp : 0 < p)
    (ha : a ≤ h*p) : (a/n)/p ≤ h/n := by
  rw [div_le_iff₀ hp, div_le_iff₀ hn]
  calc
    _ ≤ h*p := ha
    _ = h/n*p*n := by field_simp

theorem decomposition (k u p : ℝ) (hu : 0 < u) (hp : 0 < p) :
    k/p = (k/u)*(u/p) := by field_simp

theorem paired_gain (a b c d p q : ℝ) :
    (d-c)-(b-a)=(q-b)+(p-c)-(p-a)-(q-d) := by ring

theorem gain_cost (he : w = a+b-c-d) (h1 : a ≤ x+v) (h2 : b ≤ y+v)
    (h3 : -v ≤ c) (h4 : -v ≤ d) :
    w ≤ x+y+4*v := by linarith

theorem gain_exceptions (h1 : a ≤ m*v) (h2 : b ≤ m*v)
    (h3 : c ≤ v) (h4 : d ≤ v) (hm : m ≤ 1) (hv : 0 ≤ v) :
    a+b+c+d ≤ 4*v := by nlinarith

theorem split_information {α : Type*} (S : Finset α) (f : α → ℝ)
    (h : ∀ i ∈ S, f i ≤ v) : ∑ i ∈ S, f i ≤ (S.card : ℝ)*v := by
  simpa using sum_le_sum (s:=S) (g:=fun _ => v) h

theorem score_product (a b c d : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    (d/c)/(b/a)=(d/b)*(a/c) := by field_simp

theorem dominate_density (hp : 0 < p) (hy : 0 ≤ y) (hh : h ≤ p*q) :
    (y/p)*h ≤ y*q := by
  calc
    _ ≤ (y/p)*(p*q) := mul_le_mul_of_nonneg_left hh (by positivity)
    _ = y*q := by field_simp

theorem lift_cauchy {α : Type*} (S : Finset α) (f g u : α → ℝ)
    (hf : ∀ i ∈ S, 0 ≤ f i) (hg : ∀ i ∈ S, 0 ≤ g i)
    (hu : ∀ i ∈ S, u i ^ 2 ≤ f i * g i)
    (hp : ∑ i ∈ S, f i ≤ p) (hq : ∑ i ∈ S, g i ≤ q) :
    (∑ i ∈ S, u i)^2 ≤ p*q := by
  exact (sum_sq_le_sum_mul_sum_of_sq_le_mul S hf hg hu).trans
    (mul_le_mul hp hq (sum_nonneg hg) ((sum_nonneg hf).trans hp))

theorem budget_witness (hm : 0 ≤ m) (hw : 0 ≤ w)
    (ht : m*w ≤ t) (hh : t^2 ≤ x*y) : m^2*w^2 ≤ x*y := by
  rw [← mul_pow]
  exact (pow_le_pow_left₀ (mul_nonneg hm hw) ht 2).trans hh

theorem transfer_budget (ha : a ≤ 1-m+b+c) (hb : b ≤ q)
    (hc : c ≤ s*w) (hm : 1-m ≤ d) :
    a ≤ q+d+s*w := by linarith

theorem clip_two (ha : a ≤ 1) (hb : b ≤ 1) :
    1-min a b ≤ (1-a)+(1-b) := by
  rcases le_total a b with h|h
  · rw [min_eq_left h]
    linarith
  · rw [min_eq_right h]
    linarith

theorem positive_part_lower (ht : 0 < t) (ha : s*t*b ≤ a) :
    a-a/t ≤ max (a-s*b) 0 := by
  have hb : s*b ≤ a/t := by rw [le_div_iff₀ ht]; nlinarith
  exact (show a-a/t ≤ a-s*b by linarith).trans (le_max_left _ _)

theorem positive_part_upper (ha : 0 ≤ a) (hb : 0 ≤ b) (hs : 0 ≤ s) :
    max (a-s*b) 0 ≤ a := by
  rw [max_le_iff]
  exact ⟨by nlinarith, ha⟩

/- HLF18--22. -/
theorem pair_mean (a b : ℝ) :
    ((a+b)/2)^2=a*b+(a-b)^2/4 := by ring

theorem pair_cauchy (ha : 0 ≤ a) (hb : 0 ≤ b) :
    a+b ≤ 2*Real.sqrt (a*b)+|a-b| := by
  have hs := Real.sq_sqrt (mul_nonneg ha hb)
  have hn := Real.sqrt_nonneg (a*b)
  rcases le_total a b with h|h
  · rw [abs_of_nonpos (sub_nonpos.mpr h)]
    nlinarith [mul_le_mul_of_nonneg_left h ha]
  · rw [abs_of_nonneg (sub_nonneg.mpr h)]
    nlinarith [mul_le_mul_of_nonneg_left h hb]

theorem mean_square {α : Type*} (S : Finset α) (f : α → ℝ) :
    (∑ i ∈ S, f i)^2 ≤ (S.card : ℝ)*∑ i ∈ S, f i ^ 2 := by
  simpa using sum_mul_sq_le_sq_mul_sq S (fun _ => (1 : ℝ)) f

theorem transfer_positive (hx : c < x) (ht : x-y ≤ c) : 0 < y := by linarith

theorem one_must_pay (hx : 0 < x) (ht : x-y ≤ c) (h0 : x*y ≤ 0) :
    x ≤ c := by
  have hy : y ≤ 0 := by nlinarith
  linarith

theorem fixed_cost (h : x*x ≤ 0) : x = 0 := by nlinarith

theorem grant_short (hs : z*q ≤ a+b*y) (hb : 0 ≤ b)
    (hy : y ≤ x) : z*q ≤ a+b*x := by nlinarith

theorem common_low (h : d ≤ b) (hg : e-d ≤ u+v+4*w)
    (hm : u+v ≤ m) : e ≤ b+m+4*w := by linarith

theorem kept_low (hp : x ≤ 1-m+g+h) : x-(1-m)-h ≤ g := by linarith

theorem grid_bound (h : x ≤ 1) (ht : t ≤ 1) (hy : t*x-a-b ≤ y) :
    x-y ≤ 1-t+a+b := by nlinarith

theorem grid_reverse (h : x ≤ 1) (ht : t ≤ 1) (hy : t*x ≤ y) :
    x-y ≤ 1-t := by nlinarith

theorem noise_four (e : ℝ) :
    1-(1-e)^4 = 1-(1-(1-(1-e)^2))^2 := by ring

theorem noise_ratio (he : 0 < d*b+c) :
    (d*a+c)/(d*b+c)-1 = d*(a-b)/(d*b+c) := by
  field_simp
  ring

theorem slope_mean (p z : ℝ) :
    (z + p*(1-z))+(p-1)*z=p := by ring

/- HLF26--41. -/
theorem partition_cancel (a b c d p q : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hp : 0 < p) (hq : 0 < q) :
    ((a/p)*(b/q))/((c/q)*(d/p)) = a*b/(c*d) := by
  field_simp

theorem bridge_cancel (a b c d p q u v : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hp : 0 < p) (hq : 0 < q) (hu : 0 < u) (hv : 0 < v) :
    ((u*a/p)*(v*b/q))/((u*c/q)*(v*d/p)) = a*b/(c*d) := by
  field_simp

theorem swap_square (m x y z : ℝ) :
    m^2*(x*y*z)=(m*x)*(m*z*y) := by ring

theorem swap_threshold (h1 : d ≤ b) (h2 : e ≤ u)
    (h3 : b+u+2*v < g) : 2*v < g-d-e := by linarith

theorem swap_split (h1 : a ≤ b+c) (h2 : b ≤ s*z) (h3 : c ≤ m*v) :
    a ≤ s*z+m*v := by linarith

theorem projected_lower (ha : a ≤ 1) (hb : a ≤ s*b) :
    a ≤ min 1 (s*b) := le_min ha hb

theorem accepted_square (hs : 0 ≤ s) (hy : 0 ≤ y) :
    (min 1 (s*y))^2 ≤ s*y := by
  rcases le_total 1 (s*y) with h|h
  · rw [min_eq_left h]
    nlinarith
  · rw [min_eq_right h]
    nlinarith [mul_nonneg hs hy]

theorem projected_upper {α : Type*} (S : Finset α) (f g : α → ℝ)
    (hf : ∀ i ∈ S, 0 ≤ f i) (hp : ∑ i ∈ S, f i = 1) :
    (∑ i ∈ S, f i*min 1 (s*g i)) ≤ min 1 (s*∑ i ∈ S, f i*g i) := by
  apply le_min
  · refine le_trans ?_ hp.le
    apply sum_le_sum
    intro i hi
    exact mul_le_of_le_one_right (hf i hi) (min_le_left _ _)
  · rw [mul_sum]
    apply sum_le_sum
    intro i hi
    calc
      _ ≤ f i*(s*g i) := mul_le_mul_of_nonneg_left (min_le_right _ _) (hf i hi)
      _ = _ := by ring

theorem one_row_keep (a b s : ℝ) :
    a-min a (s*b) = max (a-s*b) 0 := by
  rcases le_total a (s*b) with h|h
  · rw [min_eq_left h, max_eq_right (sub_nonpos.mpr h)]
    ring
  · rw [min_eq_right h, max_eq_left (sub_nonneg.mpr h)]

theorem ordered_pair (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hl : 0 ≤ l) (hs : 0 ≤ s) (h : x ≤ l+s*y) :
    x ≤ l+Real.sqrt s * Real.sqrt (x*y) := by
  rcases le_total x l with hxl|hxl
  · exact hxl.trans (le_add_of_nonneg_right (by positivity))
  have hsq : (x-l)^2 ≤ (Real.sqrt s * Real.sqrt (x*y))^2 := by
    rw [mul_pow, Real.sq_sqrt hs, Real.sq_sqrt (mul_nonneg hx hy)]
    have hm := mul_le_mul (show x-l ≤ x by linarith)
      (show x-l ≤ s*y by linarith) (sub_nonneg.mpr hxl) hx
    nlinarith
  have hnn : 0 ≤ Real.sqrt s * Real.sqrt (x*y) := by positivity
  nlinarith

theorem unordered_pair (hx : 0 ≤ x) (hy : 0 ≤ y) (hyx : y ≤ x)
    (hl : 0 ≤ l) (hs : 0 ≤ s) (h : x ≤ l+s*y) :
    x+y ≤ l+(1+Real.sqrt s)*Real.sqrt (x*y) := by
  have hm := ordered_pair hx hy hl hs h
  have hg : y ≤ Real.sqrt (x*y) := Real.le_sqrt_of_sq_le (by
    nlinarith [mul_le_mul_of_nonneg_right hyx hy])
  linarith

theorem match_stable (ha : x-a-b ≤ y) (hb : y-a-b ≤ x) :
    |x-y| ≤ a+b := by rw [abs_le]; constructor <;> linarith

theorem reference_split (ha : a ≤ b + c)
    (hb : b = (1-x)/2) (hc : c ≤ (1+y)/2*z) :
    a ≤ (1-x)/2+(1+y)/2*z := by linarith

theorem symmetric_deficit (hx : x ≤ (1-a)/2) : a ≤ 1-2*x := by linarith

/- HLF43--47. -/
theorem folded_threshold (hx : a ≤ x) (hy : b ≤ y)
    (hc : a ≤ d + e + s*y) :
    a+b ≤ min (x+y) (d+e+(s+1)*y) := by
  apply le_min <;> linarith

theorem sharpen_factor (s x y : ℝ) :
    s*(x+y)^2 - (s+1)^2*x*y = (s*x-y)*(x-s*y) := by ring

theorem sharpen_first (hs : 1 ≤ s) (hy : 0 ≤ y) (hxy : y ≤ x) (h : x ≤ s*y) :
    s*(x+y)^2 ≤ (s+1)^2*x*y := by
  have hu : 0 ≤ s*x-y := by linarith [mul_le_mul_of_nonneg_right hs (hy.trans hxy)]
  have hprod := mul_nonpos_of_nonneg_of_nonpos hu (sub_nonpos.mpr h)
  linarith [sharpen_factor s x y]

theorem sharpen_second (hy : 0 ≤ y) (h : s*y ≤ x) :
    s*((s+1)*y)^2 ≤ (s+1)^2*x*y := by
  have hp := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right h hy) (sq_nonneg (s+1))
  linarith

theorem sharpen_pair (hs : 1 ≤ s) (hy : 0 ≤ y) (hxy : y ≤ x)
    (hl : 0 ≤ l) (ht : t ≤ min (x+y) (l+(s+1)*y)) :
    t ≤ l+(Real.sqrt s+1/Real.sqrt s)*Real.sqrt (x*y) := by
  have hs' : 0 < s := by linarith
  have hx := hy.trans hxy
  have id : (Real.sqrt s+1/Real.sqrt s)*Real.sqrt (x*y) =
      ((s+1)*Real.sqrt (x*y))/Real.sqrt s := by
    have hu : 0 < Real.sqrt s := by positivity
    field_simp
    rw [Real.sq_sqrt hs'.le]
    ring
  rw [id]
  have hu : 0 < Real.sqrt s := by positivity
  have key : ∀ u : ℝ, s*u^2 ≤ (s+1)^2*x*y →
      u ≤ ((s+1)*Real.sqrt (x*y))/Real.sqrt s := by
    intro u h
    apply (le_div_iff₀ hu).mpr
    have ha : (u*Real.sqrt s)^2 ≤ ((s+1)*Real.sqrt (x*y))^2 := by
      rw [mul_pow, mul_pow, Real.sq_sqrt hs'.le, Real.sq_sqrt (mul_nonneg hx hy)]
      linarith
    have hb : 0 ≤ (s+1)*Real.sqrt (x*y) := by positivity
    nlinarith
  rcases le_total x (s*y) with h|h
  · linarith [min_le_left (x+y) (l+(s+1)*y), key _ (sharpen_first hs hy hxy h)]
  · linarith [min_le_right (x+y) (l+(s+1)*y), key _ (sharpen_second hy h)]

theorem marked_merge (hpair : a+b ≤ 1-m+p*t+w) (href : a-b ≤ e) :
    2*a ≤ 1-m+p*t+w+e := by linarith

theorem fold_exception (hl : l ≤ b) (hr : r ≤ b) (hθ : t ≤ c)
    (hf : x ≤ l+r+t+u+29*v) : x ≤ 2*b+c+u+29*v := by linarith

theorem fixed_zero (hx : 0 ≤ x) (h : 2*x ≤ 1-a) (ha : 1 ≤ a) :
    x = 0 := by linarith

/- HLF48--51. -/
theorem single_acceptance (hx : x ≤ 1)
    (hk : k ≤ x) (hl : k ≤ y) : k ≤ min 1 (min x y) := by
  exact le_min (hk.trans hx) (le_min hk hl)

theorem menu_cost {α : Type*} (S : Finset α) (f g : α → ℝ)
    (h : ∀ i ∈ S, f i ≤ s*g i + v) :
    ∑ i ∈ S, f i ≤ s * (∑ i ∈ S, g i) + S.card*v := by
  have hm := sum_le_sum h
  rwa [sum_add_distrib, ← mul_sum, sum_const, nsmul_eq_mul] at hm

theorem menu_residual (hb : x ≤ a+b) (ha : a ≤ s*g+n*v) :
    x-s*g-n*v ≤ b := by linarith

theorem wall_mass (ht : t < 1) (hz : z ≤ x + t*(1-x)) :
    (z-t)/(1-t) ≤ x := by
  apply (div_le_iff₀ (by linarith : 0 < 1-t)).mpr
  linarith

#print axioms single_acceptance
#print axioms menu_cost
#print axioms menu_residual
#print axioms wall_mass
#print axioms folded_threshold
#print axioms sharpen_factor
#print axioms sharpen_first
#print axioms sharpen_second
#print axioms sharpen_pair
#print axioms marked_merge
#print axioms fold_exception
#print axioms fixed_zero
#print axioms partition_cancel
#print axioms bridge_cancel
#print axioms swap_square
#print axioms swap_threshold
#print axioms swap_split
#print axioms projected_lower
#print axioms accepted_square
#print axioms projected_upper
#print axioms one_row_keep
#print axioms ordered_pair
#print axioms unordered_pair
#print axioms match_stable
#print axioms reference_split
#print axioms symmetric_deficit
#print axioms anti_mean
#print axioms half_budget
#print axioms cut_complement
#print axioms cut_interval
#print axioms cut_padding
#print axioms folded_inside
#print axioms folded_other
#print axioms moving_cut
#print axioms fill_one_gap
#print axioms mixed_pair
#print axioms mixed_sum
#print axioms interp_bound
#print axioms hs_bound
#print axioms marginal_thin
#print axioms decomposition
#print axioms paired_gain
#print axioms gain_cost
#print axioms gain_exceptions
#print axioms split_information
#print axioms score_product
#print axioms dominate_density
#print axioms lift_cauchy
#print axioms budget_witness
#print axioms transfer_budget
#print axioms clip_two
#print axioms positive_part_lower
#print axioms positive_part_upper
#print axioms pair_mean
#print axioms pair_cauchy
#print axioms mean_square
#print axioms transfer_positive
#print axioms one_must_pay
#print axioms fixed_cost
#print axioms grant_short
#print axioms common_low
#print axioms kept_low
#print axioms grid_bound
#print axioms grid_reverse
#print axioms noise_four
#print axioms noise_ratio
#print axioms slope_mean

end HalfLink248

