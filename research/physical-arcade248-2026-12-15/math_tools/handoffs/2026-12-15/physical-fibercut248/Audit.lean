import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite scalar and sum identities only. See README for the operator proofs. -/
noncomputable section
namespace FiberCut248

variable {a b c d e f g h k p q r s t u v w x y z : ℝ}

theorem overlap_gap (h : 1-a ≤ b+c) (hb : b ≤ p) (hc : c ≤ p) :
    2*(1-a) ≤ 4*p := by linarith

theorem purity_cost (hg : g ≤ 8*h+16*x) (hh : h ≤ 4*p) (hx : p ≤ x) :
    g ≤ 48*x := by linarith

theorem polar_overlap (hn : 0 ≤ a + b - 2*c) :
    (1-a) + (1-b) ≤ 2*(1-c) := by linarith

theorem polar_defect (ha : a ≤ 1) (hb : b ≤ 1) :
    a+b-2*c ≤ 2*(1-c) := by linarith

theorem polar_control (he : 0 ≤ e) (hn : a^2 ≤ 2*e) :
    |a| ≤ Real.sqrt (2*e) := by
  have hv : 0 ≤ 2*e := by positivity
  nlinarith [sq_abs a, Real.sq_sqrt hv, Real.sqrt_nonneg (2*e), abs_nonneg a]

theorem polar_skew (h : 0 ≤ x - d) : 1-x ≤ 1-d := by linarith

theorem variance_sum {ι : Type*} (I : Finset ι) (p f : ι → ℝ) (m : ℝ)
    (h0 : ∑ i ∈ I, p i = 1)
    (h1 : ∑ i ∈ I, p i * f i = m)
    (h2 : ∑ i ∈ I, p i * (f i)^2 = m^2) :
    ∑ i ∈ I, p i * (f i - m)^2 = 0 := by
  calc
    _ = ∑ i ∈ I, (p i * (f i)^2 - 2*m*(p i*f i) + m^2*p i) :=
      Finset.sum_congr rfl (fun i _ => by ring)
    _ = 0 := by
      rw [Finset.sum_add_distrib, Finset.sum_sub_distrib,
          ← Finset.mul_sum, ← Finset.mul_sum, h0, h1, h2]
      ring

theorem vanishing_term (hp : 0 < p) (hx : p * (x-y)^2 ≤ 0) : x=y := by
  have he : (x-y)^2 ≤ 0 := by
    by_contra! h
    exact (not_lt_of_ge hx) (mul_pos hp h)
  nlinarith [sq_nonneg (x-y)]

theorem separated_mirrors (hn : 1 < x)
    (h : 0 ≤ 4/x - (1-1/x)*a) : (x-1)*a ≤ 4 := by
  have hx : 0 < x := by linarith
  field_simp at h
  linarith

theorem tie_second (ha : a+b=c+d) (hp : a*b=c*d) : a^2 + b^2 = c^2 + d^2 := by
  linear_combination (a+b+c+d)*ha - 2*hp

theorem tie_real (hs : a^2 + b^2 = c^2+d^2)
    (ht : a^2 + b^2 + 2*x = c^2+d^2 + 2*y) : x=y := by linarith

theorem tie_imaginary (ht : a^2 + x^2 = a^2 + y^2) :
    (x-y)*(x+y)=0 := by nlinarith

theorem reject_leading (hm : 0 < m) (hc : c ≤ -1/2) (he : e < m/2)
    (h : 0 ≤ m*c+e) : False := by nlinarith

theorem positive_leading (hm : 0 < m) (h : 0 ≤ m*c) : 0 ≤ c := by
  by_contra! hc
  exact (not_lt_of_ge h) (mul_neg_of_pos_of_neg hm hc)

theorem balanced_polarization (ha : a*b = x*y) (hb : a=b)
    (h : z ≤ (a+b)^2) : z ≤ 4*x*y := by nlinarith

theorem signed_square (a b : ℝ) :
    4*((a^2+b^2)/2-((a+b)/2)^2)=(a-b)^2 := by ring

theorem signed_tensor (a b c d : ℝ) :
    4*((a*c+b*d)/2-((a+b)/2)*((c+d)/2))=(a-b)*(c-d) := by ring

theorem rank_group (h : x/2 ≤ y) (he : y ≤ z+e) : x ≤ 2*z+2*e := by linarith

theorem cross_product (a b c d : ℝ) :
    2*a*b*c*d ≤ (a*b)^2+(c*d)^2 := by nlinarith [sq_nonneg (a*b-c*d)]

theorem orient_half (h : a+a ≤ 1) (ht : b ≤ a+d) (hp : p ≤ b) :
    p ≤ 1/2 + d := by linarith

theorem normalize_sum {ι : Type*} (I : Finset ι) (p t d : ι → ℝ)
    (hp : ∀ i ∈ I, 0 ≤ p i)
    (hn : ∑ i ∈ I, p i = 1)
    (ht : ∀ i ∈ I, t i ≤ 1/2 + d i) :
    ∑ i ∈ I, p i * t i ≤ 1/2 + ∑ i ∈ I, p i * d i := by
  calc
    _ ≤ ∑ i ∈ I, p i * (1/2 + d i) :=
      Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (ht i hi) (hp i hi))
    _ = _ := by simp_rw [mul_add]; rw [Finset.sum_add_distrib, ← Finset.sum_mul, hn, one_mul]

theorem double_band (hu : 2*d^2 ≤ b^2) :
    (b+d)^2 ≤ 3*b^2 := by nlinarith [sq_nonneg (b-d), sq_nonneg d]

theorem pair_orthogonal (ha : x+y ≤ 3*p) (hb : 2*u-2*v ≤ 2*p)
    (hc : 2*v ≤ x) (hd : 0 ≤ y) : 2*u ≤ 5*p := by linarith

theorem fiber_purity (hb : 0 < b) (h : 2*u ≤ 5*b^2*r) :
    u/b^2 ≤ (5/2)*r := by
  apply (div_le_iff₀ (by positivity : 0 < b^2)).2
  nlinarith

theorem best_sign (h : p ≤ 5/2*(2-2*x)) (ha : 0 ≤ x) (hb : x ≤ 1) :
    p ≤ 5*(1-x^2) := by nlinarith

theorem outside_mass (hp : 0 < p) (hb : p ≤ 5*t) : 0 < t := by linarith

theorem third_cost (hp : 0 < p) (hb : p ≤ 5*t)
    (hc : a*t ≤ r) (ha : 0 ≤ a) : a ≤ 5*r/p := by
  apply (le_div_iff₀ hp).2
  nlinarith [mul_le_mul_of_nonneg_left hb ha]

theorem heat_trace (ht : 2-e-f+x ≤ t) (hx : 0 ≤ x)
    (hc : 1-w ≤ x) : 2-e-f+max 0 (1-w) ≤ t := by
  have h : max 0 (1-w) ≤ x := max_le hx hc
  linarith

theorem anti_diag (hs : -1 ≤ s) (he : 0 ≤ e) (hu : u ≤ e) :
    u - e*s ≤ 2*e := by nlinarith

theorem anti_schwarz (he : 0 ≤ e) (hb : 0 ≤ b)
    (hf : a ≤ 2*e) (hg : b ≤ 2*e) (hc : x^2 ≤ a*b) :
    |x| ≤ 2*e := by
  have hm := mul_le_mul hf hg hb (by linarith)
  nlinarith [sq_abs x, abs_nonneg x]

theorem center_pair_odd (h₀ : x=y) (h₁ : x= -y) : x=0 ∧ y=0 := by
  constructor <;> linarith

theorem joint_count {p q r s : ℕ} (hp : 2 ≤ p) (hq : 1 ≤ q) (hr : 1 ≤ r) :
    4 ≤ p+q+r+s := by linarith

theorem cubic_obstruction (x y : ℝ) (h : 1 + 2*x ≥ 0)
    (h₂ : 1 + 2*(x^2-y^2) ≥ 0) (hu : x^2+y^2=1) :
    x= -1/2 ∨ 1/2 ≤ x := by
  by_cases he : x= -1/2
  · exact Or.inl he
  · right
    by_contra! hc
    have hx : -1/2 < x := lt_of_le_of_ne (by linarith) (Ne.symm he)
    nlinarith [mul_pos (sub_pos.mpr hx) (sub_pos.mpr hc)]

theorem cubic_root (x y : ℝ) (hx : x= -1/2) (hu : x^2+y^2=1) :
    x^3 -3*x*y^2=1 ∧ 3*x^2*y-y^3=0 := by
  subst x
  constructor
  · nlinarith
  · linear_combination -y * hu

theorem four_loops : (-1:ℝ) - 1 = -2 := by norm_num

theorem translated_variance {ι : Type*} (I : Finset ι) (u v : ι → ℝ)
    (h₁ : ∑ i ∈ I, (u i)^2 = ∑ i ∈ I, (v i)^2)
    (h₂ : ∑ i ∈ I, (u i)^2 = ∑ i ∈ I, u i * v i) :
    ∑ i ∈ I, (u i - v i)^2 = 0 := by
  calc
    _ = ∑ i ∈ I, ((u i)^2 + (v i)^2 - 2*(u i*v i)) :=
      Finset.sum_congr rfl (fun i _ => by ring)
    _ = 0 := by
      rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, ← h₁, ← h₂]
      ring

theorem crossing_mass (x y z : ℝ) : x*y + z*(x+y) + z^2 = (x+z)*(y+z) := by ring

theorem coeff_low (x : ℝ) : 4*x*(x+1) ≤ (2*x+1)^2 := by
  nlinarith

theorem coeff_high (hx : 0 ≤ x) : (2*x+1)^2*(x+2) ≤ 4*(x+1)^3 := by
  nlinarith

theorem block_root (x z : ℝ) :
    (1-x)*(z^2-x)-2*z^2 = x^2-(1+z^2)*x-z^2 := by ring

theorem block_large (hz : 0 ≤ z) (hr : 0 ≤ r)
    (hs : r^2=1+6*z+z^2) : 1 ≤ (1+z+r)/2 ∧ (1+z+r)/2 ≤ 1+2*z := by
  constructor
  · by_contra! h
    nlinarith [mul_pos (show 0 < 1-z-r by linarith) (show 0 < 1-z+r by linarith)]
  · by_contra! h
    nlinarith [sq_nonneg z, mul_pos (show 0 < r-1-3*z by linarith)
                  (show 0 < r+1+3*z by linarith)]

theorem ratio_eliminate (hx : 0 ≤ x) (hz : 0 ≤ z) (hu : u ≤ 1/2)
    (h : (1-u)*x ≤ y + u*z) : x ≤ 2*y+z := by
  nlinarith [mul_le_mul_of_nonneg_right hu hx, mul_le_mul_of_nonneg_right hu hz]

theorem barrier_side (h : 0 ≤ t) (hh : t ≤ 1) :
    1 ≤ 1-t^2+2*t := by nlinarith

theorem barrier_top (x : ℝ) : 1 ≤ x^2 - 1 + 2 := by nlinarith [sq_nonneg x]

theorem barrier_disk (hu : x^2+t^2 ≤ r^2) (ht : t ≤ r) :
    x^2-t^2+2*t ≤ r^2+2*r := by nlinarith [sq_nonneg t]

theorem interior_decay (hc : 0 ≤ c+a)
    (hr : (c+a)*(r^2+2*r) ≤ a/2)
    (hh : h ≤ r^2+2*r) : -a+(c+a)*h ≤ -a/2 := by
  linarith [mul_le_mul_of_nonneg_left hh hc]

theorem rearrange_widths (hu : x < 2) (hv : y < 2) :
    0 < 4-x-y ∧ 0 < min (2-x) (2-y) := by
  constructor
  · linarith
  rw [lt_min_iff]
  constructor <;> linarith

theorem fourth_tail (hp : u^4 ≤ p) (hx : 0 ≤ x)
    (hy : x ≤ v*u) : x^4 ≤ v^4*p := by
  calc
    _ ≤ (v*u)^4 := pow_le_pow_left₀ hx hy 4
    _ = v^4*u^4 := by ring
    _ ≤ v^4*p := mul_le_mul_of_nonneg_left hp (by positivity)

theorem four_ratios (h : x - y = a+b-c-d)
    (ha : a ≤ v) (hb : b ≤ v) (hc : -v ≤ c) (hd : -v ≤ d)
    (hw : y ≤ w) : x ≤ w + 4*v := by linarith

theorem four_tails (hm : 0 ≤ m) (hq : q ≤ a+2*(b+c)+2*d)
    (ht : t ≤ h+m*q) : t ≤ h+m*(a+2*b+2*(c+d)) := by
  nlinarith [mul_le_mul_of_nonneg_left hq hm]

theorem edge_chain (i : ℝ) (h : i = a+b+c+d) (hx : x=a+b) (hy : y=a+c) :
    d=i-x-y+a := by linarith

theorem edge_threshold (h : d=a-x-y+b) (hx : x ≤ u) (hy : y ≤ v) (hb : -w ≤ b)
    (hd : d ≤ z) : a ≤ z+u+v+w := by linarith

theorem real_pair (x y z w : ℝ) :
    (x*z-y*w)^2 + (y*z+x*w)^2 = (x^2+y^2)*(z^2+w^2) := by ring

theorem real_bound (x y z w : ℝ) :
    |x*z| ≤ |x*z-y*w| + |y*z+x*w| := by
  have h0 : 0 ≤ |x*z-y*w| * |y*z+x*w| := by positivity
  nlinarith [sq_abs (x*z), sq_abs (x*z-y*w), sq_abs (y*z+x*w),
    sq_nonneg (x*w), sq_nonneg (y*z), sq_nonneg (y*w),
    abs_nonneg (x*z-y*w), abs_nonneg (y*z+x*w), abs_nonneg (x*z),
    real_pair x y z w]

theorem two_masks (hv : 0 ≤ v) (h : v ≤ x+y) :
    v^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y), mul_nonneg (sub_nonneg.mpr h)
    (show 0 ≤ x+y+v by linarith)]

theorem signed_cost (h : p ≤ 2*(a+b)) (ha : a ≤ e) (hb : b ≤ e) :
    p ≤ 4*e := by linarith

theorem positive_root (hp : 0 ≤ p) (hq : 0 ≤ q) :
    2*p^2*q^2 ≤ p^3*q+p*q^3 := by
  nlinarith [mul_nonneg (mul_nonneg hp hq) (sq_nonneg (p-q))]

theorem frame_trace (h : a ≤ 2*(x+y)) (hx : x ≤ 4*e) (hy : y ≤ 4*r)
    (hp : p ≤ a) : p ≤ 8*e+8*r := by linarith

theorem mixed_loss (hp : 0 ≤ p) (ha : a ≤ x+p)
    (hv : p^2 ≤ 1-v) : v ≤ 1-(max 0 (a-x))^2 := by
  have hm : max 0 (a-x) ≤ p := max_le hp (by linarith)
  have h0 : 0 ≤ max 0 (a-x) := le_max_left _ _
  nlinarith [pow_le_pow_left₀ h0 hm 2]

theorem mixed_power (h : x= a^2) : (a^3)^2=x^3 := by rw [h]; ring

theorem gram_filter (h : x ≤ y) : x-2*b+a ≤ y-2*b+a := by linarith

theorem entry_filter (hx : 0 ≤ x) (hy : x ≤ y) : x^2 ≤ x*y := by
  nlinarith [mul_le_mul_of_nonneg_left hy hx]

#print axioms overlap_gap
#print axioms purity_cost
#print axioms gram_filter
#print axioms entry_filter
#print axioms mixed_loss
#print axioms mixed_power
#print axioms real_pair
#print axioms real_bound
#print axioms two_masks
#print axioms signed_cost
#print axioms positive_root
#print axioms frame_trace
#print axioms fourth_tail
#print axioms four_ratios
#print axioms four_tails
#print axioms edge_chain
#print axioms edge_threshold
#print axioms translated_variance
#print axioms crossing_mass
#print axioms coeff_low
#print axioms coeff_high
#print axioms block_root
#print axioms block_large
#print axioms ratio_eliminate
#print axioms barrier_side
#print axioms barrier_top
#print axioms barrier_disk
#print axioms interior_decay
#print axioms rearrange_widths
#print axioms polar_overlap
#print axioms polar_defect
#print axioms polar_control
#print axioms polar_skew
#print axioms variance_sum
#print axioms vanishing_term
#print axioms separated_mirrors
#print axioms tie_second
#print axioms tie_real
#print axioms tie_imaginary
#print axioms reject_leading
#print axioms positive_leading
#print axioms balanced_polarization
#print axioms signed_square
#print axioms signed_tensor
#print axioms rank_group
#print axioms cross_product
#print axioms orient_half
#print axioms normalize_sum
#print axioms double_band
#print axioms pair_orthogonal
#print axioms fiber_purity
#print axioms best_sign
#print axioms outside_mass
#print axioms third_cost
#print axioms heat_trace
#print axioms anti_diag
#print axioms anti_schwarz
#print axioms center_pair_odd
#print axioms joint_count
#print axioms cubic_obstruction
#print axioms cubic_root
#print axioms four_loops

end FiberCut248
