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
namespace Readout210

theorem disjoint_drop (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (h : a+b ≤ 1) :
    a*b*(a+b) ≤ a*b := by
  nlinarith [mul_nonneg ha hb, mul_le_mul_of_nonneg_left h (mul_nonneg ha hb)]

theorem dispersal (a v w : ℝ) (ha : 1/2 ≤ a) (h : v+w ≤ 1) :
    (2*a-1)^2 ≤ 2*((v-a)^2+(w-a)^2) := by
  nlinarith [sq_nonneg (v-w), mul_nonneg (show 0 ≤ 1-v-w by linarith)
    (show 0 ≤ 4*a-1-v-w by linarith)]

theorem posterior_pair (a v w : ℝ) (ha : 1/2 ≤ a) (h : v+w ≤ 1) :
    2*(a-1/2)^2 ≤ (v-a)^2+(w-a)^2 := by
  nlinarith [dispersal a v w ha h]

theorem total_variation (p : ℝ) : p-p^2 = p*(1-p) := by ring

theorem step_variance (v a : ℝ) :
    (v-a)^2 = v^2-a^2-2*a*(v-a) := by ring

theorem true_change (q v p : ℝ) :
    (q*v/p)*(1-q) = q*(1-q)*v/p := by ring

theorem posterior_stop (p c : ℝ) (h : p ≤ c) (hc : c < 1) :
    p ≤ c/(1-c)*(1-p) := by
  rw [div_mul_eq_mul_div, le_div_iff₀ (by linarith)]
  linarith

theorem stopped_constant (g v p : ℝ) (h : 2*(3/4-1/2)^2*g ≤ v)
    (hv : v ≤ p*(1-p)) (hp : 0 < p) :
    g/p ≤ 8*(1-p) := by
  rw [div_le_iff₀ hp]
  linarith

theorem exit_constant (p d : ℝ) (h : p*(1+d)=1) (hp : 0 < p) :
    (3/4)/(1-3/4)*(1-p)/p = 3*d := by
  rw [div_eq_iff (ne_of_gt hp)]
  linarith

theorem pair_weight (q r : ℝ) : (1-q)*r + (1-r)*q = r+q-2*q*r := by ring

theorem clipped_odds (d : ℝ) (hd : 0 ≤ d) :
    1-1/(1+d) = d/(1+d) := by
  field_simp
  ring

theorem half_odds (d : ℝ) (h : 0 ≤ d) :
    min 1 d ≤ 2*(d/(1+d)) := by
  rw [← mul_div_assoc, le_div_iff₀ (by positivity)]
  rcases le_total 1 d with hd | hd
  · rw [min_eq_left hd]
    linarith
  · rw [min_eq_right hd]
    nlinarith [mul_nonneg h (sub_nonneg.mpr hd)]

theorem odds_sum (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a+b)/(1+a+b) ≤ a/(1+a)+b/(1+b) := by
  field_simp
  nlinarith [mul_nonneg ha hb, mul_nonneg (sq_nonneg a) hb, mul_nonneg (sq_nonneg b) ha]

theorem reject_formula (q : ℝ) (hq : 0 < q) :
    q*(1-(1/q-1)) = 2*q-1 := by
  field_simp
  ring

theorem reject_positive (q : ℝ) (hq : 0 < q) :
    q * max (1-(1/q-1)) 0 = max (2*q-1) 0 := by
  rw [mul_max_of_nonneg _ _ hq.le, mul_zero, reject_formula q hq]

theorem one_above (v w : ℝ) (hv : 1/2 < v) (h : v+w ≤ 1) :
    w < 1/2 := by linarith

theorem high_atom (v q m : ℝ) (hm : m ≤ q*v+(1-q)*(1-v)) :
    2*m-1 ≤ (2*q-1)*(2*v-1) := by linarith

theorem other_atom (v q w : ℝ) (hq : 0 ≤ q) (h : v+w ≤ 1) :
    q*w ≤ q*(1-v) := by nlinarith

theorem max_product (v q m : ℝ) (hv : 1/2 < v)
    (hm : m ≤ q*v+(1-q)*(1-v)) :
    max (2*m-1) 0 ≤ max (2*q-1) 0 * max (2*v-1) 0 := by
  have h : 0 ≤ 2*v-1 := by linarith
  rw [max_eq_left h]
  refine max_le ?_ (mul_nonneg (le_max_right _ _) h)
  exact le_trans (high_atom v q m hm) (mul_le_mul_of_nonneg_right (le_max_left _ _) h)

theorem jensen_two (p a b : ℝ) (hp : 0 ≤ p) (hu : p ≤ 1) :
    max (2*(p*a+(1-p)*b)-1) 0 ≤ p * max (2*a-1) 0 + (1-p) * max (2*b-1) 0 := by
  refine max_le ?_ (add_nonneg (mul_nonneg hp (le_max_right _ _))
    (mul_nonneg (sub_nonneg.mpr hu) (le_max_right _ _)))
  nlinarith [mul_le_mul_of_nonneg_left (le_max_left (2*a-1) 0) hp,
    mul_le_mul_of_nonneg_left (le_max_left (2*b-1) 0) (sub_nonneg.mpr hu)]

theorem conditional_lift (p h s d : ℝ) (hp : 0 < p) (hd : p*(1+d)=1)
    (hh : 2*p-1 ≤ h) (hs : h ≤ p*s) : 1-s ≤ d := by
  apply le_of_mul_le_mul_left _ hp
  linarith

theorem single_exact (d : ℝ) : 1-max (1-d) 0 = min 1 d := by
  rcases le_total 1 d with hd | hd
  · rw [min_eq_left hd, max_eq_right (by linarith)]
    ring
  · rw [min_eq_right hd, max_eq_left (by linarith)]
    ring

theorem survival_difference (x y : ℝ) : 1-x*y = 1-x+x*(1-y) := by ring

theorem survival_floor (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    1-x-y ≤ (1-x)*(1-y) := by nlinarith

theorem novel_bound (c z d : ℝ) (hz : 0 < 1-z)
    (h : c*(1-z) ≤ d) : c ≤ d/(1-z) := by
  exact (le_div_iff₀ hz).mpr h

theorem prediction_budget (a b s : ℝ) (h : a ≤ b) (hs : 0 ≤ s) :
    s*a ≤ s*b := mul_le_mul_of_nonneg_left h hs

theorem direct_moment (x y a b : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (x*y)*(a*b/(x*y))=a*b := by field_simp

theorem erasure_law (c t : ℝ) (ht : 0 < t) :
    t*(c/t)=c ∧ t*(1-c/t)=t-c := by
  constructor <;> field_simp

theorem bond_invariant (x y c : ℝ) : x*y-c=y*x-c := by ring

theorem common_mass (a b z : ℝ) (ha : 0 < a) (h1 : z ≤ a) (h2 : z ≤ b) :
    z/a ≤ min 1 (b/a) := by
  refine le_min ((div_le_one ha).mpr h1) ?_
  exact div_le_div_of_nonneg_right h2 ha.le

theorem two_margins (a b c d u : ℝ)
    (h1 : u < a) (h2 : u < b) (h3 : c ≤ u/2) (h4 : d ≤ u/2) :
    u < a+b-c-d := by linarith

theorem cap_rank (a b t : ℝ) (h : t ≤ a) (g : t ≤ b) : 2*t ≤ a+b := by linarith

theorem replication_lower (x y : ℝ) : 2*x*y ≤ x^2+y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem truncation_split (a x y : ℝ) (hx : x ≤ a) (hy : 0 ≤ y) :
    min 1 x ≤ min 1 a + y := by
  have h : min 1 x ≤ min 1 a := min_le_min le_rfl hx
  linarith

theorem coarse_product (a b c d : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : a ≤ c) (hd : b ≤ d) : a*b ≤ c*d := by
  exact mul_le_mul hc hd hb (ha.trans hc)

theorem witness_weight (q v : ℝ) (h : q*v=1) (hq : 0 < q) : v=1/q := by
  rw [eq_div_iff hq.ne']
  linarith

theorem permutation_swap (a b c d : ℝ) :
    (a*b+c*d)^2-(a*b-c*d)^2=4*a*b*c*d := by ring


open Finset

theorem orbit_reject {ι : Type} [Fintype ι] (q v : ι → ℝ)
    (hq : ∀ i, 0 ≤ q i) (hv : ∀ i, 0 ≤ v i)
    (q1 : ∑ i, q i = 1) (v1 : ∑ i, v i = 1) :
    max (2*(∑ i, q i*v i)-1) 0 ≤ ∑ i, max (2*q i-1) 0 * max (2*v i-1) 0 := by
  classical
  have hn : ∀ i, 0 ≤ max (2*q i-1) 0 * max (2*v i-1) 0 :=
    fun _ => mul_nonneg (le_max_right _ _) (le_max_right _ _)
  by_cases hi : ∃ i, 1/2 < v i
  · obtain ⟨i, hi⟩ := hi
    have pi : i ∈ (univ : Finset ι) := mem_univ i
    have hqs : ∑ j ∈ univ.erase i, q j = 1-q i := by
      rw [sum_erase_eq_sub pi, q1]
    have hvs : ∑ j ∈ univ.erase i, v j = 1-v i := by
      rw [sum_erase_eq_sub pi, v1]
    have hu : ∑ j ∈ univ.erase i, q j*v j ≤ (1-q i)*(1-v i) := by
      rw [← hqs, sum_mul]
      refine sum_le_sum fun j hj => mul_le_mul_of_nonneg_left ?_ (hq j)
      rw [← hvs]
      exact single_le_sum (fun k _ => hv k) hj
    have htot : ∑ j, q j*v j ≤ q i*v i + (1-q i)*(1-v i) := by
      rw [← add_sum_erase _ _ pi]
      exact add_le_add le_rfl hu
    exact (max_product (v i) (q i) _ hi htot).trans
      (single_le_sum (fun j _ => hn j) pi)
  · have hall : ∀ i, v i ≤ 1/2 := fun i => le_of_not_gt (fun h => hi ⟨i,h⟩)
    have hb : ∑ i, q i*v i ≤ 1/2 := calc
      _ ≤ ∑ i, q i*(1/2) := sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (hall j) (hq j)
      _ = _ := by rw [← sum_mul, q1, one_mul]
    rw [max_eq_right (by linarith : 2*(∑ i, q i*v i)-1 ≤ 0)]
    exact sum_nonneg fun j _ => hn j

theorem weighted_reject {ι : Type} [Fintype ι] (q v : ι → ℝ)
    (hq : ∀ i, 0 < q i) (hv : ∀ i, 0 ≤ v i)
    (q1 : ∑ i, q i = 1) (v1 : ∑ i, v i = 1) :
    max (2*(∑ i, q i*v i)-1) 0 ≤ ∑ i, q i * max (1-(1/q i-1)) 0 * max (2*v i-1) 0 := by
  simpa only [reject_positive _ (hq _)] using orbit_reject q v (fun i => (hq i).le) hv q1 v1

theorem hinge_average {ι : Type} [Fintype ι] (q v : ι → ℝ)
    (hq : ∀ i, 0 ≤ q i) (q1 : ∑ i, q i = 1) :
    max (2*(∑ i, q i*v i)-1) 0 ≤ ∑ i, q i * max (2*v i-1) 0 := by
  refine max_le ?_ (sum_nonneg fun i _ => mul_nonneg (hq i) (le_max_right _ _))
  calc
    _ = ∑ i, q i*(2*v i-1) := by
      simp_rw [mul_sub, mul_one, mul_left_comm (q _) 2]
      rw [sum_sub_distrib, q1, ← mul_sum]
    _ ≤ _ := sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (le_max_left _ _) (hq i)

#print axioms disjoint_drop
#print axioms dispersal
#print axioms posterior_pair
#print axioms total_variation
#print axioms step_variance
#print axioms true_change
#print axioms posterior_stop
#print axioms stopped_constant
#print axioms exit_constant
#print axioms pair_weight
#print axioms clipped_odds
#print axioms half_odds
#print axioms odds_sum
#print axioms reject_formula
#print axioms reject_positive
#print axioms one_above
#print axioms high_atom
#print axioms other_atom
#print axioms max_product
#print axioms jensen_two
#print axioms conditional_lift
#print axioms single_exact
#print axioms survival_difference
#print axioms survival_floor
#print axioms novel_bound
#print axioms prediction_budget
#print axioms direct_moment
#print axioms erasure_law
#print axioms bond_invariant
#print axioms common_mass
#print axioms two_margins
#print axioms cap_rank
#print axioms replication_lower
#print axioms truncation_split
#print axioms coarse_product
#print axioms witness_weight
#print axioms permutation_swap
#print axioms orbit_reject
#print axioms weighted_reject
#print axioms hinge_average

end Readout210
