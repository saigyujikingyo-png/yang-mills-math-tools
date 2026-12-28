import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- The statements concern finite scalar bounds and sums. The text treats the
   path integrals, continuation of complete spectral clusters and physical limits. -/
noncomputable section
namespace ArcWall256

variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}

/- Changing the closing arc for the cost of a marked insertion. -/

theorem pair_pointwise (x y : ℝ) : 2*x*y ≤ x^2 + y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem net_screen_low (h : |x-y| ≤ 3*g/8) (hg : 0 ≤ g) (hx : 2*g ≤ x) :
    g ≤ y := by linarith [(abs_le.mp h).2]

theorem net_screen_high (h : |x-y| ≤ 3*g/8) (hg : 0 ≤ g) (hy : g ≤ y) :
    g/2 ≤ x := by linarith [(abs_le.mp h).1]

theorem local_cost (ha : 0 < a) (hg : 0 < g) (hs : 0 < s)
    (hm : (a/s)*(g/2)*m ≤ x) : m ≤ 2*x*s/(a*g) := by
  apply (le_div_iff₀ (by positivity : 0 < a*g)).mpr
  field_simp at hm
  nlinarith

theorem double_cost (ha : 0 < a) (hg : 0 < g) (hz : 0 < z) :
    (a^2/z)*(2*m*s/(a*g))^2 = 4*s^2*m^2/(z*g^2) := by
  field_simp
  ring

theorem loss_transfer (h1 : x ≤ c*y+e) (h2 : y ≤ 2*f*g)
    (hc : 0 ≤ c) : x ≤ 2*c*f*g+e := by
  nlinarith [mul_le_mul_of_nonneg_left h2 hc]

/- The local angular barrier and the extraction of a rare column. -/

theorem barrier_edge (hy : 0 ≤ y) (hu : y ≤ 1)
    (h : x^2 = 1 ∨ y = 1) : 1 ≤ x^2-y^2+2*y := by
  rcases h with h | h
  · nlinarith
  · nlinarith [sq_nonneg x]

theorem compare_inverse (hy : 0 < y) (hu : |x| ≤ r*y) :
    |x/y| ≤ r := by
  rw [abs_div, abs_of_pos hy]
  exact (div_le_iff₀ hy).mpr hu

theorem affine_ratio (h : (a+b*y)-q ≤ r*((a+b*x)-p)) :
    (a+b*y)-r*(a+b*x)+r*p ≤ q := by linarith

theorem cancel_slope (hx : 0 < x) (hy : 0 < y)
    (h : (a+b*y)-q ≤ (y/x)*((a+b*x)-p)) : (p-a)/x ≤ (q-a)/y := by
  field_simp at h ⊢
  nlinarith

theorem tangent_lower (ha : 0 < 4-a) (hy : 0 < y-a)
    (h : (0-p)/(4-a) ≤ (q-p)/(y-a)) :
    (y-4)*(-p/(4-a)) ≤ q := by
  field_simp at h ⊢
  nlinarith

theorem leading_equality (hl : u ≤ x) (hu : x ≤ y) (h : y ≤ u) :
    x = y := by linarith

theorem local_power (h : 1/2 ≤ x) (hy : 0 ≤ y) (hu : x*y ≤ e) :
    y ≤ 2*e := by nlinarith

theorem marked_trace (h : |a-b| ≤ e) (hb : b ≤ f) (hg : y/2 ≤ a) :
    y ≤ 2*(f+e) := by linarith [(abs_le.mp h).2]

theorem sum_marked_trace {ι : Type*} (S : Finset ι) (v c : ι → ℝ)
    (hv : ∀ i ∈ S, 0 ≤ v i) (hc : ∀ i ∈ S, 1/2 ≤ c i) :
    (∑ i ∈ S, v i) ≤ 2 * ∑ i ∈ S, c i*v i := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum fun i hi => by nlinarith [hv i hi, hc i hi]

theorem common_kernel {ι : Type*} (S : Finset ι) (v : ι → ℝ)
    (h : (∑ i ∈ S, v i ^ 2) = 0) (i : ι) (hi : i ∈ S) : v i = 0 := by
  have hu := Finset.single_le_sum (f := fun j => v j ^ 2)
    (fun j _ => sq_nonneg (v j)) hi
  nlinarith

theorem merged_count (h₁ : a+b ≤ n) (h₂ : c+d ≤ m) :
    (a+c)+(b+d) ≤ n+m := by linarith

theorem reach_budget (h₁ : p ≤ x) (h₂ : q ≤ y)
    (h₃ : x+y ≤ m+n) : p+q ≤ m+n := by linarith

theorem witness_union (h₁ : x ≤ a) (h₂ : y ≤ b)
    (h₃ : a+b ≤ x+y) : x=a ∧ y=b := by
  exact ⟨by linarith, by linarith⟩

theorem excitation_budget {ι : Type*} (S : Finset ι) (k a : ι → ℝ)
    (hk : ∀ i ∈ S, 0 ≤ k i) (ha : ∀ i ∈ S, b ≤ a i)
    (hb : 0 ≤ b) (hu : r ≤ ∑ i ∈ S, k i) :
    r*b ≤ ∑ i ∈ S, k i*a i := by
  refine (mul_le_mul_of_nonneg_right hu hb).trans ?_
  rw [Finset.sum_mul]
  exact Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (ha i hi) (hk i hi)

theorem repeated_type (hb : 0 ≤ b) (hr : 1 ≤ r) (hh : b*r ≤ h) : b ≤ h := by
  nlinarith

theorem odd_count (h : 2*n ≤ k) (hk : k < 2) (ht : 1 ≤ n ∨ n = 0) :
    n = 0 := by rcases ht with ht | ht <;> linarith

/- A quadratic formulation of the mirror Gram estimate. -/

theorem gram_quad (hp : 0 < p) (h : ∀ t : ℝ, 0 ≤ x-2*t*y+t^2*p) :
    y^2 ≤ p*x := by
  have hu := h (y/p)
  field_simp at hu
  nlinarith

theorem gram_finite {ι : Type*} (S : Finset ι) (f h : ι → ℝ)
    (hp : 0 < ∑ i ∈ S, h i ^ 2) :
    (∑ i ∈ S, f i * h i)^2 ≤ (∑ i ∈ S, h i^2) * (∑ i ∈ S, f i^2) := by
  apply gram_quad hp
  intro t
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  refine Finset.sum_nonneg ?_
  intro i _
  nlinarith [sq_nonneg (f i - t * h i)]

theorem gram_threshold (hc : 0 < c) (hp : p^2 ≤ (1-w)*c) :
    w ≤ 1-p^2/c := by
  have h : p^2/c ≤ 1-w := (div_le_iff₀ hc).mpr hp
  linarith

theorem pair_improvement (hp : p^2 ≤ (1-w)*c)
    (hk : 0 ≤ 1-w) (hc : c ≤ p) (hu : 0 < p) : p ≤ 1-w := by
  nlinarith [mul_le_mul_of_nonneg_left hc hk]

theorem mirror_failure (hpos : 0 ≤ c) (hc : p^2 ≤ (1-w)*c)
    (hw : 0 ≤ 1-w) : w ≤ 1-2*p+c := by
  by_cases ht : 1-w = 0
  · have he : p = 0 := by nlinarith
    linarith
  · have hh : 0 < 1-w := lt_of_le_of_ne hw (Ne.symm ht)
    apply le_of_mul_le_mul_left _ hh
    nlinarith [sq_nonneg (1-w-p)]

theorem residual_exact (p q c w : ℝ) (hw : 0 ≤ 1-w) (hc : 0 ≤ c) :
    1-2*p+q-(w+(q-c)+(Real.sqrt c-Real.sqrt (1-w))^2) =
      2*(Real.sqrt c * Real.sqrt (1-w)-p) := by
  nlinarith [Real.sq_sqrt hc, Real.sq_sqrt hw]

theorem residual_bound (hc : 0 ≤ c) (hw : 0 ≤ 1-w)
    (h : p^2 ≤ (1-w)*c) :
    w+(q-c)+(Real.sqrt c-Real.sqrt (1-w))^2 ≤ 1-2*p+q := by
  have ha : p ≤ Real.sqrt c * Real.sqrt (1-w) := by
    have hb : 0 ≤ Real.sqrt c * Real.sqrt (1-w) := by positivity
    have ht : (Real.sqrt c * Real.sqrt (1-w))^2 = (1-w)*c := by
      rw [mul_pow, Real.sq_sqrt hc, Real.sq_sqrt hw]
      ring
    nlinarith
  linarith [residual_exact p q c w hw hc]

theorem mirror_spread (u v : ℝ) :
    (u^2+v^2)/2-u*v = (u-v)^2/2 := by ring

theorem cut_moment (hr : 0 ≤ r) (h : t ≤ r) (ht : 0 < t) :
    r ≤ r^2/t := (le_div_iff₀ ht).mpr (by nlinarith)

theorem mirrored_mass (h : a+b ≤ 1+c) (ha : x ≤ a) (hb : y ≤ b) :
    x+y-1 ≤ c := by linarith

theorem rank_pay (hp : p^2 ≤ (1-w)*c)
    (h : w = 1) : p = 0 := by
  subst w
  nlinarith

/- Ranks from ordinary moments, and tests using different closing lengths. -/

theorem power_pair (a b c : ℝ) :
    (a+c)^2 - (a^2 + 2*b^2 + c^2) = 2*(a*c-b^2) := by ring

theorem block_rank (h : t ≤ min k l + min (d-k) (e-l)) :
    k ≤ l+d-t ∧ l ≤ k+e-t := by
  constructor
  · linarith [min_le_right k l, min_le_left (d-k) (e-l)]
  · linarith [min_le_left k l, min_le_right (d-k) (e-l)]

theorem two_edges (h : k ≤ l+d-s) (g : l ≤ m+e-t) :
    k ≤ m+(d-s)+(e-t) := by linarith

theorem full_block (hk : 0 ≤ k) (hd : k ≤ d)
    (h : d^2 ≤ k^2 + (d-k)^2) : k = 0 ∨ k = d := by
  have hz : k*(d-k) = 0 := by
    have hnn := mul_nonneg hk (sub_nonneg.mpr hd)
    nlinarith
  rcases mul_eq_zero.mp hz with hzero | hzero
  · exact Or.inl hzero
  · right
    linarith

theorem proper_partition (hk : 1 ≤ k) (hl : 1 ≤ l) :
    k^2+l^2 ≤ (k+l-1)^2 + 1 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hk) (sub_nonneg.mpr hl)]

theorem cell_sum {ι : Type*} (S : Finset ι) (d e : ι → ℝ)
    (hd : ∀ i ∈ S, 0 ≤ d i) (he : ∀ i ∈ S, 0 ≤ e i) :
    (∑ i ∈ S, d i*e i) ≤ (∑ i ∈ S, d i)*(∑ i ∈ S, e i) := by
  rw [Finset.sum_mul]
  apply Finset.sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_left (Finset.single_le_sum he hi) (hd i hi)

theorem equal_orthogonal {ι : Type*} (S : Finset ι) (u v : ι → ℝ)
    (he : u = v) (hz : ∑ i ∈ S, u i * v i = 0) (i : ι) (hi : i ∈ S) :
    u i = 0 := by
  subst v
  apply common_kernel S u _ i hi
  simpa only [sq] using hz

theorem odd_excitation {ι κ : Type*} (S : Finset ι) (T : Finset κ)
    (f : ι → κ → ℝ) (a : ι → ℝ) (b : κ → ℝ)
    (hr : ∀ i ∈ S, a i ≤ ∑ j ∈ T, f i j)
    (hc : ∀ j ∈ T, ∑ i ∈ S, f i j ≤ 2*b j) :
    (∑ i ∈ S, a i) ≤ 2 * ∑ j ∈ T, b j := by
  refine (Finset.sum_le_sum hr).trans ?_
  rw [Finset.sum_comm, Finset.mul_sum]
  exact Finset.sum_le_sum hc

theorem occupied_rows {ι : Type*} (S : Finset ι) (r : ι → ℝ)
    (hr : ∀ i ∈ S, 1 ≤ r i) (hu : ∑ i ∈ S, r i ≤ d) :
    ((S.card : ℕ) : ℝ) ≤ d := by
  have h := (Finset.sum_le_sum hr).trans hu
  simpa using h

theorem closure_matrix {ι : Type*} (S : Finset ι) (z v : ι → ℝ) :
    (∑ i ∈ S, z i * v i)^2 =
      ∑ i ∈ S, ∑ j ∈ S, z i*z j*(v i*v j) := by
  rw [pow_two, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j _
  ring

theorem closure_gain {ι : Type*} (S : Finset ι) (k h d z : ι → ℝ)
    (hk : ∀ i ∈ S, k i ≤ h i) :
    (∑ i ∈ S, (d i-h i)*(z i)^2) ≤ ∑ i ∈ S, (d i-k i)*(z i)^2 := by
  apply Finset.sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_right (sub_le_sub_left (hk i hi) _) (sq_nonneg _)

theorem cancel_root (v a b : ℝ) :
    (a*(v*b)-b*(v*a))^2 = 0 := by ring

/- Two exact finite traps, with no identification as lattice models. -/

theorem six_cycle (d : ℝ) (hd : 0 < d) :
    (2*d*(1-3/5)+d/10 < 2*d*(3/5)) ∧
    (2*d*(3/5) - (2*d*(1-3/5)+d/10) = 3*d/10) := by
  constructor <;> linarith

theorem cycle_positive :
    let d : ℝ := (3/5)^4
    d + d/10/6 < (1-d)/6 := by norm_num

theorem spike (hn : 0 < n) : n*(1/n) = 1 ∧ n^2*(1/n) = n := by
  constructor <;> field_simp

end ArcWall256

#print axioms ArcWall256.pair_pointwise
#print axioms ArcWall256.net_screen_low
#print axioms ArcWall256.net_screen_high
#print axioms ArcWall256.local_cost
#print axioms ArcWall256.double_cost
#print axioms ArcWall256.loss_transfer
#print axioms ArcWall256.barrier_edge
#print axioms ArcWall256.compare_inverse
#print axioms ArcWall256.affine_ratio
#print axioms ArcWall256.cancel_slope
#print axioms ArcWall256.tangent_lower
#print axioms ArcWall256.leading_equality
#print axioms ArcWall256.local_power
#print axioms ArcWall256.marked_trace
#print axioms ArcWall256.sum_marked_trace
#print axioms ArcWall256.common_kernel
#print axioms ArcWall256.merged_count
#print axioms ArcWall256.reach_budget
#print axioms ArcWall256.witness_union
#print axioms ArcWall256.excitation_budget
#print axioms ArcWall256.repeated_type
#print axioms ArcWall256.odd_count
#print axioms ArcWall256.gram_quad
#print axioms ArcWall256.gram_finite
#print axioms ArcWall256.gram_threshold
#print axioms ArcWall256.pair_improvement
#print axioms ArcWall256.mirror_failure
#print axioms ArcWall256.residual_exact
#print axioms ArcWall256.residual_bound
#print axioms ArcWall256.mirror_spread
#print axioms ArcWall256.cut_moment
#print axioms ArcWall256.mirrored_mass
#print axioms ArcWall256.rank_pay
#print axioms ArcWall256.power_pair
#print axioms ArcWall256.block_rank
#print axioms ArcWall256.two_edges
#print axioms ArcWall256.full_block
#print axioms ArcWall256.proper_partition
#print axioms ArcWall256.cell_sum
#print axioms ArcWall256.equal_orthogonal
#print axioms ArcWall256.odd_excitation
#print axioms ArcWall256.occupied_rows
#print axioms ArcWall256.closure_matrix
#print axioms ArcWall256.closure_gain
#print axioms ArcWall256.cancel_root
#print axioms ArcWall256.six_cycle
#print axioms ArcWall256.cycle_positive
#print axioms ArcWall256.spike
