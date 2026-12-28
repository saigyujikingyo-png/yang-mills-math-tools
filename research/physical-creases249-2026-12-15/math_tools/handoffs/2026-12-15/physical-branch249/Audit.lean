import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Analysis.MeanInequalities
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite inequalities and algebra in BR. The proofs for kernels and limits are in README. -/
noncomputable section
namespace Branch249

variable {a b c d e g h m n p q r t u v w x y z : ℝ}

/- A pair of positive grid points suffices for BR4. -/
theorem grid_step (hv : 0 < v) (hp : 0 ≤ a+v*d+m*v^2/2)
    (hm : 0 ≤ a-v*d+m*v^2/2) : |d| ≤ a/v+v*m/2 := by
  have he : v*(a/v)=a := mul_div_cancel₀ a hv.ne'
  apply abs_le.mpr
  constructor
  · apply (mul_le_mul_iff_right₀ hv).mp
    linarith
  apply (mul_le_mul_iff_right₀ hv).mp
  linarith

theorem round_step (hv : 0 < v) (hu : u ≤ v) (hz : v ≤ u+e)
    (hr : 0 ≤ r) (hm : m ≤ r) (ha : a=u^2*r) (hu0 : 0 ≤ u)
    (hd : |d| ≤ a/v+v*m/2) : |d| ≤ 3*(u*r)/2+e*r/2 := by
  have h₁ : a/v ≤ u*r := by
    rw [div_le_iff₀ hv, ha]
    nlinarith [mul_le_mul_of_nonneg_right hu (mul_nonneg hu0 hr)]
  have h₂ : v*m ≤ (u+e)*r :=
    (mul_le_mul_of_nonneg_left hm hv.le).trans (mul_le_mul_of_nonneg_right hz hr)
  linarith

theorem round_square (ha : a=u^2*r) : (u*r)^2 = a*r := by rw [ha]; ring

theorem round_zero (hv : 0 < v) (hd : |d| ≤ (0:ℝ)/v+v*m/2)
    (hm : m ≤ r) : |d| ≤ v*r/2 := by
  rw [zero_div, zero_add] at hd
  linarith [mul_le_mul_of_nonneg_left hm hv.le]

theorem mesh_cover (h : x ≤ a+x/2) : x ≤ 2*a := by linarith

theorem kernel_cost (h : m ≤ b*(2*(x+y))+z) :
    c*a+m ≤ c*a+2*b*x+(2*b*y+z) := by linarith

theorem weighted_cauchy {ι : Type*} (s : Finset ι) (f g : ι → ℝ)
    (hf : ∑ i ∈ s, (f i)^2 ≤ a) (hg : ∑ i ∈ s, (g i)^2 ≤ b) :
    (∑ i ∈ s, f i * g i)^2 ≤ a*b := by
  have h₁ : 0 ≤ ∑ i ∈ s, (f i)^2 := Finset.sum_nonneg (fun _ _ => sq_nonneg _)
  have h₂ : 0 ≤ ∑ i ∈ s, (g i)^2 := Finset.sum_nonneg (fun _ _ => sq_nonneg _)
  exact (Finset.sum_mul_sq_le_sq_mul_sq s f g).trans
    (mul_le_mul hf hg h₂ (h₁.trans hf))

theorem barrier_nonneg (ht : 0 ≤ t) (hs : t ≤ 1) : 0 ≤ x^2-t^2+2*t := by
  nlinarith [sq_nonneg x]

theorem barrier_side (hx : x^2=1) (ht : 0 ≤ t) (hs : t ≤ 1) :
    1 ≤ x^2-t^2+2*t := by nlinarith

theorem barrier_top : 1 ≤ x^2-1^2+2*1 := by nlinarith [sq_nonneg x]

theorem barrier_inner (ht : t ≤ e) (hx : x^2 ≤ e^2) :
    x^2-t^2+2*t ≤ e^2+2*e := by nlinarith [sq_nonneg t]

/- First three no-constant-term polynomials in BR11, t=y². -/
theorem inverse_one : 1-y*(y^2)=(1-y)*(1+y+y^2) := by ring
theorem inverse_two : 1-y*(y^2)*(1+(3/2)*(1-y^2))=
    (1-y)^2*(2+4*y+6*y^2+3*y^3)/2 := by ring
theorem inverse_three : 1-y*(y^2)*(1+(3/2)*(1-y^2)+(15/8)*(1-y^2)^2)=
    (1-y)^3*(8+24*y+48*y^2+45*y^3+15*y^4)/8 := by ring

/- The projections need not commute with one another before the limit. -/
theorem almost_projector {R : Type*} [Ring R] (M : R) :
    M-M^2=M*(1-M) := by noncomm_ring

theorem almost_central {R : Type*} [Ring R] (M G : R) :
    M*G-G*M=M*G*(1-M)-(1-M)*G*M := by noncomm_ring

theorem cross_entry (hgap : g ≤ |a-b|) :
    g*|x| ≤ |a*x-x*b| := by
  rw [show a*x-x*b=(a-b)*x by ring, abs_mul]
  exact mul_le_mul_of_nonneg_right hgap (abs_nonneg _)

theorem root_zero (hx : x ≤ 1/2) : |x| ≤ 2*|x^2-x| := by
  rw [show x^2-x=x*(x-1) by ring, abs_mul]
  have hi : 1/2 ≤ |x-1| := by linarith [neg_le_abs (x-1)]
  nlinarith [mul_le_mul_of_nonneg_left hi (abs_nonneg x)]

theorem root_one (hx : 1/2 ≤ x) : |x-1| ≤ 2*|x^2-x| := by
  rw [show x^2-x=x*(x-1) by ring, abs_mul]
  have hi : 1/2 ≤ |x| := by linarith [le_abs_self x]
  nlinarith [mul_le_mul_of_nonneg_right hi (abs_nonneg (x-1))]

theorem block_exclusion (hc : |x-(a-b)| < |a-b|) : x ≠ 0 := by
  intro he
  rw [he,zero_sub,abs_neg] at hc
  exact (lt_irrefl _) hc

/- BR1, BR16–18. -/
theorem parity_budget (k p m : ℕ) (hp : k ≤ p) (hm : k ≤ m) :
    2*k ≤ 2*min p m ∧ 2*min p m ≤ 2*((p+m)/2) ∧ 2*((p+m)/2) ≤ p+m := by
  omega

theorem sum_budget {ι : Type*} (s : Finset ι) (pairs dim : ι → ℕ)
    (hc : ∀ i ∈ s, 2*pairs i ≤ dim i) :
    2*(∑ i ∈ s, pairs i) ≤ 2*(∑ i ∈ s, dim i/2) ∧
    2*(∑ i ∈ s, dim i/2) ≤ ∑ i ∈ s, dim i := by
  rw [Finset.mul_sum, Finset.mul_sum]
  constructor
  · apply Finset.sum_le_sum
    intro i hi
    have := hc i hi
    omega
  apply Finset.sum_le_sum
  intro i _
  omega

theorem retain_leaders (v r h m : ℕ) (hv : v+h ≤ r) (hl : m ≤ h) :
    v ≤ r-m := by omega

theorem near_full (p r m : ℕ) (hv : 2*p ≤ r-m) (hs : r ≤ m+1) :
    p=0 := by omega

theorem reward_bound (hr : 0 < r) (hn : 2*p ≤ r-m)
    (hw : x ≤ y+p/r) : x ≤ y+(r-m)/(2*r) := by
  have ht : p/r ≤ (r-m)/(2*r) := by
    rw [div_le_div_iff₀ hr (by positivity : 0 < 2*r)]
    nlinarith [mul_le_mul_of_nonneg_right hn hr.le]
  linarith

/- Contrasts in §5. -/
theorem two_roots : 1+4*v^2-4*v=(2*v-1)^2 := by ring
theorem odd_weight (hv : 0 < b) (ha : 0 < a) :
    -(2*b)/(a+2*b) < 0 :=
  div_neg_of_neg_of_pos (by linarith) (by linarith)

theorem missing_jet : ((2*v-1)^2/2)^2=(v-1/2)^4*4 := by ring

#print axioms grid_step
#print axioms round_step
#print axioms round_square
#print axioms round_zero
#print axioms mesh_cover
#print axioms kernel_cost
#print axioms weighted_cauchy
#print axioms barrier_nonneg
#print axioms barrier_side
#print axioms barrier_top
#print axioms barrier_inner
#print axioms inverse_one
#print axioms inverse_two
#print axioms inverse_three
#print axioms almost_projector
#print axioms almost_central
#print axioms cross_entry
#print axioms root_zero
#print axioms root_one
#print axioms block_exclusion
#print axioms parity_budget
#print axioms sum_budget
#print axioms retain_leaders
#print axioms near_full
#print axioms reward_bound
#print axioms two_roots
#print axioms odd_weight
#print axioms missing_jet

end Branch249
