import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite algebra and event estimates. Conditional kernels and physical limits are in README. -/
noncomputable section
namespace Braid250

open Real
variable {a b c d e f g h i j k m n p q r s t u v w x y z : ℝ}

theorem room (hh : 0 < h) (hs : m*h ≤ 2-h) (ht : 2-2*h < m*h)
    (hg : 2*h < g) :
    0 < (2-m*h)/2 ∧ (2-m*h)/2+h < g := by
  constructor <;> linarith

theorem six_order (ht : 0 < t) (hl : t < u) (hu : 2*u=2-h) :
    t-u < 0 ∧ t+h < 2+t-u ∧ u+h < 2+t-u ∧ 2+t-u < 2 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

theorem swap_sign (hx : x=y) (hy : y ≠ 0) : x ≠ -y := by
  intro he
  apply hy
  linarith

theorem cancel_cross :
    (x+a+c)+(y+b+d)-(z+a+d)-(w+b+c)=x+y-z-w := by ring

theorem four_tail (hx : x ≤ v) (hy : y ≤ v) (hz : -v ≤ z) (hw : -v ≤ w) :
    x+y-z-w ≤ 4*v := by linarith

theorem sum_tail {ι : Type*} (A : Finset ι) (f : ι → ℝ)
    (hf : ∀ j ∈ A, f j ≤ 4*v) : ∑ j ∈ A, f j ≤ 4*A.card*v := by
  calc
    _ ≤ ∑ _j ∈ A, 4*v := Finset.sum_le_sum hf
    _ = _ := by rw [Finset.sum_const, nsmul_eq_mul]; ring

theorem swap_event (ha : d-e ≤ p) (hb : p ≤ q + u) (hc : q ≤ x*e)
    (hd : u ≤ 2*f) : d-(1+x)*e ≤ 2*f := by linarith

/- Finite entropy estimate by an unrestricted real test function. -/
theorem variational_term (hp : 0 < p) (hq : 0 < q) :
    p*t ≤ p*log (p/q)+q*exp t-p := by
  have he := log_le_sub_one_of_pos (div_pos (mul_pos hq (exp_pos t)) hp)
  rw [log_div (mul_pos hq (exp_pos t)).ne' hp.ne',
      log_mul hq.ne' (exp_pos t).ne', log_exp] at he
  have hh := mul_le_mul_of_nonneg_left he hp.le
  have hq' : p*(q*exp t/p) = q*exp t := mul_div_cancel₀ _ hp.ne'
  rw [log_div hp.ne' hq.ne']
  linarith

theorem entropy_test {ι : Type*} (A : Finset ι) (P Q F : ι → ℝ)
    (hp : ∀ j ∈ A, 0 < P j) (hq : ∀ j ∈ A, 0 < Q j)
    (hp1 : ∑ j ∈ A, P j = 1) (ht : ∑ j ∈ A, Q j*exp (F j) ≤ 2) :
    ∑ j ∈ A, P j*F j ≤ (∑ j ∈ A, P j*log (P j/Q j))+log 2 := by
  have he : ∀ j ∈ A,
      P j*F j-P j*log 2 ≤ P j*log (P j/Q j)+Q j*exp (F j)*(1/2)-P j := by
    intro j hj
    have hi := variational_term (t := F j-log 2) (hp j hj) (hq j hj)
    rw [exp_sub, exp_log (by norm_num : (0:ℝ) < 2)] at hi
    linarith
  have hs := Finset.sum_le_sum he
  simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib,
             ← Finset.sum_mul, hp1] at hs
  linarith

theorem event_mass (ha : 0 ≤ a) (hb : a+b=1) (hc : a*exp t ≤ 1) :
    a*exp t+b ≤ 2 := by linarith

theorem entropy_budget (ha : d-e ≤ p) (ht : 0 ≤ t) (hb : p*t ≤ 2*j+log 2) :
    (d-e)*t-log 2 ≤ 2*j := by
  linarith [mul_le_mul_of_nonneg_right ha ht]

theorem center_convex (hc : 2*u ≤ x+y) : h+b-x-y ≤ h+b-2*u := by linarith

/- All variables in these identities are log kernels. -/
theorem six_splice (kh ab az xb lh lz xh ah : ℝ) :
    (kh+lh-lz-xh)-(kh+ab-az-xb)
     = (az+lh-lz-ah)-(xh+ab-ah-xb) := by ring

theorem q_transport (ha : a ≤ i) (hb : -b ≤ w) : a-b ≤ i+w := by linarith

theorem forward_tail (hi : z-x=a-b) (ha : -w ≤ a) (hb : b ≤ w)
    (hz : z ≤ w) : x ≤ 3*w := by linarith

theorem reverse_tail (hi : z-x=a-b) (ha : a ≤ w) (hb : -w ≤ b)
    (hx : x < -v) : a-b ≤ 2*w ∧ z < -(v-2*w) := by
  constructor <;> linarith

theorem lift_event (ha : x ≤ y+z) (hb : z ≤ exp a * p) (hc : p ≤ exp (-b)) :
    x ≤ y+exp (a-b) := by
  rw [sub_eq_add_neg, exp_add]
  linarith [mul_le_mul_of_nonneg_left hc (exp_pos a).le]

theorem tail_budget (ha : f ≤ 2*x+a+b) (hb : g ≤ x+y+2*a+d) (hc : b ≤ a) :
    f+g ≤ 3*x+y+4*a+d := by linarith

theorem entropy_first (he : x*v ≤ i+q) (hv : 0 < v) :
    x ≤ (i+q)/v := (le_div_iff₀ hv).mpr he

theorem entropy_second (hw : 0 < w+q) (hp : 0 < p) (hb : p*v ≤ w+q)
    (hv : w+q < v) (hd : 0 ≤ d) (he : d*log (1/p) ≤ j+q) :
    d ≤ (j+q)/log (v/(w+q)) := by
  have hl : 1 < v/(w+q) := (one_lt_div hw).mpr hv
  have hv' : 0 < v/(w+q) := by linarith
  have ht : v/(w+q) ≤ 1/p := (div_le_div_iff₀ hw hp).mpr (by linarith)
  exact (le_div_iff₀ (log_pos hl)).mpr
    ((mul_le_mul_of_nonneg_left (log_le_log hv' ht) hd).trans he)

theorem complete_budget (hw : 0 < w) :
    3*m*w+3*(m-1)*w < 6*m*w := by linarith

theorem collision_bound {ι : Type*} (A : Finset ι) (P : ι → ℝ)
    (hp : ∀ j ∈ A, 0 ≤ P j) (hupper : ∀ j ∈ A, P j ≤ a)
    (hs : ∑ j ∈ A, P j=1) : 1-a ≤ 1-∑ j ∈ A, (P j)^2 := by
  have hu : ∑ j ∈ A, (P j)^2 ≤ ∑ j ∈ A, P j*a := by
    apply Finset.sum_le_sum
    intro j hj
    rw [sq]
    exact mul_le_mul_of_nonneg_left (hupper j hj) (hp j hj)
  rw [← Finset.sum_mul, hs] at hu
  linarith

theorem deletion (hη : 0 < t) (ha : z ≤ d+c+q) (hq : q*t ≤ e+d) :
    e+z ≤ (1+t⁻¹)*(e+d)+c := by
  have h : q ≤ (e+d)/t := (le_div_iff₀ hη).mpr hq
  rw [div_eq_mul_inv] at h
  linarith

theorem expand_deletion (hx : x ≤ a*y+c) (hy : y ≤ p*e+d) (ha : 0 ≤ a) :
    x ≤ (a*p)*e+(c+a*d) := by linarith [mul_le_mul_of_nonneg_left hy ha]

theorem hash_half : 1-(p+(1-p)/2)=(1-p)/2 := by ring

theorem tensor_threshold (hx : 0 ≤ x) (hy : y ≤ 1) (hz : 1-d < x*y) :
    1-d < x := by linarith [mul_le_mul_of_nonneg_left hy hx]

theorem nearest_residue (x y : ℤ) (hx : -2 ≤ x) (hx' : x ≤ 2)
    (hy : -2 ≤ y) (hy' : y ≤ 2) (he : x%5=y%5) : x=y := by omega

theorem rare_exponent : (2:ℤ)*7-10-20+20=4 ∧ (2:ℤ)*5-10-20+20=0 := by norm_num

end Braid250

#print axioms Braid250.room
#print axioms Braid250.six_order
#print axioms Braid250.swap_sign
#print axioms Braid250.cancel_cross
#print axioms Braid250.four_tail
#print axioms Braid250.sum_tail
#print axioms Braid250.swap_event
#print axioms Braid250.variational_term
#print axioms Braid250.entropy_test
#print axioms Braid250.event_mass
#print axioms Braid250.entropy_budget
#print axioms Braid250.center_convex
#print axioms Braid250.six_splice
#print axioms Braid250.q_transport
#print axioms Braid250.forward_tail
#print axioms Braid250.reverse_tail
#print axioms Braid250.lift_event
#print axioms Braid250.tail_budget
#print axioms Braid250.entropy_first
#print axioms Braid250.entropy_second
#print axioms Braid250.complete_budget
#print axioms Braid250.collision_bound
#print axioms Braid250.deletion
#print axioms Braid250.expand_deletion
#print axioms Braid250.hash_half
#print axioms Braid250.tensor_threshold
#print axioms Braid250.nearest_residue
#print axioms Braid250.rare_exponent
