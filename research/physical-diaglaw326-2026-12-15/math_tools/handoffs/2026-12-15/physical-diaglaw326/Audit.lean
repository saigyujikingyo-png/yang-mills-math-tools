import Mathlib.Order.Interval.Finset.Nat
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.MeanInequalities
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

noncomputable section
namespace Diag326
open Real

-- Areas and phases use column coefficients before reducing the transverse shifts.
theorem diagonal_area (Y x q : ℝ) (hq : 0 < q) :
    (Y / q) * (2*q*x) / 2 = x*Y := by field_simp

theorem reverse_area (Y x q : ℝ) (hq : 0 < q) :
    (Y / q) * (q*x) = x*Y := by field_simp

theorem slope_area (t x r s : ℝ) :
    ((t+x)*(s-r)-(r+s)*(x-t))/2=t*s-x*r := by ring

theorem column_change (x m n b : ℝ) :
    b * (x-n) + (m+b*n) = b*x + m := by ring

theorem phase_restore (j q u v ω a : ℝ) :
    (u/v-a/q)*(-j*q*ω) + j*q*(u/v)*ω = j*q*ω*(a/q) := by ring

theorem coprime_swap (p q a b : ℝ) (h : a*p-b*q=1) :
    (a+q)*p-(b+p)*q=1 := by linear_combination h

theorem double_net (r c s u d : ℝ) (hl : -(d/r) < s-u) (hu : s+u < d/r)
    (hr : 0 < r) (hc : u = c) : c*r < d := by
  rw [lt_div_iff₀ hr] at hu
  rw [neg_lt,lt_div_iff₀ hr] at hl
  rw [hc] at hl hu
  linarith

theorem adjacent_grid (Y j : ℝ) (hj : 0 < j) :
    Y/j - Y/(j+1) = Y/(j*(j+1)) := by
  have hh : 0 < j+1 := by linarith
  field_simp; ring

theorem mesh_det (Y p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    Y/p - Y/q = Y*(q-p)/(p*q) := by field_simp

theorem sample_exchange (Y x j : ℝ) (hj : 0 < j) (hY : 0 < Y) :
    (Y*x)/(Y/j)=j*x := by field_simp

theorem phase_grid (Y j k : ℝ) (hY : 0 < Y) :
    k*(Y/j)/Y=k/j := by field_simp

theorem reciprocal_segment (s t u : ℝ) (ht : t < u) (hu : 0 < s) :
    s*t < s*u := mul_lt_mul_of_pos_left ht hu

theorem almost_order (d d' c : ℝ) (hc : 0 ≤ c)
    (h : d' ≤ (1+c)*d) (g : d ≤ (1+c)*d') :
    |d'-d| ≤ c*max d d' := by
  have a := mul_le_mul_of_nonneg_left (le_max_left d d') hc
  have b := mul_le_mul_of_nonneg_left (le_max_right d d') hc
  exact abs_le.mpr ⟨by linarith,by linarith⟩

theorem slack_time (t η D : ℝ) (he : 0 < η) (hD : 0 < D)
    (h : 1+η ≤ t) (hu : t ≤ D) : 1+η/2 ≤ (1-η/(4*D))*t := by
  field_simp
  nlinarith

theorem dominance_shift (t z e d : ℝ) (h : t+e ≤ z) (hd : 0 ≤ d) :
    exp (-z*d) ≤ exp (-t*d)*exp (-e*d) := by
  rw [← exp_add,exp_le_exp]
  nlinarith

theorem liminf_denom (g a b : ℝ) (hg : 1 < g) (ha : g ≤ a) (hb : a ≤ b) :
    1 ≤ (b-1)/(a-1) := by
  rw [le_div_iff₀ (by linarith : 0 < a-1)]
  linarith

theorem diff_ends (x y z a b : ℝ) (h : |x-y| ≤ a) (g : |y-z| ≤ b) :
    |x-z| ≤ a+b := (abs_sub_le _ _ _).trans (add_le_add h g)

theorem freeze_width (h c d : ℝ) (hb : 0 ≤ c) (h0 : h ≤ d) :
    c*h ≤ c*d := mul_le_mul_of_nonneg_left h0 hb

theorem kernel_balance (A B R : ℝ) (hr : 0 < R) (h : A*R=B) :
    A*Real.sqrt R+B/Real.sqrt R=2*A*Real.sqrt R := by
  have hs : 0 < Real.sqrt R := Real.sqrt_pos.2 hr
  field_simp
  nlinarith [congrArg (fun x : ℝ => A*x) (Real.sq_sqrt hr.le)]

theorem quadrature_defect (u v f g : ℝ) :
    (u-f)-(v-g) = (u-v)-(f-g) := by ring

theorem aperture_count (Y : ℝ) (hY : 0 < Y) :
    (Y^2*Y^2)/Y^16=1/Y^12 := by field_simp

theorem density_grid (p q n m : ℝ) :
    (p + n - q) / m - n / m = (p-q)/m := by ring

theorem interpolation_cost (Y K : ℝ) :
    ((K/Y)/Y)^8=(K/Y^2)^8 := by ring

theorem reciprocal_tail (Y : ℝ) (hY : 1 ≤ Y) : 1/Y^8 ≤ 1/Y := by
  have hp : 0 < Y := by linarith
  exact one_div_le_one_div_of_le hp (le_self_pow₀ hY (by decide : (8:ℕ) ≠ 0))

theorem close_masses (p n q a b : ℝ) (h : |p-q| ≤ a)
    (h' : |n-q| ≤ b) : |p-n| ≤ a+b :=
  diff_ends p q n a b h (by rwa [abs_sub_comm])

theorem integral_step (x u v d : ℝ) (hu : |x-u| ≤ d) (hv : |x-v| ≤ d) :
    |u-v| ≤ 2*d := by
  rw [two_mul]
  exact close_masses u v x d d (by rwa [abs_sub_comm]) (by rwa [abs_sub_comm])

theorem flat_density (u d t ε : ℝ) (h : |u-d| ≤ ε) (ht : 0 ≤ t) :
    |t*u-t*d| ≤ t*ε := by
  rw [←mul_sub, abs_mul, abs_of_nonneg ht]
  exact mul_le_mul_of_nonneg_left h ht

theorem joint_shifts (x y c a d : ℝ) (hx : |x| ≤ a) (hy : |y| ≤ a)
    (hc : |c| ≤ d) : |x+c-y| ≤ d+2*a := by
  rcases abs_le.mp hx with ⟨_,_⟩
  rcases abs_le.mp hy with ⟨_,_⟩
  rcases abs_le.mp hc with ⟨_,_⟩
  exact abs_le.mpr ⟨by linarith, by linarith⟩

#print axioms diagonal_area
#print axioms reverse_area
#print axioms slope_area
#print axioms column_change
#print axioms phase_restore
#print axioms coprime_swap
#print axioms double_net
#print axioms adjacent_grid
#print axioms mesh_det
#print axioms sample_exchange
#print axioms phase_grid
#print axioms reciprocal_segment
#print axioms almost_order
#print axioms slack_time
#print axioms dominance_shift
#print axioms liminf_denom
#print axioms diff_ends
#print axioms freeze_width
#print axioms kernel_balance
#print axioms quadrature_defect
#print axioms aperture_count
#print axioms density_grid
#print axioms interpolation_cost
#print axioms reciprocal_tail
#print axioms close_masses
#print axioms integral_step
#print axioms flat_density
#print axioms joint_shifts

end Diag326
