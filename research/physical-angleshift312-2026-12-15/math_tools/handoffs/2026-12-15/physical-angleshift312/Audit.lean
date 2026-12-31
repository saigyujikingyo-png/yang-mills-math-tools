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
namespace Angleshift312
open Real

theorem forward_area (c t T v : ℝ) :
    c*t*(2*c*T*(1+v))=2*c^2*(t*(1+v)*T) := by ring

theorem backward_area (c t T v : ℝ) :
    c*t*(1+2*v)*(2*c*T*(1+v))=2*c^2*(T*(1+v)*t*(1+2*v)) := by ring

theorem seam_phase (T t q v : ℝ) (hq : q ≠ 0) (h : 1+v ≠ 0) (he : T = q*t) :
    (1/(2*q*(1+v))-1/q)*(2*T*(1+v)) = -(t*(1+2*v)) := by
  rw [he]
  field_simp
  ring

theorem second_shift (T t q v : ℝ) (he : T=q*t) :
    -T*(1+v)+q*(t*(1+2*v)) = T*v := by rw [he]; ring

theorem same_tilt (a b s v : ℝ) :
    exp (a-b) - exp (a+2*s*v-b) =
    exp (a-b)*(1 - exp (2*s*v)) := by
  rw [mul_sub, mul_one, ← Real.exp_add]
  ring_nf

theorem real_error (a b x y : ℝ) (ha : |a| ≤ x) (hb : |b| ≤ y) :
    |a*b| ≤ x*y := by
  rw [abs_mul]
  exact mul_le_mul ha hb (abs_nonneg _) (le_trans (abs_nonneg _) ha)

theorem phase_cross (k l D d : ℝ) :
    k*(D+d)-l*D=(k-l)*D+k*d := by ring

theorem bent_scale (u v : ℝ) :
    (1+u+v)^2-(1+u)^2=2*(1+u)*v+v^2 := by ring

theorem gap_identity (u b c : ℝ) (hu : 1+u ≠ 0) :
    -(b*u)+b*(1+c)^2*u/(1+u)=b*c^2-b*(u-c)^2/(1+u) := by
  field_simp
  ring

theorem bins_gap (s t a b : ℝ) (h : 0 ≤ s) (ha : a ≤ t+s) (hb : t+3*s ≤ b) :
    s ≤ b-a := by linarith

theorem spread_centers (k u v : ℝ) (hk : 0 ≤ k) (hu : -1/4 ≤ u)
    (hv : u ≤ v) :
    3*k*(v-u) ≤ 2*k*(1+v)^2 - 2*k*(1+u)^2 := by
  have h := mul_nonneg (mul_nonneg hk (sub_nonneg.mpr hv))
    (show (0:ℝ) ≤ 1+2*u+2*v by linarith)
  linarith

theorem occupied_loss (W B H : ℝ) (hW : 0 ≤ W) (hH : H*B ≤ 1/4) :
    W-W*B*H ≥ 3*W/4 := by
  nlinarith [mul_le_mul_of_nonneg_right hH hW]

theorem same_bin (x y z : ℝ) : (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (x-z), sq_nonneg (y-z)]

theorem gram_merge (s w : ℝ) (h : 0 ≤ w) (hs : w*3/4 ≤ s) :
    w^2/2 ≤ s^2 := by nlinarith

theorem pointwise_rate (B D X : ℝ) (hD : 0 < D)
    (h : D*B ≤ X) : B ≤ X/D := by rw [le_div_iff₀ hD]; nlinarith

theorem lower_mass (U W Z x : ℝ) (h : W ≤ x*U+Z) (hZ : Z ≤ W/2) :
    W/2 ≤ x*U := by linarith

theorem selection_tail (x z t : ℝ) (ht : 0 ≤ t)
    (hz : z ≤ x/4) : 3*x*t/4 ≤ (x-z)*t := by nlinarith

theorem levels (H P T B : ℝ) (hH : 0 < H) (h : H*P ≥ T)
    (hb : P ≤ B) : T ≤ H*B := by
  exact le_trans h (mul_le_mul_of_nonneg_left hb hH.le)

theorem mean_pick (M W x r : ℝ) (h : M*x ≤ W) (hr : r ≤ M) (hx : 0 ≤ x) :
    r*x ≤ W := le_trans (mul_le_mul_of_nonneg_right hr hx) h

theorem keep_scale (J s : ℝ) : 2*(s+J)-2*J=2*s := by ring

theorem width_power (r j a : ℝ) :
    2*(r+j)*a - 2*j*a - 3*(j+1)-1=2*r*a-4-3*j := by ring

theorem moments_budget (u L d : ℝ) (hu : 0 ≤ u)
    (hd : 4*L ≤ d*u^4) : 4*L*u ≤ d*u^5 := by
  nlinarith [mul_le_mul_of_nonneg_right hd hu]

theorem peak_window (t k h : ℝ) (hK : |t-4*k| ≤ h) :
    4*k-h ≤ t ∧ t ≤ 4*k+h := by
  rw [abs_le] at hK
  constructor <;> linarith

theorem end_loss (a b j η : ℝ) (h : (j+1)*a+η ≤ j*b) (hη : 0 < η) :
    (j+1)*a < j*b := by linarith

theorem amplitude_loss (M A L : ℝ) (hM : 0 ≤ M)
    (ha : 1 ≤ A) (h : L ≤ M) : L ≤ A*M := by nlinarith

theorem geometrical_cost (r a : ℝ) : (2*r)^2*(2*a)^4=64*(r^2*a^4) := by ring

theorem cap_interval (m H : ℝ) (h : 0 ≤ H) (hi : |m-H| ≤ H/4) :
    3*H/4 ≤ m ∧ m ≤ 2*(3*H/4) := by
  rw [abs_le] at hi
  constructor <;> linarith

theorem rate_margin (r y C a z : ℝ) (hy : y ≤ C+6*r)
    (hz : 0 ≤ z) (hc : z*C < 2*r*(a-3*z)) : z*y < 2*r*a := by
  nlinarith


theorem anchored_phase (T q t v : ℝ) (hq : 0 < q) (h : T=q*t) :
    (-(1+v)/(2*q))*(2*T) = -t*(1+v) := by
  rw [h]
  field_simp

theorem mean_energy (d a b c v : ℝ) :
    -a*b+c*v*(b-d) - c*v*(b-a) = -a*b+c*v*(a-d) := by ring

theorem quadratic_phase (B m v : ℝ) (h : 1-v ≠ 0) :
    B*v-m*v/(1-v) = (B-m)*v-m*v^2/(1-v) := by
  field_simp
  ring

theorem principal_modulus (x y s : ℝ) :
    -(x^2-s^2)/2 - y*s = -(x^2+y^2)/2+(s-y)^2/2 := by ring

theorem positive_pair (U V a w : ℝ) (h : U=V)
    (h' : w ≤ a*(U+V)) : w ≤ 2*a*U ∧ w ≤ 2*a*V := by
  rw [h] at *
  constructor <;> nlinarith

theorem reverse_energy (u p q : ℝ) (hp : 0 < p-u) (hq : 0 < u-q) :
    q < p := by linarith

theorem threshold_steps (K a b : ℝ) :
    K*(1-a*b)-K*(1-(a+1)*b)=K*b := by ring

theorem threshold_safe (s t d x : ℝ) (hs : 3*d ≤ s-t)
    (hx : 3*x ≥ s+2*t) (hy : 3*x ≤ 2*s+t) : t+d ≤ x ∧ x+d ≤ s := by
  constructor <;> linarith

theorem rounds_sum (w v t r z : ℝ)
    (hw : r ≤ w*t) (hv : t*(w-z) ≤ v) : r-t*z ≤ v := by
  nlinarith

#print axioms forward_area
#print axioms backward_area
#print axioms seam_phase
#print axioms second_shift
#print axioms same_tilt
#print axioms real_error
#print axioms phase_cross
#print axioms bent_scale
#print axioms gap_identity
#print axioms bins_gap
#print axioms spread_centers
#print axioms occupied_loss
#print axioms same_bin
#print axioms gram_merge
#print axioms pointwise_rate
#print axioms lower_mass
#print axioms selection_tail
#print axioms levels
#print axioms mean_pick
#print axioms keep_scale
#print axioms width_power
#print axioms moments_budget
#print axioms peak_window
#print axioms end_loss
#print axioms amplitude_loss
#print axioms geometrical_cost
#print axioms cap_interval
#print axioms rate_margin
#print axioms anchored_phase
#print axioms mean_energy
#print axioms quadratic_phase
#print axioms principal_modulus
#print axioms positive_pair
#print axioms reverse_energy
#print axioms threshold_steps
#print axioms threshold_safe
#print axioms rounds_sum

end Angleshift312
