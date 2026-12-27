import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! 第 224 轮。仅有限和及实标量代数。概率、随机积分和物理限序见正文。 -/
noncomputable section
namespace Strip224
open Finset

theorem nvs1_cancel (a b c d x y z w : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) (hx : 0 < x) (hw : 0 < w) :
    ((a*y*d)*(b*z*c))/((a*x*c)*(b*w*d))=y*z/(x*w) := by field_simp

theorem nvs2_overlap (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    min 1 (a*b) ≤ min 1 a + min 1 b := by
  rcases le_total 1 a with h|h
  · rw [min_eq_left h]
    exact le_trans (min_le_left _ _) (le_add_of_nonneg_right (le_min zero_le_one hb))
  rcases le_total 1 b with k|k
  · rw [min_eq_left k]
    exact le_trans (min_le_left _ _) (le_add_of_nonneg_left (le_min zero_le_one ha))
  rw [min_eq_right h, min_eq_right k]
  exact le_trans (min_le_right _ _) (by nlinarith)

theorem nvs2_truncate (x y m : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h1 : x ≤ m) (h2 : y ≤ m) : x*y ≤ m * min x y := by
  rcases le_total x y with h|h
  · rw [min_eq_left h, mul_comm x y]
    exact mul_le_mul_of_nonneg_right h2 hx
  · rw [min_eq_right h]
    exact mul_le_mul_of_nonneg_right h1 hy

theorem nvs2_tail (p v z i : ℝ) (h : p*(v+2*z)-i ≤ 2*p) :
    p*(v+2*z-2) ≤ i := by linarith

theorem nvs4_chain (b h ab ah bh bt ht abh abt aht bht abht : ℝ) :
    abht+ht-aht-bht=(abh+h-ah-bh)+(abt+b-ab-bt)+(abht+ab-abh-abt)
      -(aht+h-ah-ht)-(bht+b-bh-bt) := by ring

theorem nvs5_chain (uf vl f fl fvl ufl ufvl : ℝ) :
    ufvl+fl-ufl-fvl=(ufvl-uf-vl)-(fvl-f-vl)-(ufl+f-uf-fl) := by ring

theorem nvs5_heat (p q k : ℝ) (hp : 0 < p) (hq : 0 < q) :
    (p*k*q)*(k/(p*q)) = k^2 := by field_simp

theorem nvs6_holonomy (a b c d t : ℝ) (ha : |a| ≤ t) (hb : |b| ≤ t)
    (hc : |c| ≤ t) (hd : |d| ≤ t) : |a+b-c-d| ≤ 4*t := by
  rw [abs_le] at *
  constructor <;> linarith

theorem nvs6_thermal (x y z p t b w : ℝ) (hx : x ≤ p*(t+w))
    (hy : -y ≤ p*w) (hz : -z ≤ p*w) :
    x-y-z+p*(4*b) ≤ p*(t+4*b+3*w) := by linarith

theorem nvs7_event (i a b x y z c d p w : ℝ)
    (hi : i=a+b+x-y-z) (ha : a ≤ p*(c+3*w)) (hb : b ≤ p*(d+3*w))
    (hy : -y ≤ p*w) (hz : -z ≤ p*w) :
    i ≤ x+p*(c+d+8*w) := by linarith

theorem nvs8_center (a s p q : ℝ) :
    a*(2*s+p+q)-4*a*s=a*((p-s)+(q-s)) := by ring

theorem nvs9_magnetic (b x y : ℝ) :
    b*x*y-b/4*(2*x+y)^2= -b*x^2-b/4*y^2 := by ring

theorem nvs9_report (a y z : ℝ) :
    -(z-(a+y))^2/2+a*y= -z^2/2+z*a+z*y-a^2/2-y^2/2 := by ring

theorem nvs11_chain (h t hu tv ht htv hutv : ℝ) :
    hutv-hu-tv=(ht-h-t)+(htv+t-ht-tv)+(hutv+h-hu-htv) := by ring

theorem nvs12_event (i x y z j p c w : ℝ)
    (hi : i ≤ x+p*(c+8*w)) (hj : j=x+y+z)
    (hy : -y ≤ p*w) (hz : -z ≤ p*w) :
    i ≤ j+p*(c+10*w) := by linarith

theorem nvs14_mean (i v c k : ℝ) (h1 : v-2 ≤ i) (h2 : i ≤ k/2+c) :
    2*v ≤ 4+k+2*c := by linarith

theorem nvs16_drift (a b z : ℝ) :
    (a-b)*(a+z)-(a^2-b^2)/2=(a-b)*z+(a-b)^2/2 := by ring

theorem nvs16_exponent (j m d : ℝ) (h : j=m+d/2) :
    j-d=m-d/2 := by linarith

theorem nvs17_filter (a b z : ℝ) : a*z-b*z=(a-b)*z := by ring

theorem nvs18_change (x y z c : ℝ) :
    c*(z-y)=c*(z-x)+c*(x-y) := by ring

theorem nvs18_tail (x y a : ℝ) (hx : |x| ≤ a) (hy : |y| ≤ a) :
    |x-y| ≤ 2*a := by
  rw [abs_le] at *
  constructor <;> linarith

theorem nvs19_feedback (a b v w f : ℝ) (hw : 0 ≤ w)
    (h : v ≤ b+w*f) : a+w*v ≤ a+w*b+w^2*f := by
  nlinarith [mul_le_mul_of_nonneg_left h hw]

theorem nvs20_square (a b c d : ℝ) :
    (a*b+c*d)^2 ≤ (a^2+c^2)*(b^2+d^2) := by
  nlinarith [sq_nonneg (a*d-c*b)]

theorem nvs20_factor (a b c d z : ℝ) (h : 2*c^2=a^2-1)
    (hz : 0 ≤ z) (hz' : z ≤ a*b+c*d) :
    z^2 ≤ (3*a^2-1)/2*(b^2+d^2) := by
  have ht : (3*a^2-1)/2=a^2+c^2 := by linarith
  rw [ht]
  exact le_trans (by nlinarith : z^2 ≤ (a*b+c*d)^2) (nvs20_square a b c d)

theorem nvs21_stop {ι : Type*} (s : Finset ι) (m b : ι → ℝ)
    (h : ∀ i ∈ s, m i ≤ 4*b i) :
    (∑ i ∈ s, 4*m i) ≤ 16 * ∑ i ∈ s, b i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  linarith [h i hi]

theorem nvs22_cost (a b r z d : ℝ) (hr : 1 ≤ r)
    (ha : a ≤ 16*z) (hb : b ≤ 16*z)
    (h : d ≤ (3*r-1)/2*(a+b)) :
    d ≤ 16*(3*r-1)*z := by
  have hl := mul_le_mul_of_nonneg_left (add_le_add ha hb)
    (by linarith : 0 ≤ (3*r-1)/2)
  linarith

theorem nvs23_bundle (i v p w c j d k : ℝ) (hp : 0 < p)
    (hi : p*(v-2*w-2) ≤ i) (hu : i ≤ j+p*(c+10*w))
    (hj : j ≤ d+p*w) (hd : d ≤ k) :
    v ≤ 2+c+13*w+k/p := by
  rw [← sub_le_iff_le_add, sub_le_comm, le_div_iff₀ hp]
  linarith

theorem nvs24_exponent (v w c k : ℝ) (h : v ≤ 2+c+13*w+k) :
    -4-2*c-26*w-2*k ≤ -2*v := by linarith

theorem nvs24_gate (r p z : ℝ) (hr : 0 < r) (h : r*(1-p) ≤ z) :
    1-z/r ≤ p := by
  rw [sub_le_comm, le_div_iff₀ hr]
  linarith

theorem nvs25_deficit (r p z d : ℝ) (hr : 0 < r) (h : r*(1-p) ≤ z)
    (hz : z ≤ (1-d)*r) : d ≤ p := by nlinarith

theorem nvs26_change (w h c : ℝ) (hw : w ≠ 0) (hh : h ≠ 0) :
    ((w*h*c)^2/w^2)/h^2=c^2 := by field_simp

theorem nvs27_shift (x y u v a b : ℝ) :
    ((x-a)-(u-a))*((y-b)-(v-b))=(x-u)*(y-v) := by ring

theorem nvs28_distance (x y : ℝ) :
    (x-y)^2=x^2+y^2-2*x*y := by ring

theorem nvs29a_sum (f : ℕ → ℕ → ℝ) (h b : ℕ) :
    (∑ i ∈ range h, ∑ j ∈ range b,
      ((f (i+1) (j+1)-f i (j+1)) - (f (i+1) j-f i j))) =
    (f h b-f 0 b) - (f h 0-f 0 0) := by
  have e (i : ℕ) : (∑ j ∈ range b,
      ((f (i+1) (j+1)-f i (j+1)) - (f (i+1) j-f i j))) =
      (f (i+1) b-f i b) - (f (i+1) 0-f i 0) :=
    Finset.sum_range_sub (fun j => f (i+1) j-f i j) b
  simp_rw [e]
  rw [Finset.sum_sub_distrib,
      Finset.sum_range_sub (fun i => f i b), Finset.sum_range_sub (fun i => f i 0)]

theorem nvs29b_bundle (i v p w c j d n : ℝ) (hp : 0 < p)
    (hi : p*(v-2*w-2) ≤ i) (hu : i ≤ j+p*(c+8*w))
    (hj : j ≤ d+3*n*p*w) :
    v ≤ 2+c+(10+3*n)*w+d/p := by
  rw [← sub_le_iff_le_add, sub_le_comm, le_div_iff₀ hp]
  linarith

theorem nvs29c_mask (a b x y z w : ℝ) :
    a*b*x + a*(1-b)*y + (1-a)*b*z + (1-a)*(1-b)*w =
    w+a*(y-w)+b*(z-w)+a*b*(x-y-z+w) := by ring

theorem nvs29c_conditional (u v xy x y c : ℝ) :
    (u+v-xy)-(u-y)-(v-x)-c = x+y-xy-c := by ring

theorem nvs29d_magnetic (b x y : ℝ) :
    b*x*y-b/12*(6*x+y)^2= -3*b*x^2-b/12*y^2 := by ring

theorem nvs31_sign (b s q c t : ℝ) (h : 2*b*t^2=1) :
    2*b*(c^2+(s*t)*(q*t))=2*b*c^2+s*q := by
  linear_combination s*q*h

theorem nvs33_error (a : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1) :
    1-a ≤ 1-a^2 := by nlinarith

theorem nvs34_parity (a b x y u v r : ℝ) :
    (x*y+r*u*v)*(1+r*a*b)-(x+r*u*b)*(y+r*a*v)=r*(u-x*a)*(v-y*b) := by ring

theorem nvs35_power (d m n : ℝ) :
    d*n^2*(2*n^12*m^2)=2*d*n^14*m^2 := by ring

end Strip224

#print axioms Strip224.nvs1_cancel
#print axioms Strip224.nvs2_overlap
#print axioms Strip224.nvs2_truncate
#print axioms Strip224.nvs2_tail
#print axioms Strip224.nvs4_chain
#print axioms Strip224.nvs5_chain
#print axioms Strip224.nvs5_heat
#print axioms Strip224.nvs6_holonomy
#print axioms Strip224.nvs6_thermal
#print axioms Strip224.nvs7_event
#print axioms Strip224.nvs8_center
#print axioms Strip224.nvs9_magnetic
#print axioms Strip224.nvs9_report
#print axioms Strip224.nvs11_chain
#print axioms Strip224.nvs12_event
#print axioms Strip224.nvs14_mean
#print axioms Strip224.nvs16_drift
#print axioms Strip224.nvs16_exponent
#print axioms Strip224.nvs17_filter
#print axioms Strip224.nvs18_change
#print axioms Strip224.nvs18_tail
#print axioms Strip224.nvs19_feedback
#print axioms Strip224.nvs20_square
#print axioms Strip224.nvs20_factor
#print axioms Strip224.nvs21_stop
#print axioms Strip224.nvs22_cost
#print axioms Strip224.nvs23_bundle
#print axioms Strip224.nvs24_exponent
#print axioms Strip224.nvs24_gate
#print axioms Strip224.nvs25_deficit
#print axioms Strip224.nvs26_change
#print axioms Strip224.nvs27_shift
#print axioms Strip224.nvs28_distance
#print axioms Strip224.nvs29a_sum
#print axioms Strip224.nvs29b_bundle
#print axioms Strip224.nvs29c_mask
#print axioms Strip224.nvs29c_conditional
#print axioms Strip224.nvs29d_magnetic
#print axioms Strip224.nvs31_sign
#print axioms Strip224.nvs33_error
#print axioms Strip224.nvs34_parity
#print axioms Strip224.nvs35_power
