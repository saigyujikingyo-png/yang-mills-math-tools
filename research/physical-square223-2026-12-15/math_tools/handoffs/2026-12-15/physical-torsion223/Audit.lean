import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Group
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! 第 223 轮。有限和、群换元、换接、噪声消项和标量估计。
    连续积分、算子和物理极限见同行正文。 -/
noncomputable section
namespace Torsion223
open Finset

section Holonomy
variable {G : Type*} [Group G]

theorem nt1_pin (a b g h x : G) :
    (a*g) * x * (b*h)⁻¹ = a * (g*x*h⁻¹) * b⁻¹ := by group

theorem nt1_change (a b c d g h v : G) :
    (a*g*c⁻¹) * (c*v*d⁻¹) * (b*h*d⁻¹)⁻¹ =
      a * (g*v*h⁻¹) * b⁻¹ := by group

theorem nt2_detour (a b c d u v w : G) :
    (a*u*b⁻¹)*(b*v*c⁻¹)*(d*w*c⁻¹)⁻¹ = a*(u*v*w⁻¹)*d⁻¹ := by group

theorem nt3_electric (a g : G) : a*g*(a*g)⁻¹=1 := by group

theorem nt3_rotate (a b g h u v : G) :
    ((a*g)*v*(b*h)⁻¹) * (a*u*b⁻¹)⁻¹ =
       a*(g*v*h⁻¹*u⁻¹)*a⁻¹ := by group

theorem nt32_path (u v x a b c d : G) :
    (a⁻¹*u*b)*(b⁻¹*v*c)*(c⁻¹*x*d) = a⁻¹*(u*v*x)*d := by group

theorem nt32_equal (a b : G) (h : ∀ u : G, a⁻¹*u*b=u) : b=a := by
  have e := h 1
  simpa using congrArg (fun x : G => a*x) e

theorem nt32_center (a b : G) (h : ∀ u : G, a⁻¹*u*b=u) (u : G) : u*a=a*u := by
  rw [nt32_equal a b h] at h
  have e := congrArg (fun x : G => a*x) (h u)
  simpa [← mul_assoc] using e

theorem nt35_power (a b u : G) (m : ℕ) :
    a*(a^m*u*(b^m)⁻¹)*b⁻¹=a^(m+1)*u*(b^(m+1))⁻¹ := by
  rw [pow_succ', pow_succ']
  group

theorem nt48_shared (u v w : G) : (u*v)*(u*w)⁻¹=u*(v*w⁻¹)*u⁻¹ := by group

theorem nt48_swap (a b c d p q : G) :
    (p*(a*b)*q)*(p*(c*d)*q)⁻¹ = p*(a*b*d⁻¹*c⁻¹)*p⁻¹ := by group

end Holonomy

theorem nt4_pair (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    min 1 (a*b) ≤ min 1 a + min 1 b := by
  rcases le_total 1 a with h|h
  · rw [min_eq_left h]
    exact le_trans (min_le_left _ _) (le_add_of_nonneg_right (le_min zero_le_one hb))
  rcases le_total 1 b with k|k
  · rw [min_eq_left k]
    exact le_trans (min_le_left _ _) (le_add_of_nonneg_left (le_min zero_le_one ha))
  rw [min_eq_right h, min_eq_right k]
  apply le_trans (min_le_right _ _)
  nlinarith

theorem nt4_cancel (a b c d x y z w : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) (hx : 0 < x) (hw : 0 < w) :
    ((a*y*d)*(b*z*c))/((a*x*c)*(b*w*d))= y*z/(x*w) := by
  field_simp

theorem nt6_four (a b c d : ℝ) (t : ℝ) (ha : |a| ≤ t) (hb : |b| ≤ t)
    (hc : |c| ≤ t) (hd : |d| ≤ t) : |a+b-c-d| ≤ 4*t := by
  rw [abs_le] at *
  constructor <;> linarith

theorem nt7_heat (p q k : ℝ) (hp : 0 < p) (hq : 0 < q) :
    (p*k*q)*(k/(p*q)) = k^2 := by field_simp

theorem nt7_chain (x y a b i : ℝ) (h : x+a=y+b) (ha : 0 ≤ a) (hb : b ≤ i) :
    x ≤ y+i := by linarith

theorem nt8_chain (abc ab ac bc a b c base : ℝ) :
    (abc+a-ab-ac)=(abc+c-ac-bc)-(ab+base-a-b)+(bc+base-b-c) := by ring

theorem nt9_cross (x y z w t : ℝ) (hx : 3*t ≤ x) (hy : 3*t ≤ y)
    (hz : z ≤ t) (hw : w ≤ t) : 4*t ≤ x+y-z-w := by linarith

theorem nt10_bound (x y r s : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h : x ≤ r) (k : y ≤ s) : x*y ≤ r*s := mul_le_mul h k hy (by linarith)

theorem nt11_envelope (a b c d x y : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : a ≤ c) (hd : b ≤ d)
    (hx : 0 < x) (hxy : x ≤ y) : a*b/y ≤ c*d/x := by
  exact div_le_div₀ (mul_nonneg (by linarith) (by linarith))
    (nt10_bound _ _ _ _ ha hb hc hd) hx hxy

theorem nt12_factors (a b c d : ℝ) :
    (a*b)*(c*d)=(a*d)*(c*b) := by ring

theorem nt12_overlap (a b r s x y z : ℝ) (hr : 0 < r) (hs : 0 < s)
    (hx : r ≤ x) (hy : s ≤ y) (hz : z^2*(x*y) ≤ a*b) :
    z^2 ≤ a*b/(r*s) := by
  rw [le_div_iff₀ (by positivity : 0 < r*s)]
  exact le_trans (mul_le_mul_of_nonneg_left
    (nt10_bound _ _ _ _ hr.le hs.le hx hy) (sq_nonneg _)) hz

theorem nt13_cost (q b l r z u : ℝ) (hq : q ≤ 2*z) (hb : b ≤ 2*u+z)
    (hl : -l ≤ 1) (hr : -r ≤ 1) :
    q-(l+r-b)/2 ≤ 1+u+5*z/2 := by linarith

theorem nt14_hit (x y t : ℝ) (hx : 0 ≤ x) (h : t ≤ y) :
    t*x ≤ y*x := mul_le_mul_of_nonneg_right h hx

theorem nt15_tensor {ι : Type*} (s : Finset ι) (f : ι → ℝ) (a : ι)
    (ha : a ∈ s) (h : ∀ i ∈ s, f i ∈ Set.Icc (0:ℝ) 1) :
    (∏ i ∈ s, f i) ≤ f a := by
  classical
  have z : (∏ i ∈ s.erase a, f i) ≤ 1 := by
    exact prod_le_one (fun i hi => (h i (mem_of_mem_erase hi)).1)
      (fun i hi => (h i (mem_of_mem_erase hi)).2)
  rw [← mul_prod_erase s f ha]
  simpa using mul_le_mul_of_nonneg_left z (h a ha).1

theorem nt16_sq {ι : Type*} (s : Finset ι) (w x : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hp : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i*x i)^2 ≤ ∑ i ∈ s, w i*(x i)^2 := by
  let m := ∑ i ∈ s, w i*x i
  have t : 0 ≤ ∑ i ∈ s, w i*((x i)^2-2*m*x i+m^2) := by
    apply sum_nonneg
    intro i hi
    exact mul_nonneg (hw i hi) (by nlinarith [sq_nonneg (x i-m)])
  have e : (∑ i ∈ s, w i*((x i)^2-2*m*x i+m^2)) =
      (∑ i ∈ s, w i*(x i)^2) - 2*m*(∑ i ∈ s, w i*x i) + m^2*(∑ i ∈ s, w i) := by
    rw [mul_sum _ _ (2*m), mul_sum _ _ (m^2), ← sum_sub_distrib, ← sum_add_distrib]
    exact sum_congr rfl (fun i _ => by ring)
  rw [e, hp] at t
  dsimp [m] at t
  nlinarith

theorem nt17_bad (a p u : ℝ) (ha : 0 < a) (hp : 0 ≤ p) (hu : 0 ≤ u)
    (h : a^2*u^2 ≤ u*p+a^2/2*u^2) : u ≤ 2*p/a^2 := by
  rw [le_div_iff₀ (by positivity : 0 < a^2)]
  rcases hu.eq_or_lt with hz|hz
  · rw [← hz]; nlinarith
  apply le_of_mul_le_mul_right _ hz
  nlinarith

theorem nt18_bridge {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (h : ∀ i ∈ s, 0 < p i) :
    ∑ i ∈ s, p i * (q i / p i) = ∑ i ∈ s, q i := by
  apply sum_congr rfl
  intro i hi
  have hh := h i hi
  field_simp

theorem nt19_gain (a b c d p q r s : ℝ) :
    (a+p)+(b+q)-(c+r)-(d+s)-(a+b-c-d)=p+q-r-s := by ring

theorem nt20_cut (x u v : ℝ) (hu : u ≤ 1) (hv : 1 ≤ v)
    (h : u ≤ v*x) : u ≤ v*min 1 x := by
  rcases le_total x 1 with e|e
  · rw [min_eq_right e]; exact h
  rw [min_eq_left e]; linarith

theorem nt21_bound (e m p v : ℝ) (hv : 0 < v)
    (h : m ≤ p+2*v*e) : (m-p)/v ≤ 2*e := by
  rw [div_le_iff₀ hv]
  nlinarith

theorem nt22_electric (a b : ℝ) :
    a*b-(a+b)^2/2= -a^2/2-b^2/2 := by ring

theorem nt22_magnetic (s p q : ℝ) :
    s*(p+q)-(2*s+p+q)^2/4= -s^2-(p+q)^2/4 := by ring

theorem nt23_factor (a b x y : ℝ) :
    (a*x)*(b*y)=(a*y)*(b*x) := by ring

theorem nt24_data (x y z l : ℝ) (h : l-2 ≤ x) (hx : x ≤ y)
    (hy : y ≤ z) : l-2 ≤ z := by linarith

theorem nt25_center (x y z a b c : ℝ) :
    (x-a)*(y-b)*(z-c) =
      x*y*(z-c) - a*y*(z-c) - b*x*(z-c) + a*b*(z-c) := by ring

theorem nt26_square (x d t : ℝ) :
    (x+d)^2-x^2-(2*x*d+t) = d^2-t := by ring

theorem nt27_orthogonal (x a b : ℝ) :
    (x-a)^2-(x-b)^2=(a-b)^2+2*(b-a)*(x-b) := by ring

theorem nt27_quotient (p y p' y' : ℝ) (hp : 0 < p) :
    (2*y*y'*p-y^2*p')/p^2=2*(y/p)*y'-(y/p)^2*p' := by field_simp

theorem nt28_drift (x y a b u v : ℝ) :
    (x-a*u)*(y-b*v) = x*y-x*b*v-y*a*u+a*b*u*v := by ring

theorem nt28_innovation (xyz xy xz yz x y z : ℝ) :
    (xyz-xy*z)-(xz-x*z)*y-x*(yz-y*z)=
       xyz-xy*z-xz*y-yz*x+2*x*y*z := by ring

theorem nt29_cancel (a b h d c : ℝ) (ha : d=2*(h-a))
    (hb : c=2*(h-b)) : d-c=2*(b-a) := by linarith

theorem nt29_reverse (x y g z v t : ℝ) (hx : x ≤ z+v)
    (hy : t/2-2 ≤ y) (h : g=2*(y-x)) : t ≤ g+2*z+2*v+4 := by linarith

theorem nt30_positive (x y d c : ℝ) :
    (x^2-2*d)-(y^2-2*c) ≤ x^2+2*max (-d) 0+2*max c 0 := by
  nlinarith [le_max_left (-d) (0:ℝ), le_max_left c (0:ℝ), sq_nonneg y]

theorem nt31_cancel {ι : Type*} (s : Finset ι) (f x y : ι → ℝ) (a : ℝ)
    (h : ∑ i ∈ s, x i=∑ i ∈ s, y i) :
    ∑ i ∈ s, (x i-y i)*(f i-a)=∑ i ∈ s, (x i-y i)*f i := by
  simp_rw [mul_sub (x _ - y _) (f _) a]
  rw [sum_sub_distrib, ← sum_mul, sum_sub_distrib, h, sub_self, zero_mul, sub_zero]

theorem nt31_two (a b t : ℝ) (h : a+b ≤ 2*t) (hab : a=b) : a ≤ t := by linarith

theorem nt32_mean (a b r : ℝ) :
    1+1-2*(r^3*a*b)=2*(1-r^3*a*b) := by ring

theorem nt33_reverse (a b : ℝ) (h : a ≤ b)
    (hp : 0 ≤ b) : max 0 a ≤ b := max_le hp h

theorem nt34_three (x y z : ℝ) :
    (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (y-z), sq_nonneg (x-z)]

theorem nt35_split (a b d : ℝ) :
    ((1-(a*b+d))+(1-(a*b-d)))/2=1-a*b := by ring

theorem nt35_clip (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    min 1 (x+y) ≤ min 1 x + min 1 y := by
  rcases le_total 1 x with h|h
  · rw [min_eq_left h]
    exact le_trans (min_le_left _ _) (le_add_of_nonneg_right (le_min zero_le_one hy))
  rcases le_total 1 y with k|k
  · rw [min_eq_left k]
    exact le_trans (min_le_left _ _) (le_add_of_nonneg_left (le_min zero_le_one hx))
  rw [min_eq_right h, min_eq_right k]
  exact min_le_right _ _

theorem nt36_half (r a : ℝ) (hr : r ∈ Set.Icc (0:ℝ) 1)
    (h0 : -1 ≤ a) (ha : a ≤ 1) :
    (1-a)/2 ≤ 1-r*a := by
  rcases le_total 0 a with h|h
  · nlinarith [mul_le_mul_of_nonneg_right hr.2 h]
  have hz := mul_nonpos_of_nonneg_of_nonpos hr.1 h
  linarith

theorem nt37_scale (n b h : ℝ) (hn : 0 ≤ n) (hh : h ≤ b) :
    n*h ≤ n*b := mul_le_mul_of_nonneg_left hh hn

theorem nt38_four (a b c d x y z w : ℝ) :
    (a+x+z)-(b+x+w)-(c+y+z)+(d+y+w)=a-b-c+d := by ring

theorem nt38_thirds (a b c d : ℝ) (ha : a ≤ 4*d)
    (hb : b ≤ 4*d) (hc : c ≤ 4*d) : (a+b+c)/12 ≤ d := by linarith

theorem nt38_parity (a b d : ℝ) (ha : a ≤ d) (hb : b ≤ d) :
    (a+b)/2 ≤ d := by linarith

theorem nt39_twist (a b : ℝ) :
    (1-a*b)^2-(1-a^2)*(1-b^2) = (a-b)^2 := by ring

theorem nt39_sqrt (a b x : ℝ) (h : a*b ≤ 1)
    (hx : x^2 ≤ (1-a^2)*(1-b^2)) : x ≤ 1-a*b := by
  nlinarith [nt39_twist a b, sq_nonneg (a-b)]

theorem nt39_triangle (d a b x : ℝ) (hd : 0 ≤ d) (h : d ≤ a+b+x) :
    d^2 ≤ 3*(a^2+b^2+x^2) := by
  exact le_trans (pow_le_pow_left₀ hd h 2) (nt34_three a b x)

theorem nt39_clip (x : ℝ) (hx : 0 ≤ x) : min 1 (x^2) ≤ x := by
  rcases le_total 1 x with h|h
  · exact le_trans (min_le_left _ _) h
  exact le_trans (min_le_right _ _) (by nlinarith)

theorem nt39_budget (x y z : ℝ)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) :
    min 1 (3*(x^2+y^2+4*z)) ≤ 12*(x+y+min 1 z) := by
  rcases le_total 1 z with h|h
  · rw [min_eq_left h]
    exact le_trans (min_le_left _ _) (by linarith)
  rw [min_eq_right h]
  rcases le_total 1 x with e|e
  · exact le_trans (min_le_left _ _) (by linarith)
  rcases le_total 1 y with f|f
  · exact le_trans (min_le_left _ _) (by linarith)
  exact le_trans (min_le_right _ _) (by nlinarith)

theorem nt40_count (p n : ℝ) (hp : 1/2 ≤ p) (hn : 0 ≤ n) :
    n/2 ≤ p*n := by nlinarith

theorem nt40_tail (p : ℝ) (h : p ≤ 1/4) :
    (1-p)+4*p ≤ 7/4 := by linarith

theorem nt41_chord (x y : ℝ) (hx : x ≤ 2) (h : x^2=2*(1-y))
    (hy : 0 ≤ x) : 1-y ≤ x := by nlinarith

theorem nt42_geometric (x y t : ℝ) (h : x ≤ t) (hp : 0 ≤ y) :
    y*x ≤ y*t := mul_le_mul_of_nonneg_left h hp

theorem nt43_convex (x y p : ℝ) (hp : 0 ≤ p) :
    2*(p*x*y) ≤ p*x^2+p*y^2 := by
  nlinarith [mul_nonneg hp (sq_nonneg (x-y))]

theorem nt43_term (x y p : ℝ) :
    p*y^2-2*(p*x*y)+p*x^2 = p*(x-y)^2 := by ring

theorem nt44_split (x y z p : ℝ) :
    x*p-z*p=(x-y)*p+(y-z)*p := by ring

theorem nt44_resolvent (d h l r : ℝ) (e : d*l=1-h) :
    1-r*l=h+(d-r)*l := by nlinarith

theorem nt44_error (a b c w x y : ℝ) (h : |a-b| ≤ x)
    (k : |b-c| ≤ y) (m : |c-w| ≤ x) : |a-w| ≤ 2*x+y := by
  rw [abs_le] at *
  constructor <;> linarith

theorem nt45_scale (d b : ℝ) (hd : 0 ≤ d) (hb : d^3 ≤ b)
    (hp : 0 < b) : d^4/b ≤ d := by
  rw [div_le_iff₀ hp]
  nlinarith [mul_le_mul_of_nonneg_left hb hd]

theorem nt45_boundary (a b c d r : ℝ) (ha : a ≤ r) (hb : b ≤ r)
    (hc : c ≤ r) (hd : d ≤ r) : a+b+c+d ≤ 4*r := by linarith

theorem nt46_scale (d b : ℝ) (hd : 0 ≤ d) (hb : d^7 ≤ b)
    (hp : 0 < b) : d^8/b^2 ≤ d/b := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left hb hd]

theorem nt46_sum (x y : ℝ) :
    (x+y)^2 ≤ 2*(x^2+y^2) := by nlinarith [sq_nonneg (x-y)]

theorem nt47_slope (x y d b : ℝ) (hd : 0 < d) (hb : 0 < b)
    (h : d/b*x ≤ y) : x ≤ b/d*y := by
  field_simp at h ⊢
  nlinarith

theorem nt47_twoaxes (x y z r s : ℝ)
    (h : x ≤ r*y) (k : y ≤ s*z) (hr : 0 ≤ r) :
    x ≤ r*s*z := by nlinarith [mul_le_mul_of_nonneg_left k hr]

theorem nt48_add (a b c x y z : ℝ) (ha : a ≤ x)
    (hb : b ≤ y) (hc : c ≤ z) : a+b+c ≤ x+y+z := by linarith

theorem nt49_level (n d a b : ℝ) (ha : 0 < a)
    (he : a^2=d) :
    n/d*(a+d*b)=n*(1/a+b) := by
  rw [← he]
  field_simp

theorem nt50_envelope (u v c k : ℝ) (hu : u ≤ v) (hv : v ≤ c*k) :
    u ≤ c*k := le_trans hu hv

theorem nt51_tree {G : Type*} [Group G] (a u v : G) :
    a*u*(v⁻¹*a*u)⁻¹=v := by group

theorem nt51_segment {G : Type*} [Group G] (x y a b c : G) :
    (a*x*b⁻¹)*(b*y*c⁻¹)=a*(x*y)*c⁻¹ := by group

theorem nt52_four (a b c d t : ℝ) (ha : |a| ≤ t) (hb : |b| ≤ t)
    (hc : |c| ≤ t) (hd : |d| ≤ t) : a+b-c-d ≤ 4*t := by
  exact le_trans (le_abs_self _) (nt6_four _ _ _ _ _ ha hb hc hd)

theorem nt53_trees (m j : ℝ) :
    2*(m-1)*(j-1)+2*(m-1)=2*(m-1)*j := by ring

theorem nt54_rank (m b n p s : ℝ)
    (h : 2*m*b+n-s ≤ 2*m*(b-1)-(s-p)) : 2*m+n ≤ p := by linarith

theorem nt54_short (m n b k p : ℝ) (hk : 0 < k)
    (h : 2*m+n ≤ p) (g : p*k ≤ 2*m*b) : n ≤ 2*m*b/k-2*m := by
  rw [le_sub_iff_add_le, le_div_iff₀ hk]
  nlinarith [mul_le_mul_of_nonneg_right h hk.le]

theorem nt55_uniform (p x y : ℝ) (h : |p-1| ≤ x) (k : x ≤ y) :
    1-y ≤ p ∧ p ≤ 1+y := by
  rw [abs_le] at h
  constructor <;> linarith

theorem nt56_integrand (x : ℝ) : 1-x^2 ≤ 2*(1-x) := by nlinarith [sq_nonneg (x-1)]

theorem nt56_ratio (a b r : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : (2*a+1)*r ≤ 2*b*(1-r)) :
    (2*a+1)/(2*b+2*a+1) ≤ 1-r := by
  rw [div_le_iff₀ (by positivity : 0 < 2*b+2*a+1)]
  nlinarith

theorem nt56_sum (x : ℝ) : x*(x+2)+(2*(x+1)+1)=(x+1)*(x+3) := by ring

theorem nt57_increment {G : Type*} [Group G] (a b : G) :
    (b*a⁻¹)*a=b := by group

theorem nt57_terminal {G : Type*} [Group G] (a b u : G) :
    (a*u*b⁻¹)⁻¹*a*u=b := by group

theorem nt58_rate (s m b r x : ℝ) (hr : 0 < r)
    (hs : s ≤ 4*m*b) (hx : x*r=m*b) : 6*s/r ≤ 24*x := by
  rw [div_le_iff₀ hr]
  nlinarith

theorem nt59_excess (x : ℝ) (hx : 3 ≤ x) :
    (1:ℝ)/2 ≤ 1-3/(2*x) := by
  have hp : 0 < x := by linarith
  field_simp
  linarith

theorem nt60_floor (b h d : ℝ) (hh : 0 < h)
    (hd : 1 ≤ d) (hdb : b/h < d+1) : b/(2*h) ≤ d := by
  rw [div_lt_iff₀ hh] at hdb
  rw [div_le_iff₀ (by positivity : 0 < 2*h)]
  nlinarith [mul_le_mul_of_nonneg_right hd hh.le]

theorem nt61_dense (m b n : ℝ) :
    2*m*b+n-2*(m-1)*(b-1)=n+2*(m-1)+2*b := by ring

theorem nt62_overhead (m h n : ℝ) (hh : 2*(m-1)*(h-2) ≤ n) :
    2*m*h ≤ n+2*(m-1)+2*m+2*h := by nlinarith

theorem nt63_bounded (m b r x t : ℝ) (hr : 0 ≤ r) (h : x*r=m*b)
    (ht : t ≤ 24*x) : r*t ≤ 24*m*b := by
  nlinarith [mul_le_mul_of_nonneg_left ht hr]

theorem nt65_shift {G : Type*} [Group G] (a b u v : G) :
    (u*a)*(a⁻¹*v*b) = u*v*b := by group

theorem nt66_norm (x y : ℝ) (h : x^2+y^2=1) :
    (2-x)^2+y^2=1+4*(1-x) := by nlinarith

theorem nt66_reverse (a b p : ℝ) (ha : 1 ≤ a) (hp : 0 < p)
    (h : a^2 ≤ b*p) : 1/p ≤ b := by
  rw [div_le_iff₀ hp]
  nlinarith

theorem nt67_positive (a b c d : ℝ) (ha : |a| ≤ c) (hb : |b| ≤ d) :
    |a+b| ≤ c+d := by
  exact le_trans (abs_add_le a b) (add_le_add ha hb)

theorem nt69_mark (p x y : ℝ) (hx : x ≤ 4*p) (hy : y ≤ 4*p)
    (hx0 : 0 ≤ x) (hy0 : 0 ≤ y) : x*y ≤ 16*p^2 := by
  nlinarith [nt10_bound x y _ _ hx0 hy0 hx hy]

theorem nt71_count (m n b p : ℝ) (hb : 0 < b) :
    (m*n/b)*(b*p)^2=m*n*b*p^2 := by field_simp

theorem nt73_endpoint (i l d : ℝ) (hd : 2*d ≤ l) : d ≤ i ∨ d ≤ l-i := by
  rcases le_total d i with h|h
  · exact Or.inl h
  exact Or.inr (by linarith)

theorem nt74_chain (x y e f : ℝ) (h : x+e=y+f) (he : 0 ≤ e) : x ≤ y+f := by
  linarith

end Torsion223

#print axioms Torsion223.nt1_pin
#print axioms Torsion223.nt1_change
#print axioms Torsion223.nt2_detour
#print axioms Torsion223.nt3_electric
#print axioms Torsion223.nt3_rotate
#print axioms Torsion223.nt32_path
#print axioms Torsion223.nt32_equal
#print axioms Torsion223.nt32_center
#print axioms Torsion223.nt35_power
#print axioms Torsion223.nt48_shared
#print axioms Torsion223.nt48_swap
#print axioms Torsion223.nt4_pair
#print axioms Torsion223.nt4_cancel
#print axioms Torsion223.nt6_four
#print axioms Torsion223.nt7_heat
#print axioms Torsion223.nt7_chain
#print axioms Torsion223.nt8_chain
#print axioms Torsion223.nt9_cross
#print axioms Torsion223.nt10_bound
#print axioms Torsion223.nt11_envelope
#print axioms Torsion223.nt12_factors
#print axioms Torsion223.nt12_overlap
#print axioms Torsion223.nt13_cost
#print axioms Torsion223.nt14_hit
#print axioms Torsion223.nt15_tensor
#print axioms Torsion223.nt16_sq
#print axioms Torsion223.nt17_bad
#print axioms Torsion223.nt18_bridge
#print axioms Torsion223.nt19_gain
#print axioms Torsion223.nt20_cut
#print axioms Torsion223.nt21_bound
#print axioms Torsion223.nt22_electric
#print axioms Torsion223.nt22_magnetic
#print axioms Torsion223.nt23_factor
#print axioms Torsion223.nt24_data
#print axioms Torsion223.nt25_center
#print axioms Torsion223.nt26_square
#print axioms Torsion223.nt27_orthogonal
#print axioms Torsion223.nt27_quotient
#print axioms Torsion223.nt28_drift
#print axioms Torsion223.nt28_innovation
#print axioms Torsion223.nt29_cancel
#print axioms Torsion223.nt29_reverse
#print axioms Torsion223.nt30_positive
#print axioms Torsion223.nt31_cancel
#print axioms Torsion223.nt31_two
#print axioms Torsion223.nt32_mean
#print axioms Torsion223.nt33_reverse
#print axioms Torsion223.nt34_three
#print axioms Torsion223.nt35_split
#print axioms Torsion223.nt35_clip
#print axioms Torsion223.nt36_half
#print axioms Torsion223.nt37_scale
#print axioms Torsion223.nt38_four
#print axioms Torsion223.nt38_thirds
#print axioms Torsion223.nt38_parity
#print axioms Torsion223.nt39_twist
#print axioms Torsion223.nt39_sqrt
#print axioms Torsion223.nt39_triangle
#print axioms Torsion223.nt39_clip
#print axioms Torsion223.nt39_budget
#print axioms Torsion223.nt40_count
#print axioms Torsion223.nt40_tail
#print axioms Torsion223.nt41_chord
#print axioms Torsion223.nt42_geometric
#print axioms Torsion223.nt43_convex
#print axioms Torsion223.nt43_term
#print axioms Torsion223.nt44_split
#print axioms Torsion223.nt44_resolvent
#print axioms Torsion223.nt44_error
#print axioms Torsion223.nt45_scale
#print axioms Torsion223.nt45_boundary
#print axioms Torsion223.nt46_scale
#print axioms Torsion223.nt46_sum
#print axioms Torsion223.nt47_slope
#print axioms Torsion223.nt47_twoaxes
#print axioms Torsion223.nt48_add
#print axioms Torsion223.nt49_level
#print axioms Torsion223.nt50_envelope
#print axioms Torsion223.nt51_tree
#print axioms Torsion223.nt51_segment
#print axioms Torsion223.nt52_four
#print axioms Torsion223.nt53_trees
#print axioms Torsion223.nt54_rank
#print axioms Torsion223.nt54_short
#print axioms Torsion223.nt55_uniform
#print axioms Torsion223.nt56_integrand
#print axioms Torsion223.nt56_ratio
#print axioms Torsion223.nt56_sum
#print axioms Torsion223.nt57_increment
#print axioms Torsion223.nt57_terminal
#print axioms Torsion223.nt58_rate
#print axioms Torsion223.nt59_excess
#print axioms Torsion223.nt60_floor
#print axioms Torsion223.nt61_dense
#print axioms Torsion223.nt62_overhead
#print axioms Torsion223.nt63_bounded
#print axioms Torsion223.nt65_shift
#print axioms Torsion223.nt66_norm
#print axioms Torsion223.nt66_reverse
#print axioms Torsion223.nt67_positive
#print axioms Torsion223.nt69_mark
#print axioms Torsion223.nt71_count
#print axioms Torsion223.nt73_endpoint
#print axioms Torsion223.nt74_chain
