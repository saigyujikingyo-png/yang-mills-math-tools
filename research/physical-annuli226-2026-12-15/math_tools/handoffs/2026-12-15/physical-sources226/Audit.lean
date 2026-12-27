import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! 第 226 轮。有限求和和标量步骤。连续谱、微分与条件律见正文。 -/
noncomputable section
namespace Sources226
open Finset

theorem nsr1_chain (a b c d e f g : ℝ)
    (hb : b ≤ e) (hc : c ≤ f) (ha : a = b + c + d - g) (hg : 0 ≤ g) :
    a ≤ e + f + d := by linarith

theorem nsr2_telescope (v : ℕ → ℝ) (n : ℕ) :
    ∑ i ∈ range n, (v (i+1) - v i) = v n - v 0 :=
  Finset.sum_range_sub v n

theorem nsr3_subsum {ι : Type*} (s t : Finset ι) (f : ι → ℝ) (hst : s ⊆ t)
    (h : ∀ i ∈ t, 0 ≤ f i) : ∑ i ∈ s, f i ≤ ∑ i ∈ t, f i :=
  Finset.sum_le_sum_of_subset_of_nonneg hst fun i hi _ => h i hi

theorem nsr4_average {ι : Type*} (s : Finset ι) (w p : ι → ℝ) (M : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hm : ∀ i ∈ s, p i ≤ M) (h : ∑ i ∈ s, w i*p i = 1) :
    ∑ i ∈ s, w i*(p i)^2 ≤ M := by
  calc
    _ ≤ ∑ i ∈ s, w i*p i*M := by
      apply Finset.sum_le_sum
      intro i hi
      rw [pow_two, ← mul_assoc]
      exact mul_le_mul_of_nonneg_left (hm i hi) (mul_nonneg (hw i hi) (hp i hi))
    _ = M := by rw [← Finset.sum_mul, h, one_mul]

theorem nsr5_subtract (r s a : ℝ) (h : a ≤ s) : r-s ≤ r-a := by linarith

theorem nsr6_two_rows (v p h t x y j : ℝ) (h1 : v*p ≤ 1+h+t+j)
    (h2 : j ≤ x+y) (h3 : y=x) : v*p ≤ 1+h+t+2*x := by linarith

theorem nsr7_tilt (x a r : ℝ) (hx : 0 < x+r) (ha : 0 < a+r) :
    (x+r)*(x/(x+r)-a/(a+r))=x-(x+r)*a/(a+r) := by
  field_simp

theorem nsr8_integrand (x a r : ℝ) (hx : 0 < x+r) (ha : 0 < a+r) :
    x*(1/(a+r) - 1/(x+r)) + (a-x)*a/(a+r)^2 =
      r*(x-a)^2/((x+r)*(a+r)^2) := by
  field_simp
  ring

theorem nsr8_norm (x a r : ℝ) (hr : 0 < r) (hx : 0 < x+r) (ha : 0 < a+r) :
    (x+r)*(x/(x+r)-a/(a+r))^2/r = r*(x-a)^2/((x+r)*(a+r)^2) := by
  field_simp
  ring

theorem nsr8_predict (u v x y r : ℝ) (hu : u+v=1)
    (hx : 0 < x+r) (hy : 0 < y+r) :
    u*((x+r)*(x/(x+r))) + v*((y+r)*(y/(y+r))) = u*x+v*y ∧
    u*(x+r) + v*(y+r) = u*x+v*y+r := by
  constructor
  · field_simp
  · linear_combination r * hu

theorem nsr9_density (x r a : ℝ) (h : 0 < x+r) :
    (x+r)*(a/(x+r))=a := by field_simp

theorem nsr10_square (w g p b : ℝ) (h : w=g+p) :
    (w-b)^2=(g-b)^2+p^2+2*(g-b)*p := by rw [h]; ring

theorem nsr11_weight (u v d : ℝ) (hd : 0 < d) :
    d*(u - v/d)^2=(d*u-v)^2/d := by
  field_simp

theorem nsr12_block (x y M : ℝ) (h : 0 ≤ M) :
    2*M*x*y ≤ M*x^2+M*y^2 := by
  nlinarith [mul_nonneg h (sq_nonneg (x-y))]

theorem nsr13_norm (x y p q g : ℝ) (hp : p = -g*y) (hq : q=g*x) :
    2*x*p+2*y*q=0 := by rw [hp,hq]; ring

theorem nsr14_response (x y p q g r : ℝ) (hp : p = -g*y-r) (hq : q=g*x) :
    2*x*p+2*y*q= -2*x*r := by rw [hp,hq]; ring

theorem nsr15_form (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h : z^2 ≤ x^2+y^2) : z ≤ x+y := by
  by_contra! hn
  nlinarith [mul_nonneg hx hy]

theorem nsr15_factor (t p z : ℝ) (hz : 0 < z) :
    p+t*p/z = (1+t/z)*p := by field_simp

theorem nsr16_tail (a b c d x : ℝ) (ha : a ≤ 2*c*x) (hb : b ≤ 4*d*x) :
    a+b ≤ (2*c+4*d)*x := by linarith

theorem nsr17_scale : (65536:ℝ)/1024=64 := by norm_num

theorem nsr18_mean {ι : Type*} (s : Finset ι) (w p q : ι → ℝ) (a : ℝ)
    (hp : ∑ i ∈ s, w i*p i = a) (hq : ∑ i ∈ s, w i*q i = a) :
    ∑ i ∈ s, w i*(p i-q i)=0 := by
  simp_rw [mul_sub, sum_sub_distrib, hp, hq, sub_self]

theorem nsr19_loss (e d a b : ℝ) (h : |e| ≤ d) (hd : d ≤ a*b) : |e| ≤ a*b :=
  h.trans hd

theorem nsr20_replace (a b c t : ℝ) (h : c=b+t) (ht : 0 ≤ t) : c-a ≥ b-a := by
  linarith

theorem nsr21_negative (b : ℝ) (h : b ≤ 1) (u : ℝ) (hu : u ≤ -b) :
    (1-b)*u+b ≤ b^2 := by nlinarith [mul_le_mul_of_nonneg_left hu (sub_nonneg.mpr h)]

theorem nsr22_triangle (x y u v e : ℝ) (hx : x ≤ 2*(y+u))
    (hy : y ≤ v) (hu : u ≤ e) : x ≤ 2*(v+e) := by linarith

theorem nsr23_log (a x r : ℝ) (ha : 0 < a) (hx : 0 ≤ x) (hr : 0 ≤ r) :
    1+(x+r)/a ≤ (1+(x+1)/a)*(1+r) := by
  field_simp
  nlinarith [mul_nonneg hx hr]

theorem nsr24_multiplier (r t x a m : ℝ)
    (ht : t^2=r) :
    (t*(x-a)/((a+r)*m))^2=r*(x-a)^2/((a+r)^2*m^2) := by
  rw [div_pow, mul_pow, mul_pow, ht]

theorem nsr25_shift (x r a b : ℝ) (hx : 0 < x) (hr : 0 ≤ r) (ha : 0 ≤ a)
    (hb : 0 ≤ b) : r/(x+r) ≤ (r+b*a)/(x+(r+b*a)) := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg hx.le (mul_nonneg hb ha)]

theorem nsr25_price (a r b : ℝ) (hr : 0 ≤ r) (hb : 0 ≤ b) :
    a+(r+b*a) ≤ (1+b)*(a+r) := by nlinarith

theorem nsr25_total (p q x c : ℝ) (ha : p ≤ c*x) (hb : q ≤ x) :
    p+q ≤ (1+c)*x := by linarith

theorem nsr26_unit (M r a : ℝ) (h : 0 < M+r) (he : r ≤ a^2) :
    1-a^2/(M+r) ≤ M/(M+r) := by
  field_simp
  linarith

theorem nsr26_frozen (m r R : ℝ) (hm : 0 < m) (hR : 0 < R) (hr : R*m ≤ r) :
    m/(m+r) ≤ 1/(1+R) := by
  have hp : 0 < r := lt_of_lt_of_le (mul_pos hR hm) hr
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith

theorem nsr26_good (m r a R : ℝ) (hm : 0 ≤ m) (ha : 0 < a)
    (hR : 0 < R) (hr : R*a ≤ r) (h : m ≤ 2*a) : m/(m+r) ≤ 2/R := by
  have hp : 0 < r := lt_of_lt_of_le (mul_pos hR ha) hr
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right h hR.le]

theorem nsr27_first (m a u v : ℝ) (hu : u^2 ≤ m) (hv : v^2 ≤ a) :
    (u-v)^2 ≤ 2*(m+a) := by nlinarith [sq_nonneg (u+v)]

theorem nsr27_tail (m a : ℝ) (h : 0 < m+a) :
    (m+a)^2/(a+m)=m+a := by rw [add_comm a m]; field_simp

theorem nsr28_compress (t Y u : ℝ) (ht : 0 < t) (h : u ≤ Y/(1+t)) :
    t*Y/(1+t) ≤ Y-u := by field_simp at *; linarith

theorem nsr28_four (x y u v c r : ℝ) (h : x+y+u+v ≤ 4*r+c) :
    x+y+u+v ≤ 16*(r/4)+c := by linarith

theorem nsr29_deriv (m a r : ℝ) :
    2*(m+r)-(m-a)=m+a+2*r := by ring

theorem nsr29_num (m a r : ℝ) (hm : 0 ≤ m) (hr : a ≤ r) :
    m+a+2*r ≤ 3*(m+r) := by linarith

theorem nsr29_tail (m r : ℝ) (hm : 0 < m) (hr : 0 < r) :
    1/(r*(m+r)) = (1/r-1/(m+r))/m := by field_simp; ring

theorem nsr30_price (t : ℝ) (ht : 0 ≤ t) : 9/4*(1+24*t) ≤ 60*(1+t) := by linarith

theorem nsr31_weight (a b u v h : ℝ) (hu : a ≤ u) (hb : 0 ≤ b) (hh : 0 ≤ h) :
    h*a-b+h*v ≤ h*(u+v) := by nlinarith

theorem nsr32_loss (a x θ : ℝ) (ht : 0 < θ) (h : θ*x ≤ a) :
    x ≤ a/θ := (le_div_iff₀ ht).mpr (by linarith)

theorem nsr33_error (x y u v : ℝ) (hx : x^2 ≤ u) (hy : y^2 ≤ v) :
    (x+y)^2 ≤ 2*u+2*v := by nlinarith [sq_nonneg (x-y)]

theorem nsr34_collect (Y x z w q t c : ℝ)
    (h1 : 3*Y/4 ≤ x) (h2 : z + w ≤ Y/8+c)
    (h3 : q = x-z-w) (ht : t ≤ Y/8) :
    Y/2-c+t ≤ q := by linarith

theorem nsr35_filter (a b r x : ℝ) (h : a ≤ b+r) (ha : 0 ≤ a) (hc : (b+r)^2 ≤ x) :
    a^2 ≤ x := by nlinarith

theorem nsr36_norm (a b c : ℝ) (h : a = b+c) (hc : c ≤ 1) :
    a-1 ≤ b := by linarith

theorem nsr37_sinc (a x : ℝ) (ha : a ≤ 1) (hx : a*x ≤ 1) : a*(1+x) ≤ 2 := by
  linarith

theorem nsr38_scale (k d : ℝ) : k^3/d^3=(k/d)^3 := by
  rw [div_pow]

theorem nsr39_peak (x y : ℝ) (h : y < 1) : (1-y)/(1-y)=1 ∧ (x-x)/(1-y)=0 :=
  ⟨div_self (by linarith), by simp⟩

theorem nsr40_marginal (x a b t : ℝ) :
    ((1+t*x*a*b)+(1+t*x*a*(-b)))/2=1 := by ring


theorem nsr41_info (abht abh abt aht bht ab ah bh bt h ht b : ℝ) :
    (abht+ht-aht-bht) =
    (abh+h-ah-bh)+(abt+b-ab-bt)+(abht+ab-abh-abt)-(aht+h-ah-ht)
       -(bht+b-bh-bt) := by ring

theorem nsr42_stop (p q r L a v : ℝ) (hv : 0 < v)
    (h1 : v*(p-q-r) ≤ L) (h2 : L ≤ a) :
    p ≤ q+r+a/v := by
  have hx : p-q-r ≤ a/v := (le_div_iff₀ hv).mpr (by linarith)
  linarith

theorem nsr43_rows (p q u : ℝ) (h : p ≤ q+q+u) : (p-u)/2 ≤ q := by linarith

theorem nsr44_correct (x y z M K : ℝ) (hx : x ≤ 2*(y+z)) (hz : z ≤ K)
    (h : 2*(M+K) < x) : M < y := by linarith

theorem nsr45_budget (a M p : ℝ) (ha : 0 < a) (hp : p ≤ M*a) : p/a ≤ M :=
  (div_le_iff₀ ha).mpr hp


theorem nsr46_lower (x a r : ℝ) (ha : 0 < a) (hx : 0 ≤ x) (hr : 0 ≤ r) :
    a/(a+x) ≤ (a+r)/(a+r+x) := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg hx hr]

theorem nsr47_cond (u v a b c d : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 ≤ c) (hd : 0 ≤ d) :
    (c*u+d*v)^2 ≤ (c*a+d*b)*(c*(u^2/a)+d*(v^2/b)) := by
  have h : (c*a+d*b)*(c*(u^2/a)+d*(v^2/b))-(c*u+d*v)^2 =
      c*d*(b*u-a*v)^2/(a*b) := by
    field_simp
    ring
  have hn : 0 ≤ c*d*(b*u-a*v)^2/(a*b) := by positivity
  linarith

theorem nsr48_clip (x N y : ℝ) (hy : y ≤ N) (hx : N ≤ x) :
    (x-N)^2 ≤ (x-y)^2 ∧ (N-y)^2 ≤ (x-y)^2 := by
  constructor <;> nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy),
    sq_nonneg (N-y), sq_nonneg (x-N)]

theorem nsr49_inverse (a N r : ℝ) (ha : 0 < a) (hN : a ≤ N)
    (hr : 0 ≤ r) (h : r ≤ 2*N) : 1/(6*N) ≤ 1/(2*(a+r)) := by
  have hn : 0 < N := ha.trans_le hN
  exact div_le_div_of_nonneg_left (by norm_num) (by positivity) (by linarith)

theorem nsr50_split (x y z a b : ℝ) (h : x=y+z) (hx : a*x^2=b)
    (h0 : a*y*z=0) : a*y^2+a*z^2=b := by
  rw [h] at hx
  linear_combination hx - 2 * h0

theorem nsr51_seen (x y b t : ℝ) (ht : 0 < t) (h : x+t*y=b) (hx : 0 ≤ x) :
    y ≤ b/t := by
  rw [le_div_iff₀ ht]
  linarith

theorem nsr52_path (x y z a : ℝ) (ha : 0 ≤ a) (h : x=y+z) :
    a*x^2 ≤ 2*(a*y^2)+2*(a*z^2) := by
  rw [h]
  nlinarith [mul_nonneg ha (sq_nonneg (y-z))]

end Sources226

#print axioms Sources226.nsr1_chain
#print axioms Sources226.nsr2_telescope
#print axioms Sources226.nsr3_subsum
#print axioms Sources226.nsr4_average
#print axioms Sources226.nsr5_subtract
#print axioms Sources226.nsr6_two_rows
#print axioms Sources226.nsr7_tilt
#print axioms Sources226.nsr8_integrand
#print axioms Sources226.nsr8_norm
#print axioms Sources226.nsr8_predict
#print axioms Sources226.nsr9_density
#print axioms Sources226.nsr10_square
#print axioms Sources226.nsr11_weight
#print axioms Sources226.nsr12_block
#print axioms Sources226.nsr13_norm
#print axioms Sources226.nsr14_response
#print axioms Sources226.nsr15_form
#print axioms Sources226.nsr15_factor
#print axioms Sources226.nsr16_tail
#print axioms Sources226.nsr17_scale
#print axioms Sources226.nsr18_mean
#print axioms Sources226.nsr19_loss
#print axioms Sources226.nsr20_replace
#print axioms Sources226.nsr21_negative
#print axioms Sources226.nsr22_triangle
#print axioms Sources226.nsr23_log
#print axioms Sources226.nsr24_multiplier
#print axioms Sources226.nsr25_shift
#print axioms Sources226.nsr25_price
#print axioms Sources226.nsr25_total
#print axioms Sources226.nsr26_unit
#print axioms Sources226.nsr26_frozen
#print axioms Sources226.nsr26_good
#print axioms Sources226.nsr27_first
#print axioms Sources226.nsr27_tail
#print axioms Sources226.nsr28_compress
#print axioms Sources226.nsr28_four
#print axioms Sources226.nsr29_deriv
#print axioms Sources226.nsr29_num
#print axioms Sources226.nsr29_tail
#print axioms Sources226.nsr30_price
#print axioms Sources226.nsr31_weight
#print axioms Sources226.nsr32_loss
#print axioms Sources226.nsr33_error
#print axioms Sources226.nsr34_collect
#print axioms Sources226.nsr35_filter
#print axioms Sources226.nsr36_norm
#print axioms Sources226.nsr37_sinc
#print axioms Sources226.nsr38_scale
#print axioms Sources226.nsr39_peak
#print axioms Sources226.nsr40_marginal
#print axioms Sources226.nsr41_info
#print axioms Sources226.nsr42_stop
#print axioms Sources226.nsr43_rows
#print axioms Sources226.nsr44_correct
#print axioms Sources226.nsr45_budget
#print axioms Sources226.nsr46_lower
#print axioms Sources226.nsr47_cond
#print axioms Sources226.nsr48_clip
#print axioms Sources226.nsr49_inverse
#print axioms Sources226.nsr50_split
#print axioms Sources226.nsr51_seen
#print axioms Sources226.nsr52_path
