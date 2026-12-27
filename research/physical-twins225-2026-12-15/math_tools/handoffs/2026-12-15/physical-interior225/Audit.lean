import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! 第 225 轮。有限和、标量恒等式及不等式。条件核与谱定理另见正文。 -/
noncomputable section
namespace Interior225
open Finset

theorem nin3_density (a b c d u : ℝ) (ha : |a| ≤ u) (hb : |b| ≤ u)
    (hc : |c| ≤ u) (hd : |d| ≤ u) : |a+b-c-d| ≤ 4*u := by
  rw [abs_le] at *
  constructor <;> linarith

theorem nin4_mixed (o a b h t ab ah at' bh bt ht abh abt aht bht abht : ℝ) :
    (abht+ht-aht-bht) - (abh+h-ah-bh) - (abt+t-at'-bt) + (ab+o-a-b)
    = (abht+ab-abh-abt) - (aht+a-ah-at') - (bht+b-bh-bt) + (ht+o-h-t) := by
  ring

theorem nin4_predict (o a b h t ab ah at' bh bt ht abh abt aht bht abht : ℝ) :
    (abht+ab-abh-abt) - (aht+a-ah-at') - (bht+b-bh-bt) + (ht+o-h-t) =
    (abht-abt)-(abh-ab)-(aht-at')-(bht-bt)+(ah-a)+(bh-b)+(ht-t)-(h-o) := by
  ring

theorem nin4_cancel (x a b y z : ℝ) :
    (x+z)-(a+z)-(b+z)+(y+z) = x-a-b+y := by ring

theorem nin5_chain (b h ab ah bh bt ht abh abt aht bht abht : ℝ) :
    abht+ht-aht-bht=(abh+h-ah-bh)+(abt+b-ab-bt)+(abht+ab-abh-abt)
        -(aht+h-ah-ht)-(bht+b-bh-bt) := by ring

theorem nin5_signed (j x y z u v : ℝ) (hx : x ≤ u) (hy : y ≤ v) (hz : 0 ≤ z) :
    j ≤ u+v+(j-x-y+z) := by linarith

theorem nin5_unsigned (j x y z a b u v : ℝ) (hj : j=x+y+z-a-b)
    (hx : x ≤ u) (hy : y ≤ v) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    j ≤ u+v+z := by linarith

theorem nin6_gate (p v j u c : ℝ) (hn : v*p ≤ 1+j) (hu : j ≤ c+u) :
    v*p ≤ 1+c+u := by linarith

theorem nin9_read (a b c d t : ℝ) (ha : |a| ≤ t) (hb : |b| ≤ t)
    (hc : |c| ≤ t) (hd : |d| ≤ t) :
    |a-b-c+d| ≤ 4*t := by
  rw [abs_le] at *
  constructor <;> linarith

theorem nin9_telescope (x : ℕ → ℝ) (n : ℕ) :
    ∑ i ∈ range n, (x (i+1) - x i) = x n - x 0 :=
  Finset.sum_range_sub x n

theorem nin10_positive (t z : ℝ) (ht : |t| < 1) (hz : |z| ≤ 1) :
    0 < 1+t*z := by
  have h : |t*z| < 1 := by
    rw [abs_mul]
    nlinarith [mul_le_mul_of_nonneg_left hz (abs_nonneg t)]
  linarith [(abs_lt.mp h).1]

theorem nin11_tilt (x t : ℝ) (hx : 0 < 1+t*x) :
    (1+t*x)*(x/(1+t*x))=x := by field_simp

theorem nin11_difference (x y t : ℝ) (hx : 0 < 1+t*x) (hy : 0 < 1+t*y) :
    (1+t*x)*(x/(1+t*x)-y/(1+t*y))^2 =
       (x-y)^2/((1+t*x)*(1+t*y)^2) := by
  field_simp
  ring

theorem nin12_average (x t : ℝ) (hp : 0 < 1+t*x) (hm : 0 < 1-t*x) :
    (x^2/(1+t*x)+x^2/(1-t*x))/2=x^2/(1-(t*x)^2) := by
  rw [show (1:ℝ)-(t*x)^2=(1+t*x)*(1-t*x) by ring]
  generalize h₁ : 1+t*x = a at hp ⊢
  generalize h₂ : 1-t*x = b at hm ⊢
  field_simp
  rw [← h₁, ← h₂]
  ring

theorem nin12_tangent (x y t : ℝ) (hx : 0 < 1+t*x) (hy : 0 < 1+t*y) :
    x^2/(1+t*x)-y^2/(1+t*y) - (2*y+t*y^2)/(1+t*y)^2*(x-y) =
       (x-y)^2/((1+t*x)*(1+t*y)^2) := by
  generalize h₁ : 1+t*x = a at hx ⊢
  generalize h₂ : 1+t*y = b at hy ⊢
  field_simp
  rw [← h₁, ← h₂]
  ring

theorem nin13_center (x y z a b c d : ℝ) :
    (a-c-d*(x-z))-(b-c-d*(y-z))=a-b-d*(x-y) := by ring

theorem nin13_project (p x y m : ℝ) (hm : m=p*x+(1-p)*y) :
    p*(x-m)^2+(1-p)*(y-m)^2=p*x^2+(1-p)*y^2-m^2 := by
  rw [hm]
  ring

theorem nin13_common (a b x : ℝ) : (a+x)-(b+x) = a-b := by ring

theorem nin14_loss {ι : Type*} (s : Finset ι) (f : ι → ℝ)
    (hn : ∀ i ∈ s, 0 ≤ f i) (h : ∑ i ∈ s, f i = 0) :
    ∀ i ∈ s, f i = 0 := (Finset.sum_eq_zero_iff_of_nonneg hn).mp h

theorem nin16_filter {ι : Type*} (s : Finset ι) (q f g : ι → ℝ)
    (h : ∀ i ∈ s, f i = g i) :
    ∑ i ∈ s, q i*f i = ∑ i ∈ s, q i*g i := by
  apply Finset.sum_congr rfl
  intro i hi
  rw [h i hi]

theorem nin16_fixed {ι : Type*} (s : Finset ι) (q : ι → ℝ) (f : ℝ)
    (h : ∑ i ∈ s, q i = 1) : ∑ i ∈ s, q i*f = f := by
  rw [← Finset.sum_mul, h, one_mul]

theorem nin17_residual (w s r : ℝ) : (w-s)-(w-r)=r-s := by ring

theorem nin18_spectral (o a b t ab ac bc abc w : ℝ) :
    (w-o)+(w-ab)+(w-ac)+(w-bc)-(w-a)-(w-b)-(w-t)-(w-abc) =
    abc-ab-ac-bc+a+b+t-o := by ring

theorem nin18_low (o a b t ab ac bc abc w : ℝ) :
    (o+w)+(ab+w)+(ac+w)+(bc+w)-(a+w)-(b+w)-(t+w)-(abc+w) =
    o+ab+ac+bc-a-b-t-abc := by ring

theorem nin19_split (w r s b wr rs wb sb : ℝ)
    (hwr : wr=r) (hrs : rs=s) (hwb : wb=sb) :
    (w-2*wb+b)=(r-2*rs+s)+(w-2*wr+r)+(s-2*sb+b) := by
  linarith

theorem nin19_price (w r s x y : ℝ) (h : w=(r-s)+x+y) (hx : 0 ≤ x)
    (hy : 0 ≤ y) : r-s ≤ w := by linarith

theorem nin19_best (x y z : ℝ) (h : x=y+z) (hz : 0 ≤ z) : y ≤ x := by linarith

theorem nin20_cut (p v j u c f e r : ℝ) (h1 : p*v ≤ 1+j)
    (h2 : j ≤ c+u) (h3 : u ≤ f+e) (h4 : f ≤ r) :
    v*p ≤ 1+c+e+r := by linarith

theorem nin21_gram (a b c x t : ℝ) (h : c=a*t) :
    b-2*c*x+a*x^2=b-c*t+a*(x-t)^2 := by
  rw [h]
  ring

theorem nin21_linear {ι : Type*} (s : Finset ι) (c l : ι → ℝ) (x : ℝ) :
    x - ∑ i ∈ s, c i*(x-l i) =
    (1-∑ i ∈ s, c i)*x + ∑ i ∈ s, c i*l i := by
  simp_rw [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul]
  ring

theorem nin23_end (u v : ℝ) (hv : 0 < v) : (u/v) * v = u := by field_simp

theorem nin24_zero (x : ℝ) : (x-x)/(1-x) = 0 := by simp

theorem nin24_one (x : ℝ) (h : x < 1) : (1-x)/(1-x)=1 := by
  exact div_self (ne_of_gt (by linarith))

theorem nin25_cut (a b x : ℝ) (ha : 0 < a) (hb : a ≤ b) (hx : 0 ≤ x) :
    x/b ≤ x/a := by
  exact div_le_div_of_nonneg_left hx ha hb

theorem nin26_weight (x y c : ℝ) (h : |x| ≤ c) (hy : 0 ≤ y) :
    x^2*y ≤ c^2*y := by
  apply mul_le_mul_of_nonneg_right _ hy
  rw [← sq_abs x]
  exact pow_le_pow_left₀ (abs_nonneg x) h 2

theorem nin26_leak (k : ℝ) (hk : 0 < k) :
    k^3 * (1/k^2)^2=1/k := by field_simp

theorem nin27_gate (w z a e m : ℝ) (h1 : m ≤ z) (h2 : z ≤ a*w+e) :
    m-e ≤ a*w := by linarith

theorem nin28_window (x y a b e : ℝ) (hx : |x-a| ≤ e) (hy : |y-b| ≤ e) :
    |(x-y)-(a-b)| ≤ 2*e := by
  rw [abs_le] at *
  constructor <;> linarith

theorem nin29_mass (x : ℝ) : (1+x/2)/2+(1-x/2)/2=1 := by ring

theorem nin29_bit (x : ℝ) (h : |x| ≤ 1) :
    1/4 ≤ (1+x/2)/2 ∧ (1+x/2)/2 ≤ 3/4 := by
  rw [abs_le] at h
  constructor <;> linarith

theorem nin30_error (x y t : ℝ) (hx : 0 ≤ x) (hy : y ≤ t) :
    x*y ≤ x*t := mul_le_mul_of_nonneg_left hy hx

theorem nin31_bound (x : ℝ) (h : |x| ≤ 3/4) : 7/16 ≤ 1-x^2 := by
  rw [abs_le] at h
  nlinarith [mul_nonneg (sub_nonneg.mpr h.2) (sub_nonneg.mpr h.1)]

theorem nin32_const (x : ℝ) (h : |x| ≤ 3/4) : 1/(1-x^2) ≤ 16/7 := by
  have ha := nin31_bound x h
  rw [div_le_iff₀ (by linarith : 0 < 1-x^2)]
  linarith

theorem nin33_budget (j z a b e p v : ℝ) (h1 : p*v ≤ 1+j)
    (h2 : j ≤ a+z) (h3 : z ≤ e+8*b/7) :
    v*p ≤ 1+a+e+8/7*b := by linarith

theorem nin34_likelihood (x y : ℝ) (h : |y| ≤ 3/4) :
    (1+x)/2*((1+x)/(1+y))+(1-x)/2*((1-x)/(1-y)) =
    1+(x-y)^2/(1-y^2) := by
  rw [abs_le] at h
  have hp : 0 < 1+y := by linarith
  have hm : 0 < 1-y := by linarith
  rw [show (1:ℝ)-y^2 = (1+y)*(1-y) by ring]
  field_simp
  ring

theorem nin34_predict (x y : ℝ) (h : |y| ≤ 3/4) :
    (x-y)^2/(1-y^2) ≤ 16/7*(x-y)^2 := by
  rw [show (x-y)^2/(1-y^2)=1/(1-y^2)*(x-y)^2 by ring]
  exact mul_le_mul_of_nonneg_right (nin32_const y h) (sq_nonneg _)

theorem nin36_parity (x y z w r : ℝ) :
    ((1+r*x*y*z*w)+(1+r*x*y*z*(-w)))/2=1 := by ring

theorem nin37_spin (x y t : ℝ) :
    ((x+t*x)+(y+t*y))/2=(1+t)/2*(x+y) := by ring

end Interior225

#print axioms Interior225.nin3_density
#print axioms Interior225.nin4_mixed
#print axioms Interior225.nin4_predict
#print axioms Interior225.nin4_cancel
#print axioms Interior225.nin5_chain
#print axioms Interior225.nin5_signed
#print axioms Interior225.nin5_unsigned
#print axioms Interior225.nin6_gate
#print axioms Interior225.nin9_read
#print axioms Interior225.nin9_telescope
#print axioms Interior225.nin10_positive
#print axioms Interior225.nin11_tilt
#print axioms Interior225.nin11_difference
#print axioms Interior225.nin12_average
#print axioms Interior225.nin12_tangent
#print axioms Interior225.nin13_center
#print axioms Interior225.nin13_project
#print axioms Interior225.nin13_common
#print axioms Interior225.nin14_loss
#print axioms Interior225.nin16_filter
#print axioms Interior225.nin16_fixed
#print axioms Interior225.nin17_residual
#print axioms Interior225.nin18_spectral
#print axioms Interior225.nin18_low
#print axioms Interior225.nin19_split
#print axioms Interior225.nin19_price
#print axioms Interior225.nin19_best
#print axioms Interior225.nin20_cut
#print axioms Interior225.nin21_gram
#print axioms Interior225.nin21_linear
#print axioms Interior225.nin23_end
#print axioms Interior225.nin24_zero
#print axioms Interior225.nin24_one
#print axioms Interior225.nin25_cut
#print axioms Interior225.nin26_weight
#print axioms Interior225.nin26_leak
#print axioms Interior225.nin27_gate
#print axioms Interior225.nin28_window
#print axioms Interior225.nin29_mass
#print axioms Interior225.nin29_bit
#print axioms Interior225.nin30_error
#print axioms Interior225.nin31_bound
#print axioms Interior225.nin32_const
#print axioms Interior225.nin33_budget
#print axioms Interior225.nin34_likelihood
#print axioms Interior225.nin34_predict
#print axioms Interior225.nin36_parity
#print axioms Interior225.nin37_spin
