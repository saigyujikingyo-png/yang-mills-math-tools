import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! 第 227 轮 NSY，有限分布、越线投影、截断熵与维数。 -/
noncomputable section
namespace Synergy227
open Finset
variable {ι : Type*}

theorem nsy2_chain (n b d s c : ℝ) :
    n-s = (d-c)+(c-b)+(n-d)-(s-b) := by ring

theorem nsy2_lower (i j x y z t : ℝ) (h : i=j+x+y-z)
    (hx : -t ≤ x) (hy : -t ≤ y) (hz : z ≤ t) : j-3*t ≤ i := by linarith

theorem nsy3_update (p y q : ℝ) (hy : 0 < y) : (p*q/y)*y=p*q := by field_simp

theorem nsy4_super (s : Finset ι) (p u : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h1 : ∑ i ∈ s, p i = 1)
    (h2 : ∑ i ∈ s, p i*(u i)^2 = a^2) (ha : 0 ≤ a) :
    ∑ i ∈ s, p i*u i ≤ a := by
  have h := sum_nonneg (s := s) (f := fun i => p i*(u i-a)^2)
    (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
  have he : (∑ i ∈ s, p i*(u i-a)^2) =
      (∑ i ∈ s, p i*(u i)^2) - 2*a*(∑ i ∈ s, p i*u i) + a^2*(∑ i ∈ s, p i) := by
    rw [mul_sum, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    apply sum_congr rfl
    intro i _
    ring
  by_cases hpos : 0 < a
  · rw [he, h2, h1] at h
    by_contra! hn
    nlinarith [mul_pos hpos (sub_pos.mpr hn)]
  have he0 : a = 0 := by linarith
  rw [he0] at h2 ⊢
  have hz := (sum_eq_zero_iff_of_nonneg
    (s := s) (f := fun i => p i*(u i)^2)
    (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))).mp (by simpa using h2)
  apply le_of_eq
  apply sum_eq_zero
  intro i hi
  rcases mul_eq_zero.mp (hz i hi) with h0 | h0
  · rw [h0, zero_mul]
  rw [sq_eq_zero_iff.mp h0, mul_zero]

theorem nsy7_change (s : Finset ι) (p l f : ι → ℝ) (hl : ∀ i ∈ s, 0 < l i) :
    (∑ i ∈ s, p i*l i*(f i^2/l i)) = ∑ i ∈ s, p i*f i^2 := by
  apply sum_congr rfl
  intro i hi
  have h := hl i hi
  field_simp

theorem nsy9_weight (s : Finset ι) (r h f : ι → ℝ) (hf : ∑ i ∈ s, f i^2 ≤ 1) :
    (∑ i ∈ s, r i*h i*f i)^2 ≤ ∑ i ∈ s, (r i*h i)^2 := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun i => r i*h i) f
  exact h.trans (mul_le_of_le_one_right (sum_nonneg fun _ _ => sq_nonneg _) hf)

theorem nsy9_step (s : Finset ι) (p z : ι → ℝ) (v d : ℝ)
    (h1 : ∑ i ∈ s, p i=1) (hd : d=v-∑ i ∈ s, p i*z i) :
    (∑ i ∈ s, p i*(z i-v)^2) = (∑ i ∈ s, p i*z i^2)-v^2+2*v*d := by
  rw [hd, mul_sub, mul_sum, show v^2=v^2*(∑ i ∈ s, p i) by rw [h1,mul_one]]
  have he : (∑ i ∈ s, p i*(z i-v)^2) =
      (∑ i ∈ s, p i*z i^2)-(2*v)*(∑ i ∈ s, p i*z i)+v^2*(∑ i ∈ s, p i) := by
    rw [mul_sum, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    apply sum_congr rfl
    intro i _
    ring
  rw [he, ← mul_sum, h1]
  ring

theorem nsy9_activation (v z cross b w : ℝ) (hv : v=z+2*cross+b)
    (hb : 0 ≤ b) (hw : -w ≤ cross) : z ≤ v+2*w := by linarith

theorem nsy10_sum (n : ℕ) (v b d : ℕ → ℝ) (h0 : v 0 = 0)
    (h : ∀ i ∈ range n, v (i+1)=v i+b i-d i) :
    (∑ i ∈ range n, d i)=(∑ i ∈ range n, b i)-v n := by
  have he : (∑ i ∈ range n, (v (i+1)-v i)) = ∑ i ∈ range n, (b i-d i) := by
    apply sum_congr rfl
    intro i hi
    rw [h i hi]
    ring
  rw [sum_range_sub,h0,sum_sub_distrib] at he
  linarith

theorem nsy10_stopped (s : Finset ι) (w u : ι → ℝ) (a : ℝ)
    (ha : 0 < a) (hw : ∀ i ∈ s, 0 ≤ w i) (hu : ∀ i ∈ s, a ≤ u i)
    (h : ∑ i ∈ s, w i*(u i)^2 ≤ 1) :
    ∑ i ∈ s, w i*u i ≤ 1/a := by
  rw [le_div_iff₀ ha, sum_mul]
  refine le_trans (sum_le_sum ?_) h
  intro i hi
  rw [pow_two, ← mul_assoc]
  exact mul_le_mul_of_nonneg_left (hu i hi)
    (mul_nonneg (hw i hi) (ha.le.trans (hu i hi)))

/-- 越线之后的正型总费用。v 为投影能量，u 为同一时刻按 w 积分的正向量。 -/
theorem nsy11_after (n : ℕ) (v z u b d c : ℕ → ℝ)
    (hv : v 0=0) (hu : u 0=0)
    (hm : ∀ i ∈ range n, u (i+1)=u i+b i-d i)
    (hstep : ∀ i ∈ range n, c i ≤ z i-v i+2*d i)
    (hadd : ∀ i ∈ range n, z i ≤ v (i+1)+2*b i)
    (hend : v n ≤ u n) :
    (∑ i ∈ range n, c i) ≤ 4*(∑ i ∈ range n, b i)-u n := by
  have hc : (∑ i ∈ range n, c i) ≤
      ∑ i ∈ range n, (v (i+1)-v i+2*b i+2*d i) := by
    apply sum_le_sum
    intro i hi
    linarith [hstep i hi, hadd i hi]
  rw [sum_add_distrib, sum_add_distrib, sum_range_sub, hv, ← mul_sum,
      ← mul_sum, nsy10_sum n u b d hu hm] at hc
  linarith

theorem nsy11_integrate (s : Finset ι) (p w b : ι → ℝ) (m a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hw : ∀ i ∈ s, 0 ≤ w i) (hb : ∀ i ∈ s, b i ≤ a)
    (ha : 0 ≤ a) (hm : 0 ≤ m) (h1 : ∑ i ∈ s, p i=1)
    (h2 : ∑ i ∈ s, p i*w i^2=m^2) :
    ∑ i ∈ s, p i*w i*b i ≤ m*a := by
  refine le_trans ?_ (mul_le_mul_of_nonneg_right (nsy4_super s p w m hp h1 h2 hm) ha)
  rw [sum_mul]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hb i hi)
    (mul_nonneg (hp i hi) (hw i hi))

theorem nsy12_fourth (u h A : ℝ) (hA : 0 < A) (ha : h^2=A)
    (hh : 0 ≤ h) (hu : 0 ≤ u) (hbound : h*u^2 ≤ 4*u) :
    u^2 ≤ 16/A := by
  have he : h*u ≤ 4 := by
    by_contra! hn
    have hp : 0 < u := lt_of_le_of_ne hu (by intro hx; rw [← hx] at hn; linarith)
    nlinarith [mul_pos hp (sub_pos.mpr hn)]
  rw [le_div_iff₀ hA, ← ha]
  nlinarith [mul_nonneg (sub_nonneg.mpr he) (show 0 ≤ 4+h*u by positivity)]

def entCap (t x : ℝ) : ℝ :=
  if x ≤ t then x*Real.log x - x + 1 else x*Real.log t - t + 1

theorem nsy13_klroot (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (Real.sqrt y-Real.sqrt x)^2 ≤ y*(Real.log y-Real.log x)-y+x := by
  have hy' := Real.sqrt_pos_of_pos hy
  have hx' := Real.sqrt_pos_of_pos hx
  have h := Real.log_le_sub_one_of_pos (div_pos hx' hy')
  rw [Real.log_div hx'.ne' hy'.ne', Real.log_sqrt hx.le, Real.log_sqrt hy.le] at h
  have h1 := mul_le_mul_of_nonneg_left h hy.le
  rw [mul_sub y (Real.sqrt x/Real.sqrt y) 1, ← mul_div_assoc,
    show y*Real.sqrt x/Real.sqrt y=Real.sqrt x*Real.sqrt y by
      rw [div_eq_iff hy'.ne', mul_assoc, ← pow_two, Real.sq_sqrt hy.le, mul_comm]] at h1
  nlinarith [Real.sq_sqrt hx.le, Real.sq_sqrt hy.le]

theorem nsy13_caproot (x y t : ℝ) (hx : 0 < x) (hy : 0 < y)
    (hxt : x ≤ t) (hlog : 1 ≤ Real.log t-Real.log x) :
    (Real.sqrt y-Real.sqrt x)^2 ≤ entCap t y-entCap t x-Real.log x*(y-x) := by
  unfold entCap
  rw [if_pos hxt]
  by_cases h : y ≤ t
  · rw [if_pos h]
    linarith [nsy13_klroot x y hx hy]
  rw [if_neg h]
  have hty := le_of_not_ge h
  have h1 := mul_nonneg (sub_nonneg.mpr hty) (sub_nonneg.mpr hlog)
  have h2 := mul_nonneg (Real.sqrt_nonneg x)
    (sub_nonneg.mpr (Real.sqrt_le_sqrt hty))
  nlinarith [nsy13_klroot x t hx (hx.trans_le hxt),
    Real.sq_sqrt hy.le, Real.sq_sqrt (hx.le.trans hxt)]

theorem nsy13_capupper (t x : ℝ) (ht : 0 < t) (hx : 0 < x) :
    entCap t x ≤ 1+x*Real.log t := by
  unfold entCap
  split
  next h => nlinarith [mul_le_mul_of_nonneg_left (Real.log_le_log hx h) hx.le]
  next => linarith

theorem nsy13_pre (n : ℕ) (cost pot : ℕ → ℝ) (K c : ℝ)
    (h0 : pot 0 = 0) (h : ∀ j ∈ range n, cost j ≤ c*(pot (j+1)-pot j))
    (hc : 0 ≤ c) (he : pot n ≤ K) : ∑ j ∈ range n, cost j ≤ c*K := by
  have hh := sum_le_sum h
  rw [← mul_sum, sum_range_sub, h0, sub_zero] at hh
  exact hh.trans (mul_le_mul_of_nonneg_left he hc)

theorem nsy13_rank (lo hi total a b : ℝ) (ht : total ≤ lo+hi)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hl : lo^2 ≤ a^2) (hh : hi^2 ≤ b^2) :
    total ≤ a+b := by
  have hl' : lo ≤ a := by nlinarith
  have hh' : hi ≤ b := by nlinarith
  linarith

theorem nsy14_den (a q u v : ℝ) (ha : u^2=a) (hq : v^2=q) :
    (u-v)^2*(u+v)^2=(a-q)^2 := by rw [← ha,← hq]; ring

theorem nsy14_weak (m H D r : ℝ) (hr : r < 1)
    (h : H ≤ m^2/(4*(1-r))) (hd : m^2/2 ≤ D) :
    H ≤ 1/(2*(1-r))*D := by
  have he : m^2/(4*(1-r)) = 1/(2*(1-r))*(m^2/2) := by field_simp; ring
  rw [he] at h
  have hpos : 0 < 1-r := by linarith
  exact h.trans (mul_le_mul_of_nonneg_left hd (by positivity))

theorem nsy15_supp (r : ℝ) (hr : 0 < r) : -Real.log r*r ≤ 1-r := by
  have h := mul_le_mul_of_nonneg_right (Real.log_le_sub_one_of_pos (one_div_pos.mpr hr)) hr.le
  rw [Real.log_div one_ne_zero hr.ne', Real.log_one, sub_mul, sub_mul, one_div_mul_cancel hr.ne', one_mul] at h
  linarith

theorem nsy16_predict (l a v t d : ℝ) (h : |l-a| ≤ d*v+t)
    (ha : |a-2*v| ≤ d*v) : |l-2*v| ≤ 2*d*v+t := by
  rw [abs_le] at h ha ⊢
  constructor <;> linarith

theorem nsy18_residual (r v c : ℝ) (hl : r-v ≤ c) (hr : v-r ≤ c) :
    |r-v| ≤ c := by rw [abs_le]; constructor <;> linarith

theorem nsy19_ratio (r v a d : ℝ) (ha : 0 < a)
    (h : |2*r-2*v| ≤ d*a) (hv : |2*v-a| ≤ d*a) :
    |2*r/a-1| ≤ 2*d := by
  rw [abs_le] at h hv ⊢
  constructor
  · rw [le_sub_iff_add_le, le_div_iff₀ ha]
    linarith
  rw [sub_le_iff_le_add, div_le_iff₀ ha]
  linarith

theorem nsy20_joint (x y r d : ℝ) (hd1 : d ≤ 1)
    (hx : 0 ≤ x) (hy : x-d*x ≤ y) (hr : (1-d)*y ≤ 2*r) :
    (1/2-d)*x ≤ r := by
  nlinarith [mul_le_mul_of_nonneg_left hy (sub_nonneg.mpr hd1), mul_nonneg (sq_nonneg d) hx]

theorem nsy21_cross (t a z x u : ℝ) (ht : x=z+t) (hlo : a ≤ z) (hhi : z ≤ a+u) :
    x-a-u ≤ t ∧ t ≤ x-a := by constructor <;> linarith

theorem nsy23_count (s : Finset ι) (p : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, 1 ≤ a*p i) : (s.card:ℝ) ≤ a*(∑ i ∈ s, p i) := by
  rw [mul_sum]
  simpa using (sum_le_sum h)

theorem nsy24_subset (s t : Finset ι) (u v : ι → ℝ) (hst : s ⊆ t)
    (h : ∀ i ∈ s, u i ≤ v i) (hv : ∀ i ∈ t, 0 ≤ v i) :
    (∑ i ∈ s, u i) ≤ ∑ i ∈ t, v i :=
  (sum_le_sum h).trans (sum_le_sum_of_subset_of_nonneg hst fun i hi _ => hv i hi)

theorem nsy25_report (p q a b : ℝ) :
    (p-b)-(q-a)=(p-q)+(a-b) := by ring

theorem nsy25_regret (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∑ i ∈ s, q i=1) :
    ∑ i ∈ s, p i*(q i/p i)=1 := by
  refine Eq.trans (sum_congr rfl ?_) hq
  intro i hi
  have h := hp i hi
  field_simp

theorem nsy27_choose (a b x y z : ℝ) (ha : |a-x| ≤ y) (hb : |b-x| ≤ z)
    (hy : 0 ≤ y) (hz : 0 ≤ z) : |min a b-x| ≤ y+z := by
  rcases le_total a b with h | h
  · rw [min_eq_left h]
    linarith
  rw [min_eq_right h]
  linarith

theorem nsy27_cost (s : Finset ι) (a b c : ι → ℝ)
    (h : ∀ i ∈ s, |a i| ≤ b i+c i) :
    ∑ i ∈ s, a i^2 ≤ 2*(∑ i ∈ s, b i^2)+2*(∑ i ∈ s, c i^2) := by
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i hi
  have hs := pow_le_pow_left₀ (abs_nonneg (a i)) (h i hi) 2
  rw [sq_abs] at hs
  nlinarith [sq_nonneg (b i-c i)]

theorem nsy28_four (a b c d : ℝ) : (a+b+c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  nlinarith [sq_nonneg (a-b),sq_nonneg (a-c),sq_nonneg (a-d),
    sq_nonneg (b-c),sq_nonneg (b-d),sq_nonneg (c-d)]

theorem nsy29_restore (u p d : ℝ) (hu : 0 < u) : (u*p-d)/u=p-d/u := by
  field_simp

theorem nsy30_pair (x y a b : ℝ) :
    ((x+y)-(a+b))^2 ≤ 2*((x-a)^2+(y-b)^2) := by
  nlinarith [sq_nonneg ((x-a)-(y-b))]

theorem nsy31_two_orders (p q r t : ℝ) :
    (q-p)+(t-q)=t-p ∧ (r-p)+(t-r)=t-p := by constructor <;> ring

theorem nsy32_alternative (x y a b t : ℝ)
    (hxy : 2*t < x+b) (hyx : 2*t < y+a) :
    t < max x (max y (min a b)) := by
  by_contra! h
  rw [max_le_iff, max_le_iff] at h
  have ha : t < a := by linarith [h.2.1]
  have hb : t < b := by linarith [h.1]
  exact (not_lt_of_ge h.2.2) (lt_min ha hb)

theorem nsy33_reflect (p q t : ℝ) (h : p=q) (hu : t ≤ p+q) :
    t/2 ≤ p := by linarith

theorem nsy34_sequence (n : ℕ) (g h : ℕ → ℝ) :
    ((∑ i ∈ range n, h i)-(g n-g 0))^2 ≤
       (n:ℝ)*(∑ i ∈ range n, (h i - (g (i+1)-g i))^2) := by
  have h0 := sum_mul_sq_le_sq_mul_sq (range n) (fun _ => (1:ℝ))
    (fun i => h i-(g (i+1)-g i))
  simp only [one_mul, one_pow, sum_const, nsmul_eq_mul, mul_one, card_range] at h0
  rw [sum_sub_distrib, sum_range_sub] at h0
  exact h0

theorem nsy35_scalar (x m d e : ℝ) (hm : 0 ≤ m) (hx : |x| ≤ m) (hd : |d| ≤ e) :
    2*x*d ≤ 2*m*e := by
  have hh : x*d ≤ m*e := calc
    _ ≤ |x*d| := le_abs_self _
    _ = |x| * |d| := abs_mul x d
    _ ≤ m*e := mul_le_mul hx hd (abs_nonneg d) hm
  linarith

theorem nsy36_restart (n : ℕ) (x y c : ℕ → ℝ) (m : ℝ)
    (hm : 0 ≤ m) (hx : 0 ≤ x 0) (hy : y 0 ≤ m) (hyn : 0 ≤ y n)
    (hend : x n ≤ m*y n)
    (hc : ∀ j ∈ range n, c j ≤ x (j+1)-x j+2*m*(y j-y (j+1))) :
    ∑ j ∈ range n, c j ≤ 2*m^2 := by
  have h : (∑ j ∈ range n, c j) ≤ ∑ j ∈ range n,
      ((x (j+1)-2*m*y (j+1))-(x j-2*m*y j)) := by
    apply sum_le_sum
    intro j hj
    linarith [hc j hj]
  rw [sum_range_sub (fun j => x j-2*m*y j) n] at h
  nlinarith [mul_nonneg hm hyn, mul_le_mul_of_nonneg_left hy hm]

theorem nsy37_mask (p a m E : ℝ) (ha : 0 < a) (hp : p*a ≤ 1)
    (hE : E ≤ 2*m^2*p) : E ≤ 2*m^2/a := by
  rw [le_div_iff₀ ha]
  nlinarith [mul_le_mul_of_nonneg_right hE ha.le,
    mul_le_mul_of_nonneg_left hp (sq_nonneg m)]

theorem nsy37_choose (s : Finset ι) (p m : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h1 : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*(2*m i^2/max 1 (m i^2))) ≤ 2 := by
  have hb : (∑ i ∈ s, p i*(2*m i^2/max 1 (m i^2))) ≤ ∑ i ∈ s, p i*2 := by
    apply sum_le_sum
    intro i hi
    apply mul_le_mul_of_nonneg_left _ (hp i hi)
    rw [div_le_iff₀ (show 0 < max 1 (m i^2) by positivity)]
    linarith [le_max_right (1:ℝ) (m i^2)]
  simpa [← sum_mul, h1] using hb

theorem nsy38_budget (x y t : ℝ) (ht : 0 < t) :
    (x+y)^2 ≤ (1+t)*x^2+(1+1/t)*y^2 := by
  field_simp
  nlinarith [sq_nonneg (t*x-y)]

theorem nsy39_joint (I j a b c d r t : ℝ) (hI : I ≤ j+t)
    (hj : j ≤ a+c*b+t) (hb : b ≤ d+r) (hc : 0 ≤ c) :
    I ≤ a+c*d+c*r+2*t := by
  nlinarith [mul_le_mul_of_nonneg_left hb hc]

theorem nsy40_small (r l e : ℝ) (hr : 0 ≤ r) (h1 : r ≤ 1/4)
    (hl : 0 ≤ l) (he : r ≤ e/16) (hel : l ≤ e/16) :
    2/(1-r) + 2*l*(1+r)/(1-r^2)^2 ≤ 2+e := by
  have h0 : 15/16 ≤ 1-r^2 := by nlinarith
  have h2 : 2/(1-r) ≤ 2+3*r := by
    rw [div_le_iff₀ (show 0 < 1-r by linarith)]
    nlinarith
  have h3 : 2*(1+r)/(1-r^2)^2 ≤ 3 := by
    have hp : 0 < 1-r^2 := by linarith
    rw [div_le_iff₀ (pow_pos hp 2)]
    nlinarith [sq_nonneg (1-r^2-15/16)]
  rw [show 2*l*(1+r)/(1-r^2)^2=l*(2*(1+r)/(1-r^2)^2) by ring]
  linarith [mul_le_mul_of_nonneg_left h3 hl]

theorem nsy40_eta (e : ℝ) (he : 0 ≤ e) (h1 : e ≤ 1) :
    (2+e/4)*(1+e/4) ≤ 2+e := by nlinarith

theorem nsy40_compose (I j x J u t c v H r s : ℝ)
    (h1 : I ≤ j+J+6*s) (h2 : j ≤ r+s+x+c*v+t)
    (h3 : v ≤ u+H) (hc : 0 ≤ c) :
    I ≤ J+r+c*u+(x+c*H)+7*s+t := by
  linarith [mul_le_mul_of_nonneg_left h3 hc]

theorem nsy41_fees (I j t w d x y k s c : ℝ)
    (h : j=I+x+y-t-w+d) (hx : -s ≤ x) (hy : -s ≤ y)
    (ht : t ≤ k+2*s) (hw : w ≤ c+s) (hd : -s ≤ d) :
    I-j ≤ k+c+6*s := by linarith

theorem nsy41_count (u d : ℝ) : 6*u+2*u+2*u+d=10*u+d := by ring

theorem nsy42_shift (s : Finset ι) (q a b : ι → ℝ) :
    (∑ j ∈ s, (q j-b j))-(∑ j ∈ s, (q j-a j)) =
        ∑ j ∈ s, (a j-b j) := by
  simp only [sum_sub_distrib]
  ring

theorem nsy42_drift (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∀ i ∈ s, 0 < q i)
    (hp1 : ∑ i ∈ s, p i=1) (hq1 : ∑ i ∈ s, q i=1) :
    0 ≤ ∑ i ∈ s, p i*(Real.log (p i)-Real.log (q i)) := by
  have h : (∑ i ∈ s, (p i-q i)) ≤
      ∑ i ∈ s, p i*(Real.log (p i)-Real.log (q i)) := by
    apply sum_le_sum
    intro i hi
    nlinarith [nsy13_klroot (q i) (p i) (hq i hi) (hp i hi),
      sq_nonneg (Real.sqrt (p i)-Real.sqrt (q i))]
  simpa only [sum_sub_distrib, hp1, hq1, sub_self] using h

/-- s 是首次过门的前缀，t 是终叶。w 为各个前缀在叶上的联合质量。 -/
theorem nsy43_first {κ : Type*} (s : Finset ι) (t : Finset κ)
    (w : ι → κ → ℝ) (p f : κ → ℝ) (u : ℝ)
    (hw : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ w i j)
    (ht : ∀ j ∈ t, ∑ i ∈ s, w i j ≤ p j)
    (hm : ∀ i ∈ s, u*(∑ j ∈ t, w i j) ≤ ∑ j ∈ t, w i j*f j) :
    u*(∑ i ∈ s, ∑ j ∈ t, w i j) ≤ ∑ j ∈ t, p j*max (f j) 0 := by
  rw [mul_sum]
  refine (sum_le_sum hm).trans ?_
  rw [sum_comm]
  apply sum_le_sum
  intro j hj
  rw [← sum_mul]
  have h0 := sum_nonneg (s := s) (f := fun i => w i j) fun i hi => hw i hi j hj
  exact (mul_le_mul_of_nonneg_left (le_max_left (f j) 0) h0).trans
    (mul_le_mul_of_nonneg_right (ht j hj) (le_max_right (f j) 0))

theorem nsy44_skip [DecidableEq ι] (s t : Finset ι) (f : ι → ℝ) (c x z : ℝ)
    (ht : t ⊆ s) (h : ∑ i ∈ s, f i ≤ c+x) (hm : -z ≤ ∑ i ∈ s \ t, f i) :
    ∑ i ∈ t, f i ≤ c+x+z := by
  linarith [sum_sdiff ht (f := f)]

theorem nsy44_sign (s : Finset ι) (A : ι → ℝ) (S U I B : ℝ)
    (h : S+U-I=(∑ i ∈ s, A i)+B) :
    I-S ≤ |U|+(∑ i ∈ s, max (-A i) 0)+max (-B) 0 := by
  have h0 := sum_le_sum (s := s) (f := fun i => -A i)
    (g := fun i => max (-A i) 0) (fun i _ => le_max_left _ _)
  rw [sum_neg_distrib] at h0
  linarith [le_abs_self U, le_max_left (-B) 0]

theorem nsy46_move (l L a t u : ℝ) (hl : 0 < l) (hL : 0 < L) (ha : 0 < a)
    (ht1 : t < 1) (haL : a ≤ L) (h : Real.log L-Real.log l ≤ u) :
    t*Real.exp (-u)*a < l := by
  have h0 : Real.exp (-u)*L ≤ l := by
    calc
      _ = Real.exp (-u+Real.log L) := by rw [Real.exp_add, Real.exp_log hL]
      _ ≤ Real.exp (Real.log l) := Real.exp_le_exp.mpr (by linarith)
      _ = _ := Real.exp_log hl
  rw [mul_assoc]
  exact (mul_lt_of_lt_one_left (by positivity) ht1).trans_le
    ((mul_le_mul_of_nonneg_left haL (Real.exp_pos _).le).trans h0)

theorem nsy46_price (r w A T : ℝ) (hw : 0 < w) (hT : 0 < T)
    (ha : r/w ≤ A) : 2*r/max 1 (A/T) ≤ 2*T*w := by
  rw [div_le_iff₀ (show 0 < max 1 (A/T) by positivity)]
  have hs := (div_le_iff₀ hT).mp (le_max_right (1:ℝ) (A/T))
  linarith [(div_le_iff₀ hw).mp ha, mul_le_mul_of_nonneg_right hs hw.le]

theorem nsy46_menu (s : Finset ι) (r w A c : ι → ℝ) (T : ℝ)
    (hT : 0 < T) (hw : ∀ m ∈ s, 0 < w m)
    (h1 : ∑ m ∈ s, w m ≤ 1) (ha : ∀ m ∈ s, r m/w m ≤ A m)
    (hc : ∀ m ∈ s, c m ≤ 2*r m/max 1 (A m/T)) :
    ∑ m ∈ s, c m ≤ 2*T := by
  refine le_trans (b := ∑ m ∈ s, 2*T*w m) (sum_le_sum ?_) ?_
  · intro m hm
    exact (hc m hm).trans (nsy46_price _ _ _ _ (hw m hm) hT (ha m hm))
  rw [← mul_sum]
  exact mul_le_of_le_one_right (by positivity) h1

theorem nsy47_hilbert (s : Finset ι) (d h b c : ι → ℝ) (t : ℝ)
    (ht : 0 < t) (hd : ∀ i ∈ s, d i=h i+b i+c i) :
    ∑ i ∈ s, d i^2 ≤ (1+t)*(∑ i ∈ s, h i^2) +
        2*(1+1/t)*((∑ i ∈ s, b i^2)+(∑ i ∈ s, c i^2)) := by
  rw [← sum_add_distrib, mul_sum, mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i hi
  rw [hd i hi, add_assoc]
  have hs : (b i+c i)^2 ≤ 2*(b i^2+c i^2) := by nlinarith [sq_nonneg (b i-c i)]
  linarith [nsy38_budget (h i) (b i+c i) t ht,
    mul_le_mul_of_nonneg_left hs (show 0 ≤ 1+1/t by positivity)]

theorem nsy47_choice (s : Finset ι) (hs : s.Nonempty) (x : ι → ℝ) (d a b : ℝ)
    (h : ∀ i ∈ s, d ≤ a*x i+b) : d ≤ a*s.inf' hs x+b := by
  obtain ⟨i, hi, he⟩ := Finset.exists_mem_eq_inf' (s := s) hs x
  rw [he]
  exact h i hi

theorem nsy47_combine (s : Finset ι) (S L V D W E : ι → ℝ) (I z a b : ℝ)
    (ha : 0 ≤ a) (h0 : I ≤ (∑ i ∈ s, S i)+z)
    (hs : ∀ i ∈ s, S i ≤ L i+a*V i+W i)
    (hv : ∀ i ∈ s, V i ≤ b*D i+E i) :
    I ≤ (∑ i ∈ s, L i)+a*b*(∑ i ∈ s, D i)+
        (∑ i ∈ s, (W i+a*E i))+z := by
  refine h0.trans (add_le_add_left ?_ _)
  rw [mul_sum, ← sum_add_distrib, ← sum_add_distrib]
  apply sum_le_sum
  intro i hi
  linarith [hs i hi, mul_le_mul_of_nonneg_left (hv i hi) ha]

theorem nsy49_gap (I v e R : ℝ) (he : 0 < e) (hv : 0 ≤ v) (hI : v < I)
    (h : R < (1/2-e)*I) : e*v < I-(2+e)*R := by
  nlinarith [mul_lt_mul_of_pos_left h (show 0 < 2+e by positivity),
    mul_lt_mul_of_pos_left hI he, mul_nonneg (sq_nonneg e) (hv.trans hI.le)]

theorem nsy50_weights (n : ℕ) :
    ∑ m ∈ range n, 1/(((m:ℝ)+1)*(m+2)) = 1-1/((n:ℝ)+1) := by
  have hx : (∑ m ∈ range n, 1/(((m:ℝ)+1)*(m+2))) =
      ∑ m ∈ range n, (-(1:ℝ)/((↑(m+1:ℕ):ℝ)+1)-(-(1:ℝ)/((m:ℝ)+1))) := by
    apply sum_congr rfl
    intro m _
    push_cast
    field_simp
    ring
  rw [hx, sum_range_sub (fun m => -(1:ℝ)/((m:ℝ)+1))]
  push_cast
  ring

end Synergy227

#print axioms Synergy227.nsy2_chain
#print axioms Synergy227.nsy2_lower
#print axioms Synergy227.nsy3_update
#print axioms Synergy227.nsy4_super
#print axioms Synergy227.nsy7_change
#print axioms Synergy227.nsy9_weight
#print axioms Synergy227.nsy9_step
#print axioms Synergy227.nsy9_activation
#print axioms Synergy227.nsy10_sum
#print axioms Synergy227.nsy10_stopped
#print axioms Synergy227.nsy11_after
#print axioms Synergy227.nsy11_integrate
#print axioms Synergy227.nsy12_fourth
#print axioms Synergy227.nsy13_klroot
#print axioms Synergy227.nsy13_caproot
#print axioms Synergy227.nsy13_capupper
#print axioms Synergy227.nsy13_pre
#print axioms Synergy227.nsy13_rank
#print axioms Synergy227.nsy14_den
#print axioms Synergy227.nsy14_weak
#print axioms Synergy227.nsy15_supp
#print axioms Synergy227.nsy16_predict
#print axioms Synergy227.nsy18_residual
#print axioms Synergy227.nsy19_ratio
#print axioms Synergy227.nsy20_joint
#print axioms Synergy227.nsy21_cross
#print axioms Synergy227.nsy23_count
#print axioms Synergy227.nsy24_subset
#print axioms Synergy227.nsy25_report
#print axioms Synergy227.nsy25_regret
#print axioms Synergy227.nsy27_choose
#print axioms Synergy227.nsy27_cost
#print axioms Synergy227.nsy28_four
#print axioms Synergy227.nsy29_restore
#print axioms Synergy227.nsy30_pair
#print axioms Synergy227.nsy31_two_orders
#print axioms Synergy227.nsy32_alternative
#print axioms Synergy227.nsy33_reflect
#print axioms Synergy227.nsy34_sequence
#print axioms Synergy227.nsy35_scalar
#print axioms Synergy227.nsy36_restart
#print axioms Synergy227.nsy37_mask
#print axioms Synergy227.nsy37_choose
#print axioms Synergy227.nsy38_budget
#print axioms Synergy227.nsy39_joint
#print axioms Synergy227.nsy40_small
#print axioms Synergy227.nsy40_eta
#print axioms Synergy227.nsy40_compose
#print axioms Synergy227.nsy41_fees
#print axioms Synergy227.nsy41_count
#print axioms Synergy227.nsy42_shift
#print axioms Synergy227.nsy42_drift
#print axioms Synergy227.nsy43_first
#print axioms Synergy227.nsy44_skip
#print axioms Synergy227.nsy44_sign
#print axioms Synergy227.nsy46_move
#print axioms Synergy227.nsy46_price
#print axioms Synergy227.nsy46_menu
#print axioms Synergy227.nsy47_hilbert
#print axioms Synergy227.nsy47_choice
#print axioms Synergy227.nsy47_combine
#print axioms Synergy227.nsy49_gap
#print axioms Synergy227.nsy50_weights
