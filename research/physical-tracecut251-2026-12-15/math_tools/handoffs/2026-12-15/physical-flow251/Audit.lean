import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite identities for FLO. The bridge measures, operator bounds and limits
   are treated in the accompanying mathematical argument. -/
noncomputable section
namespace Flow251
open Finset Real
variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}

/- Same start slice and the two tails of the cocycle. -/
theorem conditional_ratio (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hd : 0 < d) (he : 0 < e) (hf : 0 < f) :
    (a*b*c/f) / (a*d*e*c/(f*h)) = b*h/(d*e) := by
  by_cases hh : h = 0
  · simp [hh]
  field_simp

theorem tail_lift (hx : x ≤ f+exp w*y) (hy : y ≤ exp (-(2*w))) :
    x ≤ f+exp (-w) := by
  have h := mul_le_mul_of_nonneg_left hy (exp_pos w).le
  rw [← exp_add, show w + -(2*w) = -w by ring] at h
  linarith

theorem reverse_tail (he : x*exp w ≤ 1) : x ≤ exp (-w) := by
  rw [exp_neg, ← one_div, le_div_iff₀ (exp_pos w)]
  exact he

theorem telescope (m : ℕ) (A b : ℕ → ℝ)
    (ha : ∀ i < m, |A (i+1)-A i-b i| ≤ w) :
    |A m-A 0-∑ i ∈ range m, b i| ≤ m*w := by
  induction m with
  | zero => simp
  | succ m ih =>
    have hi := ih fun i hi => ha i (by omega)
    rw [sum_range_succ, Nat.cast_succ,
        show A (m+1)-A 0-((∑ i ∈ range m, b i)+b m) =
          (A m-A 0-∑ i ∈ range m, b i)+(A (m+1)-A m-b m) by ring]
    exact (abs_add_le _ _).trans (by linarith [ha m (by omega)])

theorem bridge_cancel :
    (e-b)+(e-a-b-c)-(e-a-b)-(e-b-c)=0 := by ring

theorem four_residual (ha : |a| ≤ w) (hb : |b| ≤ w)
    (hc : |c| ≤ w) (hd : |d| ≤ w) : |a+b-c-d| ≤ 4*w := by
  rw [abs_le] at *
  constructor <;> linarith

/- Quantile rectangles and truncated rows. -/
theorem strip_sum (M : ℕ) (y : ℕ → ℝ) :
    ∑ j ∈ range M, (d+c*(y j-y (j+1))) = M*d+c*(y 0-y M) := by
  induction M with
  | zero => simp
  | succ m ih =>
    rw [sum_range_succ, ih, Nat.cast_succ]
    ring

theorem cut_bound (ha : 1 ≤ m) (hb : m^2 ≤ n) (hc : n ≤ m^2+1) :
    n*(1/m^3)+m/n ≤ 3/m := by
  have hm : 0 < m := by linarith
  have hn : 0 < n := lt_of_lt_of_le (by positivity) hb
  have h₁ : n*(1/m^3) ≤ 2/m := by
    field_simp
    nlinarith
  have h₂ : m/n ≤ 1/m := by
    rw [div_le_div_iff₀ hn hm]
    nlinarith
  exact (add_le_add h₁ h₂).trans_eq (by ring)

theorem row_norm {ι : Type*} (S : Finset ι) (p q : ι → ℝ)
    (hp : ∀ j ∈ S, 0 ≤ p j) (hc : ∀ j ∈ S, p j ≤ c*q j) :
    ∑ j ∈ S, p j ^ 2 ≤ c * ∑ j ∈ S, p j*q j := by
  rw [mul_sum]
  refine sum_le_sum fun j hj => ?_
  nlinarith [mul_le_mul_of_nonneg_left (hc j hj) (hp j hj)]

theorem three_bridge (hlow : 0 ≤ l) (hl : l ≤ 1) (hw : 0 ≤ w)
    (ha : e-x-y-z-2*w ≤ a) (hb : b ≤ e-2*x+2*w) (hc : c ≤ e-2*z+2*w)
    (hd : a-24*w ≤ l*(b+c)/2) (he : l*(e-x-z) ≤ m*(e-x-z)+w) :
    e-x-y-z ≤ m*(e-x-z)+30*w := by
  have h₁ := mul_le_mul_of_nonneg_left hb hlow
  have h₂ := mul_le_mul_of_nonneg_left hc hlow
  nlinarith [mul_le_mul_of_nonneg_right hl hw]

theorem local_residual (hn : 2 < n)
    (he : e-x-y-z ≤ (n-3)/(n-2)*(e-x-z)+w) :
    -(n-2)*w ≤ x+(n-2)*y+z-e := by
  have hd : 0 < n-2 := by linarith
  rw [← sub_le_iff_le_add, div_mul_eq_mul_div, le_div_iff₀ hd] at he
  linarith

theorem cycle_zero {ι : Type*} [Fintype ι] (σ : Equiv.Perm ι) (b : ι → ℝ)
    (hn : (Fintype.card ι : ℝ)=n) (he : ∑ i, b i=e) :
    ∑ i, (b i+(n-2)*b (σ i)+b (σ (σ i))-e)=0 := by
  have hs := Equiv.sum_comp σ b
  have ht := Equiv.sum_comp σ (fun i => b (σ i))
  simp only [sum_sub_distrib, sum_add_distrib, ← mul_sum, ht, hs, he,
             sum_const, card_univ, nsmul_eq_mul, hn]
  ring

theorem zero_sum_upper {ι : Type*} (S : Finset ι) (D : ι → ℝ)
    (hs : ∑ j ∈ S, D j=0) (hb : ∀ j ∈ S, -a ≤ D j) (j : ι) (hj : j ∈ S) :
    D j+a ≤ S.card*a := by
  have h := single_le_sum (f := fun i => D i+a)
    (fun i hi => by linarith [hb i hi]) hj
  rw [sum_add_distrib, hs, zero_add, sum_const, nsmul_eq_mul] at h
  exact h

theorem shift_residual (hg : n*g=e) :
    (x-g)+(n-2)*(y-g)+(z-g) = x+(n-2)*y+z-e := by linarith

theorem dominant (hx : |x| ≤ |y|) (hz : |z| ≤ |y|) (hn : 2 ≤ n)
    (hd : |x+(n-2)*y+z| ≤ m) :
    (n-4)*|y| ≤ m := by
  have h₁ : |(n-2)*y| ≤ |x+(n-2)*y+z|+|x+z| := by
    have h₂ := abs_sub_le (x+(n-2)*y+z) 0 (x+z)
    rw [sub_zero, zero_sub, abs_neg, show x+(n-2)*y+z-(x+z)=(n-2)*y by ring] at h₂
    exact h₂
  rw [abs_mul, abs_of_nonneg (by linarith : 0 ≤ n-2)] at h₁
  linarith [abs_add_le x z]

theorem slope_bound (hn : 8 ≤ n) (hw : 0 ≤ w) (he : (n-4)*x ≤ 30*n^3*w) :
    x ≤ 60*n^2*w := by
  apply le_of_mul_le_mul_left _ (show 0 < n-4 by linarith)
  have h : 0 ≤ 30*n^2*w*(n-8) := by
    exact mul_nonneg (by positivity) (by linarith)
  linarith

/- Pointwise positivity supplies an interval of small values. -/
theorem geometric_overlap {ι : Type*} (S : Finset ι) (P Q W : ι → ℝ)
    (hp : ∀ i ∈ S, 0 ≤ P i) (hq : ∀ i ∈ S, 0 ≤ Q i)
    (hw : ∀ i ∈ S, 0 ≤ W i) (he : ∀ i ∈ S, W i ^ 2 = P i*Q i) :
    (∑ i ∈ S, P i*Q i)^2 ≤ (∑ i ∈ S, W i*P i)*(∑ i ∈ S, W i*Q i) := by
  apply sum_sq_le_sum_mul_sum_of_sq_le_mul S
    (fun i hi => mul_nonneg (hw i hi) (hp i hi))
    (fun i hi => mul_nonneg (hw i hi) (hq i hi))
  intro i hi
  rw [mul_mul_mul_comm (W i) (P i) (W i) (Q i), ← pow_two, he i hi, pow_two]

theorem geometric_point (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (he : x^2=a*b) (hf : y^2=c*d) :
    2*(x*y) ≤ a*d+c*b := by
  apply two_mul_le_add_of_sq_le_mul (mul_nonneg ha hd) (mul_nonneg hc hb)
  rw [mul_pow, he, hf]
  exact le_of_eq (by ring)

theorem geometric_kernel {ι : Type*} (S : Finset ι) (P Q W : ι → ℝ)
    (K : ι → ι → ℝ) (hp : ∀ i ∈ S, 0 ≤ P i) (hq : ∀ i ∈ S, 0 ≤ Q i)
    (he : ∀ i ∈ S, W i ^ 2=P i*Q i)
    (hk : ∀ i ∈ S, ∀ j ∈ S, 0 ≤ K i j)
    (hs : ∀ i j, K i j = K j i) :
    ∑ i ∈ S, ∑ j ∈ S, K i j*(W i*W j) ≤
      ∑ i ∈ S, ∑ j ∈ S, K i j*(P i*Q j) := by
  have h : 2*(∑ i ∈ S, ∑ j ∈ S, K i j*(W i*W j)) ≤
      ∑ i ∈ S, ∑ j ∈ S, (K i j*(P i*Q j)+K j i*(P j*Q i)) := by
    rw [mul_sum]
    refine sum_le_sum fun i hi => ?_
    rw [mul_sum]
    refine sum_le_sum fun j hj => ?_
    have h₁ := geometric_point (hp i hi) (hq i hi) (hp j hj) (hq j hj) (he i hi) (he j hj)
    rw [hs j i]
    linarith [mul_le_mul_of_nonneg_left h₁ (hk i hi j hj)]
  have h₂ : (∑ i ∈ S, ∑ j ∈ S, K j i*(P j*Q i)) =
            ∑ i ∈ S, ∑ j ∈ S, K i j*(P i*Q j) := sum_comm
  simp only [sum_add_distrib, h₂] at h
  linarith

theorem spectral_pair {ι : Type*} (S : Finset ι) (u w : ι → ℝ)
    (hu : ∑ i ∈ S, u i ^ 2 ≤ 1) (hw : ∑ i ∈ S, w i ^ 2 ≤ t) :
    (∑ i ∈ S, w i*u i)^2 ≤ t := by
  have h₁ := sum_mul_sq_le_sq_mul_sq S w u
  exact h₁.trans ((mul_le_of_le_one_right
    (sum_nonneg (fun i _ => sq_nonneg (w i))) hu).trans hw)

theorem square_propagate (ha : z^2 ≤ a*b) (hb : a^2 ≤ t) (hc : b^2 ≤ t) :
    z^2 ≤ t := by nlinarith [sq_nonneg (a-b)]

theorem overlap_lengths (ht : 0 < t) (ha : 5*t/8 ≤ z) (hb : z ≤ 7*t/8) :
    0 ≤ t-z ∧ 0 ≤ 2*z-t ∧ (t-z)/2+(2*z-t)/2=z/2 := by
  refine ⟨?_, ?_, ?_⟩ <;> linarith

theorem factorial_strip (hn : 2 ≤ n) (he : e ≤ 3)
    (hl : 0 ≤ l) :
    16*n*l*e ≤ 100*l*(n-1) := by
  have h : 16*n*e ≤ 100*(n-1) := by
    nlinarith [mul_le_mul_of_nonneg_left he (by linarith : 0 ≤ n)]
  linarith [mul_le_mul_of_nonneg_right h hl]

theorem interpolation_exp (hn : 8*n^2*b*w ≤ x) (hn' : x ≤ 9*n^2*b*w)
    (hp : 0 < n) :
    4*b*w ≤ x/(2*n^2) ∧ n*x-40*n^3*b*w/2 ≤ -11*n^3*b*w := by
  constructor
  · rw [le_div_iff₀ (by positivity : 0 < 2*n^2)]
    linarith
  · linarith [mul_le_mul_of_nonneg_left hn' hp.le]

theorem off_time (hw : 0 ≤ w) (hb : 0 ≤ b) (he : -d*w < a-(n-t)*g-b*w) :
    (n-t)*g-d*w ≤ a := by linarith [mul_nonneg hb hw]

/- The total time and all endpoint factors cancel. -/
theorem movement (ha : a ≤ (n-x)*g+b) (hc : c ≤ (n-y)*g+b)
    (hu : (n-y)*g-d ≤ u) (hv : (n-x)*g-d ≤ v) :
    a+c-u-v ≤ 2*(b+d) := by linarith

theorem crossed_negative (ha : (n-x)*g-d ≤ a) (hc : (n-l)*g-b ≤ c)
    (hu : u ≤ (n-(l-t))*g+b) (hv : v ≤ (n-(t+x))*g+b) :
    -(a+c-u-v) ≤ d+3*b := by linarith

theorem swap_budget (hs : d-e ≤ p) (ha : p ≤ x+v*e) (hb : x ≤ n^2*(f+h)+z) :
    d-(1+v)*e ≤ n^2*(f+h)+z := by linarith

theorem conditional_split :
    a-b-c=(a+d-b-e)+(e-d-c) := by ring

theorem one_base (hc : c ≤ b) (he : d ≤ e) : a+d-b-e ≤ a-c := by linarith

theorem short_return (ha : a-b ≤ x*y) (hc : d ≤ c) :
    a+d-b-c ≤ x*y := by linarith

/- Arbitrary signed row fits at one fixed starting slice. -/
theorem basis_coefficient (hu : 0 < u) (hv : |v| * u ≤ u) : |v| ≤ 1 := by
  apply le_of_mul_le_mul_right _ hu
  simpa using hv

theorem signed_row (hq : 0 ≤ q) (hr : q ≤ 1)
    (he : p-t*q ≤ e) (hf : t*(1-q)-(1-p) ≤ e) : p-q ≤ e := by
  rcases le_total t 1 with h | h
  · linarith [mul_le_mul_of_nonneg_right h hq]
  · linarith [mul_le_mul_of_nonneg_right h (sub_nonneg.mpr hr)]

theorem column_sum {ι κ : Type*} (S : Finset ι) (T : Finset κ)
    (p : ι → ℝ) (u : κ → ℝ) (I : ι → κ → ℝ)
    (hu : ∀ j ∈ T, 0 ≤ u j) (hc : ∑ j ∈ T, u j = 1)
    (hv : ∀ j ∈ T, ∑ i ∈ S, p i * I i j ≤ q) :
    ∑ i ∈ S, p i * ∑ j ∈ T, I i j * u j ≤ q := by
  simp only [mul_sum, ← mul_assoc]
  rw [sum_comm]
  calc
    _ ≤ ∑ j ∈ T, q * u j := by
      refine sum_le_sum fun j hj => ?_
      rw [← sum_mul]
      exact mul_le_mul_of_nonneg_right (hv j hj) (hu j hj)
    _ = q := by rw [← mul_sum, hc, mul_one]

theorem signed_average {ι : Type*} (S : Finset ι) (p q e : ι → ℝ)
    (he : ∀ i ∈ S, p i-q i ≤ e i) (hq : ∑ i ∈ S, q i ≤ a) :
    (∑ i ∈ S, p i)-a ≤ ∑ i ∈ S, e i := by
  have hh := sum_le_sum he
  rw [sum_sub_distrib] at hh
  linarith

theorem spectral_tail (ha : 0 ≤ a) (he : p-b ≤ a) (hs : a^2 ≤ s) :
    (max (p-b) 0)^2 ≤ s := by
  have hm := max_le he ha
  have hz : 0 ≤ max (p-b) 0 := le_max_right _ _
  nlinarith

/- Gaussian comparison. -/
theorem mean_subtract (ha : 0 < a) (hb : a < 1) :
    (a*(1-a^4)-a^2*(1-a^2))/(1-a^6)=a/(1+a+a^2) := by
  have h₁ : 0 < 1-a^6 := sub_pos.mpr (pow_lt_one₀ ha.le hb (by decide))
  have h₂ : 0 < 1+a+a^2 := by positivity
  rw [div_eq_div_iff h₁.ne' h₂.ne']
  ring

theorem conditional_normal (hw : 0 < w) (he : w^2=v) :
    ((x+w*z)^2-(w*z)^2)/(2*v)=x^2/(2*v)+(x/w)*z := by
  rw [← he]
  field_simp
  ring

theorem endpoint_variance (hb : a < 1) (hd : c < 1) :
    (1+a)/(1-a)+(1+c)/(1-c)=2*(1-a*c)/((1-a)*(1-c)) := by
  have h₁ : 0 < 1-a := by linarith
  have h₂ : 0 < 1-c := by linarith
  field_simp
  ring

theorem affinity_exponent :
    -(x^2/2+x*y)/2-y^2/2=-(y+x/2)^2/2-x^2/8 := by ring

theorem band_test (hc : p*a ≤ b) (hd : b ≤ a*q) (hp : 0 < a) : p ≤ q := by
  apply le_of_mul_le_mul_right _ hp
  linarith

#print axioms conditional_ratio
#print axioms tail_lift
#print axioms reverse_tail
#print axioms telescope
#print axioms bridge_cancel
#print axioms four_residual
#print axioms strip_sum
#print axioms cut_bound
#print axioms row_norm
#print axioms three_bridge
#print axioms local_residual
#print axioms cycle_zero
#print axioms zero_sum_upper
#print axioms shift_residual
#print axioms dominant
#print axioms slope_bound
#print axioms geometric_overlap
#print axioms geometric_point
#print axioms geometric_kernel
#print axioms spectral_pair
#print axioms square_propagate
#print axioms overlap_lengths
#print axioms factorial_strip
#print axioms interpolation_exp
#print axioms off_time
#print axioms movement
#print axioms crossed_negative
#print axioms swap_budget
#print axioms conditional_split
#print axioms one_base
#print axioms short_return
#print axioms basis_coefficient
#print axioms signed_row
#print axioms column_sum
#print axioms signed_average
#print axioms spectral_tail
#print axioms mean_subtract
#print axioms conditional_normal
#print axioms endpoint_variance
#print axioms affinity_exponent
#print axioms band_test

end Flow251
