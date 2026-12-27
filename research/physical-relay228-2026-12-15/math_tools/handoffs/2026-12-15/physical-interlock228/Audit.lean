import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! 第 228 轮 NIL。方格、标签、残余永久式和一维极值中的有限步骤。 -/
noncomputable section
namespace Interlock228
open Finset

variable {ι κ : Type*}

theorem gram_reorder (s : Finset ι) (t : Finset κ)
    (x : ι → ℝ) (v : ι → κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, x i*x j*(∑ k ∈ t, v i k*v j k)) =
    ∑ k ∈ t, (∑ i ∈ s, x i*v i k)^2 := by
  simp only [mul_sum]
  simp_rw [sum_comm (s := s) (t := t)]
  apply sum_congr rfl
  intro k _
  rw [pow_two, sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  apply sum_congr rfl
  intro j _
  ring

theorem gram_nonneg (s : Finset ι) (t : Finset κ)
    (x : ι → ℝ) (v : ι → κ → ℝ) :
    0 ≤ ∑ i ∈ s, ∑ j ∈ s, x i*x j*(∑ k ∈ t, v i k*v j k) := by
  rw [gram_reorder]
  exact sum_nonneg fun _ _ => sq_nonneg _

theorem diagonal_both (s : Finset ι) (f y b x : ι → ι → ℝ) :
    (∑ i ∈ s, ∑ l ∈ s, (∑ j ∈ s, f i j*y j l)*(∑ k ∈ s, x i k*b k l)) =
    ∑ j ∈ s, ∑ k ∈ s, (∑ i ∈ s, f i j*x i k)*(∑ l ∈ s, y j l*b k l) := by
  simp only [sum_mul]
  simp only [mul_sum]
  conv_lhs =>
    arg 2
    ext i
    rw [sum_comm]
  rw [sum_comm]
  apply sum_congr rfl
  intro j _
  conv_lhs =>
    arg 2
    ext i
    rw [sum_comm]
  rw [sum_comm]
  apply sum_congr rfl
  intro k _
  apply sum_congr rfl
  intro i _
  apply sum_congr rfl
  intro l _
  ring

theorem moment_split (d s : ℝ) (hs : s ≠ 0) :
    d^2/s-1-2*(d/s-1)=d*(d-2)/s+1 := by
  field_simp
  ring

theorem mix_weights (d r s c : ℝ) (hd : d ≠ 1) (hc : c ≠ 0) :
    let p := r^2/c
    let q := 2*(r-p*s)/(d-1)
    p*c=r^2 ∧ p*s+q*(d-1)/2=r := by
  have h : d-1 ≠ 0 := sub_ne_zero.mpr hd
  constructor <;> field_simp
  ring

theorem mix_positive (r t p : ℝ) (h : p*t < r) (d : ℝ)
    (hd : 1 < d) : 0 < 2*(r-p*t)/(d-1) := by
  have : 0 < r-p*t := sub_pos.mpr h
  have : 0 < d-1 := sub_pos.mpr hd
  positivity

theorem mix_without_star (p q s r : ℝ)
    (h : p*s+(q/2)*(1:ℝ)=r) (hp : 0 ≤ p*s) (hq : 0 < q) :
    (p*s)^2 < r^2 := by
  have hs : p*s < r := by linarith
  nlinarith

theorem separated_pair (s : Finset ι) (t : Finset κ)
    (p a b : ι → ℝ) (q c d : κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, p i*q j*(a i*c j)*(b i*d j)) =
    (∑ i ∈ s, p i*a i*b i)*(∑ j ∈ t, q j*c j*d j) := by
  rw [sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  apply sum_congr rfl
  intro j _
  ring

theorem path_step (s : Finset ι) (h : ι → ι → ℝ)
    (a b u : ℝ) (hu : 0 < u)
    (hc : (∑ i ∈ s, ∑ k ∈ s, ∑ j ∈ s, ∑ l ∈ s,
      h i k*h j l*h i j*h k l)=u) :
    (∑ i ∈ s, ∑ k ∈ s, ∑ j ∈ s, ∑ l ∈ s,
      (a*h i k)*(b*h j l)*h i j*h k l)/u = a*b := by
  apply (div_eq_iff hu.ne').mpr
  conv_rhs => rw [← hc]
  simp only [mul_sum]
  repeat' first | apply sum_congr rfl; intro t ht | ring

theorem norm_rectangle (p h : ℕ) :
    (p+1)*(h+1) = p*h+p+h+1 := by ring

theorem rank_one_square (s : Finset ι) (p u : ι → ℝ) (x y : ℝ)
    (h : ∑ i ∈ s, p i*(u i)^2=1) :
    (∑ i ∈ s, p i*(x*u i)*(u i*y))=x*y := by
  conv_rhs => rw [← mul_one (x*y), ← h]
  rw [mul_sum]
  apply sum_congr rfl
  intro i _
  ring

theorem mirror_pair (s : Finset ι) (p u v : ι → ℝ) (a b : ℝ)
    (h : ∑ i ∈ s, p i*u i*v i=a) :
    (∑ i ∈ s, p i*(b*u i)*v i)=b*a := by
  rw [← h, mul_sum]
  apply sum_congr rfl
  intro i _
  ring

theorem row_scale (d a : ℝ) (hd : 0 < d) (ha : 1 < a) :
    1+(d*((a-1)/(a+d-1)))/(1-(a-1)/(a+d-1))=a := by
  have hp : 0 < a+d-1 := by linarith
  have h : 0 < 1-(a-1)/(a+d-1) := by
    apply sub_pos.mpr
    rw [div_lt_one hp]; linarith
  rw [show 1-(a-1)/(a+d-1)=d/(a+d-1) by field_simp; ring]
  field_simp
  ring

theorem diag_trace (d a : ℝ) :
    (a+d-1)^2+(d-1)*(a-1)^2=d*(a^2+d-1) := by ring

theorem mirror_diag (a t d : ℝ) (ha : 1 ≤ a) (ht : t ≤ 1) (hd : 0 < d) :
    t*a ≤ 1+(a-1)*(t+(1-t)/d) := by
  have h : 0 ≤ (a-1)*((1-t)/d) :=
    mul_nonneg (sub_nonneg.mpr ha) (div_nonneg (sub_nonneg.mpr ht) hd.le)
  nlinarith

theorem row_dot_bound (s : Finset ι) (v w : ι → ℝ) (z : ℝ)
    (hv : ∑ i ∈ s, (v i)^2 ≤ z) (hw : ∑ i ∈ s, (w i)^2 ≤ z) :
    ∑ i ∈ s, v i*w i ≤ z := by
  have h := sum_le_sum (s := s)
    (f := fun i => 2*(v i*w i)) (g := fun i => (v i)^2+(w i)^2)
    (fun i _ => by nlinarith [sq_nonneg (v i-w i)])
  rw [← mul_sum, sum_add_distrib] at h
  linarith

theorem label_scalar (p q : ℝ) (hp : 0 ≤ p) (hp1 : p ≤ 1)
    (hq : 0 ≤ q) (hq1 : q ≤ 1) : 3*p*q-p-q ≤ (p*q)^2 := by
  have a := mul_le_mul_of_nonneg_right (mul_le_of_le_one_right hq hp1)
    (sub_nonneg.mpr hp1)
  have b := mul_le_mul_of_nonneg_right (mul_le_of_le_one_right hp hq1)
    (sub_nonneg.mpr hq1)
  have c := mul_nonneg (mul_nonneg hp hq)
    (mul_nonneg (sub_nonneg.mpr hp1) (sub_nonneg.mpr hq1))
  nlinarith

theorem label_sum (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i ∧ p i ≤ 1)
    (hq : ∀ i ∈ s, 0 ≤ q i ∧ q i ≤ 1)
    (hp1 : ∑ i ∈ s, p i=1) (hq1 : ∑ i ∈ s, q i=1) :
    3*(∑ i ∈ s, p i*q i)-2 ≤ ∑ i ∈ s, (p i*q i)^2 := by
  have h := sum_le_sum (s := s)
    (fun i hi => label_scalar (p i) (q i) (hp i hi).1 (hp i hi).2 (hq i hi).1 (hq i hi).2)
  simp only [sum_sub_distrib, hp1, hq1, mul_assoc, ← mul_sum] at h
  linarith

theorem label_mean (s : Finset ι) (p x y : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hp1 : ∑ i ∈ s, p i=1)
    (h : ∀ i ∈ s, 3*x i-2 ≤ y i) :
    3*(∑ i ∈ s, p i*x i)-2 ≤ ∑ i ∈ s, p i*y i := by
  have h' := sum_le_sum (s := s)
    (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi))
  simp_rw [mul_sub, mul_left_comm (p _) 3, sum_sub_distrib, ← mul_sum, ← sum_mul, hp1] at h'
  linarith

theorem diagonal_extract (s : Finset ι) (v : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ v i) :
    ∑ i ∈ s, (v i)^2 ≤ (∑ i ∈ s, v i)^2 := by
  rw [pow_two, mul_sum]
  apply sum_le_sum
  intro i hi
  rw [pow_two]
  exact mul_le_mul_of_nonneg_right (single_le_sum h hi) (h i hi)

theorem transpose_factor (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (q : κ → ℝ) (u : ι → ℝ) (v : κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, p i*q j*(u i*v j)^2) =
      (∑ i ∈ s, p i*(u i)^2)*(∑ j ∈ t, q j*(v j)^2) := by
  rw [sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  apply sum_congr rfl
  intro j _
  ring

theorem conditional_fee (k t z s x y : ℝ)
    (hk : 0 ≤ k) (ht : 0 ≤ t) (hz : 0 < z)
    (hx : 0 < x) (hy : 0 < y) (hxs : x ≤ s) (hys : y ≤ s) :
    k*t*z/s^2 ≤ (k*t/z)/((x/z)*(y/z)) := by
  have hs := hx.trans_le hxs
  have h : x*y ≤ s^2 := by
    rw [pow_two]
    exact mul_le_mul hxs hys hy.le hs.le
  calc
    _ ≤ k*t*z/(x*y) := div_le_div_of_nonneg_left (by positivity) (by positivity) h
    _ = _ := by field_simp

theorem marginal_cost (s : Finset ι) (p x : ι → ℝ) (e : ℝ) (he : 0 ≤ e)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hx : ∀ i ∈ s, x i ≤ 1+e)
    (hp1 : ∑ i ∈ s, p i=1) (hx1 : ∑ i ∈ s, p i*x i=1) :
    ∑ i ∈ s, p i*|x i-1| ≤ 2*e := by
  have h := sum_le_sum (s := s)
    (f := fun i => p i*|x i-1|) (g := fun i => p i*(2*e+1-x i))
    (fun i hi => mul_le_mul_of_nonneg_left (abs_le.mpr
      ⟨by linarith [hx i hi], by linarith [hx i hi]⟩) (hp i hi))
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, hp1, hx1] at h
  linarith


theorem residual_factorial (n j : ℕ) (h : j ≤ n) :
    (j.factorial : ℝ) * (n-j).factorial ≤ n.factorial := by
  exact_mod_cast Nat.le_of_dvd (Nat.factorial_pos n)
    (Nat.factorial_mul_factorial_dvd_factorial h)

theorem residual_coeff (n j : ℕ) (h : j ≤ n) (S c : ℝ) (hs : 0 ≤ S)
    (hc : c*j.factorial ≤ S^j*(n-j).factorial) :
    c ≤ n.factorial*(Real.sqrt S ^ j / (j.factorial:ℝ))^2 := by
  have hj : 0 < (j.factorial:ℝ) := by exact_mod_cast Nat.factorial_pos j
  rw [div_pow, ← pow_mul, mul_comm j, pow_mul, Real.sq_sqrt hs, ← mul_div_assoc]
  apply (le_div_iff₀ (by positivity : 0 < (j.factorial:ℝ)^2)).mpr
  calc
    _ = c*j.factorial*j.factorial := by ring
    _ ≤ S^j*(n-j).factorial*j.factorial := by gcongr
    _ = S^j*((j.factorial:ℝ)*(n-j).factorial) := by ring
    _ ≤ S^j*n.factorial := mul_le_mul_of_nonneg_left
      (residual_factorial n j h) (by positivity)
    _ = _ := by ring

theorem residual_exp (n : ℕ) (S : ℝ) (hs : 0 ≤ S) (c : ℕ → ℝ)
    (hc : ∀ j ∈ range (n+1), c j*j.factorial ≤ S^j*(n-j).factorial) :
    ∑ j ∈ range (n+1), c j ≤ n.factorial*Real.exp (2*Real.sqrt S) := by
  have hsum := Real.sum_le_exp_of_nonneg (Real.sqrt_nonneg S) (n+1)
  let v := fun j : ℕ => Real.sqrt S ^ j/(j.factorial:ℝ)
  have hpos : ∀ j ∈ range (n+1), 0 ≤ v j := by
    intro j _
    unfold v
    positivity
  calc
    _ ≤ ∑ j ∈ range (n+1), (n.factorial:ℝ)*(v j)^2 := by
      apply sum_le_sum
      intro j hj
      exact residual_coeff n j (Nat.le_of_lt_succ (mem_range.mp hj)) S _ hs (hc j hj)
    _ = (n.factorial:ℝ)*(∑ j ∈ range (n+1), (v j)^2) := (mul_sum ..).symm
    _ ≤ (n.factorial:ℝ)*(∑ j ∈ range (n+1), v j)^2 :=
      mul_le_mul_of_nonneg_left (diagonal_extract _ v hpos) (by positivity)
    _ ≤ (n.factorial:ℝ)*(Real.exp (Real.sqrt S))^2 :=
      mul_le_mul_of_nonneg_left
        (pow_le_pow_left₀ (sum_nonneg hpos) hsum _) (by positivity)
    _ = _ := by rw [two_mul, Real.exp_add, pow_two]

theorem derangement_ratio (w : ℝ) (h : 1/3 ≤ w) (g : ℝ) (hg : 0 ≤ g) :
    g/3 ≤ w*g := by nlinarith

theorem mean_exp (s : Finset ι) (p v : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h1 : ∑ i ∈ s, p i = 1)
    (m : ℝ) (hm : ∑ i ∈ s, p i*v i=m) :
    Real.exp m ≤ ∑ i ∈ s, p i*Real.exp (v i) := by
  have he : ∀ x : ℝ, (x-m+1)*Real.exp m ≤ Real.exp x := by
    intro x
    have h := mul_le_mul_of_nonneg_right (Real.add_one_le_exp (x-m)) (Real.exp_pos m).le
    rwa [← Real.exp_add, sub_add_cancel] at h
  have h := sum_le_sum (s := s)
    (fun i hi => mul_le_mul_of_nonneg_left (he (v i)) (hp i hi))
  simp only [← mul_assoc, ← sum_mul, mul_add, mul_sub, sum_add_distrib,
    sum_sub_distrib, mul_one, hm, h1, one_mul, sub_self, zero_add] at h
  exact h

theorem tilt_markov (s t : Finset ι) (p w : ι → ℝ) (hst : t ⊆ s)
    (hp : ∀ i ∈ s, 0 ≤ p i) (a : ℝ) (ha : ∀ i ∈ t, a ≤ w i) :
    Real.exp a * (∑ i ∈ t, p i) ≤ ∑ i ∈ s, Real.exp (w i)*p i := by
  rw [mul_sum]
  refine le_trans (sum_le_sum ?_) (sum_le_sum_of_subset_of_nonneg
    (f := fun i => Real.exp (w i)*p i) hst ?_)
  · intro i hi
    exact mul_le_mul_of_nonneg_right (Real.exp_le_exp.mpr (ha i hi)) (hp i (hst hi))
  · intro i hi _
    exact mul_nonneg (Real.exp_pos _).le (hp i hi)

theorem free_slot (l x z : ℝ) (hl : 0 ≤ l) (hl1 : l ≤ 1)
    (hx : 0 < x) (hz : 0 < z) :
    0 < (1-l)*x+z*l := by
  rcases hl.eq_or_lt with h|h
  · rw [← h]; simpa
  · exact add_pos_of_nonneg_of_pos
      (mul_nonneg (sub_nonneg.mpr hl1) hx.le) (mul_pos hz h)

theorem ratio_sum (l x z : ℝ) (hl : 0 ≤ l) (hl1 : l ≤ 1)
    (hx : 0 < x) (hz : 0 < z) :
    (1-l)*x/((1-l)*x+z*l)+z*l/((1-l)*x+z*l)=1 := by
  rw [← add_div, div_self (free_slot l x z hl hl1 hx hz).ne']

theorem envelope_decrease (l x y z : ℝ) (hl : 0 ≤ l) (hl1 : l < 1)
    (hx : 0 < x) (hxy : x < y) (hz : 0 < z) :
    (1-l)/((1-l)*y+z*l) < (1-l)/((1-l)*x+z*l) := by
  have h := sub_pos.mpr hl1
  exact div_lt_div_of_pos_left h (free_slot l x z hl hl1.le hx hz)
    (add_lt_add_left (mul_lt_mul_of_pos_left hxy h) _)

theorem envelope_missed (s : Finset ι) (p v : ι → ℝ) (x : ℝ)
    (h : ∑ i ∈ s, p i*v i=1) :
    (∑ i ∈ s, p i*(x*v i))=x := by
  simp_rw [mul_left_comm (p _) x, ← mul_sum, h, mul_one]

theorem homogeneous_root (a : ℝ) (h : a < 1) :
    0 < 1-a ∧ 1/(1-a+a)=1 ∧ 1-(1-a)=a := by
  constructor
  · linarith
  · simp

theorem homogeneous_zero (a : ℝ) (ha : 1 ≤ a) (x : ℝ) (hx : 0 < x) :
    1/(x+a) < 1 := by
  rw [div_lt_one (by linarith : 0 < x+a)]
  linarith

theorem tilt_compare (s : Finset ι) (p q x : ι → ℝ)
    (h : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ (p i*q j-p j*q i)*(x i-x j)) :
    (∑ i ∈ s, q i*x i)*(∑ i ∈ s, p i) ≤
      (∑ i ∈ s, p i*x i)*(∑ i ∈ s, q i) := by
  have hh := sum_nonneg (s := s)
    (fun i hi => sum_nonneg (s := s) (fun j hj => h i hi j hj))
  have he :
      (∑ i ∈ s, ∑ j ∈ s, (p i*q j-p j*q i)*(x i-x j)) =
        2*((∑ i ∈ s, p i*x i)*(∑ j ∈ s, q j) -
          (∑ i ∈ s, q i*x i)*(∑ j ∈ s, p j)) := by
    have e : ∀ i j, (p i*q j-p j*q i)*(x i-x j) =
         p i*x i*q j-q i*x i*p j+(p j*x j*q i-q j*x j*p i) := by
      intro i j
      ring
    simp_rw [e, sum_add_distrib, sum_sub_distrib, ← mul_sum, ← sum_mul, ← mul_sum]
    ring
  rw [he] at hh
  linarith



theorem forest_strip (s : Finset ι) (p f : ι → ℝ) (b : ℝ)
    (h : ∑ i ∈ s, p i*f i=1) :
    (∑ i ∈ s, p i*(f i*b))=b := by
  simp_rw [← mul_assoc, ← sum_mul, h, one_mul]

theorem forest_count (n a : ℝ) (r : ℕ) (hn : 0 < n) :
    n^r*(a/n)^r=a^r := by rw [← mul_pow]; congr 1; field_simp

theorem cut_lightest (s : Finset ι) (w : ι → ℝ) (v : ℝ) (hv : 0 ≤ v)
    (hw : ∀ i ∈ s, v ≤ w i) (hc : 2 ≤ s.card) :
    (∑ i ∈ s, w i)/2 ≤ (∑ i ∈ s, w i)-v := by
  have h : (2:ℝ)*v ≤ (s.card:ℝ)*v :=
    mul_le_mul_of_nonneg_right (by exact_mod_cast hc) hv
  have h' := sum_le_sum hw
  rw [sum_const, nsmul_eq_mul] at h'
  linarith

theorem forest_moment (s : Finset ι) (p b f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h1 : ∑ i ∈ s, p i=1)
    (hf : ∀ i ∈ s, Real.exp (b i/2) ≤ f i) :
    Real.exp ((∑ i ∈ s, p i*b i)/2) ≤ ∑ i ∈ s, p i*f i := by
  refine le_trans (mean_exp s p (fun i => b i/2) hp h1 _ ?_) ?_
  · simp_rw [← mul_div_assoc, sum_div]
  · exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (hf i hi) (hp i hi))

theorem change_probability (s : Finset ι) (p q v : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∀ i ∈ s, 0 < q i) (h1 : ∑ i ∈ s, p i=1) :
    Real.exp ((∑ i ∈ s, p i*v i)-(∑ i ∈ s, p i*Real.log (p i/q i)))
      ≤ ∑ i ∈ s, q i*Real.exp (v i) := by
  refine le_trans (mean_exp s p (fun i => v i-Real.log (p i/q i))
    (fun i hi => (hp i hi).le) h1 _ ?_) ?_
  · simp_rw [mul_sub, sum_sub_distrib]
  · apply le_of_eq
    apply sum_congr rfl
    intro i hi
    have hp' := hp i hi
    have hq' := hq i hi
    rw [Real.exp_sub, Real.exp_log (div_pos hp' hq')]
    field_simp

theorem half_charge (i j h k d : ℝ) (h1 : j/2-k ≤ h/2)
    (h2 : (i-j)/2 ≤ h/2) (h3 : d ≤ i-k) : d ≤ i/2+h := by linarith

theorem collapsed_cost (p i j k d h t : ℝ) (hp : 0 < p) (hp1 : p ≤ 1)
    (hh : 0 ≤ h) (ht : -p*Real.log p ≤ t)
    (h1 : j/2-k-d/p+Real.log p ≤ h/2)
    (h2 : (i-j)/2+Real.log p ≤ h/2) :
    p*(i/2-k) ≤ d+h+2*t := by
  have hu := (le_div_iff₀ hp).mp (show i/2-k-h+2*Real.log p ≤ d/p by linarith)
  nlinarith [mul_le_of_le_one_left hh hp1]

theorem cauchy_density (s : Finset ι) (m a : ι → ℝ) (p : ℝ)
    (hm : ∀ i ∈ s, 0 ≤ m i) (ha : ∀ i ∈ s, 0 ≤ a i)
    (hc : ∀ i ∈ s, a i ≤ p) (h1 : ∑ i ∈ s, m i*a i=1) :
    ∑ i ∈ s, m i*(a i)^2 ≤ p := by
  conv_rhs => rw [← one_mul p, ← h1]
  rw [sum_mul]
  apply sum_le_sum
  intro i hi
  rw [pow_two, ← mul_assoc]
  exact mul_le_mul_of_nonneg_left (hc i hi) (mul_nonneg (hm i hi) (ha i hi))

theorem subtract_floor (i k n : ℝ) :
    max (i-2*n) 0 ≤ 2*(max (k-n) 0 + max (i/2-k) 0) := by
  have a := le_max_left (k-n) (0:ℝ)
  have b := le_max_right (k-n) (0:ℝ)
  have c := le_max_left (i/2-k) (0:ℝ)
  have d := le_max_right (i/2-k) (0:ℝ)
  apply max_le <;> linarith

theorem tilt_row (k n r : ℝ) :
    k+max n k/n*r ≤ max n k*(1+r/n) := by
  have h : k ≤ max n k := le_max_right n k
  rw [mul_add, mul_one, ← mul_div_assoc, div_mul_eq_mul_div]
  exact add_le_add_left h _

theorem public_price (s : Finset ι) (a b y : ι → ℝ)
    (M : ℝ) (hm : 0 ≤ M) (hy : ∀ i ∈ s, 0 ≤ y i)
    (ha : ∀ i ∈ s, 0 ≤ a i ∧ a i ≤ M) (h : 0 < ∑ i ∈ s, y i)
    (hb : ∀ i ∈ s, (∑ j ∈ s, y j) ≤ b i) :
    ∑ i ∈ s, a i*y i/b i ≤ M := by
  calc
    _ ≤ ∑ i ∈ s, M*y i/(∑ j ∈ s, y j) := by
      apply sum_le_sum
      intro i hi
      exact div_le_div₀ (mul_nonneg hm (hy i hi))
        (mul_le_mul_of_nonneg_right (ha i hi).2 (hy i hi)) h (hb i hi)
    _ = M := by rw [← sum_div, ← mul_sum, mul_div_cancel_right₀ _ h.ne']

theorem correction_gap (r d : ℝ) :
    d*(r+1)-1-2*r-r^2=(r+1)*(d-1-r) := by ring

theorem correction_upper (r t w : ℝ) (hr : 0 ≤ r) (ht : 0 ≤ t)
    (hw : 0 ≤ w) (hw1 : w ≤ 1) :
    (1-w)*t ≤ ((1-w)*r+Real.sqrt t)^2 := by
  have h := mul_nonneg (mul_nonneg (sub_nonneg.mpr hw1) hr) (Real.sqrt_nonneg t)
  nlinarith [Real.sq_sqrt ht, sq_nonneg ((1-w)*r), mul_nonneg hw ht]


end Interlock228

#print axioms Interlock228.gram_reorder
#print axioms Interlock228.gram_nonneg
#print axioms Interlock228.diagonal_both
#print axioms Interlock228.moment_split
#print axioms Interlock228.mix_weights
#print axioms Interlock228.mix_positive
#print axioms Interlock228.mix_without_star
#print axioms Interlock228.separated_pair
#print axioms Interlock228.path_step
#print axioms Interlock228.norm_rectangle
#print axioms Interlock228.rank_one_square
#print axioms Interlock228.mirror_pair
#print axioms Interlock228.row_scale
#print axioms Interlock228.diag_trace
#print axioms Interlock228.mirror_diag
#print axioms Interlock228.row_dot_bound
#print axioms Interlock228.label_scalar
#print axioms Interlock228.label_sum
#print axioms Interlock228.label_mean
#print axioms Interlock228.diagonal_extract
#print axioms Interlock228.transpose_factor
#print axioms Interlock228.conditional_fee
#print axioms Interlock228.marginal_cost
#print axioms Interlock228.residual_factorial
#print axioms Interlock228.residual_coeff
#print axioms Interlock228.residual_exp
#print axioms Interlock228.derangement_ratio
#print axioms Interlock228.mean_exp
#print axioms Interlock228.tilt_markov
#print axioms Interlock228.free_slot
#print axioms Interlock228.ratio_sum
#print axioms Interlock228.envelope_decrease
#print axioms Interlock228.envelope_missed
#print axioms Interlock228.homogeneous_root
#print axioms Interlock228.homogeneous_zero
#print axioms Interlock228.tilt_compare
#print axioms Interlock228.forest_strip
#print axioms Interlock228.forest_count
#print axioms Interlock228.cut_lightest
#print axioms Interlock228.forest_moment
#print axioms Interlock228.change_probability
#print axioms Interlock228.half_charge
#print axioms Interlock228.collapsed_cost
#print axioms Interlock228.cauchy_density
#print axioms Interlock228.subtract_floor
#print axioms Interlock228.tilt_row
#print axioms Interlock228.public_price
#print axioms Interlock228.correction_gap
#print axioms Interlock228.correction_upper
