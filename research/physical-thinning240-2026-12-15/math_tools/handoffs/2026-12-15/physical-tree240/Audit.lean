import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite sums and scalar steps only. The rank and measure arguments are in the text. -/
noncomputable section
namespace Tree240

open Finset
variable {ι κ : Type*}

theorem conditional_pair (p q pl ql px qx py qy : ℝ) :
    (p + pl - px - py) - (q + ql - qx - qy)
      = (p-q) + (pl-ql) - (px-qx) - (py-qy) := by ring

theorem density_cancel (p q l x y : ℝ)
    (hp : 0 < p) (hq : 0 < q) (hl : 0 < l) (hx : 0 < x) (hy : 0 < y) :
    (p/q) * (q/(l*x*y)) / p = 1/(l*x*y) := by field_simp

theorem envelope (s : Finset ι) (a v : ι → ℝ) (h : ∀ i ∈ s, |a i| ≤ 1) :
    |∑ i ∈ s, a i * v i| ≤ ∑ i ∈ s, |v i| := by
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  apply Finset.sum_le_sum
  intro i hi
  rw [abs_mul]
  exact mul_le_of_le_one_left (abs_nonneg _) (h i hi)

theorem square_cost (s : Finset ι) (f g : ι → ℝ) (a b : ℝ)
    (ha : ∑ i ∈ s, (f i)^2 ≤ a) (hb : ∑ i ∈ s, (g i)^2 ≤ b) :
    (∑ i ∈ s, f i * g i)^2 ≤ a*b := by
  have hx : 0 ≤ ∑ i ∈ s, (g i)^2 := sum_nonneg (fun _ _ => sq_nonneg _)
  have hy : 0 ≤ ∑ i ∈ s, (f i)^2 := sum_nonneg (fun _ _ => sq_nonneg _)
  exact (sum_mul_sq_le_sq_mul_sq s f g).trans (mul_le_mul ha hb hx (hy.trans ha))

theorem weighted_square_cost (s : Finset ι) (m f g : ι → ℝ) (a b : ℝ)
    (hm : ∀ i ∈ s, 0 ≤ m i)
    (ha : ∑ i ∈ s, m i * (f i)^2 ≤ a)
    (hb : ∑ i ∈ s, m i * (g i)^2 ≤ b) :
    (∑ i ∈ s, m i * f i * g i)^2 ≤ a*b := by
  have hi (v : ι → ℝ) :
      (∑ i ∈ s, (Real.sqrt (m i) * v i)^2) = ∑ i ∈ s, m i * (v i)^2 := by
    apply Finset.sum_congr rfl
    intro i h
    rw [mul_pow, Real.sq_sqrt (hm i h)]
  have he : (∑ i ∈ s, m i * f i * g i) =
      ∑ i ∈ s, (Real.sqrt (m i) * f i) * (Real.sqrt (m i) * g i) := by
    apply Finset.sum_congr rfl
    intro i h
    linear_combination -f i * g i * Real.sq_sqrt (hm i h)
  rw [he]
  exact square_cost _ _ _ _ _ ((hi f).trans_le ha) ((hi g).trans_le hb)

theorem deleted_marginal (s : Finset ι) (m q f : ι → ℝ) (k z : ℝ)
    (h : ∀ i ∈ s, m i ≤ k*z*q i)
    (hn : ∑ i ∈ s, q i * (f i)^2 = 1) :
    ∑ i ∈ s, m i * (f i)^2 ≤ k*z := by
  calc
    _ ≤ ∑ i ∈ s, k*z * (q i * (f i)^2) := by
      apply Finset.sum_le_sum
      intro i hi
      rw [← mul_assoc]
      exact mul_le_mul_of_nonneg_right (h i hi) (sq_nonneg _)
    _ = _ := by rw [← Finset.mul_sum, hn, mul_one]

theorem local_pair (s : Finset ι) (m f g : ι → ℝ) (k z : ℝ)
    (hm : ∀ i ∈ s, 0 ≤ m i)
    (ha : ∑ i ∈ s, m i * (f i)^2 ≤ k*z)
    (hb : ∑ i ∈ s, m i * (g i)^2 ≤ k*z) :
    ∑ i ∈ s, m i * f i * g i ≤ k*z := by
  have hn : 0 ≤ k*z := (Finset.sum_nonneg
    (fun i hi => mul_nonneg (hm i hi) (sq_nonneg (f i)))).trans ha
  have ht := weighted_square_cost s m f g (k*z) (k*z) hm ha hb
  nlinarith

theorem exp_average (s : Finset ι) (w x : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (ht : ∑ i ∈ s, w i = 1) :
    Real.exp (∑ i ∈ s, w i * x i) ≤ ∑ i ∈ s, w i * Real.exp (x i) := by
  simpa only [smul_eq_mul] using
    (convexOn_exp.map_sum_le hw ht (fun i _ => Set.mem_univ (x i)))

theorem selected_average (s : Finset ι) (w d : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (ht : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i * d i)/2 ≤
      Real.log (∑ i ∈ s, w i * Real.exp (d i/2)) := by
  have h := exp_average s w (fun i => d i/2) hw ht
  simp only [← mul_div_assoc, ← Finset.sum_div] at h
  exact (Real.le_log_iff_exp_le ((Real.exp_pos _).trans_le h)).mpr h

theorem price_of_selection (s : Finset ι) (w b d : ι → ℝ) (n u : ℝ)
    (hn : 0 < n) (hw : ∀ i ∈ s, 0 ≤ w i) (ht : ∑ i ∈ s, w i = 1)
    (hb : ∀ i ∈ s, w i ≤ b i)
    (h : u = 2 * Real.log (∑ i ∈ s, w i * Real.exp (d i/2))) :
    Real.exp (-u/n) ≤ ∑ i ∈ s, b i * Real.exp (-d i/n) := by
  have hl := selected_average s w d hw ht
  have hsum : -u/n ≤ ∑ i ∈ s, w i * (-d i/n) := by
    simp only [← mul_div_assoc, mul_neg, ← Finset.sum_div, Finset.sum_neg_distrib]
    exact div_le_div_of_nonneg_right (by linarith) hn.le
  apply ((Real.exp_le_exp.mpr hsum).trans
    (exp_average s w (fun i => -d i/n) hw ht)).trans
  exact Finset.sum_le_sum (fun i hi =>
    mul_le_mul_of_nonneg_right (hb i hi) (Real.exp_pos _).le)

theorem weight_budget (s : Finset ι) (t : Finset κ) (m : ι → ℝ)
    (b : κ → ℝ) (h : ι → κ → ℝ) (u : ι → ℝ)
    (hm : ∀ i ∈ s, 0 ≤ m i) (hb : ∀ j ∈ t, 0 ≤ b j)
    (hu : ∀ i ∈ s, u i ≤ ∑ j ∈ t, b j * h i j)
    (hh : ∀ j ∈ t, ∑ i ∈ s, m i * h i j ≤ 1) :
    ∑ i ∈ s, m i * u i ≤ ∑ j ∈ t, b j := by
  calc
    _ ≤ ∑ i ∈ s, ∑ j ∈ t, m i * (b j * h i j) := by
      apply Finset.sum_le_sum
      intro i hi
      rw [← Finset.mul_sum]
      exact mul_le_mul_of_nonneg_left (hu i hi) (hm i hi)
    _ ≤ _ := by
      rw [Finset.sum_comm]
      apply Finset.sum_le_sum
      intro j hj
      calc
        _ = b j * ∑ i ∈ s, m i * h i j := by
          rw [Finset.mul_sum]
          exact Finset.sum_congr rfl (fun _ _ => mul_left_comm _ _ _)
        _ ≤ _ := mul_le_of_le_one_right (hb j hj) (hh j hj)

theorem homogeneous_weight (s : Finset ι) (x y : ι → ℝ) (c : ℝ)
    (h : ∀ i ∈ s, c ≤ x i) (hy : ∀ i ∈ s, 0 ≤ y i) :
    c * ∑ i ∈ s, y i ≤ ∑ i ∈ s, x i * y i := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_right (h i hi) (hy i hi))

theorem normalized_exp (s : Finset ι) (w x : ι → ℝ) (a : ℝ) (ha : 0 < a)
    (h : ∑ i ∈ s, w i * Real.exp (x i) ≤ a) :
    ∑ i ∈ s, w i * Real.exp (x i - Real.log a) ≤ 1 := by
  simp only [Real.exp_sub, Real.exp_log ha, ← mul_div_assoc, ← Finset.sum_div]
  exact (div_le_iff₀ ha).2 (by simpa only [one_mul] using h)

theorem two_exp (x y a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (ht : a+b=1) :
    Real.exp (a*x + b*y) ≤ a*Real.exp x + b*Real.exp y := by
  simpa only [smul_eq_mul] using
    (convexOn_exp.2 (Set.mem_univ x) (Set.mem_univ y) ha hb ht)

theorem mixed_moment (s : Finset ι) (m x y : ι → ℝ) (a b : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (ht : a+b=1) (hm : ∀ i ∈ s, 0 ≤ m i)
    (hx : ∑ i ∈ s, m i * Real.exp (x i) ≤ 1)
    (hy : ∑ i ∈ s, m i * Real.exp (y i) ≤ 1) :
    ∑ i ∈ s, m i * Real.exp (a*x i + b*y i) ≤ 1 := by
  calc
    _ ≤ ∑ i ∈ s, (a*(m i*Real.exp (x i)) + b*(m i*Real.exp (y i))) := by
      apply Finset.sum_le_sum
      intro i hi
      exact (mul_le_mul_of_nonneg_left (two_exp (x i) (y i) a b ha hb ht)
        (hm i hi)).trans_eq (by ring)
    _ ≤ 1 := by
      rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
      linarith [mul_le_of_le_one_right ha hx, mul_le_of_le_one_right hb hy]

theorem cancel_score (n i d u v : ℝ) (hn : 0 < n) :
    2/(n+2)*((i+d)/2-u) + n/(n+2)*(-d/n-v)
     = (i-2*u-n*v)/(n+2) := by
  field_simp
  ring

theorem rate (n q a b l g h r : ℝ) (hn : 2 ≤ n)
    (hh : l + (n+2)*g ≤ 2*a + n*b)
    (ha : 2*a ≤ 2*(n-1)*q + r) (hb : b ≤ h) :
    l - 2*(n-1)*q + (n+2)*g - n*h ≤ r := by nlinarith

theorem overlap_ge_min (p t : ℝ) (hp : 0 ≤ p) (ht : 0 ≤ t) :
    min p (t^2) ≤ Real.sqrt p * t := by
  have hs := Real.sq_sqrt hp
  have hr := Real.sqrt_nonneg p
  rcases le_total t (Real.sqrt p) with h | h
  · exact (min_le_right _ _).trans (by nlinarith)
  · exact (min_le_left _ _).trans (by nlinarith)

theorem signed_deficit (p f : ℝ) :
    p - |p-f| ≤ min p |f| := by
  have h := le_abs_self (p-f)
  exact le_min (by linarith [abs_nonneg (p-f)]) (by linarith [le_abs_self f])

theorem purity_deficit (s : Finset ι) (f t : ι → ℝ) (p e : ℝ)
    (hp : ∑ i ∈ s, (f i)^2 = p)
    (he : ∑ i ∈ s, (f i - t i)^2 ≤ e^2) :
    (p - ∑ i ∈ s, f i*t i)^2 ≤ p*e^2 := by
  have h : p - ∑ i ∈ s, f i*t i = ∑ i ∈ s, f i * (f i-t i) := by
    simp only [mul_sub, Finset.sum_sub_distrib, ← sq, hp]
  rw [h]
  exact square_cost _ f (fun i => f i - t i) _ _ hp.le he

theorem l2_probability_error (a b x y e : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hx : x ≤ a+b) (hy : 0 ≤ y) (h : y ≤ e) :
    x*y ≤ (a+b)*e := mul_le_mul hx h hy (by linarith)

theorem crossing_sizes (q k s : ℝ) (h : s ≤ k) (hh : k ≤ q-s) :
    s*(q-s) ≤ k*(q-k) := by nlinarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hh)]

theorem singleton_fee (q w : ℝ) (h : q ≤ 2*w) : q/2 ≤ w := by linarith

theorem normalized_tariff (n c d : ℝ) (hn : 2 ≤ n) (hc : 0 ≤ c) (hd : 0 ≤ d) :
    (n+2)*c + n*d ≤ (n-1)*(4*c+2*d) := by nlinarith

theorem parity_dtc (n q a : ℝ) :
    (q-1)*((n-1)*a) = (n-1)*(q-1)*a := by ring

theorem graph_cut_packing (s : Finset ι) (t : Finset κ)
    (price : κ → ℝ) (weight : ι → ℝ) (load : ι → κ → ℝ) (j : ℝ)
    (hprice : ∀ a ∈ t, 0 ≤ price a) (hw : ∀ i ∈ s, 0 ≤ weight i)
    (hcut : ∀ i ∈ s, j ≤ ∑ a ∈ t, load i a * price a)
    (hcover : ∀ a ∈ t, ∑ i ∈ s, weight i * load i a ≤ 1) :
    j * ∑ i ∈ s, weight i ≤ ∑ a ∈ t, price a := by
  calc
    _ ≤ ∑ i ∈ s, (∑ a ∈ t, load i a * price a) * weight i :=
      homogeneous_weight s _ weight j hcut hw
    _ ≤ _ := by
      simp only [Finset.sum_mul]
      rw [Finset.sum_comm]
      apply Finset.sum_le_sum
      intro a ha
      calc
        _ = (∑ i ∈ s, weight i * load i a) * price a := by
          rw [Finset.sum_mul]
          exact Finset.sum_congr rfl (fun _ _ => by ring)
        _ ≤ _ := mul_le_of_le_one_left (hprice a ha) (hcover a ha)

theorem localized_z (s : Finset ι) (u cost : ι → ℝ) (k charge : ℝ)
    (hc : 0 ≤ charge)
    (h : charge ≤ k * ∑ i ∈ s, u i * cost i) :
    charge^2 ≤ k^2 * ((∑ i ∈ s, (u i)^2)*(∑ i ∈ s, (cost i)^2)) := by
  calc
    _ ≤ (k * ∑ i ∈ s, u i * cost i)^2 := by nlinarith
    _ ≤ _ := by
      rw [mul_pow]
      exact mul_le_mul_of_nonneg_left (sum_mul_sq_le_sq_mul_sq s u cost) (sq_nonneg _)

theorem group_density_identity (k i full rest deletions m : ℝ) (hk : 0 < k) :
    ((k-1)*full + rest - deletions) / k + (k-1)/k*(m-full)
       + (k-1)/k*i = (rest+(k-1)*(m+i)-deletions)/k := by
  field_simp
  ring

theorem group_moment_cancel (n k i d u v : ℝ) (hn : 0 < n) (hk : 1 < k) :
    k/(k+n*(k-1))*((k-1)/k*i+d/k-u) +
    n*(k-1)/(k+n*(k-1))*(-d/(n*(k-1))-v)
     = ((k-1)*i-k*u-n*(k-1)*v)/(k+n*(k-1)) := by
  have h1 : 0 < k-1 := by linarith
  have h2 : 0 < k := by linarith
  field_simp
  ring

#print axioms conditional_pair
#print axioms density_cancel
#print axioms envelope
#print axioms square_cost
#print axioms weighted_square_cost
#print axioms deleted_marginal
#print axioms local_pair
#print axioms exp_average
#print axioms selected_average
#print axioms price_of_selection
#print axioms weight_budget
#print axioms homogeneous_weight
#print axioms normalized_exp
#print axioms two_exp
#print axioms mixed_moment
#print axioms cancel_score
#print axioms rate
#print axioms overlap_ge_min
#print axioms signed_deficit
#print axioms purity_deficit
#print axioms l2_probability_error
#print axioms crossing_sizes
#print axioms singleton_fee
#print axioms normalized_tariff
#print axioms parity_dtc
#print axioms graph_cut_packing
#print axioms localized_z
#print axioms group_density_identity
#print axioms group_moment_cancel

end Tree240
