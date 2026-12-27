import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.MeanInequalitiesPow
import Mathlib.Algebra.BigOperators.Group.Finset.Powerset
import Mathlib.Data.Nat.Choose.Bounds
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! 第 231 轮 NFC。有限求和、逐槽归一化、曲线和迭代证书。 -/
noncomputable section
namespace FractCover231
open Finset
variable {ι κ : Type*}

theorem coordinate_holder (s : Finset ι) (t : Finset κ) (w : ι → ℝ)
    (p : κ → ℝ) (f : ι → κ → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hws : ∑ i ∈ s, w i = 1)
    (hp : ∀ j ∈ t, 0 ≤ p j) (hf : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ f i j)
    (norm : ∀ i ∈ s, ∑ j ∈ t, p j * f i j = 1) :
    ∑ j ∈ t, p j * ∏ i ∈ s, (f i j) ^ (w i) ≤ 1 := by
  calc
    _ ≤ ∑ j ∈ t, p j * ∑ i ∈ s, w i * f i j :=
      sum_le_sum fun j hj => mul_le_mul_of_nonneg_left
        (Real.geom_mean_le_arith_mean_weighted s w (fun i => f i j)
          hw hws (fun i hi => hf i hi j hj)) (hp j hj)
    _ = ∑ i ∈ s, w i := by
      simp_rw [mul_sum, mul_left_comm (p _) (w _)]
      rw [sum_comm]
      apply sum_congr rfl
      intro i hi
      rw [← mul_sum, norm i hi, mul_one]
    _ = 1 := hws

theorem matching_envelope (s : Finset ι) (p f : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∑ i ∈ s, p i ≤ 1)
    (hf : ∀ i ∈ s, f i ≤ c) (hc : 0 ≤ c) :
    ∑ i ∈ s, p i * f i ≤ c := by
  calc
    _ ≤ ∑ i ∈ s, p i * c :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hf i hi) (hp i hi)
    _ ≤ c := by rw [← sum_mul]; exact mul_le_of_le_one_left hc h

theorem factorial_cancel (x l m : ℝ) (hx : 0 < x) :
    x ^ (m - l) / x ^ (m - 1 : ℝ) = 1 / x ^ (l - 1 : ℝ) := by
  rw [← Real.rpow_sub hx, show m-l-(m-1) = -(l-1) by ring, Real.rpow_neg hx.le, one_div]

theorem power_sum (s : Finset ι) (f : ι → ℝ) (p : ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (hp : 1 ≤ p) :
    ∑ i ∈ s, (f i)^p ≤ (∑ i ∈ s, f i)^p := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [Real.zero_rpow (show p ≠ 0 by linarith)]
  | @insert i s hi ih =>
    rw [sum_insert hi, sum_insert hi]
    have hs : ∀ j ∈ s, 0 ≤ f j := fun j hj => hf j (mem_insert_of_mem hj)
    exact (add_le_add le_rfl (ih hs)).trans
      (Real.add_rpow_le_rpow_add (hf i (mem_insert_self _ _)) (sum_nonneg hs) hp)

theorem series_term (n z p : ℝ) (i : ℕ) (hn : 0 < n) (hz : 0 < z) (hp : 1 ≤ p) :
    (n^i / (i.factorial : ℝ)) * (z^i * (n^i / (i.factorial : ℝ))^(p-1)) =
    ((n * z ^ p⁻¹)^i / (i.factorial : ℝ))^p := by
  let a := n^i / (i.factorial : ℝ)
  have ha : 0 < a := by unfold a; positivity
  have hz' : 0 < z^p⁻¹ := Real.rpow_pos_of_pos hz _
  rw [show (n*z^p⁻¹)^i / (i.factorial : ℝ) = a*(z^p⁻¹)^i by unfold a; rw [mul_pow]; ring,
    Real.mul_rpow ha.le (by positivity), ← Real.rpow_natCast_mul hz'.le,
    mul_comm (i : ℝ) p, Real.rpow_mul_natCast hz'.le,
    Real.rpow_inv_rpow hz.le (by linarith : p ≠ 0)]
  change a * (z^i * a^(p-1)) = a^p * z^i
  rw [Real.rpow_sub ha, Real.rpow_one]
  field_simp

theorem subset_series (s : Finset ι) (hs : 0 < s.card) (z p : ℝ)
    (hz : 0 < z) (hp : 1 ≤ p) :
    ∑ t ∈ s.powerset, z^t.card *
      ((s.card : ℝ)^t.card / (t.card.factorial : ℝ))^(p-1) ≤
      Real.exp ((s.card : ℝ) * z^p⁻¹ * p) := by
  let x := (s.card : ℝ) * z ^ p⁻¹
  have hn : 0 < (s.card : ℝ) := by exact_mod_cast hs
  have hx : 0 ≤ x := by unfold x; positivity
  rw [sum_powerset]
  calc
    _ ≤ ∑ i ∈ range (s.card+1), (x^i / (i.factorial : ℝ))^p := by
      apply sum_le_sum
      intro i _
      rw [sum_powersetCard i s
        (fun j => z^j * ((s.card : ℝ)^j / (j.factorial : ℝ))^(p-1)), nsmul_eq_mul]
      exact (mul_le_mul_of_nonneg_right (Nat.choose_le_pow_div i s.card)
        (by positivity)).trans_eq (series_term _ _ _ i hn hz hp)
    _ ≤ (∑ i ∈ range (s.card+1), x^i / (i.factorial : ℝ))^p :=
      power_sum _ _ p (fun i _ => by positivity) hp
    _ ≤ (Real.exp x)^p := Real.rpow_le_rpow
      (sum_nonneg fun i _ => by positivity) (Real.sum_le_exp_of_nonneg hx _) (by linarith)
    _ = _ := (Real.exp_mul x p).symm

theorem all_moments (s : Finset ι) (t : Finset κ) (hs : 0 < s.card)
    (p z : ℝ) (hp : 1 ≤ p) (hz : 0 < z)
    (w : κ → ℝ) (V : κ → ι → ℝ)
    (mom : ∀ a ⊆ s, ∑ o ∈ t, w o * ∏ i ∈ a, V o i ≤
      ((s.card : ℝ)^a.card / (a.card.factorial : ℝ))^(p-1)) :
    ∑ o ∈ t, w o * ∏ i ∈ s, (1 + z * V o i) ≤
      Real.exp ((s.card : ℝ)*z^p⁻¹*p) := by
  simp_rw [prod_one_add, mul_sum, prod_mul_distrib, prod_const]
  rw [sum_comm]
  refine le_trans ?_ (subset_series s hs z p hz hp)
  apply sum_le_sum
  intro a ha
  simp_rw [mul_left_comm (w _) (z ^ a.card), ← mul_sum]
  exact mul_le_mul_of_nonneg_left (mom a (mem_powerset.mp ha)) (by positivity)

theorem mixture_density (s : Finset ι) (t : Finset κ)
    (w : ι → ℝ) (p : κ → ℝ) (f : ι → κ → ℝ)
    (hw : 0 < ∑ i ∈ s, w i)
    (hf : ∀ i ∈ s, ∑ j ∈ t, p j * f i j = 1) :
    ∑ j ∈ t, p j * ((∑ i ∈ s, w i * f i j) / (∑ i ∈ s, w i)) = 1 := by
  simp_rw [← mul_div_assoc, ← sum_div, mul_sum, mul_left_comm (p _) (w _)]
  rw [sum_comm, div_eq_iff hw.ne', one_mul]
  apply sum_congr rfl
  intro i hi
  rw [← mul_sum, hf i hi, mul_one]

theorem mass_step (s : Finset ι) (w f : ι → ℝ) (z : ℝ) (hz : 0 < z)
    (norm : ∑ i ∈ s, w i * f i = (∑ i ∈ s, w i) * z) :
    ∑ i ∈ s, w i * f i / z = ∑ i ∈ s, w i := by
  rw [← sum_div, norm, mul_div_cancel_right₀ _ hz.ne']

theorem product_step (s : Finset ι) (w f z : ι → ℝ) :
    ∏ i ∈ s, (w i * f i / z i) =
    (∏ i ∈ s, w i) * (∏ i ∈ s, f i) / (∏ i ∈ s, z i) := by
  rw [prod_div_distrib, prod_mul_distrib]

theorem exact_sum (s : Finset ι) (t : Finset κ)
    (w : ι → ℝ) (A : ι → κ → ℝ) (z : κ → ℝ)
    (h : ∀ j ∈ t, ∑ i ∈ s, w i * A i j = 1) :
    ∑ i ∈ s, w i * ∑ j ∈ t, A i j * z j = ∑ j ∈ t, z j := by
  simp_rw [mul_sum, ← mul_assoc]
  rw [sum_comm]
  apply sum_congr rfl
  intro j hj
  rw [← sum_mul, h j hj, one_mul]

theorem log_cap (x w : ℝ) (hx : 0 < x) (hw : 0 ≤ w) (hw' : w ≤ 1) :
    w * Real.log x ≤ x / Real.exp 1 := by
  have h := Real.log_le_sub_one_of_pos (div_pos hx (Real.exp_pos 1))
  rw [Real.log_div hx.ne' (Real.exp_pos 1).ne', Real.log_exp] at h
  exact (mul_le_mul_of_nonneg_left (by linarith : Real.log x ≤ x / Real.exp 1) hw).trans
    (mul_le_of_le_one_left (by positivity) hw')

theorem all_covers (s : Finset ι) (t : Finset κ) (γ w k cost : ι → ℝ)
    (A : ι → κ → ℝ) (z : κ → ℝ) (r : ℝ)
    (hγ : ∀ i ∈ s, 0 ≤ γ i ∧ γ i ≤ 1)
    (hp : ∀ i ∈ s, 0 < w i)
    (cover : ∀ j ∈ t, ∑ i ∈ s, γ i * A i j = 1)
    (size : ∑ i ∈ s, γ i * k i = t.card)
    (terminal : ∀ i ∈ s, cost i = (∑ j ∈ t, A i j * z j) - k i*r + Real.log (w i)) :
    ∑ i ∈ s, γ i * cost i ≤
       (∑ j ∈ t, z j) - (t.card : ℝ)*r + (∑ i ∈ s, w i)/Real.exp 1 := by
  calc
    _ ≤ ∑ i ∈ s, (γ i * (∑ j ∈ t, A i j * z j) -
                  γ i*k i*r + w i / Real.exp 1) := by
      apply sum_le_sum
      intro i hi
      rw [terminal i hi, mul_add, mul_sub, ← mul_assoc]
      exact add_le_add le_rfl (log_cap _ _ (hp i hi) (hγ i hi).1 (hγ i hi).2)
    _ = _ := by
      rw [sum_add_distrib, sum_sub_distrib, exact_sum s t γ A z cover,
        ← sum_mul, size, ← sum_div]

theorem posterior_cancel (s : Finset ι) (p f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) :
    ∑ i ∈ s, p i * (f i / p i) = ∑ i ∈ s, f i := by
  exact sum_congr rfl fun i hi => mul_div_cancel₀ _ (hp i hi).ne'

theorem collision_factor (k m L h b d : ℝ) (hb : d-(m-k)*L ≤ b) :
    Real.exp ((1-m)*L+h-b) ≤ Real.exp ((1-k)*L+h-d) := by
  apply Real.exp_le_exp.mpr
  linarith

theorem ranked_budget (s I : Finset ι) (x : ι → ℝ) (T C : ℝ)
    (hi : I ⊆ s) (h : ∑ i ∈ s, Real.exp (x i) ≤ C)
    (hl : ∀ i ∈ I, T ≤ x i) :
    (I.card : ℝ) * Real.exp T ≤ C := by
  calc
    _ = ∑ _i ∈ I, Real.exp T := by simp
    _ ≤ ∑ i ∈ I, Real.exp (x i) :=
      sum_le_sum fun i hii => Real.exp_le_exp.mpr (hl i hii)
    _ ≤ C := (sum_le_sum_of_subset_of_nonneg hi (fun _ _ _ => (Real.exp_pos _).le)).trans h


theorem merged_identity (k b c w t a l h : ℝ)
    (ht : t = w - (a*l + c)) :
    c - (b-k) = (w - (h-k)) - (t - (h-b-a*l)) := by linarith

theorem crossing_cancels (a b u v x y z w l : ℝ)
    (hm : x+y=z+w) :
    (a-(x-1)*l)+(b-(y-1)*l)-(u-(z-1)*l)-(v-(w-1)*l) =
    a+b-u-v := by
  have h := congrArg (fun p : ℝ => p*l) hm
  linarith

theorem graft_tight (g g' merged cap d : ℝ) (h : g+g' ≤ merged+cap+d)
    (hc : cap ≤ 0) : g + g' - d ≤ merged := by linarith

theorem merge_chain (f : ℕ → ℝ) (d : ℝ) (n : ℕ)
    (h : ∀ k < n, f k - d ≤ f (k+1)) :
    f 0 - (n : ℝ)*d ≤ f n := by
  have hm : ∑ k ∈ range n, (f k - f (k+1)) ≤ ∑ _k ∈ range n, d :=
    sum_le_sum fun k hk => by linarith [h k (mem_range.mp hk)]
  rw [sum_range_sub', sum_const, card_range, nsmul_eq_mul] at hm
  linarith

theorem extension_four (x y x' y' e f e' f' d : ℝ)
    (h₁ : x ≤ x') (h₂ : y ≤ y') (h₃ : e' ≤ e) (h₄ : f' ≤ f)
    (h : x'+y' ≤ e'+f'+d) : x+y ≤ e+f+d := by linarith

theorem exact_slope (s : Finset ι) (γ k x : ι → ℝ) (m a : ℝ)
    (h : ∑ i ∈ s, γ i * k i = m) :
    ∑ i ∈ s, γ i * (x i + a*(k i-1)) =
       ∑ i ∈ s, γ i*x i + a*(m - ∑ i ∈ s, γ i) := by
  simp_rw [mul_add, mul_left_comm (γ _) a, mul_sub, mul_one, sum_add_distrib]
  rw [sum_sub_distrib, ← mul_sum, h, ← mul_sum]

theorem support_error (s : Finset ι) (γ p q : ι → ℝ) (b t : ℝ)
    (hγ : ∀ i ∈ s, 0 ≤ γ i) (ht : 0 ≤ t)
    (hp : ∀ i ∈ s, p i ≤ q i + t)
    (hm : ∑ i ∈ s, γ i ≤ b) :
    ∑ i ∈ s, γ i * p i ≤ (∑ i ∈ s, γ i*q i) + b*t := by
  have h := sum_le_sum (s := s) fun i hi =>
    mul_le_mul_of_nonneg_left (hp i hi) (hγ i hi)
  simp_rw [mul_add, sum_add_distrib, ← sum_mul] at h
  exact h.trans (add_le_add le_rfl (mul_le_mul_of_nonneg_right hm ht))

theorem shadow_margin (m d a b c : ℝ) (hm : 2 ≤ m) (hd : 0 ≤ d)
    (lo : b - m/2*((m-2)*d) ≤ a)
    (hi : a ≤ b+(m*(m-1)/2+m-1)*d)
    (hc : c = m*(m-1)/2 + m-1) : |a-b| ≤ c*d := by
  rw [hc, abs_le]
  constructor
  · have ht := mul_nonneg (show 0 ≤ 3*m-2 by linarith) hd
    linarith
  · linarith

theorem uniform_curve (m w φ a b c t e : ℝ)
    (hw : |w-φ| ≤ e) (hp : |a-b| ≤ m*e) (hb : |b-c| ≤ t) :
    |(w-a)-(φ-c)| ≤ (m+1)*e+t := by
  rw [abs_le] at *
  constructor <;> linarith

theorem pythagoras (s : Finset ι) (p q logp logq logb : ι → ℝ)
    (h : ∑ i ∈ s, p i * (logq i - logb i) =
         ∑ i ∈ s, q i * (logq i - logb i)) :
    ∑ i ∈ s, p i * (logp i - logb i) =
      ∑ i ∈ s, p i * (logp i - logq i) +
      ∑ i ∈ s, q i * (logq i - logb i) := by
  rw [← h, ← sum_add_distrib]
  apply sum_congr rfl
  intro i _
  ring

theorem oscillation (s : Finset ι) (p q f : ι → ℝ) (x ω : ℝ)
    (mass : ∑ i ∈ s, p i = ∑ i ∈ s, q i)
    (band : ∀ i ∈ s, |f i-x| ≤ ω/2) :
    ∑ i ∈ s, (p i-q i)*f i ≤ (∑ i ∈ s, |p i-q i|)*ω/2 := by
  calc
    _ = ∑ i ∈ s, (p i-q i)*(f i-x) := by
      simp_rw [mul_sub, sum_sub_distrib, ← sum_mul, sum_sub_distrib, mass, sub_self,
        zero_mul, sub_zero]
    _ ≤ ∑ i ∈ s, |p i-q i| * (ω/2) := by
      apply sum_le_sum
      intro i hi
      refine (le_abs_self _).trans ?_
      rw [abs_mul]
      exact mul_le_mul_of_nonneg_left (band i hi) (abs_nonneg _)
    _ = _ := by rw [← sum_mul]; ring

theorem sym_kl (s : Finset ι) (p q a b : ι → ℝ) :
    (∑ i ∈ s, p i * (a i - b i)) + (∑ i ∈ s, q i * (b i - a i)) =
    ∑ i ∈ s, (p i - q i) * (a i - b i) := by
  rw [← sum_add_distrib]
  apply sum_congr rfl
  intro i _
  ring

theorem repair_row (s : Finset ι) (surplus missing : ι → ℝ) (r : ℝ)
    (hr : 0 < r) (h : ∑ j ∈ s, missing j = r) (i : ι) :
    ∑ j ∈ s, surplus i * missing j / r = surplus i := by
  rw [← sum_div, ← mul_sum, h, mul_div_cancel_right₀ _ hr.ne']

theorem repair_col (s : Finset ι) (surplus missing : ι → ℝ) (r : ℝ)
    (hr : 0 < r) (h : ∑ j ∈ s, surplus j = r) (i : ι) :
    ∑ j ∈ s, surplus j * missing i / r = missing i := by
  rw [← sum_div, ← sum_mul, h, mul_comm, mul_div_cancel_right₀ _ hr.ne']

theorem repaired_kl (kl entropy b h tv err ω : ℝ) (he : entropy ≤ 0)
    (hk : kl = entropy+b+h) (ht : b ≤ ω*tv) (hp : h ≤ ω*err)
    (hu : tv ≤ err) (hω : 0 ≤ ω) : kl ≤ 2*ω*err := by
  linarith [mul_le_mul_of_nonneg_left hu hω]

theorem sweep_square (s : Finset ι) (v weight : ι → ℝ)
    (ω r d e : ℝ) (hr : 0 ≤ r)
    (hs : r ≤ ∑ i ∈ s, weight i * v i)
    (hd : 2*(∑ i ∈ s, v i ^ 2) ≤ d-e) :
    (2*ω*r)^2 ≤ (2*ω^2*(∑ i ∈ s, weight i ^ 2))*(d-e) := by
  have h := sum_mul_sq_le_sq_mul_sq s weight v
  have h₁ : r^2 ≤ (∑ i ∈ s, weight i ^ 2)*(∑ i ∈ s, v i ^ 2) :=
    (pow_le_pow_left₀ hr hs 2).trans h
  have h₂ := mul_le_mul_of_nonneg_left hd
    (sum_nonneg (s := s) (fun i _ => sq_nonneg (weight i)))
  have h₃ : 2*r^2 ≤ (∑ i ∈ s, weight i ^ 2)*(d-e) := by linarith
  linarith [mul_le_mul_of_nonneg_left h₃ (sq_nonneg ω)]

theorem reciprocal_step (d e a : ℝ) (hd : 0 < d) (he : 0 < e)
    (ha : 0 < a) (h : d^2 ≤ a*(d-e)) : 1/d+1/a ≤ 1/e := by
  have hde : e ≤ d := by
    by_contra! h'
    nlinarith
  field_simp
  nlinarith

theorem rate (d a b : ℝ) (n : ℕ)
    (ha : 0 < a) (hb : 0 < b) (hd : 0 < d)
    (h : b/a+(n : ℝ)/a ≤ 1/d) : d ≤ a/((n : ℝ)+b) := by
  field_simp at h ⊢
  linarith

theorem window (D E : ℕ → ℝ) (a : ℝ) (n : ℕ) (hn : 0 < n)
    (ha : 0 ≤ a) (hd : 0 ≤ D n)
    (step : ∀ i < n, (E i)^2 ≤ a*(D i - D (i+1))) :
    ∃ i < n, (E i)^2 ≤ a*D 0 / n := by
  have h : ∑ i ∈ range n, (E i)^2 ≤ ∑ _i ∈ range n, a*D 0 / (n : ℝ) := by
    refine (sum_le_sum (s := range n) fun i hi => step i (mem_range.mp hi)).trans ?_
    rw [← mul_sum, sum_range_sub', sum_const, card_range, nsmul_eq_mul,
      mul_div_cancel₀ _ (show (n : ℝ) ≠ 0 by positivity)]
    exact mul_le_mul_of_nonneg_left (sub_le_self _ hd) ha
  obtain ⟨i, hi, he⟩ := exists_le_of_sum_le ⟨0, mem_range.mpr hn⟩ h
  exact ⟨i, mem_range.mp hi, he⟩

theorem input_perturbation (s : Finset ι) (p q logp logq logQ Δ a : ι → ℝ)
    (h : ∀ i ∈ s, logQ i = logq i + Δ i + a i)
    (ha : ∑ i ∈ s, p i * a i = ∑ i ∈ s, q i * a i) :
    (∑ i ∈ s, p i * (logp i - logQ i)) - (∑ i ∈ s, p i * (logp i - logq i)) =
      ∑ i ∈ s, q i * (logq i - logQ i) + ∑ i ∈ s, (q i - p i) * Δ i := by
  have key : ∑ i ∈ s, (q i - p i) * a i = 0 := by
    simp_rw [sub_mul, sum_sub_distrib, ha, sub_self]
  rw [← sum_sub_distrib, ← sum_add_distrib, ← add_zero
    (∑ i ∈ s, (q i * (logq i - logQ i) + (q i - p i) * Δ i)), ← key, ← sum_add_distrib]
  apply sum_congr rfl
  intro i hi
  rw [h i hi]
  ring

theorem adaptive_integral (s : Finset ι) (t : Finset κ) (p z : ι → ℝ)
    (guess : ι → κ → ℝ) (score : ι → κ → ℝ) (k : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hz : ∀ i ∈ s, 0 ≤ z i)
    (hn : ∑ i ∈ s, p i * z i = 1)
    (hg : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ guess i j)
    (hs : ∀ i ∈ s, ∑ j ∈ t, guess i j ≤ 1)
    (he : ∀ i ∈ s, ∀ j ∈ t, score i j ≤ z i * Real.exp k) :
    ∑ i ∈ s, p i * ∑ j ∈ t, guess i j * score i j ≤ Real.exp k := by
  calc
    _ ≤ ∑ i ∈ s, p i * (z i * Real.exp k) := by
      apply sum_le_sum
      intro i hi
      exact mul_le_mul_of_nonneg_left (matching_envelope _ _ _ _ (hg i hi)
        (hs i hi) (he i hi) (mul_nonneg (hz i hi) (Real.exp_pos _).le)) (hp i hi)
    _ = _ := by simp_rw [← mul_assoc, ← sum_mul, hn, one_mul]

theorem signed_groups (h o a b c ac bc abc : ℝ) :
    (h-o-a-bc)+(h-o-ac-b)-(h-o-abc)-(h-o-a-c-b) = abc+c-ac-bc := by ring

theorem prefix_count (v : ℕ → ℝ) (n : ℕ) :
    ∑ j ∈ range n, (∑ k ∈ range (j+1), v k) =
    ∑ k ∈ range n, ((n : ℝ)-k)*v k := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih, sum_range_succ v, sum_range_succ (n := n)
      (f := fun k => ((↑(n+1) : ℝ)-k)*v k)]
    push_cast
    have h : ∀ k : ℕ, ((n : ℝ)+1-k)*v k = ((n : ℝ)-k)*v k + v k :=
      fun k => by ring
    simp_rw [h, sum_add_distrib]
    ring

theorem all_rounds (D : ℕ → ℝ) (a b : ℝ) (ha : 0 < a) (hb : 0 < b)
    (init : D 0 ≤ a/b) (hd : ∀ i, 0 ≤ D i)
    (step : ∀ i, (D i)^2 ≤ a*(D i - D (i+1))) (n : ℕ) :
    D n ≤ a/((n : ℝ)+b) := by
  induction n with
  | zero => simpa using init
  | succ n ih =>
    rcases (hd (n+1)).eq_or_lt with hz | he
    · rw [← hz]
      positivity
    have hp : 0 < D n := by
      by_contra! h
      nlinarith [step n, hd n]
    have hb' : 0 < (n : ℝ)+b := by positivity
    have h₁ : b/a + (n : ℝ)/a ≤ 1/D n := by
      rw [← add_div, div_le_div_iff₀ ha hp]
      rw [le_div_iff₀ hb'] at ih
      linarith
    apply rate _ _ _ _ ha hb he
    push_cast
    rw [add_div]
    linarith [reciprocal_step _ _ _ hp he ha (step n)]

end FractCover231

#print axioms FractCover231.coordinate_holder
#print axioms FractCover231.matching_envelope
#print axioms FractCover231.factorial_cancel
#print axioms FractCover231.power_sum
#print axioms FractCover231.series_term
#print axioms FractCover231.subset_series
#print axioms FractCover231.all_moments
#print axioms FractCover231.mixture_density
#print axioms FractCover231.mass_step
#print axioms FractCover231.product_step
#print axioms FractCover231.exact_sum
#print axioms FractCover231.log_cap
#print axioms FractCover231.all_covers
#print axioms FractCover231.posterior_cancel
#print axioms FractCover231.collision_factor
#print axioms FractCover231.ranked_budget
#print axioms FractCover231.merged_identity
#print axioms FractCover231.crossing_cancels
#print axioms FractCover231.graft_tight
#print axioms FractCover231.merge_chain
#print axioms FractCover231.extension_four
#print axioms FractCover231.exact_slope
#print axioms FractCover231.support_error
#print axioms FractCover231.shadow_margin
#print axioms FractCover231.uniform_curve
#print axioms FractCover231.pythagoras
#print axioms FractCover231.oscillation
#print axioms FractCover231.sym_kl
#print axioms FractCover231.repair_row
#print axioms FractCover231.repair_col
#print axioms FractCover231.repaired_kl
#print axioms FractCover231.sweep_square
#print axioms FractCover231.reciprocal_step
#print axioms FractCover231.rate
#print axioms FractCover231.window
#print axioms FractCover231.input_perturbation
#print axioms FractCover231.adaptive_integral
#print axioms FractCover231.signed_groups
#print axioms FractCover231.prefix_count
#print axioms FractCover231.all_rounds
