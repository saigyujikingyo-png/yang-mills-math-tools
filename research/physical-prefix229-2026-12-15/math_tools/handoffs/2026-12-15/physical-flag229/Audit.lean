import Mathlib.LinearAlgebra.Matrix.Hadamard
import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Group.Finset.Powerset
import Mathlib.Data.Nat.Choose.Bounds

/-! 第 229 轮，有限标签逆向界、闭圈和共同列权。 -/
noncomputable section
namespace Flag229

open Finset
variable {ι α β : Type*}

theorem right_price (y : Finset ι) (nu nu' L : ι → ℝ)
    (h : ∀ i ∈ y, 0 < nu i) (h' : ∀ i ∈ y, 0 < nu' i)
    (base : ∑ i ∈ y, nu i * L i = 1) :
    ∑ i ∈ y, nu' i * (L i / (nu' i / nu i)) = 1 := by
  refine Eq.trans ?_ base
  apply sum_congr rfl
  intro i hi
  have m := h i hi
  have n := h' i hi
  field_simp

theorem tilt_bound (w h : ℝ) (hw : 0 < w) (hh : 0 < h) (hz : w ≤ 1) :
    1 / h ≤ 1 / (h*w) := by
  exact one_div_le_one_div_of_le (by positivity) (by nlinarith)

theorem guess_given_rest (perms : Finset ι) (r p : ι → ℝ) (m : ℕ)
    (hr : ∀ i ∈ perms, 0 < r i) (hp : ∑ i ∈ perms, p i ≤ 1) :
    ∑ i ∈ perms, (r i / (m.factorial : ℝ)) * (p i / r i) ≤
    1 / (m.factorial : ℝ) := by
  calc
    _ = (∑ i ∈ perms, p i) / (m.factorial : ℝ) := by
      rw [sum_div]
      apply sum_congr rfl
      intro i hi
      have h := hr i hi
      field_simp
    _ ≤ _ := div_le_div_of_nonneg_right hp (by positivity)

theorem lift_guess (obs : Finset α) (mass score : α → ℝ) (c : ℝ)
    (hm : ∀ o ∈ obs, 0 ≤ mass o) (hs : ∀ o ∈ obs, score o ≤ c)
    (hn : ∑ o ∈ obs, mass o = 1) :
    ∑ o ∈ obs, mass o * score o ≤ c := by
  calc
    _ ≤ ∑ o ∈ obs, mass o * c :=
      sum_le_sum fun o ho => mul_le_mul_of_nonneg_left (hs o ho) (hm o ho)
    _ = _ := by rw [← sum_mul, hn, one_mul]

theorem subset_bound (s : Finset ι) (b : ℝ) (hb : 0 ≤ b) :
    ∑ t ∈ s.powerset, b ^ t.card / (t.card.factorial : ℝ) ≤
      Real.exp (2 * Real.sqrt (s.card * b)) := by
  let x := Real.sqrt ((s.card : ℝ)*b)
  have hx : 0 ≤ x := Real.sqrt_nonneg _
  have hx2 : x^2 = (s.card : ℝ)*b := Real.sq_sqrt (by positivity)
  have he : (∑ i ∈ range (s.card+1), x^i / (i.factorial : ℝ)) ≤ Real.exp x :=
    Real.sum_le_exp_of_nonneg hx _
  rw [sum_powerset]
  calc
    _ = ∑ i ∈ range (s.card+1), (s.card.choose i : ℝ) *
                            (b^i / (i.factorial : ℝ)) := by
      apply sum_congr rfl
      intro i _
      rw [sum_powersetCard i s (fun k => b^k / (k.factorial : ℝ)), nsmul_eq_mul]
    _ ≤ ∑ i ∈ range (s.card+1), (x^i / (i.factorial : ℝ))^2 := by
      apply sum_le_sum
      intro i _
      calc
        _ ≤ ((s.card : ℝ)^i / (i.factorial : ℝ))*(b^i / (i.factorial : ℝ)) :=
          mul_le_mul_of_nonneg_right (Nat.choose_le_pow_div i s.card) (by positivity)
        _ = _ := by rw [div_pow, ← pow_mul, mul_comm i 2, pow_mul, hx2, mul_pow]
                    ring
    _ ≤ (∑ i ∈ range (s.card+1), x^i / (i.factorial : ℝ))^2 :=
      sum_sq_le_sq_sum_of_nonneg fun _ _ => by positivity
    _ ≤ (Real.exp x)^2 := pow_le_pow_left₀ (by positivity) he 2
    _ = _ := by rw [two_mul, Real.exp_add, pow_two]

theorem tagged_cost (s : Finset ι) (p : Finset ι → ℝ) (t : Finset ι) (ht : t ⊆ s)
    (x : ι → ℝ) (hp : ∀ a ⊆ s, 0 ≤ p a) (hx : ∀ i, 0 ≤ x i)
    (hmono : ∀ a b, a ⊆ b → b ⊆ s → p b ≤ p a) :
    p t * (∏ i ∈ t, max 1 (x i)) ≤
    ∑ a ∈ s.powerset, p a * ∏ i ∈ a, x i := by
  let a := t.filter fun i => 1 < x i
  have hat : a ⊆ t := filter_subset _ _
  have ha : a ∈ s.powerset := mem_powerset.mpr (hat.trans ht)
  have he : (∏ i ∈ t, max 1 (x i)) = ∏ i ∈ a, x i := by
    unfold a
    rw [prod_filter]
    apply prod_congr rfl
    intro i _
    split
    next h => exact max_eq_right h.le
    next h => exact max_eq_left (le_of_not_gt h)
  rw [he]
  exact (mul_le_mul_of_nonneg_right (hmono a t hat ht)
    (prod_nonneg fun i _ => hx i)).trans
    (single_le_sum (f := fun b => p b * ∏ i ∈ b, x i)
      (fun b hb => mul_nonneg (hp b (mem_powerset.mp hb)) (prod_nonneg fun i _ => hx i)) ha)

/-- Finite version of NFG8 with an arbitrary selector evaluated on the completed sample. -/
theorem all_subsets (s : Finset ι) (obs : Finset α) (w : α → ℝ) (b : ℝ) (hb : 0 ≤ b)
    (p : α → Finset ι → ℝ) (x : α → ι → ℝ) (pick : α → Finset ι)
    (hw : ∀ o ∈ obs, 0 ≤ w o) (ht : ∀ o ∈ obs, pick o ⊆ s)
    (hp : ∀ o ∈ obs, ∀ a ⊆ s, 0 ≤ p o a) (hx : ∀ o ∈ obs, ∀ i, 0 ≤ x o i)
    (hmono : ∀ o ∈ obs, ∀ a t, a ⊆ t → t ⊆ s → p o t ≤ p o a)
    (cost : ∀ a ⊆ s, (∑ o ∈ obs, w o * (p o a * ∏ i ∈ a, x o i)) ≤
                              b ^ a.card / (a.card.factorial : ℝ)) :
    (∑ o ∈ obs, w o * (p o (pick o) * ∏ i ∈ pick o, max 1 (x o i))) ≤
                              Real.exp (2 * Real.sqrt (s.card * b)) := by
  calc
    _ ≤ ∑ o ∈ obs, w o * ∑ a ∈ s.powerset, p o a * ∏ i ∈ a, x o i :=
      sum_le_sum fun o ho => mul_le_mul_of_nonneg_left
        (tagged_cost s (p o) (pick o) (ht o ho) (x o) (hp o ho) (hx o ho) (hmono o ho)) (hw o ho)
    _ = ∑ a ∈ s.powerset, ∑ o ∈ obs, w o * (p o a * ∏ i ∈ a, x o i) := by
      simp only [mul_sum]
      rw [sum_comm]
    _ ≤ _ := (sum_le_sum fun a ha => cost a (mem_powerset.mp ha)).trans (subset_bound s b hb)

/-- The selected low rows may depend on the entire batch of observations. -/
theorem low_selected (s : Finset ι) (obs : Finset α) (w : α → ℝ) (b : ℝ) (hb : 0 ≤ b)
    (p : α → Finset ι → ℝ) (x : α → ι → ℝ) (pick : α → Finset ι)
    (hw : ∀ o ∈ obs, 0 ≤ w o) (hn : ∑ o ∈ obs, w o = 1)
    (ht : ∀ o ∈ obs, pick o ⊆ s)
    (hp : ∀ o ∈ obs, ∀ a ⊆ s, 0 ≤ p o a) (hx : ∀ o ∈ obs, ∀ i, 0 ≤ x o i)
    (cost : ∀ a ⊆ s, (∑ o ∈ obs, w o * (p o a * ∏ i ∈ a, x o i)) ≤
                              b ^ a.card / (a.card.factorial : ℝ))
    (valid : ∀ o ∈ obs, p o (pick o) = 1)
    (tag : ∀ o ∈ obs, ∀ i ∈ pick o, Real.exp 2 ≤ x o i) :
    (∑ o ∈ obs, w o * (pick o).card) ≤ Real.sqrt (s.card * b) := by
  have hj := convexOn_exp.map_sum_le hw hn fun o _ => Set.mem_univ (2*((pick o).card : ℝ))
  have h : Real.exp (∑ o ∈ obs, w o * (2*((pick o).card : ℝ))) ≤
          Real.exp (2 * Real.sqrt (s.card * b)) := by
    calc
      _ ≤ ∑ o ∈ obs, w o * Real.exp (2*((pick o).card : ℝ)) := hj
      _ ≤ ∑ o ∈ obs, w o * ∑ a ∈ s.powerset, p o a * ∏ i ∈ a, x o i := by
        apply sum_le_sum
        intro o ho
        apply mul_le_mul_of_nonneg_left _ (hw o ho)
        calc
          _ = ∏ _ ∈ pick o, Real.exp 2 := by
            rw [prod_const, ← Real.exp_nat_mul, mul_comm]
          _ ≤ p o (pick o) * ∏ i ∈ pick o, x o i := by
            rw [valid o ho, one_mul]
            exact prod_le_prod (fun _ _ => Real.exp_nonneg _) (tag o ho)
          _ ≤ _ := single_le_sum (f := fun a => p o a * ∏ i ∈ a, x o i)
            (fun a ha => mul_nonneg (hp o ho a (mem_powerset.mp ha))
              (prod_nonneg fun i _ => hx o ho i)) (mem_powerset.mpr (ht o ho))
      _ = ∑ a ∈ s.powerset, ∑ o ∈ obs, w o * (p o a * ∏ i ∈ a, x o i) := by
        simp only [mul_sum]
        rw [sum_comm]
      _ ≤ _ := (sum_le_sum fun a ha => cost a (mem_powerset.mp ha)).trans (subset_bound s b hb)
  have h' := Real.exp_le_exp.mp h
  refine (mul_le_mul_iff_of_pos_left (by norm_num : (0:ℝ) < 2)).mp ?_
  apply le_trans _ h'
  rw [mul_sum]
  exact sum_le_sum fun i _ => le_of_eq (by ring)

theorem low_constant (n t : ℝ) (hn : 0 < n) :
    Real.sqrt (n*Real.exp (Real.log n-t+2)) / n = Real.exp 1 * Real.exp (-t/2) := by
  rw [div_eq_iff hn.ne', ← Real.exp_add]
  have h : n * Real.exp (Real.log n-t+2) = (Real.exp (1 + -t / 2) * n)^2 := by
    rw [mul_pow, ← Real.exp_nat_mul, show Real.log n-t+2 = Real.log n + 2*(1 + -t/2) by ring,
      Real.exp_add, Real.exp_log hn]
    norm_num
    ring
  rw [h, Real.sqrt_sq (by positivity)]

theorem row_product (s : Finset ι) (obs : Finset α) (w : α → ℝ) (b : ℝ) (hb : 0 ≤ b)
    (x : α → ι → ℝ)
    (cost : ∀ a ⊆ s, (∑ o ∈ obs, w o * ∏ i ∈ a, x o i) ≤
                              b ^ a.card / (a.card.factorial : ℝ)) :
    (∑ o ∈ obs, w o * ∏ i ∈ s, (1 + x o i)) ≤
                              Real.exp (2 * Real.sqrt (s.card * b)) := by
  simp only [prod_one_add, mul_sum]
  rw [sum_comm]
  exact (sum_le_sum fun a ha => cost a (mem_powerset.mp ha)).trans (subset_bound s b hb)

theorem threshold_charge (s : Finset ι) (v : ℝ) (I : ι → ℝ)
    (h : ∀ i ∈ s, I i ≤ v-2) :
    2 * (s.card : ℝ) ≤ ∑ i ∈ s, max (v-I i) 0 := by
  calc
    _ = ∑ _ ∈ s, (2:ℝ) := by rw [sum_const, nsmul_eq_mul, mul_comm]
    _ ≤ _ := sum_le_sum fun i hi => le_max_of_le_left (by linarith [h i hi])

theorem row_reciprocal (s : Finset ι) (p L : ι → ℝ) (n : ℝ)
    (hp : ∀ i ∈ s, 0 < p i) :
    (∑ i ∈ s, p i * (min 1 (L i / n) / p i)) = ∑ i ∈ s, min 1 (L i / n) := by
  apply sum_congr rfl
  intro i hi
  exact mul_div_cancel₀ _ (hp i hi).ne'

theorem row_threshold (p l n : ℝ) (hp : p ≤ 1) :
    p / min 1 (l/n) ≤ max 1 (n*p/l) := by
  by_cases h : l/n ≤ 1
  · rw [min_eq_right h, div_div_eq_mul_div, mul_comm p]
    exact le_max_right _ _
  · rw [min_eq_left (le_of_not_ge h), div_one]
    exact hp.trans (le_max_left _ _)


theorem mirror_mean (s : Finset ι) (w f : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, w i * f i)^2 ≤ (∑ i ∈ s, w i)*(∑ i ∈ s, w i * f i ^ 2) := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun i => Real.sqrt (w i))
    (fun i => Real.sqrt (w i)*f i)
  have he : (∑ i ∈ s, Real.sqrt (w i)*(Real.sqrt (w i)*f i)) =
      ∑ i ∈ s, w i * f i := by
    apply sum_congr rfl
    intro i hi
    rw [← mul_assoc, Real.mul_self_sqrt (hw i hi)]
  have ha : (∑ i ∈ s, Real.sqrt (w i)^2) = ∑ i ∈ s, w i :=
    sum_congr rfl fun i hi => Real.sq_sqrt (hw i hi)
  have hb : (∑ i ∈ s, (Real.sqrt (w i)*f i)^2) = ∑ i ∈ s, w i * f i ^ 2 := by
    apply sum_congr rfl
    intro i hi
    rw [mul_pow, Real.sq_sqrt (hw i hi)]
  rwa [he, ha, hb] at h

theorem mirror_pair (s : Finset ι) (w f : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, w i * f i)^2 ≤ ∑ i ∈ s, ∑ j ∈ s, w i * (w j * f j^2) := by
  simp only [← mul_sum]
  rw [← sum_mul]
  exact mirror_mean s w f hw

theorem leaf_charge (s : Finset ι) (nu L f : ι → ℝ) (t : ℝ)
    (hn : ∀ i ∈ s, 0 ≤ nu i) (hf : ∀ i ∈ s, f i ≤ t * L i)
    (he : ∑ i ∈ s, nu i * L i = 1) :
    ∑ i ∈ s, nu i * f i ≤ t := by
  calc
    _ ≤ ∑ i ∈ s, nu i * (t * L i) :=
        sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hf i hi) (hn i hi)
    _ = t * ∑ i ∈ s, nu i * L i := by
        rw [mul_sum]
        apply sum_congr rfl
        intro i _
        ring
    _ = _ := by rw [he, mul_one]

theorem true_edge_majorant (h t : ℝ) (r : ℕ) (hr : 2 ≤ r)
    (hh : 1 ≤ h) (ht : 0 ≤ t) :
    h^r * t^(r-1) ≤ (h^2*t)^(r-1) := by
  rw [mul_pow, ← pow_mul]
  exact mul_le_mul_of_nonneg_right (pow_le_pow_right₀ hh (by omega)) (by positivity)

theorem tilted_edge_majorant (a h t : ℝ) (r : ℕ) (hr : 2 ≤ r)
    (ha : 1 ≤ a) (hh : 1 ≤ h) (ht : 0 ≤ t) :
    a^r * h^r * t^(r-1) ≤ (a^2*h^2*t)^(r-1) := by
  rw [← mul_pow, ← mul_pow]
  exact true_edge_majorant _ _ r hr (one_le_mul_of_one_le_of_one_le ha hh) ht

theorem clipped_square (a b : ℝ) (ha : 0 ≤ a) :
    (min 1 a)^2 ≤ a^2 ∧ (min 1 a)^2 ≤ 1 ∧ min 1 b ≤ 1 := by
  have h : 0 ≤ min 1 a := le_min (by norm_num) ha
  refine ⟨pow_le_pow_left₀ h (min_le_right _ _) 2, ?_, min_le_left _ _⟩
  simpa using pow_le_pow_left₀ h (min_le_left (1:ℝ) a) 2

theorem bridge_collapse (x : Finset α) (y : Finset β)
    (l : α → ℝ) (k : α → β → ℝ) (r : β → ℝ) :
    (∑ u ∈ x, ∑ v ∈ y, l u * k u v * r v) =
      ∑ u ∈ x, l u * ∑ v ∈ y, k u v * r v := by
  simp only [mul_sum, mul_assoc]

theorem guarded_reciprocal (r a b : ℝ) (hr : 0 < r) (ha : 1 ≤ a) (hb : 1 ≤ b)
    (left : a / r < 1) (right : b*r < 1) : False := by
  have h : a < r := by simpa using (div_lt_iff₀ hr).mp left
  nlinarith

theorem crossing_budget (loss plain guarded omega mass t : ℝ) (ht : 0 < t)
    (h : loss ≤ plain + guarded) (hp : plain ≤ mass)
    (hi : t * guarded ≤ omega * mass) :
    loss ≤ (1 + omega / t) * mass := by
  have ha : guarded ≤ omega / t * mass := by
    rw [div_mul_eq_mul_div, le_div_iff₀ ht]
    linarith
  nlinarith

theorem deletion_sum (s : Finset ι) (c d k : ι → ℝ) (z : ℝ)
    (hc : ∀ i ∈ s, 0 ≤ c i) (hd : ∀ i ∈ s, d i ≤ k i*z)
    (hz : 0 < z) (hw : ∑ i ∈ s, c i*(2*k i) < 1) :
    z/2 < z - ∑ i ∈ s, c i * d i := by
  have h : (∑ i ∈ s, c i*d i) ≤ (∑ i ∈ s, c i*(2*k i)) * (z/2) := by
    rw [sum_mul]
    apply sum_le_sum
    intro i hi
    exact (mul_le_mul_of_nonneg_left (hd i hi) (hc i hi)).trans_eq (by ring)
  nlinarith

theorem pivot_positive (d n rhs : ℝ) (hd : 0 < d) (hn : 0 < n)
    (hr : 0 ≤ rhs) : 0 < n/d ∧ 0 ≤ rhs/(n/d) := by
  constructor <;> positivity

theorem add_price (s : Finset ι) (k p q : ι → ℝ) (x : ℝ)
    (hk : ∀ i ∈ s, 0 ≤ k i) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hq : ∀ i ∈ s, q i = p i + k i*x) (hx : 0 ≤ x) :
    ∀ i ∈ s, 0 ≤ q i := by
  intro i hi
  rw [hq i hi]
  exact add_nonneg (hp i hi) (mul_nonneg (hk i hi) hx)

theorem scaled_dominance (s : Finset ι) (k e p : ι → ℝ) (diag phi d c g ed : ℝ)
    (hg : 0 < g) (hp : ∀ i ∈ s, 0 ≤ p i) (hd : 0 ≤ diag) (hphi : 0 ≤ phi)
    (he : ∀ i ∈ s, |e i| ≤ g*k i) (hv : c*diag ≤ |ed|) (hc : g*d ≤ c)
    (h : (∑ i ∈ s, k i*p i) < d*diag*phi) :
    (∑ i ∈ s, |e i| *p i) < |ed| *phi := by
  calc
    _ ≤ ∑ i ∈ s, g*k i*p i :=
        sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (he i hi) (hp i hi)
    _ = g * ∑ i ∈ s, k i*p i := by simp only [mul_sum, mul_assoc]
    _ < g * (d*diag*phi) := mul_lt_mul_of_pos_left h hg
    _ = g*d*diag*phi := by ring
    _ ≤ c*diag*phi := mul_le_mul_of_nonneg_right
                         (mul_le_mul_of_nonneg_right hc hd) hphi
    _ ≤ _ := mul_le_mul_of_nonneg_right hv hphi

/-- The scaled comparison in NFG24 really gives an invertible square matrix. -/
theorem price_nonsingular [Fintype ι] [DecidableEq ι] (A : Matrix ι ι ℝ) (p : ι → ℝ)
    (hp : ∀ i, 0 < p i)
    (h : ∀ i, (∑ j ∈ univ.erase i, |A i j| *p j) < |A i i| *p i) :
    A.det ≠ 0 := by
  have inj : Function.Injective A.mulVec := by
    intro u v heq
    by_contra hne
    have hex : ∃ i, u i ≠ v i := by
      by_contra! he
      exact hne (funext he)
    obtain ⟨r, hr⟩ := hex
    let w := u - v
    have hw : A.mulVec w = 0 := by
      unfold w
      rw [Matrix.mulVec_sub, heq, sub_self]
    obtain ⟨i, _, hm⟩ := exists_max_image univ (fun j => |w j| / p j)
      ⟨r, mem_univ _⟩
    let t := |w i| / p i
    have ht : 0 < t := (div_pos (abs_pos.mpr (sub_ne_zero.mpr hr)) (hp r)).trans_le
                              (hm r (mem_univ r))
    have hi : A i i * w i + ∑ j ∈ univ.erase i, A i j * w j = 0 := by
      exact (add_sum_erase _ (fun j => A i j * w j) (mem_univ i)).trans (congrFun hw i)
    have key : |A i i * w i| < |A i i * w i| := by
      calc
        _ = |∑ j ∈ univ.erase i, A i j*w j| := by
             rw [eq_neg_of_add_eq_zero_left hi, abs_neg]
        _ ≤ ∑ j ∈ univ.erase i, |A i j*w j| := abs_sum_le_sum_abs _ _
        _ ≤ ∑ j ∈ univ.erase i, |A i j| *p j*t := by
             apply sum_le_sum
             intro j _
             have hj : |w j| ≤ t * p j := (div_le_iff₀ (hp j)).mp (hm j (mem_univ j))
             rw [abs_mul]
             exact (mul_le_mul_of_nonneg_left hj (abs_nonneg _)).trans_eq (by ring)
        _ = (∑ j ∈ univ.erase i, |A i j| *p j)*t := (sum_mul _ _ _).symm
        _ < |A i i| *p i*t := mul_lt_mul_of_pos_right (h i) ht
        _ = _ := by
             unfold t
             rw [abs_mul]
             have hz := (hp i).ne'
             field_simp
    exact lt_irrefl _ key
  exact (A.isUnit_iff_isUnit_det.mp (Matrix.mulVec_injective_iff_isUnit.mp inj)).ne_zero


theorem robust_square [Fintype ι] [DecidableEq ι]
    (A K : Matrix ι ι ℝ) (p : ι → ℝ) (g d c : ℝ)
    (hp : ∀ i, 0 < p i) (hg : 0 < g) (hd : ∀ i, 0 ≤ K i i)
    (he : ∀ i j, i ≠ j → |A i j| ≤ g*K i j) (hv : ∀ i, c*K i i ≤ |A i i|)
    (hc : g*d ≤ c)
    (h : ∀ i, ∑ j ∈ univ.erase i, K i j * p j < d * K i i * p i) :
    A.det ≠ 0 := by
  apply price_nonsingular A p hp
  intro i
  exact scaled_dominance _ (K i) (A i) p (K i i) (p i) d c g (A i i)
    hg (fun j _ => (hp j).le) (hd i) (hp i).le
    (fun j hj => he i j (mem_erase.mp hj).1.symm) (hv i) hc (h i)

theorem geometric_clip (q B a : ℝ) (n : ℕ) (hb : 1 ≤ B) (ha : 0 ≤ a)
    (h1 : q ≤ 1) (hg : q ≤ B * (∑ i ∈ range n, a^(i+1))) :
    q ≤ 2 * B * a := by
  by_cases h : a ≤ 1 / 2
  · have hsum : (∑ i ∈ range n, a^i) ≤ 2 := by
      have hp : 0 ≤ ∑ i ∈ range n, a ^ i := sum_nonneg fun i _ => pow_nonneg ha i
      nlinarith [geom_sum_mul a n, pow_nonneg ha n]
    have he : (∑ i ∈ range n, a^(i+1)) = (∑ i ∈ range n, a^i) * a := by
      rw [sum_mul]
      simp only [pow_succ]
    rw [he] at hg
    have hp : 0 ≤ B*a := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_right hsum hp]
  · nlinarith

theorem one_margin (n d b s : ℝ) (hn : 0 < n) (h : n*s < d)
    (hm : b ≤ s/2) :
    n*(s/2) < d - n*b := by nlinarith

theorem high_inclusion (I u v s q : ℝ) (hq : 0 < q)
    (h : v/q + s/2 < I) (hb : u ≤ s/2) :
    v < q * (I-u) := by
  rw [mul_comm q, ← div_lt_iff₀ hq]
  linarith

theorem high_fraction (m h b f : ℝ) (hb : 0 ≤ b) (hf : 0 ≤ f)
    (hp : h - b - f ≤ m) : max (h-m) 0 ≤ b+f := by
  exact max_le (by linarith) (by linarith)

theorem rank_fraction (m h r : ℝ) (hu : m ≤ r) :
    max (h-r) 0 ≤ max (h-m) 0 := by
  exact max_le_max (by linarith) le_rfl

theorem population_high (M Q Q' : ℝ) :
    Q - max (Q-M) 0 ≤ M ∧ M ≤ Q' + max (M-Q') 0 := by
  constructor
  · linarith [le_max_left (Q-M) 0]
  · linarith [le_max_left (M-Q') 0]

theorem keep_fixed_points (all moved : Finset ι) [DecidableEq ι]
    (w : ι → ℝ) (h : moved ⊆ all)
    (hp : ∀ i ∈ all, 0 ≤ w i) (hb : ∀ i ∈ all, w i ≤ 1) :
    (∏ i ∈ all, w i) ≤ ∏ i ∈ moved, w i := by
  have hu : (∏ i ∈ all \ moved, w i) ≤ 1 := by
    have hle : (∏ i ∈ all \ moved, w i) ≤ ∏ _i ∈ all \ moved, (1:ℝ) :=
      prod_le_prod (fun i hi => hp i (mem_sdiff.mp hi).1) (fun i hi => hb i (mem_sdiff.mp hi).1)
    simpa using hle
  rw [← prod_sdiff h]
  exact mul_le_of_le_one_left (prod_nonneg fun i hi => hp i (h hi)) hu

theorem insertion_weight (old new x : ℝ) (j : ℕ)
    (h : new = old + (j:ℝ)*(old*x)) :
    new = old*(1+(j:ℝ)*x) := by rw [h]; ring

theorem insertion_product (f : ℕ → ℝ) (x : ℝ) (h0 : f 0 = 1)
    (h : ∀ j, f (j+1) = f j + (j:ℝ)*(f j*x)) (n : ℕ) :
    f n = ∏ j ∈ range n, (1+(j:ℝ)*x) := by
  induction n with
  | zero => simpa using h0
  | succ n ih =>
      rw [prod_range_succ, insertion_weight (f n) _ x n (h n), ih]

theorem insertion_log (x : ℝ) (hx : 0 ≤ x) (n : ℕ) :
    Real.log (∏ j ∈ range n, (1+(j:ℝ)*x)) ≤ (n:ℝ)*((n:ℝ)-1)*x/2 := by
  induction n with
  | zero => simp
  | succ n ih =>
      rw [prod_range_succ, Real.log_mul
        (ne_of_gt (prod_pos fun j _ => by positivity)) (by positivity)]
      push_cast
      linarith [Real.log_le_sub_one_of_pos (show 0 < 1+(n:ℝ)*x by positivity)]

theorem positive_part (v s i : ℝ) :
    max ((v-s)-max (v-i) 0) 0 = max (min i v -s) 0 := by
  rcases le_total i v with h | h
  · rw [min_eq_left h, max_eq_left (sub_nonneg.mpr h)]
    congr 1
    ring
  · rw [min_eq_right h, max_eq_right (sub_nonpos.mpr h), sub_zero]

theorem slope (x s w : ℝ) (hw : 0 < w) :
    0 ≤ max (x-s) 0 - max (x-(s+w)) 0 ∧
    max (x-s) 0 - max (x-(s+w)) 0 ≤ w := by
  constructor
  · exact sub_nonneg.mpr (max_le_max (by linarith) le_rfl)
  · apply sub_le_iff_le_add.mpr
    exact max_le (by linarith [le_max_left (x-(s+w)) 0])
      (by linarith [le_max_right (x-(s+w)) 0])

theorem slope_upper (u v a b err : ℝ) (hu : |u-a| ≤ err) (hv : |v-b| ≤ err) :
    |(u-v)-(a-b)| ≤ 2*err := by
  rw [abs_le] at *
  constructor <;> linarith

theorem guess_split (p u v : ℝ) (hu : 3*p/4 ≤ u) (hv : v ≤ p/4) :
    p/2 ≤ u-v := by linarith

theorem crossing_sum (n h p : ℝ) (hn : 0 < n) (hh : 0 < h)
    (hp : p ≤ 2/(64*n*h)) : 2*h*n*p ≤ 1/16 := by
  have h0 : 0 < 64*n*h := by positivity
  have h1 := (le_div_iff₀ h0).mp hp
  linarith

theorem tree_term (k n H : ℝ) (hk : 0 < k) (hn : 0 < n) (hH : 0 < H) :
    let p := k/(64*n*H)
    let l := 2*k*p
    (p/2)^2 * (n/(8*l)) = 1/(4096*H) := by
  dsimp
  field_simp
  ring

theorem tree_growth (H x : ℝ) (hh : 0 < H) (hx : 0 ≤ x)
    (hs : x^2 = 1/(4096*H)) :
    H*x = Real.sqrt H/64 := by
  have hp : 0 ≤ H*x := mul_nonneg hh.le hx
  have hy : 0 ≤ Real.sqrt H/64 := by positivity
  have h : (H*x)^2 = (Real.sqrt H/64)^2 := by
    rw [mul_pow, div_pow, hs, Real.sq_sqrt hh.le]
    field_simp
    ring
  nlinarith

theorem smallest_price (size A p d : ℝ) (hp : 0 < p) (h : (size-1)*p < d*A*p) :
    size-1 < d*A := (mul_lt_mul_iff_of_pos_right hp).mp h


theorem projected_price [DecidableEq α] (obs : Finset α) (s : Finset β)
    (p q : β → ℝ) (f : β → α) (W : α → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∀ i ∈ s, 0 < q i) (hf : ∀ i ∈ s, f i ∈ obs)
    (hn : ∑ a ∈ obs, (∑ i ∈ s, if f i = a then p i else 0) * W a = 1) :
    ∑ i ∈ s, q i * (W (f i) / (q i / p i)) = 1 := by
  apply right_price s p q (fun i => W (f i)) hp hq
  simp only [sum_mul, ite_mul, zero_mul] at hn
  rw [sum_comm] at hn
  refine Eq.trans ?_ hn
  apply sum_congr rfl
  intro i hi
  simp [hf i hi]

theorem pair_margin (c d u v a b x y : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hd : 0 ≤ d) (hx : c*a ≤ |x|) (hy : d*b ≤ |y|)
    (hm : u*v ≤ c*d) : u*v*(a*b) ≤ |x*y| := by
  calc
    _ ≤ c*d*(a*b) := mul_le_mul_of_nonneg_right hm (mul_nonneg ha hb)
    _ = c*a*(d*b) := by ring
    _ ≤ _ := by
      rw [abs_mul]
      exact mul_le_mul hx hy (mul_nonneg hd hb) (abs_nonneg _)

theorem product_width [Fintype ι] [Fintype α] [Fintype β]
    (U : Matrix ι α ℝ) (V : Matrix α ι ℝ) (X : Matrix ι β ℝ) (Y : Matrix β ι ℝ) :
    ((U*V).hadamard (X*Y)).rank ≤ Fintype.card α * Fintype.card β := by
  let L : Matrix ι (α × β) ℝ := Matrix.of fun i k => U i k.1 * X i k.2
  let R : Matrix (α × β) ι ℝ := Matrix.of fun k j => V k.1 j * Y k.2 j
  have fact : (U*V).hadamard (X*Y) = L*R := by
    ext i j
    simp only [Matrix.hadamard_apply, Matrix.mul_apply, Fintype.sum_prod_type, L, R,
      Matrix.of_apply, sum_mul, mul_sum]
    rw [sum_comm]
    apply sum_congr rfl
    intro a _
    apply sum_congr rfl
    intro b _
    ring
  rw [fact, ← Fintype.card_prod]
  exact (Matrix.rank_mul_le_left L R).trans (Matrix.rank_le_card_width L)

theorem paired_obstruction [Fintype ι] [DecidableEq ι] [Fintype α] [Fintype β]
    (U : Matrix ι α ℝ) (V : Matrix α ι ℝ) (X : Matrix ι β ℝ) (Y : Matrix β ι ℝ)
    (K : Matrix ι ι ℝ) (p : ι → ℝ) (g d c : ℝ)
    (hp : ∀ i, 0 < p i) (hg : 0 < g) (hd : ∀ i, 0 ≤ K i i)
    (he : ∀ i j, i ≠ j → |(U*V) i j * (X*Y) i j| ≤ g*K i j)
    (hv : ∀ i, c*K i i ≤ |(U*V) i i * (X*Y) i i|)
    (hc : g*d ≤ c)
    (h : ∀ i, ∑ j ∈ univ.erase i, K i j * p j < d * K i i * p i) :
    Fintype.card ι ≤ Fintype.card α * Fintype.card β := by
  have hdet := robust_square ((U*V).hadamard (X*Y)) K p g d c hp hg hd he hv hc h
  have hu := (Matrix.isUnit_iff_isUnit_det _).mpr (isUnit_iff_ne_zero.mpr hdet)
  exact (Matrix.rank_of_isUnit _ hu).ge.trans (product_width U V X Y)

theorem fractional_packing (s : Finset α) (roots : Finset β)
    (weight deficit : α → ℝ) (inc : α → β → ℝ) (lost : β → ℝ)
    (hw : ∀ a ∈ s, 0 ≤ weight a)
    (hl : ∀ i ∈ roots, 0 ≤ lost i)
    (hd : ∀ a ∈ s, deficit a ≤ ∑ i ∈ roots, inc a i * lost i)
    (hb : ∀ i ∈ roots, ∑ a ∈ s, weight a * inc a i ≤ 1) :
    ∑ a ∈ s, weight a * deficit a ≤ ∑ i ∈ roots, lost i := by
  calc
    _ ≤ ∑ a ∈ s, weight a * ∑ i ∈ roots, inc a i * lost i :=
      sum_le_sum fun a ha => mul_le_mul_of_nonneg_left (hd a ha) (hw a ha)
    _ = ∑ i ∈ roots, (∑ a ∈ s, weight a * inc a i) * lost i := by
      simp only [sum_mul, mul_sum, mul_assoc]
      exact sum_comm
    _ ≤ _ := by
      apply sum_le_sum
      intro i hi
      exact (mul_le_mul_of_nonneg_right (hb i hi) (hl i hi)).trans_eq (one_mul _)

theorem advice_rebate (s : Finset ι) (post base g : ι → ℝ)
    (hb : ∀ i ∈ s, 0 ≤ base i) (hg : ∀ i ∈ s, 0 ≤ g i) :
    ∑ i ∈ s, post i * (base i / post i * g i) ≤ ∑ i ∈ s, base i * g i := by
  apply sum_le_sum
  intro i hi
  rw [← mul_assoc]
  by_cases h : post i = 0
  · rw [h, zero_mul, zero_mul]
    exact mul_nonneg (hb i hi) (hg i hi)
  · rw [mul_div_cancel₀ _ h]

theorem advice_budget (u k n t x y : ℝ) (hu : 0 < u) (hn : 0 < n)
    (h : u*k-x ≤ 2*n*Real.exp ((u-t)/2))
    (g : u*k-y ≤ 2*n*Real.exp ((u-t)/2)) :
    k/n ≤ (2*Real.exp ((u-t)/2)+min x y/n)/u := by
  rw [le_div_iff₀ hu, div_mul_eq_mul_div, ← sub_le_iff_le_add, ← sub_div, div_le_iff₀ hn]
  rcases le_total x y with a | a
  · rw [min_eq_left a]
    nlinarith
  · rw [min_eq_right a]
    nlinarith

theorem advice_coin (r d budget unitCost : ℝ)
    (hr : r < 1) (hd : d ≤ budget) (hu : 0 < unitCost) :
    let q := min 1 ((budget - d) / ((1-r)*unitCost))
    0 ≤ q ∧ q ≤ 1 ∧ d + q*(1-r)*unitCost ≤ budget ∧
    r + q*(1-r) = min 1 (r + (budget-d)/unitCost) := by
  have hp : 0 < 1-r := sub_pos.mpr hr
  have hz : 0 < (1-r)*unitCost := by positivity
  dsimp
  refine ⟨le_min zero_le_one (div_nonneg (sub_nonneg.mpr hd) hz.le), min_le_left _ _, ?_, ?_⟩
  · rw [mul_assoc]
    have a := (le_div_iff₀ hz).mp (min_le_right (1:ℝ) ((budget-d) / ((1-r)*unitCost)))
    linarith
  · have eq : (budget-d)/((1-r)*unitCost)*(1-r) = (budget-d)/unitCost := by
      field_simp
    rcases le_total 1 ((budget-d)/((1-r)*unitCost)) with h | h
    · have hm := mul_le_mul_of_nonneg_right h hp.le
      rw [eq] at hm
      rw [min_eq_left h, min_eq_left (by linarith : 1 ≤ r + (budget-d)/unitCost)]
      ring
    · have hm := mul_le_mul_of_nonneg_right h hp.le
      rw [eq] at hm
      rw [min_eq_right h, min_eq_right (by linarith : r + (budget-d)/unitCost ≤ 1), eq]

end Flag229


#print axioms Flag229.right_price
#print axioms Flag229.tilt_bound
#print axioms Flag229.guess_given_rest
#print axioms Flag229.lift_guess
#print axioms Flag229.subset_bound
#print axioms Flag229.tagged_cost
#print axioms Flag229.all_subsets
#print axioms Flag229.low_selected
#print axioms Flag229.low_constant
#print axioms Flag229.row_product
#print axioms Flag229.threshold_charge
#print axioms Flag229.row_reciprocal
#print axioms Flag229.row_threshold
#print axioms Flag229.mirror_mean
#print axioms Flag229.mirror_pair
#print axioms Flag229.leaf_charge
#print axioms Flag229.true_edge_majorant
#print axioms Flag229.tilted_edge_majorant
#print axioms Flag229.clipped_square
#print axioms Flag229.bridge_collapse
#print axioms Flag229.guarded_reciprocal
#print axioms Flag229.crossing_budget
#print axioms Flag229.deletion_sum
#print axioms Flag229.pivot_positive
#print axioms Flag229.add_price
#print axioms Flag229.scaled_dominance
#print axioms Flag229.price_nonsingular
#print axioms Flag229.robust_square
#print axioms Flag229.geometric_clip
#print axioms Flag229.one_margin
#print axioms Flag229.high_inclusion
#print axioms Flag229.high_fraction
#print axioms Flag229.rank_fraction
#print axioms Flag229.population_high
#print axioms Flag229.keep_fixed_points
#print axioms Flag229.insertion_weight
#print axioms Flag229.insertion_product
#print axioms Flag229.insertion_log
#print axioms Flag229.positive_part
#print axioms Flag229.slope
#print axioms Flag229.slope_upper
#print axioms Flag229.guess_split
#print axioms Flag229.crossing_sum
#print axioms Flag229.tree_term
#print axioms Flag229.tree_growth
#print axioms Flag229.smallest_price

#print axioms Flag229.projected_price
#print axioms Flag229.pair_margin
#print axioms Flag229.product_width
#print axioms Flag229.paired_obstruction
#print axioms Flag229.fractional_packing

#print axioms Flag229.advice_rebate
#print axioms Flag229.advice_budget

#print axioms Flag229.advice_coin
