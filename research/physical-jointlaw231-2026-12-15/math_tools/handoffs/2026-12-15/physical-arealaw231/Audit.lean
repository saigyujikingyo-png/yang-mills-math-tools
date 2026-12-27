import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! DAL231 的有限部分。几何、积分和多层核的前提见 README。 -/
noncomputable section
namespace AreaLaw231
open Finset
variable {ι : Type*}

theorem positive_mass (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    p - q ≤ p * Real.log (p / q) := by
  have h := mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos (div_pos hq hp)) hp.le
  rw [Real.log_div hq.ne' hp.ne', mul_sub, mul_sub, mul_div_cancel₀ _ hp.ne', mul_one] at h
  rw [Real.log_div hp.ne' hq.ne']
  linarith

theorem nonnegative_KL (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∀ i ∈ s, 0 < q i)
    (ht : ∑ i ∈ s, p i = ∑ i ∈ s, q i) :
    0 ≤ ∑ i ∈ s, p i * Real.log (p i / q i) := by
  have h := sum_le_sum (s := s) fun i hi => positive_mass _ _ (hp i hi) (hq i hi)
  rw [sum_sub_distrib, ht, sub_self] at h
  exact h

theorem ratio_chain (x y z : ℝ) (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) :
    Real.log (x / z) = Real.log (x / y) + Real.log (y / z) := by
  rw [Real.log_div hx.ne' hz.ne', Real.log_div hx.ne' hy.ne',
      Real.log_div hy.ne' hz.ne']
  ring

theorem conditional_comparison (p q a b c d m : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hm : 0 < m) (hp : 0 ≤ p) (h : p ≤ m*q)
    (hu : a ≤ m*c) (hv : b ≤ m*d) :
    p^2/(c*d) ≤ m^4 * (q^2/(a*b)) := by
  rw [← mul_div_assoc, div_le_div_iff₀ (by positivity) (by positivity)]
  calc
    _ ≤ (m*q)^2 * ((m*c)*(m*d)) :=
      mul_le_mul (pow_le_pow_left₀ hp h 2)
        (mul_le_mul hu hv hb.le (by positivity)) (by positivity) (by positivity)
    _ = _ := by ring

theorem weighted_square (s : Finset ι) (p f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i * f i)^2 ≤ ∑ i ∈ s, p i * (f i)^2 := by
  let m := ∑ i ∈ s, p i*f i
  have h := sum_nonneg (s := s) (f := fun i => p i*(f i-m)^2)
    fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  have eq : ∀ i, p i*(f i-m)^2 = p i*(f i)^2 - p i*f i*(2*m) + p i*m^2 :=
    fun i => by ring
  simp_rw [eq] at h
  rw [sum_add_distrib, sum_sub_distrib, ← sum_mul, ← sum_mul, ht] at h
  dsimp [m] at h
  nlinarith

theorem rank_square (s : Finset ι) (w : ι → ℝ) (h : ∀ i ∈ s, |w i| ≤ 3/2) :
    (∑ i ∈ s, (w i)^2) ≤ (s.card : ℝ)*(3/2)^2 := by
  calc
    _ ≤ ∑ _i ∈ s, (3/2:ℝ)^2 := sum_le_sum fun i hi => by
      simpa using pow_le_pow_left₀ (abs_nonneg (w i)) (h i hi) 2
    _ = _ := by simp

theorem relative_rank (e b r : ℝ) (h₁ : e/4 ≤ b) (h₂ : b ≤ r*(3/2)^2) :
    e ≤ 9*r := by linarith

theorem short_tail (s : Finset ι) (p : ι → ℝ) (m n : ℕ)
    (c : ℝ) (hp : ∀ i ∈ s, 0 ≤ p i)
    (ht : ∀ i ∈ s, (p i)^m ≤ c) :
    (∑ i ∈ s, (p i)^(m*(n+1))) ≤ c^n * ∑ i ∈ s, (p i)^m := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  rw [pow_mul, pow_succ]
  have hh := pow_nonneg (hp i hi) m
  exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hh ((ht i hi).trans (le_refl c)) n) hh

theorem opposite_scale (k m g : ℝ) (h : g^2 = k*m) :
    k^2*g*g = k^3*m := by linear_combination k^2 * h

theorem quarter_scale (r : ℝ) :
    (r^4)^2*r*r^3 = (r^4)^3 := by ring

theorem seventh_scale (r : ℝ) :
    (r^7)^2*r^4*r^3 = (r^7)^3 ∧ (r^4)^2 = r^7*r := by constructor <;> ring

theorem schatten_parameter (p : ℝ) (hp : 8 ≤ p) :
    let θ := p/(2*p-8)
    (1-θ)/4 + θ/p = 1/8 ∧ 1/2 ≤ θ ∧ θ ≤ 1 := by
  have hp' : 0 < p := by linarith
  have hd : 0 < 2*p-8 := by linarith
  dsimp
  refine ⟨?_, ?_, ?_⟩
  · generalize heq : (2*p-8) = d
    have hdp : 0 < d := heq ▸ hd
    field_simp
    rw [← heq]
    ring
  · rw [le_div_iff₀ hd]
    linarith
  · rw [div_le_iff₀ hd]
    linarith

theorem replicate_cost (p θ f d a z c : ℝ)
    (hp : 0 < p) (ht : 0 < θ)
    (h : θ*f ≤ d+(1-θ)*a/4 + θ/p*z) :
    p*f-(z-c) ≤ p/θ*(d+(1-θ)*a/4)+c := by
  have h' := mul_le_mul_of_nonneg_left h (div_pos hp ht).le
  field_simp at h' ⊢
  linarith

theorem copy_average (s : Finset ι) (x : ι → ℝ) (t b : ℝ)
    (ha : ∀ i ∈ s, t ≤ x i) (hb : ∑ i ∈ s, x i ≤ b) :
    (s.card : ℝ)*t ≤ b := by
  simpa using (sum_le_sum ha).trans hb

theorem four_axis_cancellation (p : ℝ) (hp : 0 < p) :
    p^4 / (p/2)^4 = 16 := by field_simp; ring

theorem shell_cut (u g r x f d l : ℝ)
    (a : u-g ≤ l) (b : g-r ≤ x) (c : r-f ≤ d) :
    u-f ≤ l+x+d := by linarith

theorem reveal_shells (h : ℕ → ℝ) (n : ℕ) :
    (∑ i ∈ range n, (h i - h (i+1))) = h 0 - h n := by
  induction n with
  | zero => simp
  | succ n ih => rw [sum_range_succ, ih]; ring

theorem marginal_gain (u a b m : ℝ) (h : a ≤ b) (g : u-a ≤ m) :
    u-b ≤ m := by linarith

theorem total_chain (s : Finset ι) (x q : ι → ℝ) (z y : ℝ) :
    (∑ i ∈ s, (q i+x i)) - (z+y)
      = ((∑ i ∈ s, q i)-z) + ((∑ i ∈ s, x i)-y) := by
  rw [sum_add_distrib]
  ring

theorem delete_cost (s : Finset ι) (h : ι → ℝ) (a b d k : ℝ)
    (he : ∀ i ∈ s, h i ≤ 0) (hf : -b ≤ d+k) :
    a + (∑ i ∈ s, h i) - b ≤ a + d+k := by
  have hs : (∑ i ∈ s, h i) ≤ 0 := sum_nonpos he
  linarith

theorem total_step (old small joint coarse cost err : ℝ)
    (hu : old ≤ small+cost) (hv : small ≤ joint) (hw : joint ≤ coarse+err) :
    old ≤ coarse+cost+err := by linarith

theorem level_sum (t c : ℕ → ℝ) (n : ℕ)
    (h : ∀ i < n, t (i+1) ≤ t i+c i) :
    t n ≤ t 0 + ∑ i ∈ range n, c i := by
  have g := sum_le_sum (s := range n) (f := fun i => t (i+1)-t i)
    (g := c) (fun i hi => sub_le_iff_le_add'.mpr (h i (mem_range.mp hi)))
  have s := reveal_shells (fun i => -t i) n
  simp only [neg_sub_neg] at s
  linarith

theorem edge_count (l w d : ℝ) :
    (2*w*d)*(l*d)^2*(2*w*d) = 4*(w*d)^2*l^2*d^2 := by ring

theorem tilted_score (i d a b x : ℝ) (h : x = i+a+b-d)
    (ha : a ≤ d) (hb : b ≤ d) : x ≤ i+d := by linarith

theorem tilt_to_moment (m d r s b : ℝ) (hb : 0 < b)
    (h : m ≤ r+b*d) (hr : s ≤ m/b-d) : s ≤ r/b := by
  rw [← sub_le_iff_le_add] at h
  have h₁ := (div_le_iff₀ hb).2 (show m-r ≤ d*b by nlinarith)
  rw [sub_div] at h₁
  linarith

theorem negative_part (q l : ℝ) (hq : 0 < q) (hl : 0 < l) :
    q * Real.log (l / q) ≤ l-q := by
  have h := mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos (div_pos hl hq)) hq.le
  rw [mul_sub, mul_div_cancel₀ _ hq.ne', mul_one] at h
  exact h

theorem corner_union (z t i a v : ℝ)
    (h : i < z-a-3*v) : z-t > a+2*v ∨ t-i > v := by
  by_contra! hn
  linarith

theorem posterior_miss (s : Finset ι) (q : ι → ℝ) (j : ι) (hj : j ∈ s) :
    1 - (∑ i ∈ s, (q i)^2) ≤ 2*(1-q j) := by
  have h := single_le_sum (s := s) (f := fun i => (q i)^2)
    (fun i _ => sq_nonneg _) hj
  nlinarith [sq_nonneg (1-q j)]

theorem posterior_log (q u v : ℝ) (hq : 0 < q)
    (hu : q ≤ u) (hv : q ≤ v) (hu' : u ≤ 1) (hv' : v ≤ 1) :
    |Real.log (q/(u*v))| ≤ -Real.log q := by
  have hpu := hq.trans_le hu
  have hpv := hq.trans_le hv
  have a := Real.log_le_log hq hu
  have b := Real.log_le_log hq hv
  have c := Real.log_nonpos hpu.le hu'
  have d := Real.log_nonpos hpv.le hv'
  rw [Real.log_div hq.ne' (mul_pos hpu hpv).ne', Real.log_mul hpu.ne' hpv.ne']
  exact abs_le.mpr ⟨by linarith, by linarith⟩

end AreaLaw231

#print axioms AreaLaw231.positive_mass
#print axioms AreaLaw231.nonnegative_KL
#print axioms AreaLaw231.ratio_chain
#print axioms AreaLaw231.conditional_comparison
#print axioms AreaLaw231.weighted_square
#print axioms AreaLaw231.rank_square
#print axioms AreaLaw231.relative_rank
#print axioms AreaLaw231.short_tail
#print axioms AreaLaw231.opposite_scale
#print axioms AreaLaw231.quarter_scale
#print axioms AreaLaw231.seventh_scale
#print axioms AreaLaw231.schatten_parameter
#print axioms AreaLaw231.replicate_cost
#print axioms AreaLaw231.copy_average
#print axioms AreaLaw231.four_axis_cancellation
#print axioms AreaLaw231.shell_cut
#print axioms AreaLaw231.reveal_shells
#print axioms AreaLaw231.marginal_gain
#print axioms AreaLaw231.total_chain
#print axioms AreaLaw231.delete_cost
#print axioms AreaLaw231.total_step
#print axioms AreaLaw231.level_sum
#print axioms AreaLaw231.edge_count
#print axioms AreaLaw231.tilted_score
#print axioms AreaLaw231.tilt_to_moment
#print axioms AreaLaw231.negative_part
#print axioms AreaLaw231.corner_union
#print axioms AreaLaw231.posterior_miss
#print axioms AreaLaw231.posterior_log
