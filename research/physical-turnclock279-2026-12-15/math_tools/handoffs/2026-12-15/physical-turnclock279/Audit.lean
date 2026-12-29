import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

noncomputable section
namespace Turnclock279
open Finset
variable {ι : Type} {a b c d e f g l m n p q r t u v x y z : ℝ}

/- Finite weighted forms of the two successive Jensen steps. -/
theorem avg_sq (S : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ S, 0 ≤ w i) (h1 : ∑ i ∈ S, w i = 1) :
    (∑ i ∈ S, w i * f i)^2 ≤ ∑ i ∈ S, w i * (f i)^2 := by
  set t := ∑ i ∈ S, w i * f i with ht
  have h := sum_nonneg (s := S)
      (f := fun i => w i * (f i - t)^2)
      (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))
  have hh : (∑ i ∈ S, w i * (f i - t)^2) =
      (∑ i ∈ S, w i * (f i)^2) - 2*t*(∑ i ∈ S, w i*f i) +
         t^2*(∑ i ∈ S, w i) := by
    rw [mul_sum _ _ (2*t), mul_sum _ _ (t^2), ← sum_sub_distrib, ← sum_add_distrib]
    exact sum_congr rfl fun _ _ => by ring
  rw [hh, ← ht, h1] at h
  linarith

theorem dyadic_jensen (S : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ S, 0 ≤ w i) (h1 : ∑ i ∈ S, w i = 1) (n : ℕ) :
    (∑ i ∈ S, w i * f i)^(2^(n+1)) ≤
        ∑ i ∈ S, w i * (f i)^(2^(n+1)) := by
  induction n with
  | zero => simpa using avg_sq S w f hw h1
  | succ n ih =>
    let k : ℕ := 2^(n+1)
    have hp : 0 ≤ (∑ i ∈ S, w i * f i)^k := by
      unfold k
      rw [pow_succ, pow_mul]
      exact sq_nonneg _
    have h := (pow_le_pow_left₀ hp ih 2).trans
        (avg_sq S w (fun i => f i ^ k) hw h1)
    simp only [← pow_mul] at h
    simpa only [pow_succ 2 (n+1), k] using h

theorem arc_subtract (h : p = x+y) (ha : |a-x| ≤ t) (hb : |b-y| ≤ u) :
    |p-a-b| ≤ t+u := by
  rw [abs_le] at *
  constructor <;> linarith

theorem domination (hs : x ≤ y) (ha : b ≤ a) (hc : y ≤ c) :
    x+b ≤ c+a := by linarith

theorem meet_budget (h : x = y+z) (h0 : y ≤ u) (h1 : z ≤ v) :
    x ≤ u+v := by linarith

theorem head_lower (ha : |a-q| ≤ x) (hb : |a*t-b| ≤ y)
    (hc : q-z ≤ b) : a - (x+y+z) ≤ a*t := by
  linarith [(abs_le.mp ha).2, (abs_le.mp hb).1]

theorem pass_upper (ht : x ≤ t+y) (h : t ≤ c) :
    x ≤ c+y := by linarith

theorem survivor (h0 : 0 < a) (h1 : a-p ≤ a*t) :
    1 - p/a ≤ t := by
  field_simp; linarith

theorem discrete_budget (h : x ≤ 1) (hz : 0 ≤ z)
    (hn : 1 ≤ v*q) (hv : 0 ≤ v) :
    x ≤ v*(q+z) := by
  nlinarith [mul_nonneg hv hz]

theorem peak_omitted (ht : 0 < t) (hp : t*p ≤ z) :
    p ≤ z/t := by
  apply (le_div_iff₀ ht).mpr
  linarith

theorem retain_under_shift (h : q ≥ w) (hz : z < e) :
    w-e < q-z := by linarith

theorem derivative_test (hl : l ≤ 1) (h : 1 ≤ (b-2)*x) :
    0 ≤ (b-2)*x-l := by linarith

theorem log_budget (r : ℕ) (h : 0 < a) (hk : Real.log a ≥ -t - t^2) :
    Real.exp ((r:ℝ)*(-t-t^2)) ≤ a^r := by
  have h' := Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left hk (Nat.cast_nonneg r : (0:ℝ) ≤ r))
  rw [Real.exp_nat_mul (Real.log a) r, Real.exp_log h] at h'
  exact h'

theorem exp_slack (hd : 0 ≤ d) (ha : 0 ≤ a) :
    Real.exp (-d) - Real.exp (-d-a) ≤ a := by
  have h : Real.exp (-d) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
  have ha' := Real.add_one_le_exp (-a)
  rw [sub_eq_add_neg (-d), Real.exp_add]
  nlinarith [mul_le_mul_of_nonneg_left ha' (Real.exp_pos (-d)).le]

theorem weight_spectrum (hx : 0 ≤ x) 
    (hk : w ≤ c) : w * x ≤ c * x := by
  exact mul_le_mul_of_nonneg_right hk hx

theorem local_count (h : x ≤ t + (k+6)*a) (hp : 0 ≤ p) :
    p*x ≤ p*t+p*(k+6)*a := by nlinarith [mul_le_mul_of_nonneg_left h hp]

theorem two_anchor (hx : x ≤ b+c) (hy : y ≤ c+d) :
    x+y ≤ b+d+2*c := by linarith

theorem positivity_coupling (ha : 0 ≤ a - x)
    (hc : 0 ≤ v) (hv : v ≤ b-x) (hu : u ≤ a-x) (hh : x^2 ≤ u*v) :
    x^2 ≤ (a-x)*(b-x) := by
  exact hh.trans ((mul_le_mul_of_nonneg_right hu hc).trans
            (mul_le_mul_of_nonneg_left hv ha))

theorem harmonic_bound (h : x^2 ≤ (a-x)*(b-x)) (hp : 0 < a+b) :
    x ≤ a*b/(a+b) := by
  apply (le_div_iff₀ hp).mpr; nlinarith

theorem psd_rate (hr : 0 ≤ r) (hx : x^2 ≤ (1/2-x)*(r/2-x)) :
    2*x ≤ r/(1+r) := by
  apply (le_div_iff₀ (by linarith : 0 < 1+r)).mpr; nlinarith

theorem harmonic_attain (ha : 0 < a) (hb : 0 ≤ b) :
    2*a*b/(a+b) = a*(b/(a+b))+b*(a/(a+b)) := by
  have hp : 0 < a+b := by positivity
  field_simp
  ring

theorem cross_budget (hp : 0 ≤ p) :
    2*p*x*y ≤ p*x^2+p*y^2 := by
  nlinarith [mul_nonneg hp (sq_nonneg (x-y))]

theorem cross_lower (hp : 0 ≤ p) :
    -(p*x^2+p*y^2) ≤ 2*p*x*y := by
  nlinarith [mul_nonneg hp (sq_nonneg (x+y))]

theorem schur (hp : 0 < p) (h : a^2 ≤ p*b) :
    a^2/p ≤ b := by
  apply (div_le_iff₀ hp).mpr; linarith

theorem schur_sum (h : s^2 ≤ s*(a+b)) (hp : 0 ≤ a+b) :
    s ≤ a+b := by
  by_contra! c
  nlinarith

theorem drop (h : 0 < t) (hs : t < 1)
    (hb : s/t + a-s ≤ a + b) : s ≤ b*t/(1-t) := by
  apply (le_div_iff₀ (by linarith : 0 < 1-t)).mpr
  have hst : s/t ≤ s+b := by linarith
  have h' := (div_le_iff₀ h).mp hst
  nlinarith

theorem threshold (h : 0 < t) (hs : t < 1/(1+r)) (hr : 0 ≤ r) :
    0 < 1-r*t/(1-t) := by
  have hn : 0 < 1+r := by linarith
  have h' := (lt_div_iff₀ hn).mp hs
  have h'' : 0 < 1-t := by nlinarith [mul_nonneg hr h.le]
  exact sub_pos.mpr ((div_lt_iff₀ h'').mpr (by nlinarith))

theorem rank_at_half (h : 0 < t) (ht : t < 1/2) :
    0 < 1 - t / (1-t) := by
  apply sub_pos.mpr
  exact (div_lt_iff₀ (by linarith : 0 < 1-t)).mpr (by linarith)

theorem escape_sum (S : Finset ι) (p f : ι → ℝ)
    (h : ∀ i ∈ S, 0 ≤ p i) (hf : ∀ i ∈ S, c ≤ f i)
    (ht : ∑ i ∈ S, p i*f i ≤ x) :
    c*(∑ i ∈ S, p i) ≤ x := by
  rw [mul_sum]
  apply le_trans _ ht
  exact sum_le_sum fun i hi => by simpa [mul_comm] using mul_le_mul_of_nonneg_left (hf i hi) (h i hi)

theorem bayes (hp : 0 < a+b) :
    (a+b)*(a/(a+b)) = a := by field_simp

theorem coupling_mass (h : 0 ≤ x) (h' : x ≤ 1) :
    x^2 ≤ x := by nlinarith

theorem counted_errors (h : x+y ≤ t) (h' : 0 ≤ y) (he : b ≤ a+x) :
    b ≤ a+t := by linarith


theorem reciprocal_tangent (ht : 0 < t) :
    2*x - t ≤ x^2 / t := by
  apply (le_div_iff₀ ht).mpr
  nlinarith [sq_nonneg (t-x)]

theorem support_moment (hd : 0 < d) :
    b - b^2/d ≤ d/4 := by
  have he : b-b^2/d = (b*d-b^2)/d := by field_simp
  rw [he]
  apply (div_le_iff₀ hd).mpr
  nlinarith [sq_nonneg (2*b-d)]

theorem original_gain (hd : 0 < d) (hu : 0 < u) :
    u*(u+(1-u)^2/(d*u)) = u^2+(1-u)^2/d := by
  field_simp

theorem missed_marks (hc : 0 < c)
    (hs : d*c ≤ x) : d ≤ x/c :=
  (le_div_iff₀ hc).mpr hs

theorem gram_drop (ht : 0 < t) (he : 0 ≤ e)
    (h : t*(1+e) ≤ 1) : e ≤ 1/t - 1/(t*(1+e)) := by
  have hh := mul_le_mul_of_nonneg_right h he
  have : 0 < 1+e := by positivity
  field_simp
  nlinarith

theorem split_change (hf : 0 ≤ f) (hg : 0 ≤ g) :
    f^2 + g^2 ≤ (f+g)^2 := by nlinarith

theorem balance_swap (hp : t+b = 1) :
    (t+b)*(1-t)=b := by rw [hp, one_mul]; linarith


theorem clash_necessary (hz : 0 < z) (hu : 0 < 1+x)
    (h : (1+x^2/z)/(1+x) ≤ 1/2) : 8 ≤ z := by
  rw [div_le_iff₀ hu] at h
  field_simp at h
  by_contra! bad
  nlinarith [sq_nonneg (4*x-z), mul_lt_mul_of_pos_right bad hz]

theorem clash_envelope (hz : 0 < z)
    (h : 1+x^2/z ≤ t*(1+x)) :
    4*(1-t) ≤ t^2*z := by
  field_simp at h
  nlinarith [sq_nonneg (2*x-t*z)]

theorem clash_rank (h : 8*x ≤ (1:ℝ)) :
    7/8 ≤ 1-x := by linarith

theorem collision_drop
    (h : x ≤ c * (2*m)) : x/4 ≤ m*c/2 := by nlinarith

theorem sparse_half (hx : 0 ≤ x) (hy : 0 ≤ y) (h : x+y ≤ 1) :
    x*y ≤ 1/4 := by nlinarith [sq_nonneg (x-y)]

theorem compound_mark
    (h : b^2 ≤ (a + x) * t) (ht : 0 < t) :
    b^2 / t - x ≤ a := by
  rw [sub_le_iff_le_add, div_le_iff₀ ht]
  exact h

#print axioms avg_sq
#print axioms dyadic_jensen
#print axioms arc_subtract
#print axioms domination
#print axioms meet_budget
#print axioms head_lower
#print axioms pass_upper
#print axioms survivor
#print axioms discrete_budget
#print axioms peak_omitted
#print axioms retain_under_shift
#print axioms derivative_test
#print axioms log_budget
#print axioms exp_slack
#print axioms weight_spectrum
#print axioms local_count
#print axioms two_anchor
#print axioms positivity_coupling
#print axioms harmonic_bound
#print axioms psd_rate
#print axioms harmonic_attain
#print axioms cross_budget
#print axioms cross_lower
#print axioms schur
#print axioms schur_sum
#print axioms drop
#print axioms threshold
#print axioms rank_at_half
#print axioms escape_sum
#print axioms bayes
#print axioms coupling_mass
#print axioms counted_errors
#print axioms reciprocal_tangent
#print axioms support_moment
#print axioms original_gain
#print axioms missed_marks
#print axioms gram_drop
#print axioms split_change
#print axioms balance_swap
#print axioms clash_necessary
#print axioms clash_envelope
#print axioms clash_rank
#print axioms collision_drop
#print axioms sparse_half
#print axioms compound_mark

end Turnclock279
