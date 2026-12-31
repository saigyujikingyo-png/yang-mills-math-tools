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
namespace Growing295

/- Real scalar and finite graph inequalities only. -/
open Finset

theorem right_trace {n : ℕ} (u : ℕ → ℝ) (hu : u n = 0) :
    u 0 ^ 2 ≤ (n : ℝ) * ∑ j ∈ range n, (u (j+1) - u j)^2 := by
  have h := Finset.sum_mul_sq_le_sq_mul_sq (range n) (fun _ => (1 : ℝ))
    (fun j => u (j+1) - u j)
  simp only [one_mul,one_pow,sum_const,card_range,nsmul_eq_mul,mul_one,
    sum_range_sub,hu,zero_sub,even_two.neg_pow] at h
  exact h

theorem mask_split {p c x y : ℝ} (hp : 0 ≤ p) (hc : 0 ≤ c)
    (h : |x| ≤ Real.sqrt (p * c)) (h' : |y| ≤ Real.sqrt (p * c)) :
    (x+y)^2 ≤ 4*p*c := by
  have t : |x+y| ≤ 2 * Real.sqrt (p * c) := by
    linarith [abs_add_le x y]
  have z := pow_le_pow_left₀ (abs_nonneg _) t 2
  rw [sq_abs, mul_pow, Real.sq_sqrt (mul_nonneg hp hc)] at z
  nlinarith

theorem cap_remainder (u v : ℝ) : u^2 / 2 - v^2 ≤ (u-v)^2 := by
  nlinarith [sq_nonneg (u-2*v)]

theorem cap_absorb {h q d c : ℝ} (h₁ : q ≤ h+c) (hc : c ≤ d*q) :
    (1-d)*q ≤ h := by linarith

theorem first_pull {k h x y : ℝ} (hh : 0 < h)
    (h₁ : k*h^2 ≤ (x+y)*h) : k*h ≤ x+y := by
  apply le_of_mul_le_mul_right _ hh
  linarith

theorem face_expansion (d : ℝ) :
    d ^ 2 * d^3 = d^5 ∧ d^3 * d^2 = d^5 := by constructor <;> ring

theorem weighted_cost (d r s : ℝ) (hd : 0 < d) (hd' : 1 ≤ d)
    (hs : 0 ≤ s) : r / d^2 + s ≤ d^3 * (r / d^5 + s / d) := by
  have h : 0 ≤ (d^2 - 1)*s := mul_nonneg (by nlinarith) hs
  have h' : d^3 * (r / d^5 + s / d) = r / d^2 + d^2 * s := by
    field_simp
  rw [h']
  linarith

theorem narrow_cost (d r s : ℝ) (hd : 0 < d) (hd' : 1 ≤ d)
    (hs : 0 ≤ s) : r+s ≤ d^3 * (r/d^3+s/d) := by
  have h' : d^3 * (r / d^3 + s / d) = r + d^2 * s := by
    field_simp
  rw [h']
  nlinarith [mul_nonneg (show 0 ≤ d^2 - 1 by nlinarith) hs]

theorem cluster_sum {a b x y : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hx : 0 ≤ x) (hy : 0 ≤ y) : a*x+b*y ≤ (a+b)*(x+y) := by
  nlinarith [mul_nonneg ha hy, mul_nonneg hb hx]

theorem clause_tree {D l n s z : ℝ} (h₁ : D*n+s ≤ l+z)
    (h₂ : z ≤ D*n/2) : D*n/2+s ≤ l := by linarith

theorem absorb_long {D l n y : ℝ} (h₁ : D*n/2 ≤ l+y)
    (h₂ : y ≤ D*n/4) : D*n ≤ 4*l ∧ y ≤ l := by constructor <;> linarith

theorem marked_budget {W D n h A e : ℝ} (hw : 0 ≤ W) (hd : 0 < D)
    (hn : D*n ≤ A+e) (hh : h ≤ n) :
    W*h ≤ W*((A+e)/D) := by
  apply mul_le_mul_of_nonneg_left _ hw
  rw [le_div_iff₀ hd]
  nlinarith

theorem fixed_weight {ι : Type} (s : Finset ι) (w y : ι → ℝ)
    (l : ℝ) (hw : ∀ i ∈ s, 0 ≤ w i) (hy : ∀ i ∈ s, y i ≤ l) :
    ∑ i ∈ s, w i*y i ≤ l * ∑ i ∈ s, w i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  rw [mul_comm l]
  exact mul_le_mul_of_nonneg_left (hy i hi) (hw i hi)

theorem antipodal_pair (x y m : ℝ) :
    (x-y)^2 ≤ 2*(x-m)^2 + 2*(y-m)^2 := by
  nlinarith [sq_nonneg (x+y-2*m)]

theorem discrepancy {x y m a : ℝ} (ha : a ≤ y-x) :
    a/2 ≤ |y-m| ∨ a/2 ≤ |x-m| := by
  by_cases h : a/2 ≤ |y-m|
  · exact Or.inl h
  · right
    linarith [le_abs_self (y-m),neg_le_abs (x-m)]

theorem variance_from_pair (x y z : ℝ) :
    (x-y)^2 = (x-z)^2 + (y-z)^2 - 2*(x-z)*(y-z) := by ring

theorem resolvent_energy {M Q d r w : ℝ} (hd : 0 ≤ d) (hw : 0 ≤ w)
    (ht : M^2 ≤ d * Q * w) (hs : Q ≤ d*r) :
    M^2 ≤ d^2*r*w := by
  calc
    _ ≤ d * Q * w := ht
    _ ≤ d * (d*r) * w := mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left hs hd) hw
    _ = _ := by ring

theorem weighted_mgf_tail {B x y z : ℝ} (hB : 0 < B)
    (h : x*y ≤ B*z) : x*y/B ≤ z := by
  rw [div_le_iff₀ hB]
  simpa [mul_comm B] using h


theorem long_expect {v q n A : ℝ} (hv : v ≤ q*n) (hq : 0 ≤ q)
    (hn : n ≤ A) : v ≤ q*A := le_trans hv (mul_le_mul_of_nonneg_left hn hq)

theorem mark_moment {x y A B : ℝ} (ha : x^2 ≤ A) (hb : y^2 ≤ B) :
    (x+y)^2 ≤ 2*(A+B) := by nlinarith [sq_nonneg (x-y)]

theorem threshold_cut {x b m : ℝ} (hx : x ≥ m/3) (hb : |b| < m/6) :
    m/6 < x+b := by linarith [neg_le_abs b]

theorem wall_score {m z : ℝ} (hz : z ≤ m/3) :
    m/3 ≤ 2*m/3 - z := by linarith

theorem rate_exact {m d L β : ℝ} (hm : 0 < m) (hd : 0 < d)
    (hl : 0 < L) (hb : 0 < β) :
    (m/6)^2 / ((L/β)*d^3*m) = (β/L)*m/(36*d^3) := by
  field_simp
  ring

theorem one_arm {h a b : ℝ} (ha : a^2 ≤ h) (hb : b^2 ≤ h) :
    a*b ≤ h := by nlinarith [sq_nonneg (a-b)]

theorem compare_medians {x y w a : ℝ} (hg : x + a/2 ≤ y) :
    a/4 ≤ |x-w| ∨ a/4 ≤ |y-w| := by
  by_cases h : a/4 ≤ |x-w|
  · exact Or.inl h
  · right
    linarith [neg_le_abs (x-w), le_abs_self (y-w)]

theorem transfer_readout {x y u v a : ℝ} (h₁ : x+3*a/4 ≤ y)
    (h₂ : |x-u| ≤ a/8) (h₃ : |y-v| ≤ a/8) :
    u+a/2 ≤ v := by
  linarith [neg_le_abs (x-u),le_abs_self (y-v)]

theorem same_sign {x y u v a : ℝ} (h₁ : x+3*a/8 ≤ y)
    (h₂ : |x-u| ≤ a/8) (h₃ : |y-v| ≤ a/8) :
    u+a/8 ≤ v := by
  linarith [neg_le_abs (x-u),le_abs_self (y-v)]

theorem gaussian_prune {x γ p₁ p₂ : ℝ} (h₁ : p₁ ≤ γ)
    (h₂ : p₂ ≤ γ) (h₃ : x ≤ p₁+p₂) : x ≤ 2*γ := by linarith

theorem gain_exact {d β L S : ℝ} (hd : 0 < d) (hb : 0 < β)
    (hl : 0 < L) (hs : 0 < S) :
    L / ((L/β)*d^3*(β/S^2)) = S^2/d^3 := by
  field_simp

theorem spread {m t r ε : ℝ} (ht : t ≤ r/2) (hr : 0 < r)
    (h : m ≤ ε*t) (he : 0 ≤ ε) : 2*m/r ≤ ε := by
  rw [div_le_iff₀ hr]
  nlinarith

theorem box_reduction {u v ρ m E t n L b C : ℝ}
    (ht : 0 ≤ t) (hρ : 0 ≤ ρ) (hu : 0 ≤ u)
    (hm : m ≤ n^2*E) (he : E*t ≤ u) (hC : ρ*b*n^4 ≤ C*L*v)
    (hb : 0 ≤ b) : ρ * (b*n^2)*m*t ≤ C*L*v*u := by
  calc
    _ ≤ ρ * (b*n^2)*(n^2*E)*t := by gcongr
    _ = (ρ*b*n^4)*(E*t) := by ring
    _ ≤ (ρ*b*n^4)*u :=
        mul_le_mul_of_nonneg_left he (by positivity)
    _ ≤ _ := mul_le_mul_of_nonneg_right hC hu

theorem low_angle {a b E c : ℝ} (h₁ : 0 ≤ a) (h₂ : 0 ≤ E)
    (h₃ : a ≤ b) (h₄ : E*b^3 ≤ c) : E*a^3 ≤ c := by
  exact le_trans (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ h₁ h₃ 3) h₂) h₄

theorem cap_jensen {x y t : ℝ} (h : x^2 ≤ t) (g : y^2 ≤ t)
    (a : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1) :
    (a*x+(1-a)*y)^2 ≤ t := by
  have h₀ := mul_nonneg (mul_nonneg ha (sub_nonneg.mpr hb)) (sq_nonneg (x-y))
  have h₁ := mul_le_mul_of_nonneg_left h ha
  have h₂ := mul_le_mul_of_nonneg_left g (sub_nonneg.mpr hb)
  nlinarith


theorem two_tests {r : ℝ} (hr : 0 ≤ r) :
    (min 1 (2*r))^2 ≤ 2*r := by
  rcases le_total 1 (2*r) with h|h
  · rw [min_eq_left h]
    linarith
  · rw [min_eq_right h]
    nlinarith

theorem angle_loss {A m r z : ℝ}
    (hA : 2*m/5 ≤ A) (hR : r ≤ m/15) (hZ : A-r ≤ z) :
    m/3 ≤ z := by linarith

theorem stopped_expectation {ι : Type} (s : Finset ι)
    (p r : ι → ℝ) (f : ι → ℝ) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hr : ∀ i ∈ s, f i ≤ r i) :
    ∑ i ∈ s, p i*f i ≤ ∑ i ∈ s, p i*r i := by
  exact Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (hr i hi) (hp i hi))

theorem trunc_max {x y a : ℝ} (h : |x| ≤ a/16) (k : |y| ≤ a/16) :
    |x-y| ≤ a/8 := by
  linarith [abs_sub x y]

theorem level_bound (x y : ℝ) :
    (x+y)^2 ≤ (x^2+y^2)*(1+1) := by nlinarith [sq_nonneg (x-y)]

#print axioms right_trace
#print axioms mask_split
#print axioms cap_remainder
#print axioms cap_absorb
#print axioms first_pull
#print axioms face_expansion
#print axioms weighted_cost
#print axioms narrow_cost
#print axioms cluster_sum
#print axioms clause_tree
#print axioms absorb_long
#print axioms marked_budget
#print axioms fixed_weight
#print axioms antipodal_pair
#print axioms discrepancy
#print axioms variance_from_pair
#print axioms resolvent_energy
#print axioms weighted_mgf_tail
#print axioms long_expect
#print axioms mark_moment
#print axioms threshold_cut
#print axioms wall_score
#print axioms rate_exact
#print axioms one_arm
#print axioms compare_medians
#print axioms transfer_readout
#print axioms same_sign
#print axioms gaussian_prune
#print axioms gain_exact
#print axioms spread
#print axioms box_reduction
#print axioms low_angle
#print axioms cap_jensen
#print axioms two_tests
#print axioms angle_loss
#print axioms stopped_expectation
#print axioms trunc_max
#print axioms level_bound

end Growing295
