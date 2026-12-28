import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset

/- Finite scalar steps of WHH. No assertion about the continuum limit. -/
namespace WallHeat244
noncomputable section
open Finset
variable {ι κ : Type*}

theorem trace_floor (s : Finset ι) (d v : ι → ℝ) {c b : ℝ}
    (hc : 0 ≤ c) (hd : ∀ i ∈ s, 0 ≤ d i)
    (hv : ∀ i ∈ s, c ≤ v i) (h : b ≤ ∑ i ∈ s, d i) :
    c*b ≤ ∑ i ∈ s, d i*v i := by
  refine (mul_le_mul_of_nonneg_left h hc).trans ?_
  rw [mul_comm, sum_mul]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hv i hi) (hd i hi)

theorem small_field {β : ℝ} (h : β ≤ 1/36) : 18*β ≤ 1/2 := by linarith

theorem entropy_split (s : Finset ι) (t : Finset κ)
    (p a : ι → κ → ℝ) (m : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, p i j*a i j) - ∑ i ∈ s, m i =
      ∑ i ∈ s, ((∑ j ∈ t, p i j*a i j) - m i) := by
  rw [sum_sub_distrib]

theorem score_floor (s : Finset ι) (p v : ι → ℝ) {b d r : ℝ}
    (hp : ∀ i ∈ s, 0 ≤ p i) (hv : ∀ i ∈ s, b ≤ v i)
    (hd : (∑ i ∈ s, p i*v i) - r ≤ d) :
    b*(∑ i ∈ s, p i)-r ≤ d := by
  rw [mul_comm, sum_mul]
  have he : (∑ i ∈ s, p i*b) ≤ ∑ i ∈ s, p i*v i :=
    sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (hv i hi) (hp i hi))
  linarith

theorem log_ratio {a b c d u : ℝ} (h : |a-b| ≤ u) (k : |c-d| ≤ u) :
    |(a-c)-(b-d)| ≤ 2*u := by
  rw [abs_le] at *
  constructor <;> linarith

theorem remaining_edges (V p : ℝ) :
    (3*V-2*p-(V-p)) + (3*V-(V-1)) = (2*V-p)+(2*V+1) := by ring

theorem oscillation (s : Finset ι) (v : ι → ℝ) {β : ℝ}
    (h : ∀ i ∈ s, v i ≤ 2*β*2) :
    (∑ i ∈ s, v i) ≤ 4*β*(s.card : ℝ) := by
  calc
    _ ≤ ∑ _i ∈ s, 2*β*2 := sum_le_sum h
    _ = _ := by rw [sum_const, nsmul_eq_mul]; ring

theorem inverse_density (s : Finset ι) (p w : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hw : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i*p i/p i) = 1 := by
  refine Eq.trans (sum_congr rfl ?_) hw
  intro i hi
  exact mul_div_cancel_right₀ _ (hp i hi).ne'

theorem half_mass (s : Finset ι) (p u : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hu : ∀ i ∈ s, 2 ≤ u i)
    (h : ∑ i ∈ s, p i*u i ≤ 1) : (∑ i ∈ s, p i) ≤ 1/2 := by
  have hh : (∑ i ∈ s, p i)*2 ≤ 1 := by
    rw [sum_mul]
    exact (sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hu i hi) (hp i hi)).trans h
  linarith

theorem bath_order {a b c : ℝ} (h : b ≤ c) : a-c ≤ a-b := by linarith

theorem relative_step {a d e l : ℝ} (hd : 0 < d) (ha : a ≤ l/d)
    (h : e ≤ d-l) : e ≤ d*(1-a) := by
  have hx := (le_div_iff₀ hd).mp ha
  nlinarith

theorem relative_product (d a : ℕ → ℝ) {B : ℝ}
    (h0 : d 0 ≤ B) (hc : ∀ i, a i ≤ 1)
    (hd : ∀ i, d (i+1) ≤ d i*(1-a i)) (n : ℕ) :
    d n ≤ B * ∏ i ∈ range n, (1-a i) := by
  induction n with
  | zero => simpa using h0
  | succ n ih =>
    rw [prod_range_succ, ← mul_assoc]
    exact (hd n).trans (mul_le_mul_of_nonneg_right ih (sub_nonneg.mpr (hc n)))

theorem conditional_mass (s : Finset ι) (p bad : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hb : ∀ i ∈ s, 1/2 ≤ bad i) :
    (∑ i ∈ s, p i) ≤ 2 * ∑ i ∈ s, p i*bad i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  nlinarith [mul_le_mul_of_nonneg_left (hb i hi) (hp i hi)]

theorem profile_step {A d e l b : ℝ}
    (hb : A ≤ b) (he : e ≤ d) (hl : e ≤ d-l)
    (hg : A ≤ d → d-l ≤ b) : e ≤ b := by
  by_cases h : A ≤ d
  · exact hl.trans (hg h)
  · linarith

theorem adaptive_chain (d b : ℕ → ℝ) (h0 : d 0 ≤ b 0)
    (step : ∀ j, 0 < j → (∀ i, i < j → d i ≤ b i) → d j ≤ b j)
    (n : ℕ) : d n ≤ b n := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    by_cases hn : n = 0
    · simpa [hn] using h0
    · exact step n (Nat.pos_of_ne_zero hn) ih

theorem clipped_loss {A d e l c p : ℝ}
    (h : A < e) (k : e ≤ d-l) (b : min (d-A) (c*p) ≤ l) :
    c*p ≤ d-e := by
  rcases min_le_iff.mp b with q | q <;> linarith

theorem nonlinear_step {a d e p x y : ℝ} (hp : 0 < p)
    (h : a*p ≤ d-e) (k : (d-e)/p ≤ x-y) : a ≤ x-y :=
  ((le_div_iff₀ hp).mpr h).trans k

theorem nonlinear_path (u c : ℕ → ℝ) (h : ∀ i, c i ≤ u i-u (i+1))
    (n : ℕ) : u n ≤ u 0 - ∑ i ∈ range n, c i := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ]
    linarith [h n]

theorem finite_budget {a b s H ε : ℝ}
    (h : a ≤ H) (k : H-ε ≤ b) (p : b ≤ a-s) : s ≤ ε := by linarith

theorem side_identity (u v x y : ℝ) :
    (u-v)+(x-u)-(y-v) = x-y := by ring

theorem side_event {i j a b K t : ℝ}
    (h : j = i+a-b) (ha : -t ≤ a) (hb : b ≤ t)
    (hi : K+2*t < i) : K < j := by linarith

theorem chosen_position (s : Finset ι) (p : ι → ℝ) (r : ι → κ)
    (v : ι → κ → ℝ) (b : ι → ℝ) (h : ∀ i ∈ s, v i (r i) = b i) :
    (∑ i ∈ s, p i * v i (r i)) = ∑ i ∈ s, p i*b i :=
  sum_congr rfl (fun i hi => by rw [h i hi])

theorem score_half {d K r p : ℝ} (h : 0 < K+r) (hd : d ≤ K)
    (hp : 2*(K+r)*p-r ≤ d) : p ≤ 1/2 := by
  by_contra! hn
  nlinarith [mul_pos h (sub_pos.mpr hn)]

theorem two_halves {a b c d t : ℝ} (ha : a ≤ 2*b) (hb : b ≤ 2*c)
    (hc : c ≤ d+t) : a ≤ 4*(d+t) := by linarith

#print axioms trace_floor
#print axioms small_field
#print axioms entropy_split
#print axioms score_floor
#print axioms log_ratio
#print axioms remaining_edges
#print axioms oscillation
#print axioms inverse_density
#print axioms half_mass
#print axioms bath_order
#print axioms relative_step
#print axioms relative_product
#print axioms conditional_mass
#print axioms profile_step
#print axioms adaptive_chain
#print axioms clipped_loss
#print axioms nonlinear_step
#print axioms nonlinear_path
#print axioms finite_budget
#print axioms side_identity
#print axioms side_event
#print axioms chosen_position
#print axioms score_half
#print axioms two_halves
end
end WallHeat244
