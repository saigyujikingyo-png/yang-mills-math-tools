import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
Finite-row overlap, nonnegative heat moments and forward pressure windows.
Dimension and dynamics enter through the displayed hypotheses.
-/

noncomputable section
namespace Collapse117
open Finset

variable {I J : Type*} [Fintype I] [Fintype J]

def innerRow (u v : J → ℝ) : ℝ := ∑ j, u j * v j

def average (μ : I → ℝ) (a : I → J → ℝ) : J → ℝ :=
  fun j => ∑ i, μ i * a i j

def mix (μ : I → ℝ) (f : I → I → ℝ) : ℝ :=
  ∑ i, μ i * ∑ k, μ k * f i k

theorem avg_inner (μ : I → ℝ) (a : I → J → ℝ) (v : J → ℝ) :
    innerRow v (average μ a) = ∑ i, μ i * innerRow v (a i) := by
  simp only [innerRow, average, mul_sum]
  rw [sum_comm]
  exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by ring

theorem mean_sq (μ : I → ℝ) (a : I → J → ℝ) :
    innerRow (average μ a) (average μ a) =
      mix μ (fun i k => innerRow (a i) (a k)) := by
  rw [avg_inner]
  apply sum_congr rfl
  intro i _
  have h : innerRow (average μ a) (a i) = innerRow (a i) (average μ a) :=
    sum_congr rfl fun j _ => mul_comm _ _
  rw [h, avg_inner]

theorem jensen_sq (μ f : I → ℝ) (hμ : ∀ i, 0 ≤ μ i) (hp : ∑ i, μ i = 1) :
    (∑ i, μ i * f i)^2 ≤ ∑ i, μ i * (f i)^2 := by
  let z := ∑ i, μ i * f i
  have h : 0 ≤ ∑ i, (μ i * (f i)^2 - (μ i * f i) * (2 * z) + μ i * z^2) := by
    apply sum_nonneg
    intro i _
    have hi := mul_nonneg (hμ i) (sq_nonneg (f i - z))
    linarith
  rw [sum_add_distrib, sum_sub_distrib, ← sum_mul, ← sum_mul, hp] at h
  change 0 ≤ (∑ i, μ i * (f i)^2) - z * (2 * z) + 1 * z^2 at h
  change z^2 ≤ _
  linarith

/-- The rows are square roots of conditional probabilities. The cap is the
    quadratic form of X times the right Gram matrix on the feature space. -/
structure Table (I J : Type*) [Fintype I] [Fintype J] where
  μ : I → ℝ
  a : I → J → ℝ
  X : ℝ
  K : ℝ
  posX : 0 < X
  posK : 0 < K
  prob : ∑ i, μ i = 1
  hn : ∀ i, 0 ≤ μ i
  ha : ∀ i j, 0 ≤ a i j
  unit : ∀ i, innerRow (a i) (a i) = 1
  purity : X * mix μ (fun i k => (innerRow (a i) (a k))^2) = 1
  cap : ∀ v, X * (∑ i, μ i * (innerRow v (a i))^2) ≤ K * innerRow v v

namespace Table

variable (P : Table I J)

def L (i k : I) := innerRow (P.a i) (P.a k)

def loss := P.X * mix P.μ (fun i k => (P.L i k)^2 * (1 - P.L i k))

theorem lnneg (i k : I) : 0 ≤ P.L i k :=
  sum_nonneg fun j _ => mul_nonneg (P.ha i j) (P.ha k j)

theorem lone (i k : I) : P.L i k ≤ 1 := by
  have h : 0 ≤ ∑ j, (P.a i j * P.a i j + P.a k j * P.a k j - 2 * (P.a i j * P.a k j)) := by
    apply sum_nonneg
    intro j _
    linarith [sq_nonneg (P.a i j - P.a k j)]
  rw [sum_sub_distrib, sum_add_distrib, ← mul_sum] at h
  change 0 ≤ innerRow (P.a i) (P.a i) + innerRow (P.a k) (P.a k) - 2 * P.L i k at h
  rw [P.unit, P.unit] at h
  linarith

theorem row_cap (i : I) : P.X * (∑ k, P.μ k * (P.L i k)^2) ≤ P.K := by
  have h := P.cap (P.a i)
  rw [P.unit, mul_one] at h
  exact h

theorem avg_cap : P.X * mix P.μ P.L ≤ P.K := by
  let v := average P.μ P.a
  have hv : innerRow v v = mix P.μ P.L := mean_sq P.μ P.a
  have h0 : innerRow v v = ∑ i, P.μ i * innerRow v (P.a i) := avg_inner P.μ P.a v
  have hq := jensen_sq P.μ (fun i => innerRow v (P.a i)) P.hn P.prob
  rw [← h0] at hq
  have h := (mul_le_mul_of_nonneg_left hq P.posX.le).trans (P.cap v)
  rw [← hv]
  by_cases hn : 0 < innerRow v v
  · apply le_of_mul_le_mul_right _ hn
    linarith
  · exact (mul_nonpos_of_nonneg_of_nonpos P.posX.le (le_of_not_gt hn)).trans P.posK.le

theorem mix_mono {f g : I → I → ℝ} (h : ∀ i k, f i k ≤ g i k) :
    mix P.μ f ≤ mix P.μ g :=
  sum_le_sum fun i _ => mul_le_mul_of_nonneg_left
    (sum_le_sum fun k _ => mul_le_mul_of_nonneg_left (h i k) (P.hn k)) (P.hn i)

theorem mix_nonneg {f : I → I → ℝ} (h : ∀ i k, 0 ≤ f i k) :
    0 ≤ mix P.μ f :=
  sum_nonneg fun i _ => mul_nonneg (P.hn i)
    (sum_nonneg fun k _ => mul_nonneg (P.hn k) (h i k))

theorem purityL : P.X * mix P.μ (fun i k => (P.L i k)^2) = 1 := P.purity

theorem modulus :
    P.X * mix P.μ (fun i k => P.L i k * (1 - P.L i k)) ≤ P.K - 1 := by
  have h : (fun i k => P.L i k * (1 - P.L i k)) =
      (fun i k => P.L i k - (P.L i k)^2) := by funext i k; ring
  rw [h]
  have hc := P.avg_cap
  have hq := P.purityL
  simp only [mix, mul_sub, sum_sub_distrib] at *
  linarith

theorem defect_identity :
    P.K^2 * (1 - 1/P.K - P.loss) =
      (P.K - P.X * mix P.μ P.L) +
        P.X * mix P.μ (fun i k => P.L i k * (P.K * P.L i k - 1)^2) := by
  have hk := P.posK.ne'
  have hq := P.purityL
  have h : (fun i k => P.L i k * (P.K * P.L i k - 1)^2) =
      (fun i k => P.L i k + (P.K^2-2*P.K) * (P.L i k)^2 -
        P.K^2 * ((P.L i k)^2 * (1-P.L i k))) := by funext i k; ring
  rw [h]
  have lin (f g : I → I → ℝ) (a b : ℝ) :
      mix P.μ (fun i k => P.L i k + a * f i k - b * g i k) =
        mix P.μ P.L + a * mix P.μ f - b * mix P.μ g := by
    simp only [mix, mul_sub, mul_add, sum_sub_distrib, sum_add_distrib, mul_sum]
    have eq (f : I → I → ℝ) (d : ℝ) :
        (∑ i, ∑ j, P.μ i * (P.μ j * (d * f i j))) =
        ∑ i, ∑ j, d * (P.μ i * (P.μ j * f i j)) :=
      sum_congr rfl fun i _ => sum_congr rfl fun j _ => by ring
    rw [eq f a, eq g b]
  rw [lin]
  unfold loss
  have ht := congrArg (fun s : ℝ => (P.K^2-2*P.K) * s) hq
  have hu : P.K^2 * (1/P.K) = P.K := by field_simp
  linarith

theorem sharp_bound : 0 ≤ P.loss ∧ P.loss ≤ 1 - 1/P.K := by
  constructor
  · exact mul_nonneg P.posX.le
      (P.mix_nonneg fun i k => mul_nonneg (sq_nonneg _) (sub_nonneg.mpr (P.lone i k)))
  · have h : 0 ≤ P.K^2 * (1 - 1/P.K - P.loss) := by
      rw [P.defect_identity]
      exact add_nonneg (sub_nonneg.mpr P.avg_cap) (mul_nonneg P.posX.le
        (P.mix_nonneg fun i k => mul_nonneg (P.lnneg i k) (sq_nonneg _)))
    exact sub_nonneg.mp (nonneg_of_mul_nonneg_right h (pow_pos P.posK 2))

end Table

/-- A single root's error in the tangent approximation at 1.
    The exponent is n+3, so there is no truncated subtraction on powers. -/
def rem (n : ℕ) (u : ℝ) : ℝ :=
  u ^ (n+3) - (n+2:ℝ)*u^2 + (n+1:ℝ)*u

theorem rem_succ (n : ℕ) (u : ℝ) :
    rem (n+1) u = u * rem n u + (n+2:ℝ) * (u*(u-1)^2) := by
  unfold rem
  push_cast
  rw [show (n+1+3 : ℕ) = (n+3)+1 by omega, pow_succ u (n+3)]
  ring

theorem rem_bound (n : ℕ) (u K : ℝ) (hu : 0 ≤ u) (huk : u ≤ K) (hk : 1 ≤ K) :
    0 ≤ rem n u ∧
    rem n u ≤ ((n+2:ℝ)*(n+1:ℝ)/2) * K^n * (u*(u-1)^2) := by
  have h₀ := mul_nonneg hu (sq_nonneg (u - 1))
  induction n with
  | zero =>
    have hh : rem 0 u = u*(u-1)^2 := by simp only [rem, Nat.cast_zero]; ring
    rw [hh]
    exact ⟨h₀, by norm_num⟩
  | succ n ih =>
    rw [rem_succ]
    have hn : 0 ≤ (n+2:ℝ) := by positivity
    constructor
    · exact add_nonneg (mul_nonneg hu ih.1) (mul_nonneg hn h₀)
    · have hm := mul_le_mul huk ih.2 ih.1 (by linarith : 0 ≤ K)
      have ht := le_mul_of_one_le_left (mul_nonneg hn h₀) (one_le_pow₀ hk (n := n+1))
      push_cast
      apply le_trans (add_le_add hm ht)
      rw [pow_succ]
      exact le_of_eq (by ring)

def spread (u : I → ℝ) : ℝ := ∑ i, u i * (u i-1)^2

theorem moment_bound (u : I → ℝ) (n : ℕ) (X K : ℝ)
    (h1 : ∑ i, u i = X) (h2 : ∑ i, (u i)^2 = X)
    (hu : ∀ i, 0 ≤ u i) (huk : ∀ i, u i ≤ K) (hk : 1 ≤ K) :
    0 ≤ (∑ i, (u i)^(n+3)) - X ∧
    (∑ i, (u i)^(n+3)) - X ≤
        ((n+2:ℝ)*(n+1:ℝ)/2) * K^n * spread u := by
  have he : (∑ i, rem n (u i)) = (∑ i, (u i)^(n+3)) - X := by
    simp only [rem, sum_add_distrib, sum_sub_distrib, ← mul_sum, h1, h2]
    ring
  rw [← he]
  constructor
  · exact sum_nonneg fun i _ => (rem_bound n (u i) K (hu i) (huk i) hk).1
  · unfold spread
    rw [mul_sum]
    exact sum_le_sum fun i _ => (rem_bound n (u i) K (hu i) (huk i) hk).2

theorem weighted_tail (u : I → ℝ) (hu : ∀ i, 0 ≤ u i)
    (s : Finset I) (r : ℝ) (hr : 0 ≤ r)
    (tail : ∀ i ∈ s, r ≤ |u i - 1|) :
    r^2 * ∑ i ∈ s, u i ≤ spread u := by
  rw [mul_sum]
  apply le_trans _ (sum_le_sum_of_subset_of_nonneg (subset_univ s)
    (f := fun i => u i * (u i - 1)^2) (fun i _ _ => mul_nonneg (hu i) (sq_nonneg _)))
  apply sum_le_sum
  intro i hi
  rw [mul_comm]
  exact mul_le_mul_of_nonneg_left
    (by simpa using pow_le_pow_left₀ hr (tail i hi) 2) (hu i)

theorem low_count (u : I → ℝ) (hu : ∀ i, 0 ≤ u i)
    (s : Finset I) (r : ℝ) (hr : 0 ≤ r)
    (large : ∀ i ∈ s, 1 + r ≤ u i) :
    s.card * r^2 ≤ spread u := by
  have ht := weighted_tail u hu s r hr fun i hi =>
    le_trans (by linarith [large i hi] : r ≤ u i-1) (le_abs_self _)
  have hc : (s.card:ℝ) ≤ ∑ i ∈ s, u i := by
    simpa using (sum_le_sum (s := s) (f := fun _ => (1:ℝ)) (g := u)
      (fun i hi => by linarith [large i hi]))
  rw [mul_comm]
  exact (mul_le_mul_of_nonneg_left hc (sq_nonneg r)).trans ht

/-- The four-volume multiplier is the only cross-scale input here. -/
theorem pressure_step (a : ℕ → ℝ) (step : ∀ n, a (n+1) ≤ 16 * a n)
    (n j : ℕ) : a (n+j) ≤ 16^j * a n := by
  induction j with
  | zero => simp
  | succ j ih =>
    apply (step (n+j)).trans
    rw [pow_succ]
    linarith

theorem pressure_sum (a c : ℕ → ℝ) (step : ∀ n, a (n+1) ≤ 16 * a n)
    (n r : ℕ) (ε : ℝ) (readout : ∀ j < r, c (n+j) ≤ a (n+j) + ε) :
    (∑ j ∈ range r, c (n+j)) ≤ (16^r-1)/15 * a n + r*ε := by
  induction r with
  | zero => simp
  | succ r ih =>
    rw [sum_range_succ]
    have hs := ih (fun j hj => readout j (by omega))
    have he := readout r (by omega)
    have hp := pressure_step a step n r
    rw [pow_succ, Nat.cast_succ]
    linarith

section Powers

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- One may choose the larger of the two power norms as denominator. -/
theorem normalization (u v : E) (hu : 0 < ‖u‖) (hv : 0 < ‖v‖) :
    ‖u‖ * ‖‖u‖⁻¹ • u - ‖v‖⁻¹ • v‖ ≤ 2 * ‖u-v‖ := by
  have hv' : ‖‖v‖⁻¹ • v‖ = 1 := by
    rw [norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr hv), inv_mul_cancel₀ hv.ne']
  have he : ‖u‖ • (‖u‖⁻¹ • u - ‖v‖⁻¹ • v) =
      (u-v) + (‖v‖-‖u‖) • (‖v‖⁻¹ • v) := by
    rw [smul_sub, smul_inv_smul₀ hu.ne', sub_smul, smul_inv_smul₀ hv.ne']
    abel
  have h := norm_add_le (u-v) ((‖v‖-‖u‖) • (‖v‖⁻¹ • v))
  rw [← he, norm_smul, Real.norm_eq_abs, abs_of_pos hu,
    norm_smul, hv', Real.norm_eq_abs, mul_one, abs_sub_comm] at h
  linarith [abs_norm_sub_norm_le u v]

theorem product_error (d ε : ℝ) (err : ℕ → ℝ) (hd : 0 < d)
    (base : err 0 ≤ ε)
    (next : ∀ n, err (n+1) ≤ d * err n + ε*d^(n+1)) (n : ℕ) :
    err n ≤ (n+1:ℝ)*d^n*ε := by
  induction n with
  | zero => simpa using base
  | succ n ih =>
    have h := mul_le_mul_of_nonneg_left ih hd.le
    have h' := next n
    rw [pow_succ] at h'
    rw [pow_succ, Nat.cast_succ]
    linarith

theorem normalized_power (u v : E) (n : ℕ) (d ε : ℝ)
    (hd : 0 < d) (hu : d^(n+1) ≤ ‖u‖) (hv : 0 < ‖v‖)
    (h : ‖u-v‖ ≤ (n+1:ℝ)*d^n*ε) :
    ‖‖u‖⁻¹ • u - ‖v‖⁻¹ • v‖ ≤ 2 * (n+1:ℝ)*ε/d := by
  have h₁ := normalization u v (lt_of_lt_of_le (pow_pos hd _) hu) hv
  have h₂ := mul_le_mul_of_nonneg_right hu (norm_nonneg (‖u‖⁻¹ • u - ‖v‖⁻¹ • v))
  rw [le_div_iff₀ hd]
  apply le_of_mul_le_mul_left _ (pow_pos hd n)
  rw [pow_succ] at h₂
  linarith

end Powers

def oneCell : Table Unit Unit where
  μ := fun _ => 1
  a := fun _ _ => 1
  X := 1
  K := 1
  posX := by norm_num
  posK := by norm_num
  prob := by simp
  hn := by simp
  ha := by simp
  unit := by simp [innerRow]
  purity := by simp [mix, innerRow]
  cap := by intro v; simp [innerRow, sq]

theorem check_one : oneCell.loss = 0 := by
  have h := oneCell.sharp_bound
  exact le_antisymm (h.2.trans (by norm_num [oneCell])) h.1

/-- MAP on the nonnegative scores. The last term counts unordered pairs. -/
theorem decode {A : Type*} [Fintype A] [DecidableEq A]
    (h s : A → ℝ) (b : A)
    (hn : ∀ i, 0 ≤ s i) (hm : ∀ i, s i ≤ s b) (hb : s b ^ 2 ≤ h b) :
    (∑ i, h i) - h b ≤
      (∑ i, (h i - s i^2)) + ((∑ i, s i)^2 - ∑ i, s i^2)/2 := by
  let T := univ.erase b
  have ha : ∑ i ∈ T, (s i)^2 ≤ (∑ i ∈ T, s i)*s b := by
    rw [sum_mul]
    exact sum_le_sum fun i _ => by rw [sq]; exact mul_le_mul_of_nonneg_left (hm i) (hn i)
  have hc : ∑ i ∈ T, (s i)^2 ≤ (∑ i ∈ T, s i)^2 := by
    rw [sq, sum_mul]
    apply sum_le_sum
    intro i hi
    rw [sq]
    exact mul_le_mul_of_nonneg_left
      (single_le_sum (f := s) (fun j _ => hn j) hi) (hn i)
  have hs : (∑ i, s i) = s b + ∑ i ∈ T, s i := (add_sum_erase _ _ (mem_univ b)).symm
  have hs2 : (∑ i, s i^2) = s b^2 + ∑ i ∈ T, s i^2 :=
    (add_sum_erase _ _ (mem_univ b)).symm
  rw [sum_sub_distrib, hs, hs2]
  linarith

/-- Distinct nonorthogonal rows, with an explicit nonzero loss. -/
def binary : Table Bool (Fin 3) where
  μ := fun _ => 1/2
  a := fun i j => if i then (if j = 0 then 9/25 else if j = 1 then 12/25 else 4/5)
      else (if j = 0 then 3/5 else if j = 1 then 4/5 else 0)
  X := 25/17
  K := 20/17
  posX := by norm_num
  posK := by norm_num
  prob := by norm_num [Fintype.sum_bool]
  hn := by intro i; norm_num
  ha := by intro i j; split_ifs <;> norm_num
  unit := by intro i; cases i <;> norm_num [innerRow, Fintype.sum_bool, Fin.sum_univ_succ, show (2 : Fin 3) ≠ 1 by decide]
  purity := by norm_num [innerRow, mix, Fintype.sum_bool, Fin.sum_univ_succ, show (2 : Fin 3) ≠ 1 by decide]
  cap := by
    intro v
    norm_num [innerRow, Fintype.sum_bool, Fin.sum_univ_succ, show (2 : Fin 3) ≠ 1 by decide]
    linarith [sq_nonneg (3/5 * v 0 + 4/5 * v 1 - 2 * v 2),
      sq_nonneg (4/5 * v 0 - 3/5 * v 1)]

theorem check_binary : binary.loss = 9/85 ∧ binary.loss ≤ 1 - 1/binary.K := by
  exact ⟨by norm_num [Table.loss, Table.L, innerRow, binary, mix, Fintype.sum_bool, Fin.sum_univ_succ, show (2 : Fin 3) ≠ 1 by decide],
    binary.sharp_bound.2⟩

end Collapse117

#print axioms Collapse117.Table.defect_identity
#print axioms Collapse117.Table.sharp_bound
#print axioms Collapse117.Table.row_cap
#print axioms Collapse117.Table.modulus
#print axioms Collapse117.check_one
#print axioms Collapse117.moment_bound
#print axioms Collapse117.weighted_tail
#print axioms Collapse117.low_count
#print axioms Collapse117.pressure_sum
#print axioms Collapse117.product_error
#print axioms Collapse117.normalized_power
#print axioms Collapse117.decode
#print axioms Collapse117.check_binary
