import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.Ring.Pow
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! NPL232 的有限核查。正算子、Haar 积分、随机极限与物理输入见正文。 -/
noncomputable section
namespace Pool232
open Finset
variable {ι κ : Type*}

/- NPL2–7. -/
theorem productSlack (d : ℝ) (n : ℕ) (h1 : d ≤ 1)
    (h : (n : ℝ)*d ≤ 1/4) : 3/4 ≤ (1-d)^n := by
  have h' := one_add_mul_sub_le_pow (show -1 ≤ 1-d by linarith) n
  linarith

theorem thermalComparison (w W l L r : ℝ) (hW : w ≤ W) (hw : 0 ≤ w)
    (hl : 0 < l) (hL : 0 < L) (hr : 3/4 ≤ r) (h : r*L ≤ l) :
    w/l ≤ 4/3 * (W/L) := by
  have hh : 3/4 * L ≤ l := le_trans (mul_le_mul_of_nonneg_right hr hL.le) h
  rw [← mul_div_assoc, div_le_div_iff₀ hl hL]
  nlinarith [mul_le_mul_of_nonneg_left hh hw, mul_le_mul_of_nonneg_right hW hl.le]

theorem diagonalBound (a b c x y : ℝ)
    (hb : 0 ≤ b) (hc : 0 ≤ c) (hx : b ≤ x) (hy : c ≤ y) (h : a^2 ≤ b*c) :
    a^2 ≤ x*y :=
  h.trans (mul_le_mul hx hy hc (hb.trans hx))

theorem capOne (a x : ℝ) (hx : 0 < x) (h : a^2 ≤ x^2) : a/x ≤ 1 := by
  rw [div_le_iff₀ hx, one_mul]
  nlinarith

theorem edgeCancellation (v w a t : ℝ) (hv : 0 < v) (hw : 0 < w) :
    v^2 * w^2 * (a/(v*w)) * (t/(w*v)) = a*t := by field_simp

theorem endpointBridge (v w a b : ℝ) (hv : 0 < v) (hw : 0 < w) :
    (v*a) * (b*w) / ((v^2)*(w^2)) = a*b/(v*w) := by field_simp

/- 给定整池后重抽旧槽。 -/
theorem redrawPosterior (s : Finset ι) (w f : ι → ℝ) (h : 0 < ∑ i ∈ s, w i) :
    (∑ i ∈ s, w i*((∑ j ∈ s, w j*f j)/(∑ j ∈ s, w j))) = ∑ j ∈ s, w j*f j := by
  rw [← sum_mul]
  exact mul_div_cancel₀ _ h.ne'

theorem redrawBalance (p q z : ℝ) : p*(q/z) = q*(p/z) := by ring

/- NPL8–12. -/
theorem ceilingBudget (z : ℝ) (r : ℕ) :
    (2*z)^(2*r) * (2:ℝ)^(2*r) = (16*z^2)^r := by
  rw [pow_mul, pow_mul, ← mul_pow]
  congr 1
  ring

theorem cutPrice (z : ℝ) (s r : ℕ) (hz : 1 ≤ z) (hr : r ≤ s) :
    (16*z^2)^r * (z^2)^s ≤ (16*z^4)^s := by
  have h : 1 ≤ 16*z^2 := by nlinarith
  calc
    _ ≤ (16*z^2)^s * (z^2)^s :=
      mul_le_mul_of_nonneg_right (pow_le_pow_right₀ h hr) (by positivity)
    _ = (16*z^4)^s := by rw [← mul_pow]; congr 1; ring

theorem splitNonneg (F R U : ℝ) (hF : 0 < F) (hR : 0 < R) (h : R ≤ U) :
    0 ≤ F*(U-R)/(U*(F+R)) ∧ 0 < R*(F+U)/(U*(F+R)) := by
  have hU : 0 < U := hR.trans_le h
  have hs : 0 ≤ U-R := sub_nonneg.mpr h
  constructor <;> positivity

theorem residualTotal (F R U : ℝ) (hF : 0 < F) (hR : 0 < R) (hU : 0 < U) :
    F*(U-R)/(U*(F+R)) + R*(F+U)/(U*(F+R)) = 1 := by field_simp; ring

theorem residualFresh (F R U : ℝ) (hF : 0 < F) (hR : 0 < R) (hU : 0 < U) :
    F/(F+U) + (1-F/(F+U))*(F*(U-R)/(U*(F+R))) = F/(F+R) := by
  field_simp
  ring

theorem residualOld (F R U : ℝ) (hF : 0 < F) (hR : 0 < R) (hU : 0 < U) :
    (1-F/(F+U))*(R*(F+U)/(U*(F+R))) = R/(F+R) := by
  field_simp
  ring

theorem residualEvents (F R U x y : ℝ) (hF : 0 < F) (hR : 0 < R) (hU : 0 < U) :
    F/(F+U)*(x/F) + (1-F/(F+U))*
      ((F*(U-R)/(U*(F+R)))*(x/F)+(R*(F+U)/(U*(F+R)))*(y/R)) = (x+y)/(F+R) := by
  field_simp
  ring

theorem scaleFree (F U a : ℝ) (ha : 0 < a) :
    (a*F)/(a*F+a*U) = F/(F+U) := by
  rw [← mul_add, mul_div_mul_left _ _ ha.ne']

/- NPL13–16. -/
theorem runBound (u z v : ℝ) (h : u ≤ z) (hv : 0 < v) :
    u/v ≤ z/v := div_le_div_of_nonneg_right h hv.le

theorem deletedRuns (z y : ℝ) (s l m : ℕ) (hz : 1 ≤ z) (hy : 1 ≤ y)
    (hl : l ≤ s) (hs : s ≤ m) :
    z^l / z^(m-s) ≤ y / z^m * (z^2)^s := by
  have hp : 0 < z := zero_lt_one.trans_le hz
  have hx : z^l ≤ z^s := pow_le_pow_right₀ hz hl
  have hpow : z^m = z^(m-s)*z^s := by rw [← pow_add, Nat.sub_add_cancel hs]
  rw [hpow, ← pow_mul, mul_comm 2 s, pow_mul]
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left hy (pow_nonneg hp.le s)]

theorem jointCount (N z : ℝ) (m : ℕ) :
    (∑ s ∈ range (m+1), (2*(16*z^4))^s * (N-1)^(m-s) * (m.choose s : ℝ))
      = (32*z^4+N-1)^m := by
  rw [← add_pow, show 2*(16*z^4)+(N-1) = 32*z^4+N-1 by ring]

theorem countRatio (N z : ℝ) (m : ℕ) (h : 1 ≤ N) :
    (32*z^4+N-1)^m / N^m ≤ (1+32*z^4/N)^m := by
  rw [← div_pow]
  have hn : 0 < N := zero_lt_one.trans_le h
  apply pow_le_pow_left₀ (div_nonneg (by nlinarith [pow_nonneg (sq_nonneg z) 2]) hn.le)
  rw [div_le_iff₀ hn, add_mul, div_mul_cancel₀ _ hn.ne']
  linarith

theorem commonCauchy (s : Finset ι) (p F U : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hF : ∀ i ∈ s, 0 < F i)
    (hU : ∀ i ∈ s, 0 ≤ U i) :
    (∑ i ∈ s, p i * F i)^2 ≤
      (∑ i ∈ s, p i * (F i/(F i+U i))) * ∑ i ∈ s, p i * (F i*(F i+U i)) := by
  refine sum_sq_le_sum_mul_sum_of_sq_le_mul s ?_ ?_ ?_
  · intro i hi
    have h₁ := hp i hi
    have h₂ := hF i hi
    have h₃ := hU i hi
    positivity
  · intro i hi
    have h₁ := hp i hi
    have h₂ := hF i hi
    have h₃ := hU i hi
    positivity
  · intro i hi
    have h₂ := hF i hi
    have h₃ := hU i hi
    apply le_of_eq
    field_simp

theorem commonProbability (f c v D : ℝ) (hf : 0 < f) (hc : 0 ≤ c)
    (hD : 0 < D) (h : f^2 ≤ c*v) (hv : v ≤ f^2*D) :
    1/D ≤ c := by
  rw [div_le_iff₀ hD]
  apply le_of_mul_le_mul_left _ (by positivity : 0 < f^2)
  nlinarith [mul_le_mul_of_nonneg_left hv hc]

theorem failProbability (c x : ℝ) (m : ℕ) (hx : 0 ≤ x)
    (h : 1/(1+x)^m ≤ c) : 1-c ≤ m*x := by
  have h₁ : 0 < 1+x := by linarith
  have h₂ : 1-x ≤ 1/(1+x) := by
    rw [le_div_iff₀ h₁]
    nlinarith [sq_nonneg x]
  have h₃ := one_add_mul_sub_le_pow (show -1 ≤ 1/(1+x) by
    have hh : 0 < 1/(1+x) := by positivity
    linarith) m
  rw [div_pow, one_pow] at h₃
  nlinarith [mul_le_mul_of_nonneg_left h₂ (Nat.cast_nonneg (α := ℝ) m)]

/- Conservation for deterministic horizons, even with different pool sizes. -/
theorem preserveTwo (s : Finset ι) (p : ι → ℝ) (P Q : ι → ι → ℝ)
    (hP : ∀ j, ∑ i ∈ s, p i*P i j = p j)
    (hQ : ∀ j, ∑ i ∈ s, p i*Q i j = p j) (k : ι) :
    ∑ i ∈ s, p i*(∑ j ∈ s, P i j*Q j k) = p k := by
  simp_rw [mul_sum, ← mul_assoc]
  rw [sum_comm]
  simp_rw [← sum_mul, hP, hQ]

theorem coupledMap (P Q R : ι → ι) (u : ι) (hQ : ∀ i, Q i = u) (x y : ι) :
    P (Q (R x)) = P (Q (R y)) := by rw [hQ, hQ]

theorem errorFromFailure (a b x y z : ℝ)
    (ha : a = z+x) (hb : b = z+y) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (r : ℝ) (h₁ : x ≤ r) (h₂ : y ≤ r) : |a-b| ≤ r := by
  rw [abs_le]
  constructor <;> linarith

theorem firstFailure (a n t : ℝ) (ha : a ≤ n) (hn : 0 < n)
    (ht : 0 < t) : a/(n*t) ≤ 1/t := by
  rw [div_le_div_iff₀ (by positivity) ht, one_mul]
  exact mul_le_mul_of_nonneg_right ha ht.le

theorem triangularTail (t : ℕ) :
    (∏ s ∈ range t, (2:ℝ)^s) = (2:ℝ)^(∑ s ∈ range t, s) := by
  rw [prod_pow_eq_pow_sum]

/- Each step's hitting measure is independent of the input. The remainder
   is a substochastic matrix. The list starts with the most recent step. -/
structure SplitStep (s : Finset ι) (p : ι → ℝ) where
  hit : ι → ℝ
  rest : ι → ι → ℝ
  failure : ℝ
  stays : ∀ y, p y = hit y + ∑ i ∈ s, p i * rest i y
  pos : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ rest i j
  total : ∀ i ∈ s, ∑ j ∈ s, rest i j = failure

def replay {s : Finset ι} {p : ι → ℝ} : List (SplitStep s p) → ι → ℝ
  | [], _ => 0
  | t :: l, y => t.hit y + ∑ i ∈ s, replay l i * t.rest i y

theorem replayDifference (s : Finset ι) (p : ι → ℝ) (t : SplitStep s p)
    (l : List (SplitStep s p)) (y : ι) :
    p y - replay (t::l) y = ∑ i ∈ s, (p i-replay l i) * t.rest i y := by
  simp_rw [sub_mul, sum_sub_distrib]
  rw [replay]
  linarith [t.stays y]

theorem finiteReplay (s : Finset ι) (p : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1)
    (l : List (SplitStep s p)) :
    (∀ i ∈ s, 0 ≤ p i - replay l i) ∧
      (∑ i ∈ s, (p i - replay l i)) = (l.map SplitStep.failure).prod := by
  induction l with
  | nil => simpa [replay, hn] using hp
  | cons t l ih =>
    constructor
    · intro j hj
      rw [replayDifference]
      exact sum_nonneg fun i hi => mul_nonneg (ih.1 i hi) (t.pos i hi j hj)
    · simp_rw [replayDifference]
      rw [sum_comm, List.map_cons, List.prod_cons, ← ih.2, mul_comm, sum_mul]
      exact sum_congr rfl fun i hi => by rw [← mul_sum, t.total i hi]

theorem toyStationary : (8/25:ℝ)*(1/4) / (17/25+8/25*(1/4)) = 2/19 := by norm_num

theorem toyCommon : (8/25:ℝ)/13 / ((17/25)/4+(8/25)/13) = 32/253 := by norm_num

theorem toyMismatch : (2/19:ℝ) ≠ 32/253 := by norm_num

/- Exact sampling and the single global correction. -/
theorem momentUpdate (x a b : ℝ) (hb : 0 < b) :
    x * ((a+1/2)/b) = (x*(2*a+1))/(2*b) := by field_simp

theorem prefixEnvelope (s : Finset ι) (p J : ι → ℝ) (H a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1)
    (h : ∀ i ∈ s, a ≤ H*J i) : a ≤ H * ∑ i ∈ s, p i * J i := by
  calc
    a = ∑ i ∈ s, p i*a := by rw [← sum_mul, hn, one_mul]
    _ ≤ ∑ i ∈ s, p i*(H*J i) := sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_left (h i hi) (hp i hi)
    _ = _ := by rw [mul_sum]; exact sum_congr rfl (by intros; ring)

theorem prefixRate (s : Finset ι) (p J : ι → ℝ) (H z : ℝ)
    (hz : 0 < z) (h : ∑ i ∈ s, p i*J i = z) :
    (∑ i ∈ s, p i * (J i/(H*z))) = 1/H := by
  simp_rw [div_eq_mul_inv, ← mul_assoc]
  rw [← sum_mul, h, mul_inv, mul_left_comm, mul_inv_cancel₀ hz.ne', mul_one, one_mul]

theorem correctionRate (x y : ℝ) (hy : 0 < y) (h : y ≤ x) (h' : 3/4*x ≤ y) :
    1/2 ≤ x/(2*y) ∧ x/(2*y) ≤ 2/3 := by
  constructor
  · rw [le_div_iff₀ (by positivity)]
    linarith
  · rw [div_le_iff₀ (by positivity)]
    linarith

theorem correctionLaw (x y : ℝ) (hy : 0 < y) : y*(x/(2*y)) = x/2 := by field_simp

theorem correctionMass (s : Finset ι) (p x y : ι → ℝ)
    (h : ∀ i ∈ s, 0 < y i) :
    (∑ i ∈ s, p i * y i * (x i/(2*y i))) = (∑ i ∈ s, p i*x i)/2 := by
  conv_rhs => rw [div_eq_mul_inv, sum_mul]
  apply sum_congr rfl
  intro i hi
  rw [mul_assoc, correctionLaw _ _ (h i hi), div_eq_mul_inv, mul_assoc]

theorem unresolvedLength (t d y : ℝ) (hy : 1 ≤ y) (hd : 0 ≤ d) :
    (t+d)/(2*y) - t/(2*y) ≤ d/2 := by
  rw [← sub_div, add_sub_cancel_left, div_le_div_iff₀ (by linarith) (by norm_num)]
  nlinarith [mul_nonneg hd (sub_nonneg.mpr hy)]

theorem cycleScale (a : ℝ) : (a^4)^2*a = a^9 ∧ (a^4)^3 = a^9*a^3 := by
  constructor <;> ring

theorem batchTotal (s : Finset ι) (c : ι → ℝ) (m : ℝ)
    (h : ∀ i ∈ s, c i ≤ m) : ∑ i ∈ s, c i ≤ s.card * m := by
  simpa using sum_le_sum h

theorem rootSurvival (p x : ℝ) (h : x^2 = 1-p) : p/2 ≤ 1-x := by
  nlinarith [sq_nonneg (x-1)]

theorem dyadicPrefix (n m a b y : ℝ) (hm : m ≤ 2*n)
    (hy : 0 ≤ y) (hab : a ≤ b) (ha : n*(2*y) < a) : m*y < b := by
  nlinarith [mul_le_mul_of_nonneg_right hm hy]

theorem dyadicUnion (r : ℕ) (t : ℝ) :
    ∑ j ∈ range r, (1/2:ℝ)^j/t^2 = 2*(1-(1/2:ℝ)^r)/t^2 := by
  induction r with
  | zero => simp
  | succ r ih =>
    rw [sum_range_succ, ih, pow_succ]
    ring

#print axioms productSlack
#print axioms thermalComparison
#print axioms diagonalBound
#print axioms capOne
#print axioms edgeCancellation
#print axioms endpointBridge
#print axioms redrawPosterior
#print axioms redrawBalance
#print axioms ceilingBudget
#print axioms cutPrice
#print axioms splitNonneg
#print axioms residualTotal
#print axioms residualFresh
#print axioms residualOld
#print axioms residualEvents
#print axioms scaleFree
#print axioms runBound
#print axioms deletedRuns
#print axioms jointCount
#print axioms countRatio
#print axioms commonCauchy
#print axioms commonProbability
#print axioms failProbability
#print axioms preserveTwo
#print axioms coupledMap
#print axioms errorFromFailure
#print axioms firstFailure
#print axioms triangularTail
#print axioms replayDifference
#print axioms finiteReplay
#print axioms toyStationary
#print axioms toyCommon
#print axioms toyMismatch
#print axioms momentUpdate
#print axioms prefixEnvelope
#print axioms prefixRate
#print axioms correctionRate
#print axioms correctionLaw
#print axioms correctionMass
#print axioms unresolvedLength
#print axioms cycleScale
#print axioms batchTotal
#print axioms rootSurvival
#print axioms dyadicPrefix
#print axioms dyadicUnion

end Pool232
