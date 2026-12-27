import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.Ring.Pow
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! BIA233. Finite algebra for the two cuts. The continuous field, copy
argument, entropy estimates and asymptotic costs are in README.md. -/
noncomputable section
namespace Biaxis233
open Finset
variable {ι κ : Type*}

/- Projecting a good submeasure. -/
theorem badAfterProjection (p g b : ℝ) (hg : g ≤ b) (h : 2*b ≤ p) :
    p ≤ 2*(p-g) := by linarith

theorem prefixPrice (u t r : ℝ) (m : ℕ) (hu : 0 ≤ u) (hr : 0 ≤ r)
    (h : u ≤ r^m) (ht : t ≤ r) : u*t ≤ r^(m+1) := by
  rw [pow_succ]
  exact (mul_le_mul_of_nonneg_left ht hu).trans (mul_le_mul_of_nonneg_right h hr)

theorem projectedPrice (s : Finset ι) (u q : ι → ℝ) (c : ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (h : ∀ i ∈ s, u i ≤ c) :
    ∑ i ∈ s, q i * u i ≤ c * ∑ i ∈ s, q i := by
  rw [mul_comm, sum_mul]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hq i hi)

theorem collisionFactor (s : Finset ι) (p u : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, p i * p j * (u i * u j)) = (∑ i ∈ s, p i * u i)^2 := by
  rw [sq, sum_mul]
  refine sum_congr rfl fun i _ => ?_
  rw [mul_sum]
  exact sum_congr rfl fun _ _ => by ring

theorem collisionCap (s : Finset ι) (q u : ι → ℝ) (c : ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (hu : ∀ i ∈ s, 0 ≤ u i)
    (hc : 0 ≤ c) (h : ∀ i ∈ s, u i ≤ c)
    (ht : ∑ i ∈ s, q i * u i ≤ 1) :
    ∑ i ∈ s, q i * (u i)^2 ≤ c := by
  calc
    _ ≤ ∑ i ∈ s, (q i*u i)*c := sum_le_sum fun i hi => by
      rw [sq, ← mul_assoc]
      exact mul_le_mul_of_nonneg_left (h i hi) (mul_nonneg (hq i hi) (hu i hi))
    _ ≤ c := by rw [← sum_mul]; simpa using mul_le_mul_of_nonneg_right ht hc

theorem collisionCount (x : ℝ) (r : ℕ) :
    (∑ j ∈ range (r+1), x^j * (r.choose j : ℝ)) - 1 = (1+x)^r-1 := by
  rw [add_comm 1, add_pow]
  simp

theorem capVariance (x : ℝ) (r : ℕ) (hx : 0 ≤ x) (h : (r:ℝ)*x ≤ 1/2) :
    (1+x)^r-1 ≤ 2*(r:ℝ)*x := by
  have hbase : 0 < 1+x := by linarith
  have ha : 1-x ≤ 1/(1+x) := by
    rw [le_div_iff₀ hbase]
    nlinarith [sq_nonneg x]
  have hb := one_add_mul_sub_le_pow (show -1 ≤ 1/(1+x) by
    have : 0 < 1/(1+x) := by positivity
    linarith) r
  rw [div_pow, one_pow] at hb
  have hc : 1-(r:ℝ)*x ≤ 1/(1+x)^r := by
    nlinarith [mul_le_mul_of_nonneg_left ha (Nat.cast_nonneg (α := ℝ) r)]
  have hv : 0 < (1+x)^r := by positivity
  rw [le_div_iff₀ hv] at hc
  have hd : 0 < 1-(r:ℝ)*x := by linarith
  apply le_of_mul_le_mul_left _ hd
  nlinarith [mul_nonneg (mul_nonneg (Nat.cast_nonneg (α := ℝ) r) hx)
    (show 0 ≤ 1 - 2*(r:ℝ)*x by linarith)]

theorem varianceIdentity (s : Finset ι) (p u : ι → ℝ) (a : ℝ)
    (ht : ∑ i ∈ s, p i = 1) (ha : ∑ i ∈ s, p i*u i = a) :
    (∑ i ∈ s, p i*(u i-a)^2) = (∑ i ∈ s, p i*(u i)^2)-a^2 := by
  calc
    _ = ∑ i ∈ s, (p i*(u i)^2 - 2*a*(p i*u i) + p i*a^2) :=
      sum_congr rfl fun _ _ => by ring
    _ = _ := by rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← sum_mul, ht, ha]; ring

theorem meanAbsolute (s : Finset ι) (p u : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*|u i|)^2 ≤ ∑ i ∈ s, p i*(u i)^2 := by
  have h : (∑ i ∈ s, p i*|u i|)^2 ≤
      (∑ i ∈ s, p i)*(∑ i ∈ s, p i*(u i)^2) := by
    refine sum_sq_le_sum_mul_sum_of_sq_le_mul s hp ?_ ?_
    · exact fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
    · intro i hi
      rw [mul_pow, sq_abs]
      exact le_of_eq (by ring)
  rwa [ht, one_mul] at h

theorem truncateTail (u g a : ℝ) (h : g ≤ u) (ha : a ≤ 1) :
    |u-1| ≤ |g-a| + (u-g) + (1-a) := by
  have h₁ := le_abs_self (g-a)
  have h₂ := neg_le_abs (g-a)
  rw [abs_le]
  constructor <;> linarith

theorem positiveDeviation (s : Finset ι) (p u : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hu : ∀ i ∈ s, 0 ≤ u i)
    (ht : ∑ i ∈ s, p i = 1) (hm : ∑ i ∈ s, p i*u i = 1) :
    ∑ i ∈ s, p i*|u i-1| ≤ 2 := by
  calc
    _ ≤ ∑ i ∈ s, (p i*u i + p i) := sum_le_sum fun i hi => by
      have h : |u i-1| ≤ u i+1 := by
        rw [abs_le]; constructor <;> linarith [hu i hi]
      simpa [mul_add] using mul_le_mul_of_nonneg_left h (hp i hi)
    _ = 2 := by rw [sum_add_distrib, ht, hm]; norm_num

/- The selected bridge uses the same inner pool as the selected weight. -/
theorem posteriorCancel (s : Finset ι) (w f : ι → ℝ) (n : ℝ)
    (h : 0 < ∑ i ∈ s, w i) :
    ((∑ i ∈ s, w i)/n) * ((∑ i ∈ s, w i*f i)/(∑ i ∈ s, w i)) =
      (∑ i ∈ s, w i*f i)/n := by
  rw [div_mul_eq_mul_div, mul_div_cancel₀ _ h.ne']

theorem samePoolTwo (a b f g : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (a*b)*(f/a)*(g/b) = f*g := by field_simp

theorem samePoolMany (s : Finset ι) (a f : ι → ℝ) (ha : ∀ i ∈ s, 0 < a i) :
    (∏ i ∈ s, a i) * (∏ i ∈ s, f i/a i) = ∏ i ∈ s, f i := by
  rw [← prod_mul_distrib]
  exact prod_congr rfl fun i hi => mul_div_cancel₀ _ (ha i hi).ne'

theorem independentMass (s : Finset ι) (t : Finset κ) (p f : ι → ℝ)
    (q g : κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, p i*q j*(f i*g j)) =
       (∑ i ∈ s, p i*f i)*(∑ j ∈ t, q j*g j) := by
  rw [sum_mul]
  refine sum_congr rfl fun i _ => ?_
  rw [mul_sum]
  exact sum_congr rfl fun _ _ => by ring

theorem edgeError (x y : ℝ) (hy : 0 ≤ y) :
    |x*y-1| ≤ |x-1| * y + |y-1| := by
  calc
    _ = |(x-1)*y + (y-1)| := by ring_nf
    _ ≤ |(x-1)*y| + |y-1| := abs_add_le _ _
    _ = _ := by rw [abs_mul, abs_of_nonneg hy]

theorem normalizedEvent (a z : ℝ) (ha : 0 ≤ a) (hz : 0 < z) (h : a ≤ z) :
    |a/z-a| ≤ |z-1| := by
  have hq : a/z ≤ 1 := (div_le_iff₀ hz).mpr (by simpa)
  rw [show a/z-a = -(a/z)*(z-1) by field_simp; ring, abs_mul, abs_neg,
    abs_of_nonneg (div_nonneg ha hz.le)]
  simpa using mul_le_mul_of_nonneg_right hq (abs_nonneg (z-1))

theorem normalizedMean (s : Finset ι) (p a z : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, 0 ≤ a i)
    (hz : ∀ i ∈ s, 0 < z i) (h : ∀ i ∈ s, a i ≤ z i) :
    |(∑ i ∈ s, p i*(a i/z i)) - ∑ i ∈ s, p i*a i| ≤ ∑ i ∈ s, p i*|z i-1| := by
  rw [← sum_sub_distrib]
  refine (abs_sum_le_sum_abs _ _).trans ?_
  apply sum_le_sum
  intro i hi
  rw [← mul_sub, abs_mul, abs_of_nonneg (hp i hi)]
  exact mul_le_mul_of_nonneg_left (normalizedEvent _ _ (ha i hi) (hz i hi) (h i hi)) (hp i hi)

/- Two endpoint laws, using the ordinary symmetric return. -/
theorem endpointSquare (x y z a : ℝ) (hx : 0 < x) (hz : 0 < z) (ha : 0 < a) :
    (x*y/z)^2/(x^2/a) = a/z^2 * y^2 := by field_simp

theorem endpointSum (s : Finset ι) (x y : ι → ℝ) (z a : ℝ)
    (hx : ∀ i ∈ s, 0 < x i) (hz : 0 < z) (ha : 0 < a) :
    (∑ i ∈ s, (x i*y i/z)^2/((x i)^2/a)) = a/z^2 * ∑ i ∈ s, (y i)^2 := by
  rw [mul_sum]
  exact sum_congr rfl fun i hi => endpointSquare _ _ _ _ (hx i hi) hz ha

theorem heatBudget (x y z a : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hz : 1 ≤ z) (h₁ : x ≤ a) (h₂ : y ≤ a) : x/z^2 * y ≤ a^2 := by
  have ha := hx.trans h₁
  rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
  have hl : x*y ≤ a^2 := by rw [sq]; exact mul_le_mul h₁ h₂ hy ha
  nlinarith [mul_le_mul_of_nonneg_left (show 1 ≤ z^2 by nlinarith) (sq_nonneg a)]

theorem transferMoment (s : Finset ι) (p q e : ι → ℝ)
    (hq : ∀ i ∈ s, 0 < q i) :
    (∑ i ∈ s, p i * e i)^2 ≤
      (∑ i ∈ s, (p i)^2/q i) * ∑ i ∈ s, q i * (e i)^2 := by
  refine sum_sq_le_sum_mul_sum_of_sq_le_mul s ?_ ?_ ?_
  · exact fun i hi => div_nonneg (sq_nonneg _) (hq i hi).le
  · exact fun i hi => mul_nonneg (hq i hi).le (sq_nonneg _)
  · intro i hi
    have := hq i hi
    apply le_of_eq
    field_simp

theorem errorMoment (s : Finset ι) (q e : ι → ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (he : ∀ i ∈ s, 0 ≤ e i)
    (hu : ∀ i ∈ s, e i ≤ 2) :
    ∑ i ∈ s, q i * (e i)^2 ≤ 2 * ∑ i ∈ s, q i * e i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    rw [mul_left_comm 2, sq]
    exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right (hu i hi) (he i hi)) (hq i hi)

theorem endpointRisk (s : Finset ι) (p q e : ι → ℝ) (z η : ℝ)
    (hq : ∀ i ∈ s, 0 < q i) (he : ∀ i ∈ s, 0 ≤ e i)
    (hu : ∀ i ∈ s, e i ≤ 2) (h : (∑ i ∈ s, (p i)^2/q i) ≤ z^2)
    (hs : ∑ i ∈ s, q i*e i ≤ η) :
    (∑ i ∈ s, p i*e i)^2 ≤ z^2 * (2*η) := by
  have hq' : ∀ i ∈ s, 0 ≤ q i := fun i hi => (hq i hi).le
  refine (transferMoment s p q e hq).trans (mul_le_mul h ?_ ?_ (sq_nonneg z))
  · exact (errorMoment s q e hq' he hu).trans (by linarith)
  · exact sum_nonneg fun i hi => mul_nonneg (hq' i hi) (sq_nonneg _)

/- Denominator estimates are controlled on the realized candidate list only. -/
theorem reciprocalError (a b δ : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hd : 0 ≤ δ) (hu : δ ≤ 1/2) (h : |b/a-1| ≤ δ) : |a/b-1| ≤ 2*δ := by
  rw [abs_le] at h ⊢
  have h₁ := (le_div_iff₀ ha).mp (show 1-δ ≤ b/a by linarith)
  have h₂ := (div_le_iff₀ ha).mp (show b/a ≤ 1+δ by linarith)
  have h₃ : a ≤ 2*b := by nlinarith
  have h₄ := mul_le_mul_of_nonneg_left h₃ hd
  constructor
  · have h₅ : 1-2*δ ≤ a/b := (le_div_iff₀ hb).mpr (by nlinarith)
    linarith
  · have h₅ : a/b ≤ 1+2*δ := (div_le_iff₀ hb).mpr (by nlinarith)
    linarith

theorem factorLower (δ : ℝ) (m : ℕ) (h : δ ≤ 1/2) :
    1 - (m:ℝ)*(2*δ) ≤ (1-2*δ)^m := by
  have := one_add_mul_sub_le_pow (show -1 ≤ 1-2*δ by linarith) m
  linarith

theorem factorUpper (δ : ℝ) (m : ℕ) (hd : 0 ≤ δ) (h : (m:ℝ)*δ ≤ 1/4) :
    (1+2*δ)^m ≤ 1+4*(m:ℝ)*δ := by
  have := capVariance (2*δ) m (by linarith) (by linarith)
  linarith

theorem sumSlack (s : Finset ι) (p q : ι → ℝ) (δ : ℝ)
    (hp : ∀ i ∈ s, |q i-p i| ≤ δ*p i) :
    |(∑ i ∈ s, q i) - ∑ i ∈ s, p i| ≤ δ * ∑ i ∈ s, p i := by
  rw [← sum_sub_distrib, mul_sum]
  exact (abs_sum_le_sum_abs _ _).trans (sum_le_sum hp)

theorem normalizeSlack (a b c d δ : ℝ) (ha : 0 ≤ a) (hb : 0 < b)
    (hab : a ≤ b) (hd : 0 < d) (hδ : 0 ≤ δ) (hu : δ ≤ 1/2)
    (h₁ : |c-a| ≤ δ*a) (h₂ : |d-b| ≤ δ*b) :
    |c/d-a/b| ≤ 4*δ := by
  have hr := (abs_le.mp h₂).1
  have hdb : b ≤ 2*d := by nlinarith
  rw [div_sub_div _ _ hd.ne' hb.ne', abs_div, abs_of_pos (mul_pos hd hb),
    div_le_iff₀ (mul_pos hd hb)]
  calc
    _ = |(c-a)*b + a*(b-d)| := by ring_nf
    _ ≤ |(c-a)*b| + |a*(b-d)| := abs_add_le _ _
    _ = |c-a| * b + a * |d-b| := by
      rw [abs_mul, abs_mul, abs_of_pos hb, abs_of_nonneg ha, abs_sub_comm b d]
    _ ≤ δ*a*b + a*(δ*b) := add_le_add (mul_le_mul_of_nonneg_right h₁ hb.le)
      (mul_le_mul_of_nonneg_left h₂ ha)
    _ ≤ _ := by
      have := mul_le_mul_of_nonneg_left (hab.trans hdb) (mul_nonneg hδ hb.le)
      linarith

theorem listFailure (m n η ε : ℝ) (hm : 0 < m) (hε : 0 < ε) :
    (m*n)*(η/(ε/(16*m))) = 16*m^2*n*η/ε := by field_simp

theorem probabilityBudget (m n z η ε : ℝ) (hn : 0 < n) (hm : 0 < m)
    (he : 0 < ε) (ha : 0 ≤ η)
    (h : 512*m^2*(n+z^2)*η ≤ ε^2) :
    16*m^2*n*η/ε ≤ ε/32 ∧ m^2*z^2*(2*η) ≤ (ε/16)^2 := by
  constructor
  · rw [div_le_iff₀ he]
    nlinarith [show 0 ≤ m^2*z^2*η by positivity]
  · nlinarith [show 0 ≤ m^2*n*η by positivity]

theorem changedProposal (n m ε : ℝ) (hn : 0 < n) (hm : 0 < m) :
    (m*n) * (ε/(m*n)) = ε := mul_div_cancel₀ _ (mul_pos hm hn).ne'

/- Two warning examples for the selected law and for reciprocals. -/
theorem freshBridge : (4/5 : ℝ) - 1/2 = 3/10 := by norm_num

theorem inverseBias : ((1/2+1/8)/2 : ℝ) - 1/5 = 9/80 := by norm_num

theorem starSelection (q z w : ℝ) (hz : 0 < z) :
    q * z * (w/z) = q*w := by field_simp

theorem centerFactor (a : ℝ) (h : 0 ≤ a) (h' : a ≤ 1) :
    |a - 1/2| ≤ 1/2 := by
  rw [abs_le]
  constructor <;> linarith

theorem normalizedTV (s : Finset ι) (p z f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hf : ∀ i ∈ s, 0 ≤ f i)
    (hu : ∀ i ∈ s, f i ≤ 1)
    (ht : ∑ i ∈ s, p i = 1) (hw : ∑ i ∈ s, p i*z i = 1) :
    |(∑ i ∈ s, p i*f i) - ∑ i ∈ s, p i*z i*f i| ≤
      (∑ i ∈ s, p i*|z i-1|)/2 := by
  have he :
      (∑ i ∈ s, p i*f i) - (∑ i ∈ s, p i*z i*f i) =
      ∑ i ∈ s, p i * (f i - 1/2) * (1-z i) := by
    calc
      _ = (∑ i ∈ s, p i*f i) - (∑ i ∈ s, p i*z i*f i) -
          (∑ i ∈ s, p i)* (1/2) + (∑ i ∈ s, p i*z i)*(1/2) := by rw [hw, ht]; ring
      _ = _ := by
        rw [sum_mul, sum_mul, ← sum_sub_distrib, ← sum_sub_distrib, ← sum_add_distrib]
        exact sum_congr rfl fun _ _ => by ring
  rw [he]
  conv_rhs => rw [div_eq_mul_inv, sum_mul]
  refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun i hi => ?_)
  rw [abs_mul, abs_mul, abs_of_nonneg (hp i hi), abs_sub_comm 1 (z i)]
  have h := mul_le_mul_of_nonneg_left (centerFactor _ (hf i hi) (hu i hi)) (hp i hi)
  exact (mul_le_mul_of_nonneg_right h (abs_nonneg (z i-1))).trans (le_of_eq (by ring))

theorem listUnion (s : Finset ι) (p a : ι → ℝ) (t δ : ℝ) (ht : 0 < t)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, t ≤ a i)
    (h : ∑ i ∈ s, p i*a i ≤ δ) : ∑ i ∈ s, p i ≤ δ/t := by
  rw [le_div_iff₀ ht, sum_mul]
  exact (sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (ha i hi) (hp i hi)).trans h

/- The DAL5 route. F denotes the raw log partition and L the true slope. -/
theorem seamSubtract (f F l L a w d : ℝ) (hw : 0 ≤ w)
    (hf : |a*f - F| ≤ a*d*w) (hl : |a*l - L| ≤ a*d) :
    |a*(f-w*l) - (F-w*L)| ≤ 2*a*d*w := by
  rw [abs_le] at hf hl ⊢
  have h₁ := mul_le_mul_of_nonneg_left hl.1 hw
  have h₂ := mul_le_mul_of_nonneg_left hl.2 hw
  constructor <;> linarith

theorem localDensity (x y u v b e : ℝ) (hv : 0 < v) (hy : 0 < y)
    (hx : 0 ≤ x) (hu : 0 ≤ u) (h : x ≤ b*y) (h' : u ≤ e*v) :
    (x*u)/(y*v) ≤ b*e := by
  have hb : 0 ≤ b := nonneg_of_mul_nonneg_left (hx.trans h) hy
  rw [div_le_iff₀ (mul_pos hy hv)]
  have := mul_le_mul h h' hu (mul_nonneg hb hy.le)
  linarith

theorem tailBudget (u e p d a : ℝ) (hp : 0 ≤ p)
    (hu : e ≤ u) (h : u*p ≤ d) (ha : a ≤ e*p) : a ≤ d :=
  ha.trans ((mul_le_mul_of_nonneg_right hu hp).trans h)

theorem balanceDAL5 (x : ℝ) (h : 0 < x) :
    (x^13/x^4)^3 = x^27 ∧ (x^13)^2*x^4/x^3 = x^27 ∧
      (x^13)^2*x = x^27 ∧ x^13*x^4*x = x^18 := by
  constructor
  · field_simp
  constructor
  · field_simp
  constructor <;> ring

theorem balanceSquare (x : ℝ) : x^2*x*x = (x^2)^2 := by ring

/- Entropy price per simultaneous positive copy. -/
theorem oneMoreAxis (D d p q b : ℝ) (hp : 0 < p) (hq : 0 < q)
    (h : d ≤ 2*q*(D+b)) :
    d/(p*q) ≤ 2*(D/p+b/p) := by
  rw [← add_div, ← mul_div_assoc, div_le_div_iff₀ (by positivity) hp]
  linarith [mul_le_mul_of_nonneg_right h hp.le]

theorem simultaneousPrice (D H p q : ℝ) (hp : 0 < p) (hq : 0 < q)
    (h : D ≤ p/q*H) : D/p ≤ H/q := by
  rw [div_le_div_iff₀ hp hq]
  calc
    _ ≤ (p/q*H)*q := mul_le_mul_of_nonneg_right h hq.le
    _ = H*p := by field_simp

theorem copyScaling (R s l : ℝ) (n : ℕ) (hR : 0 < R) (hs : 0 < s)
    (hl : 0 < l) :
    R^(n+1)/((R/s)*(R/l)^n) = s*l^n := by
  rw [pow_succ, div_pow]
  field_simp

theorem absorbEntropy (U H I q a b : ℝ) (hH : 0 ≤ H) (hU : 0 ≤ U)
    (hq : 0 < q) (ha : 4*a ≤ q)
    (h : I ≤ a*(H/q)+b) (h' : H ≤ 2*I-U) :
    H ≤ 4*b := by
  have hh : a*(H/q) ≤ H/4 := by
    rw [← mul_div_assoc, div_le_iff₀ hq]
    linarith [mul_le_mul_of_nonneg_right ha hH]
  linarith

theorem tiltedTail (d x c s : ℝ) (hc : 0 < c) (h : x ≤ c*(s+d)) :
    x/c-d ≤ s := by
  rw [sub_le_iff_le_add, div_le_iff₀ hc]
  linarith

theorem jointError (e d r t : ℝ) (he : e ≤ 2*d + t)
    (hd : d ≤ r/4) (ht : t ≤ r/2) : e ≤ r := by linarith

theorem projectionRatio (p q d D : ℝ) (hd : 0 < d) (hD : 0 < D)
    (hq : 0 ≤ q) (h : p ≤ q) (h' : D ≤ d) :
    p/d ≤ q/D := by
  rw [div_le_div_iff₀ hd hD]
  exact mul_le_mul h h' hD.le hq

end Biaxis233

#print axioms Biaxis233.badAfterProjection
#print axioms Biaxis233.prefixPrice
#print axioms Biaxis233.projectedPrice
#print axioms Biaxis233.collisionFactor
#print axioms Biaxis233.collisionCap
#print axioms Biaxis233.collisionCount
#print axioms Biaxis233.capVariance
#print axioms Biaxis233.varianceIdentity
#print axioms Biaxis233.meanAbsolute
#print axioms Biaxis233.truncateTail
#print axioms Biaxis233.positiveDeviation
#print axioms Biaxis233.posteriorCancel
#print axioms Biaxis233.samePoolTwo
#print axioms Biaxis233.samePoolMany
#print axioms Biaxis233.independentMass
#print axioms Biaxis233.edgeError
#print axioms Biaxis233.normalizedEvent
#print axioms Biaxis233.normalizedMean
#print axioms Biaxis233.endpointSquare
#print axioms Biaxis233.endpointSum
#print axioms Biaxis233.heatBudget
#print axioms Biaxis233.transferMoment
#print axioms Biaxis233.errorMoment
#print axioms Biaxis233.endpointRisk
#print axioms Biaxis233.reciprocalError
#print axioms Biaxis233.factorLower
#print axioms Biaxis233.factorUpper
#print axioms Biaxis233.sumSlack
#print axioms Biaxis233.normalizeSlack
#print axioms Biaxis233.listFailure
#print axioms Biaxis233.probabilityBudget
#print axioms Biaxis233.changedProposal
#print axioms Biaxis233.freshBridge
#print axioms Biaxis233.inverseBias
#print axioms Biaxis233.seamSubtract
#print axioms Biaxis233.localDensity
#print axioms Biaxis233.tailBudget
#print axioms Biaxis233.balanceDAL5
#print axioms Biaxis233.balanceSquare
#print axioms Biaxis233.oneMoreAxis
#print axioms Biaxis233.simultaneousPrice
#print axioms Biaxis233.copyScaling
#print axioms Biaxis233.absorbEntropy
#print axioms Biaxis233.tiltedTail
#print axioms Biaxis233.jointError
#print axioms Biaxis233.projectionRatio
#print axioms Biaxis233.starSelection
#print axioms Biaxis233.centerFactor
#print axioms Biaxis233.normalizedTV
#print axioms Biaxis233.listUnion
