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

/- Finite checks for the DR estimates, with unnormalized weights allowed. -/
noncomputable section
namespace Cross209
open Finset
variable {ι κ : Type*}

section Tilt

theorem finiteQuotient (s : Finset ι) (a : ι → ℝ) (d : ℝ) :
    (∑ i ∈ s, a i)/d = ∑ i ∈ s, a i/d := by
  simp only [div_eq_mul_inv, sum_mul]

theorem pairExchange (m n h j x y u v : ℝ)
    (hm : 0 < m) (hn : 0 < n) (hx : 0 < x) (hy : 0 < y)
    (hu : 0 < u) (hv : 0 < v) :
    (x*h*v)*(y*j*u)/((x*m*u)*(y*n*v)) = h*j/(m*n) := by
  field_simp


theorem exchangedMarginal (s : Finset ι) (t : Finset κ)
    (p : ι → κ → ℝ) (x : ι) (y : κ) :
    (∑ u ∈ s, ∑ v ∈ t, p x v * p u y) =
       (∑ v ∈ t, p x v) * (∑ u ∈ s, p u y) := by
  rw [mul_sum]
  exact sum_congr rfl (fun _ _ => (sum_mul _ _ _).symm)

theorem exchangeEnergy (s : Finset ι) (w : ι → ι → ℝ) (b g : ι → ℝ)
    (hw : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ w i j)
    (hr : ∀ i ∈ s, (∑ j ∈ s, w i j) = b i)
    (hc : ∀ i ∈ s, (∑ j ∈ s, w j i) = b i) :
    (∑ i ∈ s, ∑ j ∈ s, w i j*(g i*g j)) ≤ ∑ i ∈ s, b i*g i^2 := by
  have h₁ :
      (∑ i ∈ s, ∑ j ∈ s, w i j*g i^2) = ∑ i ∈ s, b i*g i^2 := by
    refine sum_congr rfl ?_
    intro i hi
    rw [← sum_mul, hr i hi]
  have h₂ :
      (∑ i ∈ s, ∑ j ∈ s, w i j*g j^2) = ∑ i ∈ s, b i*g i^2 := by
    rw [sum_comm]
    refine sum_congr rfl ?_
    intro i hi
    rw [← sum_mul, hc i hi]
  have h₃ : 2 * (∑ i ∈ s, ∑ j ∈ s, w i j*(g i*g j)) ≤
      (∑ i ∈ s, ∑ j ∈ s, w i j*g i^2)+(∑ i ∈ s, ∑ j ∈ s, w i j*g j^2) := by
    rw [mul_sum, ← sum_add_distrib]
    refine sum_le_sum ?_
    intro i hi
    rw [mul_sum, ← sum_add_distrib]
    refine sum_le_sum ?_
    intro j hj
    rw [mul_left_comm, ← mul_add]
    exact mul_le_mul_of_nonneg_left (by nlinarith [sq_nonneg (g i-g j)]) (hw i hi j hj)
  rw [h₁,h₂] at h₃
  linarith

theorem finiteGram (s : Finset ι) (p b c : ι → ℝ) (w G : ι → ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hb : ∀ i ∈ s, 0 < b i) (ha : ∀ i ∈ s, 0 ≤ c i)
    (hw : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ w i j)
    (hr : ∀ i ∈ s, (∑ j ∈ s, w i j) = b i)
    (hc : ∀ i ∈ s, (∑ j ∈ s, w j i) = b i)
    (hg : ∀ i ∈ s, ∀ j ∈ s, p i*p j*G i j ≤ w i j)
    (hps : ∀ f : ι → ℝ, (∑ i ∈ s, f i*c i)^2 ≤ ∑ i ∈ s, ∑ j ∈ s, f i*f j*G i j) :
    (∑ i ∈ s, p i^2*c i^2/b i) ≤ 1 := by
  let g := fun i => p i*c i/b i
  have hzero (i : ι) (hi : i ∈ s) : 0 ≤ g i :=
    div_nonneg (mul_nonneg (hp i hi) (ha i hi)) (hb i hi).le
  have h₁ : (∑ i ∈ s, p i*g i*c i) = ∑ i ∈ s, p i^2*c i^2/b i := by
    exact sum_congr rfl (fun i _ => by dsimp [g]; ring)
  have h₂ : (∑ i ∈ s, b i*g i^2) = ∑ i ∈ s, p i^2*c i^2/b i := by
    refine sum_congr rfl ?_
    intro i hi
    have hi' := hb i hi
    dsimp [g]
    field_simp
  have h₃ :
      (∑ i ∈ s, ∑ j ∈ s, p i*g i*(p j*g j)*G i j) ≤
      ∑ i ∈ s, ∑ j ∈ s, w i j*(g i*g j) := by
    refine sum_le_sum ?_
    intro i hi
    refine sum_le_sum ?_
    intro j hj
    rw [mul_mul_mul_comm, mul_right_comm]
    exact mul_le_mul_of_nonneg_right (hg i hi j hj) (mul_nonneg (hzero i hi) (hzero j hj))
  have h := (hps (fun i => p i*g i)).trans (h₃.trans (exchangeEnergy s w b g hw hr hc))
  rw [h₁,h₂] at h
  nlinarith

theorem tiltJoin (k f c u v t : ℝ) (hu : 0 < u) (hv : 0 < v)
    (ht : 0 < t) :
    (k*(f/t)/((u/t)*(v/t)))*c^2*(f/t) = k*c^2*f^2/(u*v) := by
  field_simp

theorem tiltCube (k f c u v : ℝ) (hu : 0 < u) (hv : 0 < v) :
    k*c^2*f^2/(u*v)*u*v = k*(c*f)^2 := by
  field_simp

theorem weightedCS (s : Finset ι) (w x y : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, w i * (x i*y i))^2 ≤
      (∑ i ∈ s, w i * (x i)^2) * (∑ i ∈ s, w i * (y i)^2) := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun i => Real.sqrt (w i) * x i)
    (fun i => Real.sqrt (w i) * y i)
  have a (f g : ι → ℝ) :
      (∑ i ∈ s, Real.sqrt (w i) * f i * (Real.sqrt (w i) * g i)) =
        ∑ i ∈ s, w i * (f i * g i) := by
    refine sum_congr rfl ?_
    intro i hi
    rw [mul_mul_mul_comm, ← sq, Real.sq_sqrt (hw i hi)]
  simp only [sq] at *
  rwa [a, a, a] at h

theorem tiltedMoment (s : Finset ι) (w x : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, w i*x i)^2 ≤ (∑ i ∈ s, w i) * ∑ i ∈ s, w i*x i^2 := by
  simpa using weightedCS s w (fun _ => 1) x hw

theorem rectangleSum (s : Finset ι) (q p r : ι → ℝ) (c : ℝ)
    (hr : ∀ i ∈ s, 0 ≤ r i) (hq : ∀ i ∈ s, p i ≤ c*q i) :
    (∑ i ∈ s, p i*r i) ≤ c * ∑ i ∈ s, q i*r i := by
  rw [mul_sum]
  refine sum_le_sum ?_
  intro i hi
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right (hq i hi) (hr i hi)

theorem rectBound (s : Finset ι) (x y z : ι → ℝ) (c : ℝ)
    (h : ∀ i ∈ s, x i^2 ≤ c*y i) (hz : ∀ i ∈ s, 0 ≤ z i) :
    (∑ i ∈ s, z i*x i)^2 ≤ (∑ i ∈ s, z i) * (c*∑ i ∈ s, z i*y i) := by
  apply (tiltedMoment s z x hz).trans
  apply mul_le_mul_of_nonneg_left _ (sum_nonneg hz)
  rw [mul_sum]
  refine sum_le_sum ?_
  intro i hi
  rw [mul_left_comm c]
  exact mul_le_mul_of_nonneg_left (h i hi) (hz i hi)

theorem smallRectangle (x y t z n : ℝ)
    (hn : 0 ≤ n) (hz : 0 < z) (hx : 0 ≤ x)
    (hy : y*z = n*t*x) (ht : t ≤ 1) :
    y ≤ n*x/z := by
  rw [le_div_iff₀ hz, hy]
  nlinarith [mul_le_mul_of_nonneg_right (show n*t ≤ n by nlinarith) hx]

theorem boxStability (u v t : ℝ)
    (hu : t ≤ u) (hv : |v-u| ≤ t/2) : t/2 ≤ v := by
  linarith [(abs_le.mp hv).1]

theorem tailSpectrum (s : Finset ι) (x : ι → ℝ) (a : ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (h : ∀ i ∈ s, x i ≤ a) :
    (∑ i ∈ s, x i^2) ≤ a*∑ i ∈ s, x i := by
  rw [mul_sum]
  exact sum_le_sum (fun i hi => by
    rw [sq]
    exact mul_le_mul_of_nonneg_right (h i hi) (hx i hi))

theorem threshold (s : Finset ι) (w x : ι → ℝ) (d : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hx : ∀ i ∈ s, d ≤ x i) :
    d*(∑ i ∈ s, w i) ≤ ∑ i ∈ s, w i*x i := by
  rw [mul_sum]
  exact sum_le_sum (fun i hi => by
    rw [mul_comm d]
    exact mul_le_mul_of_nonneg_left (hx i hi) (hw i hi))

theorem reflectPower (n : ℕ) (p : ℕ → ℝ) (h : ∀ j, p j ^ 2 ≤ p (j+1))
    (hp : 0 ≤ p 0) : p 0 ^ (2^n) ≤ p n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, pow_mul]
    exact (pow_le_pow_left₀ (pow_nonneg hp _) ih 2).trans (h n)

end Tilt

section Bridge

theorem bridgePower (s : Finset ι) (w : ι → ℝ) (n : ℕ)
    (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, w i^(n+1)) ≤ (∑ i ∈ s, w i)^(n+1) := by
  rw [pow_succ, mul_sum]
  refine sum_le_sum ?_
  intro i hi
  rw [pow_succ]
  exact mul_le_mul_of_nonneg_right
    (pow_le_pow_left₀ (hw i hi) (single_le_sum hw hi) n) (hw i hi)

theorem twins (s : Finset ι) (p r : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, p i*p j*(r i*r j)) =
      (∑ i ∈ s, p i*r i)^2 := by
  rw [sq, sum_mul]
  refine sum_congr rfl ?_
  intro i _
  rw [mul_sum]
  exact sum_congr rfl (fun j _ => by ring)

theorem bridgeSecond (s : Finset ι) (q r : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ q i) (h : (∑ i ∈ s, q i) = 1) :
    (∑ i ∈ s, ∑ j ∈ s, q i*q j*(r i*r j)) ≤ ∑ i ∈ s, q i*r i^2 := by
  rw [twins]
  simpa only [h, one_mul] using tiltedMoment s q r hp

theorem normalizedBridge (s : Finset ι) (q r : ι → ℝ) (m : ℝ)
    (hm : 0 < m) (h : (∑ i ∈ s, q i*r i^2) = m^2) :
    (∑ i ∈ s, q i*(r i/m)^2) = 1 := by
  simp only [div_pow, ← mul_div_assoc, ← finiteQuotient]
  rw [h, div_self (by positivity)]

theorem changeCircle (v u z t : ℝ)
    (hv : 0 < v) (hz : 0 < z) (ht : 0 < t) :
    v^2/z * (z*u/(t*v))^2 = (z/t^2)*u^2 := by
  field_simp

theorem halfBudget (x y c : ℝ) (hc : 0 < c)
    (h : x^2 ≤ c*y) : x^2/c ≤ y := by
  rw [div_le_iff₀ hc, mul_comm]
  exact h

theorem crossedFour (s : Finset ι) (u v r : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, u i*v i*(u j*v j)*(r i*r j)) =
      (∑ i ∈ s, u i*r i*v i)^2 := by
  simpa only [mul_right_comm _ (v _) (r _)] using twins s (fun i => u i*v i) r

theorem fourMarginal (s : Finset ι) (t : Finset κ)
    (u : ι → ℝ) (v : κ → ι → ℝ) (a : ι) :
    (∑ b ∈ t, ∑ j ∈ s, u a * v b a * (u j * v b j)) =
      u a * ∑ b ∈ t, v b a * (∑ j ∈ s, u j * v b j) := by
  rw [mul_sum]
  refine sum_congr rfl ?_
  intro b _
  rw [← mul_assoc, mul_sum]

theorem signDirect (a b : ℝ) : ((a+b)/2)^2 ≤ (a^2+b^2)/2 := by
  nlinarith [sq_nonneg (a-b)]

theorem spectrumChoice (a b p q : ℝ) (hb : 0 < b)
    (hp : p*b ≤ a) (hq : a ≤ q*b) : p ≤ q := by
  exact le_of_mul_le_mul_right (hp.trans hq) hb

theorem simultaneousTail (b m h v : ℝ) (hh : 0 ≤ h) (hv : 0 ≤ v)
    (hb : b+v < m) (hm : m ≤ b+h) : v^2 < h^2 := by
  nlinarith

end Bridge

section Relative

theorem squaredLoss (s : Finset ι) (q r : ι → ℝ) (t : ℝ)
    (h : (∑ i ∈ s, q i) = 1) :
    (∑ i ∈ s, q i*(1-t*r i)^2) =
      1 - 2*t*(∑ i ∈ s, q i*r i) + t^2*(∑ i ∈ s, q i*r i^2) := by
  conv_rhs => rw [← h]
  rw [mul_sum, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
  exact sum_congr rfl (fun i _ => by ring)

theorem lossMinimum (m v t : ℝ) (hv : 0 < v) :
    1 - m^2/v ≤ 1-2*t*m+t^2*v := by
  have h := sq_nonneg (m-t*v)
  rw [sub_le_iff_le_add, ← sub_le_iff_le_add', le_div_iff₀ hv]
  nlinarith

theorem lossAttained (m v : ℝ) (hv : 0 < v) :
    1 - 2*(m/v)*m+(m/v)^2*v = 1-m^2/v := by
  field_simp
  ring

theorem thresholdSplit (m d f : ℝ) (hd : 0 ≤ d) (hm : 0 ≤ m)
    (hf : f ≤ 1) (hh : m ≤ d+f) :
    m^2 ≤ f^2+2*d+d^2 := by
  nlinarith [mul_self_le_mul_self hm hh]

theorem anchoredProduct (s : Finset ι) (k u : ι → ℝ)
    (hk : ∀ i ∈ s, k i ≠ 0) :
    (∏ i ∈ s, u i / k i) * (∏ i ∈ s, k i) = ∏ i ∈ s, u i := by
  rw [prod_div_distrib, div_mul_cancel₀ _ (prod_ne_zero_iff.mpr hk)]

theorem oneFreeRoot (a b d e x y : ℝ) (hd : 0 < d) (he : 0 < e) :
    d/e * ((a/d)*(x/y)*(b/1)) = (a*b/e)*(x/y) := by
  by_cases h : y = 0
  · simp [h]
  · field_simp

theorem centeredProduct (s : Finset ι) (a b c d : ι → ℝ)
    (hc : ∀ i ∈ s, 0 ≤ c i) (hd : ∀ i ∈ s, 0 ≤ d i)
    (h : ∀ i ∈ s, a i*b i = c i*d i) :
    (∑ i ∈ s, a i*b i) ≤ (∑ i ∈ s, c i)*(∑ i ∈ s, d i) := by
  rw [sum_mul]
  exact sum_le_sum (fun i hi => by
    rw [h i hi]
    exact mul_le_mul_of_nonneg_left (single_le_sum hd hi) (hc i hi))

theorem rootMixture (s : Finset ι) (q a b : ι → ℝ) (d : ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (ht : (∑ i ∈ s, q i) = 1)
    (h : ∀ i ∈ s, a i^2 ≤ d*b i) :
    (∑ i ∈ s, q i*a i)^2 ≤ d*∑ i ∈ s, q i*b i := by
  simpa only [ht, one_mul] using rectBound s a b q d h hq

theorem bayesSecond (s : Finset ι) (p r : ι → ℝ) (m : ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hm : 0 < m) :
    (∑ i ∈ s, (p i * r i / m)^2 / p i) =
    (∑ i ∈ s, p i * r i^2) / m^2 := by
  rw [finiteQuotient]
  refine sum_congr rfl ?_
  intro i hi
  have a := hp i hi
  field_simp

theorem varianceShift (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i)
    (h : (∑ i ∈ s, p i) = 1) (g : (∑ i ∈ s, q i) = 1) :
    1 + (∑ i ∈ s, (q i-p i)^2/p i) = ∑ i ∈ s, q i^2/p i := by
  have aux (i : ι) (hi : i ∈ s) :
      (q i-p i)^2/p i = q i^2/p i - 2*q i + p i := by
    have a := hp i hi
    field_simp
    ring
  rw [sum_congr rfl aux, sum_add_distrib, sum_sub_distrib, ← mul_sum, h, g]
  ring

theorem noiseSquare (s : Finset ι) (p r : ι → ℝ) (u m : ℝ)
    (hp : (∑ i ∈ s, p i) = 1) (hr : (∑ i ∈ s, p i*r i) = m) :
    (∑ i ∈ s, p i * ((1-u)*r i+u*m)^2) =
      (1-u)^2*(∑ i ∈ s, p i*r i^2)+(2*u-u^2)*m^2 := by
  have aux (i : ι) :
      p i * ((1-u)*r i+u*m)^2 = (1-u)^2*(p i*r i^2)+
          (2*(1-u)*u*m)*(p i*r i) + (u*m)^2*p i := by ring
  simp only [aux, sum_add_distrib, ← mul_sum, hp, hr]
  ring

theorem twoRoots (n x y : ℝ) :
    (1+(n-1)*x)*(1+(n-1)*y)+(n-1)*(1-x)*(1-y) =
       n*(1+(n-1)*(x*y)) := by ring

theorem realPrecision (r : ℝ) (hp : 0 < 1+r) (hm : 0 < 1-r) :
    (2-1/(1+r))*(2-1/(1-r)) = (1-4*r^2)/(1-r^2) := by
  rw [show 1-r^2=(1+r)*(1-r) by ring]
  field_simp
  ring

end Relative


section Conditional

theorem bridgeRatio (s : Finset ι) (f g h : ι → ℝ) (m : ℝ)
    (hf : ∀ i ∈ s, 0 < f i) (hm : 0 < m) :
    (∑ i ∈ s, (f i*g i/m)*(h i/f i)) = (∑ i ∈ s, h i*g i)/m := by
  rw [finiteQuotient]
  refine sum_congr rfl ?_
  intro i hi
  have hp := hf i hi
  field_simp

theorem towerProjection (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (q z : ι → κ → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hq : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ q i j)
    (hn : ∀ i ∈ s, (∑ j ∈ t, q i j) = 1) :
    (∑ i ∈ s, p i*(∑ j ∈ t, q i j*z i j)^2) ≤
       ∑ i ∈ s, ∑ j ∈ t, p i * (q i j * z i j ^ 2) := by
  refine sum_le_sum ?_
  intro i hi
  have h := tiltedMoment t (q i) (z i) (hq i hi)
  rw [hn i hi, one_mul] at h
  rw [← mul_sum]
  exact mul_le_mul_of_nonneg_left h (hp i hi)

theorem ratioDirection (m u v : ℝ) (hv : 0 < v) (hu : v ≤ u) :
    m^2/u ≤ m^2/v := by
  exact div_le_div_of_nonneg_left (sq_nonneg _) hv hu

theorem estimatorVariance (m a n : ℝ) (hm : 0 < m) (hn : 0 < n) :
    (n*a+n*(n-1)*m^2)/(n*m)^2-1 = (a/m^2-1)/n := by
  field_simp
  ring

theorem conditionalGain (s : Finset ι) (p m a : ι → ℝ)
    (ha : ∀ i ∈ s, 0 < a i) :
    (∑ i ∈ s, p i*((m i/a i)*m i)) =
     ∑ i ∈ s, p i*((m i/a i)^2*a i) := by
  refine sum_congr rfl ?_
  intro i hi
  have h := ha i hi
  field_simp

theorem signedBasis (s : Finset ι) (p x y : ι → ℝ) (r : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hx : (∑ i ∈ s, p i*x i^2) ≤ 2*r) :
    (∑ i ∈ s, p i*(x i*y i))^2 ≤ (2*r) * ∑ i ∈ s, p i*y i^2 := by
  apply (weightedCS s p x y hp).trans
  exact mul_le_mul_of_nonneg_right hx
      (sum_nonneg (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)))

end Conditional

#print axioms finiteQuotient
#print axioms pairExchange
#print axioms exchangedMarginal
#print axioms exchangeEnergy
#print axioms finiteGram
#print axioms tiltJoin
#print axioms tiltCube
#print axioms weightedCS
#print axioms tiltedMoment
#print axioms rectangleSum
#print axioms rectBound
#print axioms smallRectangle
#print axioms boxStability
#print axioms tailSpectrum
#print axioms threshold
#print axioms reflectPower
#print axioms bridgePower
#print axioms twins
#print axioms bridgeSecond
#print axioms normalizedBridge
#print axioms changeCircle
#print axioms halfBudget
#print axioms crossedFour
#print axioms fourMarginal
#print axioms signDirect
#print axioms spectrumChoice
#print axioms simultaneousTail
#print axioms squaredLoss
#print axioms lossMinimum
#print axioms lossAttained
#print axioms thresholdSplit
#print axioms anchoredProduct
#print axioms oneFreeRoot
#print axioms centeredProduct
#print axioms rootMixture
#print axioms bayesSecond
#print axioms varianceShift
#print axioms noiseSquare
#print axioms twoRoots
#print axioms realPrecision
#print axioms bridgeRatio
#print axioms towerProjection
#print axioms ratioDirection
#print axioms estimatorVariance
#print axioms conditionalGain
#print axioms signedBasis

end Cross209

