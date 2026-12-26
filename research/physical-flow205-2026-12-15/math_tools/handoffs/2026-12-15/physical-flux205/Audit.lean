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

/- Arithmetic and finite sums for NF. No conditional probability or continuum limit. -/
noncomputable section
namespace Flux205

open Finset

theorem current (x : ℝ) : 4*x ≤ (1+x)^2 := by
  nlinarith [sq_nonneg (1-x)]

theorem rootCurrent (x t : ℝ) (hx : 0 ≤ x) (ht : 0 < t) :
    2*Real.sqrt x*Real.sqrt t ≤ 1+t*x := by
  nlinarith [sq_nonneg (Real.sqrt (t*x)-1),
    Real.sq_sqrt (show 0 ≤ t*x by positivity), Real.sqrt_mul hx t, mul_comm t x,
    sq_nonneg (Real.sqrt x * Real.sqrt t - 1),
    show (Real.sqrt x * Real.sqrt t)^2 = x*t by
      rw [mul_pow, Real.sq_sqrt hx, Real.sq_sqrt ht.le]]

theorem resolventMultiplier (x t : ℝ) (hx : 0 ≤ x) (ht : 0 < t) :
    x * (1/(1+t*x))^2 ≤ 1/(4*t) := by
  field_simp
  nlinarith [current (t*x)]

theorem drawDegree (h : ℝ) (hh : h ≤ 1) (k : ℕ) :
    (1+(k:ℝ)*h)*(1-h)^k ≤ 1 := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_succ, Nat.cast_succ]
    have a : (1+((k:ℝ)+1)*h)*(1-h) ≤ 1+(k:ℝ)*h := by
      nlinarith [show 0 ≤ (k:ℝ) * h^2 by positivity]
    have r := mul_le_mul_of_nonneg_right a (pow_nonneg (sub_nonneg.mpr hh) k)
    nlinarith

theorem oneSchedule (h : ℝ) (hp : 0 < h) (hh : h ≤ 1) (k : ℕ) :
    (k:ℝ)*((1-h)^k)^2 ≤ 1/(2*h) := by
  have a := drawDegree h hh (k*2)
  rw [pow_mul, Nat.cast_mul, Nat.cast_ofNat] at a
  rw [le_div_iff₀ (show 0 < 2*h by positivity)]
  nlinarith [sq_nonneg ((1-h)^k)]

theorem singleCost (t h a b : ℝ) (ht : 0 < t) (hh : 0 < h)
    (ha : 0 ≤ a) (h₁ : a ≤ 1/(4*t)) (h₂ : b ≤ 1/(2*h)) :
    a*b ≤ 1/(8*h*t) := by
  calc
    a*b ≤ a * (1/(2*h)) := mul_le_mul_of_nonneg_left h₂ ha
    _ ≤ 1/(4*t)*(1/(2*h)) := mul_le_mul_of_nonneg_right h₁ (by positivity)
    _ = _ := by field_simp; norm_num

theorem triangleSum (a b c d e : ℝ) (x : |a-b| ≤ c) (y : |b-d| ≤ e) :
    |a-d| ≤ c+e := by
  rw [abs_le] at x y ⊢
  constructor <;> linarith

theorem signedPair (x y c d : ℝ) :
    (x-y)*(c-d) = x*c+y*d-x*d-y*c := by ring

theorem compensate (z u x y : ℝ) :
    (z-u-x)*y = (z-u)*y-x*y := by ring

theorem noiseSplit (a b r c : ℝ) :
    (a-b)*(1-r)*c + (a-b)*(r-r*b)*c = (a-b)*(1-r*b)*c := by ring

theorem cauchy (s : Finset ℕ) (a b : ℕ → ℝ) :
    (∑ i ∈ s, a i*b i)^2 ≤ (∑ i ∈ s, (a i)^2)*(∑ i ∈ s, (b i)^2) :=
  Finset.sum_mul_sq_le_sq_mul_sq s a b

theorem derivativeError (q x t a m : ℝ) (hq : 0 < q)
    (ha : 0 ≤ a) (hm : m ≤ q/4) (ht : 0 ≤ t)
    (bound : (q*x)^2 ≤ t*m*a) : x^2 ≤ t*a/(4*q) := by
  rw [le_div_iff₀ (by positivity : 0 < 4*q)]
  apply (mul_le_mul_iff_right₀ hq).mp
  nlinarith [mul_le_mul_of_nonneg_left hm (show 0 ≤ t*a by positivity)]

theorem uniformIntegral (s : Finset ℕ) (a w : ℕ → ℝ) (c : ℝ)
    (p : ∀ i ∈ s, 0 ≤ w i) (b : ∀ i ∈ s, a i ≤ c) :
    (∑ i ∈ s, (a i)*(w i)) ≤ c*∑ i ∈ s, w i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (b i hi) (p i hi)

theorem noiseSum (q v e : ℝ) (hp : 0 < q) (hv : 0 < v) (he : e ≤ q/(4*v)) :
    e/q^2 ≤ 1/(4*q*v) := by
  field_simp at he ⊢
  nlinarith

theorem recover (a b e t : ℝ) (h : |a-b| ≤ e) (ht : t ≤ a) (he : e ≤ t/2) :
    t/2 ≤ b := by linarith [(abs_le.mp h).2]

theorem resolventLoss (x : ℝ) (hx : 0 ≤ x) :
    x/(1+x) ≤ x := by
  rw [div_le_iff₀ (show 0 < 1+x by positivity)]
  nlinarith

theorem twoSided (y : ℝ) (hy : 0 < y) :
    Real.sqrt y/(1+y) ≤ min (Real.sqrt y) (1/Real.sqrt y) := by
  apply le_min
  · rw [div_le_iff₀ (by positivity : 0 < 1+y)]
    nlinarith [show 0 ≤ y*Real.sqrt y by positivity]
  · rw [div_le_div_iff₀ (by positivity : 0 < 1+y) (by positivity : 0 < Real.sqrt y)]
    nlinarith [Real.sq_sqrt hy.le]

theorem geometricHalf (n : ℕ) : (∑ i ∈ range n, ((3:ℝ)/4)^i) ≤ 4 := by
  suffices h : (∑ i ∈ range n, ((3:ℝ)/4)^i) + 4*((3:ℝ)/4)^n = 4 by
    linarith [show 0 ≤ ((3:ℝ)/4)^n by positivity]
  induction n with
  | zero => simp
  | succ m ih =>
    rw [sum_range_succ, pow_succ]
    linarith

theorem ratio (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (h : 2*x^2 = y^2) :
    x ≤ (3:ℝ)/4*y := by
  nlinarith

theorem dyadicTotal (a b : ℝ) (n m : ℕ)
    (h : a ≤ ∑ i ∈ range n, ((3:ℝ)/4)^i)
    (e : b ≤ ∑ i ∈ range m, ((3:ℝ)/4)^i) : a+b ≤ 8 := by
  linarith [geometricHalf n, geometricHalf m]

theorem multiplierFromDegree (s : Finset ℕ) (x : ℕ → ℝ) (c : ℝ) (hc : 0 < c)
    (b : ∀ i ∈ s, x i * (s.card:ℝ) * c ≤ 16) :
    (∑ i ∈ s, x i) ≤ 16/c := by
  by_cases hs : (s.card:ℝ) = 0
  · have hz : s = ∅ := card_eq_zero.mp (by exact_mod_cast hs)
    rw [hz, sum_empty]
    positivity
  have hpos : (0:ℝ) < s.card := lt_of_le_of_ne (by positivity) (Ne.symm hs)
  have h := sum_le_sum b
  rw [← sum_mul, ← sum_mul, sum_const, nsmul_eq_mul] at h
  rw [le_div_iff₀ hc]
  apply (mul_le_mul_iff_right₀ hpos).mp
  nlinarith

theorem multiplierNoise (s : Finset ℕ) (x : ℕ → ℝ) (c : ℝ) (hc : 0 < c)
    (b : ∀ i ∈ s, x i * (s.card:ℝ) * c ≤ 64) :
    (∑ i ∈ s, x i) ≤ 64/c := by
  have r := multiplierFromDegree s (fun i => x i/4) c hc
    (fun i hi => by linarith [b i hi])
  simp only [div_eq_mul_inv, ← sum_mul] at r
  field_simp at r ⊢
  linarith

theorem filterFactor (r x y : ℝ) :
    (1-r)+r*(1-x) = 1-r*x ∧ y*(1-r*x)=y*(1-r)+y*r*(1-x) := by
  constructor <;> ring

theorem scales (s t v a n : ℝ) (ha : a = t*v) :
    s/(n^2*a) = s/(t*n^2*v) := by rw [ha]; ring

theorem suppress (x t : ℝ) (hx : 0 ≤ x) (ht : 0 < t) :
    x - x/(1+t*x) = t*x^2/(1+t*x) := by
  field_simp
  ring

theorem highFrequency (x t : ℝ) (hx : 0 ≤ x) (ht : 0 < t) (h : 1 ≤ t*x) :
    x ≤ 2*(t*x^2/(1+t*x)) := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left h hx]

theorem cap (x t : ℝ) (hx : 0 ≤ x) (ht : 0 < t) : x/(1+t*x) ≤ 1/t := by
  field_simp
  linarith

theorem mixedForce (a b c : ℝ) :
    (a+b*c)^2 = a^2+2*a*b*c+(b*c)^2 := by ring

theorem chainRuleThree (a b c ab ac bc abc : ℝ) :
    (ab+a*b)*c+a*bc+b*ac+abc = abc+a*bc+b*ac+c*ab+a*b*c := by ring

theorem angleGram (u v c : ℝ) :
    (u-c)*(v-c) = u*v-c*(u+v)+c^2 := by ring

theorem cube (a b c d : ℝ) : (a-b)-(c-d) = (a-c)-(b-d) := by ring

theorem stepBound (R L u b t : ℝ) (hR : L ≤ R) (ht : 0 < t)
    (hc : 2*b ≤ t*L) (hu : u ≤ b/t) : L/2 ≤ R-u := by
  rw [le_div_iff₀ ht] at hu
  apply (mul_le_mul_iff_right₀ ht).mp
  nlinarith

theorem chainLower (x : ℕ → ℝ) (L : ℝ) (hL : 0 ≤ L)
    (b : ∀ n, x n * (L/2) ≤ x (n+1)) (m : ℕ) :
    x 0 * (L/2)^m ≤ x m := by
  induction m with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, ← mul_assoc]
    exact le_trans (mul_le_mul_of_nonneg_right ih (by positivity)) (b n)

theorem largeBound (x L y : ℝ) (m : ℕ) (hL : 0 < L)
    (h : x * (L/2)^m ≤ y) : x ≤ (2/L)^m * y := by
  have hm := mul_le_mul_of_nonneg_left h (show 0 ≤ (2/L)^m by positivity)
  rwa [mul_left_comm, ← mul_pow, show 2/L*(L/2)=1 by field_simp, one_pow, mul_one] at hm

theorem forcing (e d w y : ℝ) (h : e ≤ d+w+y) (h₁ : d ≤ e/4) (h₂ : w ≤ e/4) :
    e/2 ≤ y := by linarith

theorem positiveCross (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) : 0 ≤ x*y*z^2 := by
  positivity

theorem spread (s : Finset ℕ) (a : ℕ → ℝ) (p : ℝ) (hp : ∑ i ∈ s, (a i)^2 ≤ p) :
    (∑ i ∈ s, a i)^2 ≤ (s.card:ℝ)*p := by
  have hs := cauchy s (fun _ => 1) a
  simp at hs
  exact le_trans hs (mul_le_mul_of_nonneg_left hp (by positivity))

theorem forbidden (x y p k : ℝ) (hx : 0 ≤ x) (h : y^2 ≤ k*p)
    (hyp : 4*k*p ≤ x^2) : x/2 ≤ x-y := by nlinarith

theorem smallTotal (x L : ℝ) (hx : 0 ≤ x) (h : x ≤ L) : x^2 ≤ L*x := by
  nlinarith

theorem spreadPower (x L w : ℝ) (m : ℕ) (hL : 0 < L) (hx : L ≤ x)
    (hw : x*(x/2)^(m+1) ≤ w) :
    x^2 ≤ 2^(m+1) * w / L^m := by
  have h₁ := pow_le_pow_left₀ hL.le hx m
  rw [le_div_iff₀ (by positivity)]
  have h₂ := mul_le_mul_of_nonneg_left h₁ (sq_nonneg x)
  rw [div_pow, ← mul_div_assoc, div_le_iff₀ (by positivity), pow_succ x] at hw
  nlinarith

theorem lowerMixed (z l a b e : ℝ)
    (h : z ≤ l+a+b) (h₁ : l ≤ e/4) (h₂ : a ≤ e/4) (h₃ : e ≤ z) :
    e/2 ≤ b := by linarith

theorem tightBound (z x r eps : ℝ) (h : z ≤ x+r) (he : x ≤ eps) :
    z-eps ≤ r := by linarith

theorem tailRoot (x : ℝ) (h : 1 ≤ x) : 1/2 ≤ x/(1+x) := by
  rw [le_div_iff₀ (show 0 < 1+x by linarith)]
  linarith

theorem markerLoss (r e w : ℝ) (hr : 0 ≤ r) (h : e ≤ w) :
    r*e ≤ r*w := mul_le_mul_of_nonneg_left h hr

theorem productMarker (a b x y z : ℝ) :
    a*x + b*y - (a+b)*z = a*(x-z)+b*(y-z) := by ring

theorem totalVariation (a b c : ℝ) : |a-c| ≤ |a-b| + |b-c| := abs_sub_le a b c

theorem retained (h : ℝ) (hh : h ≤ 1) (hp : 0 ≤ h) (k : ℕ) :
    1-(k:ℝ)*h ≤ (1-h)^k := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Nat.cast_succ, pow_succ]
    have h₁ := mul_le_mul_of_nonneg_right ih (sub_nonneg.mpr hh)
    nlinarith [mul_nonneg (show 0 ≤ (k:ℝ)*h by positivity) hp]

theorem survivingBin (x y : ℝ) (hx : 1/2 ≤ x) (hy : 0 < y) (hu : y ≤ 2) :
    1/4 ≤ x/y := by
  rw [le_div_iff₀ hy]
  linarith

theorem lowerMenu (a H k n b : ℝ) (ha : 0 < a) (hn : 0 < n) (hH : 0 < H)
    (hk : 1/(4*H) ≤ k) (hb : 1/(4*n) ≤ b) :
    1/(128*a*n^2) ≤ k*(H/(2*a))*b^2 := by
  have hb₁ := pow_le_pow_left₀ (by positivity : 0 ≤ 1/(4*n)) hb 2
  calc
    1/(128*a*n^2) = 1/(4*H)*(H/(2*a))*(1/(4*n))^2 := by field_simp; ring
    _ ≤ k*(H/(2*a))*b^2 :=
      mul_le_mul (mul_le_mul_of_nonneg_right hk (by positivity)) hb₁
        (by positivity) (mul_nonneg (le_trans (by positivity) hk) (by positivity))

#print axioms current
#print axioms rootCurrent
#print axioms resolventMultiplier
#print axioms drawDegree
#print axioms oneSchedule
#print axioms singleCost
#print axioms triangleSum
#print axioms signedPair
#print axioms compensate
#print axioms noiseSplit
#print axioms cauchy
#print axioms derivativeError
#print axioms uniformIntegral
#print axioms noiseSum
#print axioms recover
#print axioms resolventLoss
#print axioms twoSided
#print axioms geometricHalf
#print axioms ratio
#print axioms dyadicTotal
#print axioms multiplierFromDegree
#print axioms multiplierNoise
#print axioms filterFactor
#print axioms scales
#print axioms suppress
#print axioms highFrequency
#print axioms cap
#print axioms mixedForce
#print axioms chainRuleThree
#print axioms angleGram
#print axioms cube
#print axioms stepBound
#print axioms chainLower
#print axioms largeBound
#print axioms forcing
#print axioms positiveCross
#print axioms spread
#print axioms forbidden
#print axioms smallTotal
#print axioms spreadPower
#print axioms lowerMixed
#print axioms tightBound
#print axioms tailRoot
#print axioms markerLoss
#print axioms productMarker
#print axioms totalVariation
#print axioms retained
#print axioms survivingBin
#print axioms lowerMenu

end Flux205
