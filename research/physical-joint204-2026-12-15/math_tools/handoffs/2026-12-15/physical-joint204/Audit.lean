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

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Joint204

open Finset

theorem quad (x : ℝ) : x ≤ (1 + x)^2 / 4 := by nlinarith [sq_nonneg (1-x)]

theorem absorb (a b : ℝ) (ha : 0 ≤ a) (h : a^2 ≤ 2*a*b) : a ≤ 2*b ∨ a = 0 := by
  rcases ha.eq_or_lt with he | hp
  · exact Or.inr he.symm
  left
  by_contra! hf
  nlinarith

theorem lossPair (x y z : ℝ) : (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (y-z), sq_nonneg (z-x)]

theorem scaleChoice (T a v : ℝ) (hv : 0 < v) (e : T * v^2 = a) :
    T * v + a/v = 2*T*v := by rw [← e]; field_simp; ring

theorem scaleBound (b t x : ℝ) (h : b^2 ≤ t*x) :
    b ≤ Real.sqrt (t*x) := by
  have hn : 0 ≤ t*x := le_trans (sq_nonneg _) h
  nlinarith [Real.sq_sqrt hn, Real.sqrt_nonneg (t*x)]

theorem tagBudget (M S L : ℝ) (hM : 0 ≤ M) (hS : 0 ≤ S) (hL : M*S ≤ L^2) (hl : 0 ≤ L) :
    Real.sqrt (M*S) ≤ L := by
  nlinarith [Real.sq_sqrt (show 0 ≤ M*S by positivity)]

theorem collisionBound (d u : ℝ) (h : |d| ≤ u) : d^2 ≤ u^2 := by
  rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) h 2

theorem varianceScale (c d t : ℝ) (ht : 0 ≤ t) (h : d ≤ c) :
    t*d ≤ t*c := mul_le_mul_of_nonneg_left h ht

theorem duality (a b c d : ℝ) (h : a = b+c) (h' : b = d) : a-d = c := by linarith

theorem contraction (a b c : ℝ) (h : a^2+b^2 = c) : b^2 ≤ c := by nlinarith

theorem projectionMass (a b c : ℝ) (h : a + b ≤ c) (hb : 0 ≤ b) : a ≤ c := by linarith

theorem compensated (y z b t : ℝ) :
    (z-y)*t = (b-y)*t + (z-b)*t := by ring

theorem supportPair (q k m a : ℝ) (hq : 0 < q) (h : (q*a)^2 ≤ k*(q*m)) :
    a^2 ≤ k/q*m := by
  field_simp
  apply (mul_le_mul_iff_right₀ hq).mp
  nlinarith

theorem disjoint (a b s t : ℝ) :
    (a-b)*(s-t) = a*s+b*t-(a*t+b*s) := by ring

theorem noiseScale (h : ℝ) (h₁ : h ≤ 1) (k : ℕ) :
    (1+(k:ℝ)*h)*(1-h)^k ≤ 1 := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_succ, Nat.cast_succ]
    have e : (1+((k:ℝ)+1)*h)*(1-h) ≤ 1+(k:ℝ)*h := by
      have : (0:ℝ) ≤ (k:ℝ)*h^2 := by positivity
      nlinarith
    have b := mul_le_mul_of_nonneg_right e (pow_nonneg (sub_nonneg.mpr h₁) k)
    nlinarith

theorem noiseDegree (h : ℝ) (h₀ : 0 < h) (h₁ : h ≤ 1) (k : ℕ) :
    (k:ℝ)*((1-h)^k)^2 ≤ 1/(2*h) := by
  have hn := noiseScale h h₁ (k*2)
  rw [pow_mul, Nat.cast_mul, Nat.cast_ofNat] at hn
  rw [le_div_iff₀ (by positivity : (0:ℝ)<2*h)]
  nlinarith [sq_nonneg ((1-h)^k)]

theorem cutLow (s t q e b m : ℝ) (hs : 0 ≤ s)
    (hq : 0 < q) (he : 0 ≤ e) (hm : 0 ≤ m) (k : ℝ) (hk : k*t ≤ b*q) :
    s*t/q * k * e*m ≤ s*b*e*m := by
  have u := mul_le_mul_of_nonneg_right hk (show 0 ≤ s*e*m by positivity)
  field_simp
  nlinarith

theorem noiseMass (q h t s m e a : ℝ) (hq : 0 < q) (hh : 0 < h)
    (u : a^2 * (2*q*h) ≤ s*e*t*m) : a^2 ≤ (s*e*t*m)/(2*q*h) := by
  rwa [le_div_iff₀ (by positivity : 0 < 2*q*h)]

theorem signAccount (a c d m : ℝ) (ha : |a-c| ≤ m) (hd : |c+d| ≤ m) :
    |a+d| ≤ 2*m := by
  rw [abs_le] at ha hd ⊢
  constructor <;> linarith

theorem signedFloor (a b e : ℝ) (hp : e ≤ a) (ht : |a+b/2| ≤ e/2) :
    e ≤ -b := by linarith [(abs_le.mp ht).2]

theorem productLower (s n d z c e : ℝ) (hs : 0 < s) (he : 0 ≤ e) (hn : 0 ≤ n)
    (h : d^2 ≤ z*c) (lo : e ≤ -Real.sqrt (s*n)*d) :
    e^2/s ≤ n*z*c := by
  have g := pow_le_pow_left₀ he lo 2
  rw [mul_pow, neg_sq, Real.sq_sqrt (show 0 ≤ s*n by positivity)] at g
  rw [div_le_iff₀ hs]
  nlinarith [mul_le_mul_of_nonneg_left h (show 0 ≤ s*n by positivity)]

theorem centeredCost (c d u a : ℝ) (hu : c^2 + d^2 = u) (h : u ≤ a) :
    d^2 ≤ a := by nlinarith

theorem forceError (a b q v : ℝ) (hq : 0 < q) (hv : 0 < v) (h : a ≤ q/4)
    (hb : b ≤ a/(v*q^2)) : b ≤ 1/(4*q*v) := by
  apply le_trans hb
  field_simp
  linarith

theorem transferLoss (a b c d : ℝ) (h : |a-b| ≤ c) (k : |b| ≤ d) :
    |a| ≤ c+d := by
  rw [abs_le] at h k ⊢
  constructor <;> linarith

theorem inverseLoss (f z m q h s e t : ℝ) (hq : 0 < q) (hh : 0 < h)
    (hu : 0 < s*e*t) (hm : 0 ≤ m) (he : f-z ≤ Real.sqrt (s*e*t*m/(2*q*h))) :
    2*q*h/(s*e*t)*(max (f-z) 0)^2 ≤ m := by
  have a := max_le he (Real.sqrt_nonneg _)
  have b := pow_le_pow_left₀ (le_max_right (f-z) (0:ℝ)) a 2
  have hc : 0 ≤ s*e*t*m/(2*q*h) := div_nonneg (mul_nonneg hu.le hm) (by positivity)
  rw [Real.sq_sqrt hc, le_div_iff₀ (by positivity : (0:ℝ)<2*q*h)] at b
  rw [div_mul_eq_mul_div, div_le_iff₀ hu]
  nlinarith

theorem sumCauchy (s : Finset ℕ) (a b : ℕ → ℝ) :
    (∑ i ∈ s, a i*b i)^2 ≤ (∑ i ∈ s, (a i)^2)*(∑ i ∈ s, (b i)^2) :=
  Finset.sum_mul_sq_le_sq_mul_sq s a b

theorem gramDegree (s : Finset ℕ) (a : ℕ → ℝ) :
    (∑ i ∈ s, a i)^2 ≤ (s.card:ℝ)*(∑ i ∈ s, (a i)^2) := by
  simpa using sumCauchy s (fun _ => 1) a

theorem signedFilter (s : Finset ℕ) (x y : ℕ → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, x i ^ 2 ≤ b * (y i)^2) :
    ∑ i ∈ s, (x i)^2 ≤ b * ∑ i ∈ s, (y i)^2 :=
  calc
    _ ≤ ∑ i ∈ s, b*(y i)^2 := sum_le_sum h
    _ = _ := (mul_sum _ _ _).symm

theorem paritySharp (t v : ℝ) (h : t^2 = v) : (t^2)*t^2 = v^2 := by rw [h]; ring

#print axioms quad
#print axioms absorb
#print axioms lossPair
#print axioms scaleChoice
#print axioms scaleBound
#print axioms tagBudget
#print axioms collisionBound
#print axioms varianceScale
#print axioms duality
#print axioms contraction
#print axioms projectionMass
#print axioms compensated
#print axioms supportPair
#print axioms disjoint
#print axioms noiseScale
#print axioms noiseDegree
#print axioms cutLow
#print axioms noiseMass
#print axioms signAccount
#print axioms signedFloor
#print axioms productLower
#print axioms centeredCost
#print axioms forceError
#print axioms transferLoss
#print axioms inverseLoss
#print axioms sumCauchy
#print axioms gramDegree
#print axioms signedFilter
#print axioms paritySharp

end Joint204
