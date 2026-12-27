import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! NOD. Only finite scalar and sum identities. The geometry, analytic
conditioning, heat equation, spectral theorem and limits are in README.md. -/
noncomputable section
namespace Odd234
open Finset
variable {ι : Type*}

theorem weightedSquare (s : Finset ι) (p x : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h1 : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i * x i)^2 ≤ ∑ i ∈ s, p i * (x i)^2 := by
  let m := ∑ i ∈ s, p i * x i
  have hz := sum_nonneg (s := s) (f := fun i => p i * (x i - m)^2)
    (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
  have eq (i : ι) : p i * (x i - m)^2 =
      p i * (x i)^2 - p i * x i * (2*m) + p i * m^2 := by ring
  simp_rw [eq, sum_add_distrib, sum_sub_distrib, ← sum_mul, h1] at hz
  dsimp [m] at hz
  nlinarith

theorem fourthPower (x a w : ℝ) (ha : 0 ≤ a) (h1 : x^2 ≤ a) (h2 : a^2 ≤ w) :
    x^4 ≤ w := by
  nlinarith only [h2, mul_nonneg (sub_nonneg.mpr h1) (add_nonneg ha (sq_nonneg x))]

theorem oddOrbit (w : ℝ) :
    ((1-w)^2 + (1- -w)^2)/2 = 1+w^2 := by ring

theorem fourCap (a b c d e : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hd : 0 ≤ d) (hb' : b ≤ e) (hc' : c ≤ e) :
    a*b*c*d ≤ e^2*a*d := by
  have h := mul_le_mul hb' hc' hc (hb.trans hb')
  have f := mul_le_mul_of_nonneg_left h (mul_nonneg ha hd)
  nlinarith only [f]

theorem markFourth (p n u v : ℝ)
    (h1 : p^4 ≤ n) (h2 : n ≤ u) (h3 : u ≤ v) : p^4 ≤ v :=
  h1.trans (h2.trans h3)

theorem chainGap (j₀ j x y z a b c e f g h : ℝ)
    (h1 : j = j₀+x+y-z) (h2 : a = c+x+e) (h3 : b = f+y+g) (h4 : h = z+c+e+f+g) :
    j = j₀+a+b-h := by linarith

theorem clipAdd (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    min 1 (a+b) ≤ min 1 a + min 1 b := by
  rcases le_total a 1 with h|h
  · rw [min_eq_right h]
    rcases le_total b 1 with k|k
    · rw [min_eq_right k]
      exact min_le_right _ _
    · rw [min_eq_left k]
      exact (min_le_left _ _).trans (le_add_of_nonneg_left ha)
  · rw [min_eq_left h]
    exact (min_le_left _ _).trans (le_add_of_nonneg_right (le_min zero_le_one hb))

theorem clipJensen (s : Finset ι) (p x : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h1 : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i * min 1 (x i)) ≤ min 1 (∑ i ∈ s, p i * x i) := by
  apply le_min
  · calc
      _ ≤ ∑ i ∈ s, p i * 1 :=
        sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (min_le_left _ _) (hp i hi))
      _ = 1 := by simpa
  · exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (min_le_right _ _) (hp i hi))

theorem clipThreshold (x b v : ℝ) (hb : 0 ≤ b) (hv : 0 < v) :
    min 1 (x/v) ≤ (if b < x then (1:ℝ) else 0)+b/v := by
  split
  · exact (min_le_left _ _).trans (le_add_of_nonneg_right (div_nonneg hb hv.le))
  · next h =>
      rw [zero_add]
      exact (min_le_right _ _).trans (div_le_div_of_nonneg_right (not_lt.mp h) hv.le)

theorem costCount (C a b v : ℝ) :
    (C+a)/v+5*a/v+2*(a/v+b/v)=(C+8*a+2*b)/v := by ring

theorem constantTail (n x : ℝ) :
    n*(4*x+(4*x)*(1/5)/(1-1/5)) ≤ 5*n*x := by
  exact le_of_eq (by ring)

theorem geometricStep (a b : ℝ) (hb : b ≤ a/5) :
    a+5*b/4 ≤ 5*a/4 := by linarith

theorem orientEnergy (x y h g : ℝ) (hc : x = y+h+g) :
    x^2 = y^2+h^2+g^2+2*(y*h+y*g+h*g) := by rw [hc]; ring

theorem cancelWeight (a q t : ℝ) (hq : q ≠ 0) :
    q*(a/q-t/q) = a-t := by field_simp

theorem cancelPrivate (s : Finset ι) (p x q : ι → ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hq : ∀ i ∈ s, q i ≠ 0) :
    ∑ i ∈ s, p i*q i*((x i-(∑ j ∈ s, p j*x j))/q i) = 0 := by
  let m := ∑ i ∈ s, p i*x i
  calc
    _ = ∑ i ∈ s, p i*(x i-m) := by
      refine sum_congr rfl (fun i hi => ?_)
      have hiq := hq i hi
      dsimp [m]
      field_simp
    _ = 0 := by simp_rw [mul_sub, sum_sub_distrib, ← sum_mul, hp, one_mul]
                exact sub_self _

theorem orthogonalResidual (s : Finset ι) (p x y : ι → ℝ)
    (h : ∑ i ∈ s, p i*(x i*y i) = 0) :
    (∑ i ∈ s, p i*(x i+y i)^2) =
      (∑ i ∈ s, p i*(x i)^2) + (∑ i ∈ s, p i*(y i)^2) := by
  have e (i : ι) : p i*(x i+y i)^2 = p i*(x i)^2+p i*(y i)^2+2*(p i*(x i*y i)) := by ring
  simp_rw [e, sum_add_distrib, ← mul_sum, h, mul_zero, add_zero]

theorem trialBound (r u v w : ℝ) (h : r = u+v+w) (hv : 0 ≤ v) (hw : 0 ≤ w) :
    u ≤ r := by linarith

theorem forceProjection (m n b : ℝ) :
    (m-b)^2-(n-b)^2 = (m-n)^2+2*(m-n)*(n-b) := by ring

theorem degreeTwoODE (t : ℝ) :
    -(6*t^8) = -8*((1+3*t^8)/4)+2 := by ring

theorem momentRecursion (c a b d : ℝ) (h : a-b ≠ 0) (hc : c = d/(a-b)) :
    -b*c = -a*c+d := by
  have hcd : c*(a-b)=d := (eq_div_iff h).mp hc
  nlinarith

theorem polynomialSquare (p a b x y : ℝ) :
    p*((a-x)^2+(b-y)^2) =
      p*(a^2+b^2) - 2*p*(a*x+b*y) + p*(x^2+y^2) := by ring

theorem normCorrection (a b c : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (h : a ≤ b+c) : a^2 ≤ b^2+2*b*c+c^2 := by
  nlinarith only [mul_nonneg (sub_nonneg.mpr h) (add_nonneg (add_nonneg hb hc) ha)]

theorem conditionalMark (a : ℝ) : a*(1-a)^2+(1-a)*a^2 = a*(1-a) := by ring

theorem dropConstant (s : Finset ι) (p x : ι → ℝ) (hp : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, p i * (x i - (∑ j ∈ s, p j*x j))^2 ≤
    ∑ i ∈ s, p i * (x i)^2 := by
  let m := ∑ i ∈ s, p i*x i
  have e (i : ι) : p i * (x i-m)^2 = p i * (x i)^2 - p i*x i*(2*m)+p i*m^2 := by ring
  change (∑ i ∈ s, p i * (x i - m)^2) ≤ _
  simp_rw [e, sum_add_distrib, sum_sub_distrib, ← sum_mul, hp]
  dsimp [m]
  nlinarith

theorem windowCost (a b e t r : ℝ) (ha : a ≤ b+e) (he : e ≤ t*r) :
    a ≤ b+t*r := by linarith

theorem affinityCap (r h : ℝ) (hr : 0 ≤ r) (hh : r = h^2) (h0 : 0 ≤ h) :
    (1-(1-r)/(1+r))^2 ≤ 4*h := by
  have h1 : 0 < 1+r := by linarith
  have e : 1-(1-r)/(1+r) = 2*r/(1+r) := by field_simp; ring
  rw [e]
  have H : (2*r/(1+r))^2 ≤ 4*r/(1+r) := by
    rw [div_pow, div_le_div_iff₀ (by positivity) h1]
    nlinarith only [show 0 ≤ 4*r*(1+r) by positivity]
  apply H.trans
  rw [div_le_iff₀ h1, hh]
  have f : 0 ≤ h*((h-1)^2+1) := by positivity
  nlinarith

theorem swapReciprocal (r : ℝ) (hr : 0 < r) :
    (1-1/r)/(1+1/r) = -((1-r)/(1+r)) := by
  field_simp
  ring

theorem derivativeCap (w : ℝ) :
    1-w^2 ≤ 2*(1-w) := by nlinarith [sq_nonneg (1-w)]

theorem differenceRing (x y z : ℝ)  :
    (1+z^2)*(z*x+z*y) = z*(x+z^2*y)+z*(z^2*x+y) := by ring

theorem correlation (k : ℝ) (hk : 0 < k) :
    2/(k+1/k) = 2*k/(1+k^2) := by field_simp; ring

theorem hitBoth (u v : ℝ) : 1 - (1-u) - (1-v) + (1-u)*(1-v) = u*v := by ring

theorem pinBound (x y : ℝ) : x^2 ≤ 2*y^2+2*(x-y)^2 := by
  nlinarith [sq_nonneg (x-2*y)]

theorem heatCost (t : ℝ) (ht : 0 ≤ t) :
    1 - (2/(2+t)+1)/2 = t/(4+2*t) := by
  have h : 2+t ≠ 0 := by positivity
  have h' : 4+2*t ≠ 0 := by positivity
  field_simp
  ring

theorem weightedOverlap (s : Finset ι) (p x : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*x i)^2 ≤ (∑ i ∈ s, p i)*(∑ i ∈ s, p i*(x i)^2) := by
  have hpair (i j : ι) (hi : i ∈ s) (hj : j ∈ s) :
      2*(p i*x i)*(p j*x j) ≤ p i*(p j*(x j)^2)+(p i*(x i)^2)*p j := by
    nlinarith only [mul_nonneg (mul_nonneg (hp i hi) (hp j hj)) (sq_nonneg (x i-x j))]
  have h := sum_le_sum (s := s) (fun i hi =>
      sum_le_sum (s := s) (fun j hj => hpair i j hi hj))
  simp_rw [sum_add_distrib, ← mul_sum, ← sum_mul] at h
  rw [← mul_sum] at h
  nlinarith only [h]

theorem doubleLowEvent (p x y a b : ℝ) (hp : 0 ≤ p)
    (hxy : x^2 ≤ p*y) (h1 : y ≤ a+b) :
    x^2 ≤ p*(a+b) := hxy.trans (mul_le_mul_of_nonneg_left h1 hp)

theorem conditionalLow (p r b e : ℝ) (hp : 0 ≤ p) (hr : r ≤ b) :
    p*(r+e) ≤ p*(b+e) := mul_le_mul_of_nonneg_left (by linarith) hp

theorem rowHit (u v : ℝ) (hu : u ≤ v) :
    min 1 u ≤ v := (min_le_right _ _).trans hu
end Odd234
#print axioms Odd234.weightedOverlap
#print axioms Odd234.doubleLowEvent
#print axioms Odd234.conditionalLow
#print axioms Odd234.rowHit
#print axioms Odd234.weightedSquare
#print axioms Odd234.fourthPower
#print axioms Odd234.oddOrbit
#print axioms Odd234.fourCap
#print axioms Odd234.markFourth
#print axioms Odd234.chainGap
#print axioms Odd234.clipAdd
#print axioms Odd234.clipJensen
#print axioms Odd234.clipThreshold
#print axioms Odd234.costCount
#print axioms Odd234.constantTail
#print axioms Odd234.geometricStep
#print axioms Odd234.orientEnergy
#print axioms Odd234.cancelWeight
#print axioms Odd234.cancelPrivate
#print axioms Odd234.orthogonalResidual
#print axioms Odd234.trialBound
#print axioms Odd234.forceProjection
#print axioms Odd234.degreeTwoODE
#print axioms Odd234.momentRecursion
#print axioms Odd234.polynomialSquare
#print axioms Odd234.normCorrection
#print axioms Odd234.conditionalMark
#print axioms Odd234.dropConstant
#print axioms Odd234.windowCost
#print axioms Odd234.affinityCap
#print axioms Odd234.swapReciprocal
#print axioms Odd234.derivativeCap
#print axioms Odd234.differenceRing
#print axioms Odd234.correlation
#print axioms Odd234.hitBoth
#print axioms Odd234.pinBound
#print axioms Odd234.heatCost
