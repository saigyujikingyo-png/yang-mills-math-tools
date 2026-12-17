import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite algebra for the tests, the four-cell argument, the shifts and
   the positive-window estimates. Analysis and limiting hypotheses are
   stated separately in README.md. -/

namespace Twist183
open Finset

section Experiments

theorem threeRegions (u r t s : ℝ) (h : s = u+r) : s+t = u+r+t := by rw [h]

theorem halfRow (u r t : ℝ) : ((2*(u+r))+2*t)/2=u+r+t := by ring

theorem missTwice (a b d : ℝ) (ha : a ≤ d) (hb : b ≤ d) : a+b ≤ 2*d := by
  linarith

theorem missFour (a b c d e : ℝ) (ha : a ≤ e) (hb : b ≤ e)
    (hc : c ≤ e) (hd : d ≤ e) : a+b+c+d ≤ 4*e := by linarith

theorem crossBoth (x : ℝ) : min 1 (x^2) ≤ x ∨ x < 0 := by
  by_cases h : x < 0
  · exact Or.inr h
  left
  rcases le_total 1 x with g | g
  · exact (min_le_left _ _).trans g
  · exact (min_le_right _ _).trans (by nlinarith)

theorem crossSquare (s e : ℝ) (hs : 0 ≤ s) (he : 0 ≤ e) :
    min 1 (s^2*e^2) ≤ s*e := by
  rw [← mul_pow]
  exact (crossBoth _).resolve_right (not_lt.mpr (mul_nonneg hs he))

theorem fourCorrect (a b e s : ℝ)
    (ha : a ≤ 4*e) (hb : b ≤ s*(2*e)) :
    a+b ≤ (4+2*s)*e := by linarith

theorem lowLow (a b : ℝ) : min (a^2) (b^2) ≤ a*b ∨ a*b < 0 := by
  by_cases h : a*b < 0
  · exact Or.inr h
  left
  rcases le_total (a^2) (b^2) with g | g
  · rw [min_eq_left g]
    have h₁ := mul_le_mul_of_nonneg_left g (sq_nonneg a)
    by_contra! hn
    nlinarith [mul_pos (sub_pos.mpr hn) (show 0 < a^2+a*b by linarith)]
  · rw [min_eq_right g]
    have h₁ := mul_le_mul_of_nonneg_left g (sq_nonneg b)
    by_contra! hn
    nlinarith [mul_pos (sub_pos.mpr hn) (show 0 < b^2+a*b by linarith)]

theorem lowCell (h r b s : ℝ) (hh : 0 ≤ h) (hr : 0 ≤ r)
    (hb : 0 ≤ b) (hs : 0 ≤ s) :
    min (h^2) (b^2*r^2*s^2) ≤ h*(r*b*s) := by
  rw [mul_comm (b^2) (r^2), ← mul_pow, ← mul_pow]
  exact (lowLow h (r*b*s)).resolve_right (not_lt.mpr (by positivity))

theorem truePriorCS {ι : Type} (j : Finset ι) (p s : ι → ℝ)
    (hs : ∑ i ∈ j, s i ^ 2 = 1) :
    (∑ i ∈ j, p i * s i)^2 ≤ ∑ i ∈ j, p i ^ 2 := by
  have h := sum_mul_sq_le_sq_mul_sq j p s
  rwa [hs, mul_one] at h

theorem priorIntegral {ι : Type} (j : Finset ι) (p h : ι → ℝ)
    (hp : ∀ i ∈ j, 0 ≤ p i) (hs : ∑ i ∈ j, p i = 1) :
    (∑ i ∈ j, p i * h i)^2 ≤ ∑ i ∈ j, p i * (h i)^2 := by
  have e := sum_sq_le_sum_mul_sum_of_sq_le_mul j
    (f := p) (g := fun i => p i*h i^2) (r := fun i => p i*h i)
    hp (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
    (fun i _ => by ring_nf; exact le_rfl)
  rwa [hs, one_mul] at e

theorem lowCost (x t c : ℝ) (h : x ≤ (1-t)^2+c) :
    x-c ≤ (1-t)^2 := by linarith

theorem zeroPair (t : ℝ) : 1-(1-t)^2=2*t-t^2 := by ring

theorem addTwoTests (x y a b c t : ℝ) (h : x ≤ (1-t)^2+a)
    (k : y ≤ 1-(1-t)^2+b+c) : x+y ≤ 1+a+b+c := by linarith

theorem thresholdOptimize (a b r : ℝ) (hr : 0 < r) (h : 2*a = r^2*b) :
    2*a/r+r*b = 2*r*b := by
  rw [h]
  field_simp
  ring

theorem optimizeSquare (a b r : ℝ) (h : 2*a=r^2*b) :
    (2*r*b)^2=8*a*b := by
  linarith [congrArg (fun z : ℝ => z * (4*b)) h]

theorem errorCertificate (z u s e : ℝ) (hs : 0 ≤ s) (he : 0 ≤ e)
    (h : z ≤ 1+u+(6+2*s)*e) :
    max (z-1-u) 0 / (6+2*s) ≤ e := by
  refine (div_le_iff₀ (by linarith : (0 : ℝ) < 6+2*s)).mpr ?_
  exact max_le (by linarith) (by positivity)

theorem fourPattern (a b c d : Prop)
    (h₁ : a ∨ b) (h₂ : a ∨ d) (h₃ : c ∨ b) (h₄ : c ∨ d) :
    (a ∧ c) ∨ (b ∧ d) := by
  rcases h₁ with ha | hb
  · rcases h₃ with hc | hb
    · exact Or.inl ⟨ha,hc⟩
    · rcases h₄ with hc | hd
      · exact Or.inl ⟨ha,hc⟩
      · exact Or.inr ⟨hb,hd⟩
  · rcases h₂ with ha | hd
    · rcases h₄ with hc | hd
      · exact Or.inl ⟨ha,hc⟩
      · exact Or.inr ⟨hb,hd⟩
    · exact Or.inr ⟨hb,hd⟩

theorem twoHighColumns (b a : ℝ) (h : b^2 ≤ a) :
    2*b^2-a^2 ≤ 2*b^2-b^4 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ a+b^2 by nlinarith)]

theorem tangency (v h : ℝ) (hc : 3*h^2=2) :
    4*h/3*v-(2*v^2-v^4)=v*(v-h)^2*(v+2*h) := by
  linarith [congrArg (fun z : ℝ => z*(3*v^2-2*h*v)) hc]

theorem bestLinear (v h : ℝ) (hv : 0 ≤ v) (hh : 0 ≤ h) (hc : 3*h^2=2) :
    2*v^2-v^4 ≤ 4*h/3*v := by
  apply sub_nonneg.mp
  rw [tangency _ _ hc]
  positivity

theorem stability (v : ℝ) :
    2*v-v^2-(2*v^2-v^4)=v*(2+v)*(1-v)^2 := by ring

theorem stableCells (v : ℝ) (hv : 0 ≤ v) :
    2*v^2-v^4 ≤ 2*v-v^2 := by
  apply sub_nonneg.mp
  rw [stability]
  positivity

theorem stableIntegral (t z d : ℝ) :
    (1-t)^2 + (2*t-z-d) = 1-(z-t^2)-d := by ring

theorem posteriorCap (n t : ℝ) (ht : 0 < t) (h : n*t ≤ 1) :
    n ≤ 1/t := (le_div_iff₀ ht).mpr h

theorem threeEdgeCost (p e : ℝ) (h : 2*p ≤ 2*e+2*e+2*e) : p ≤ 3*e := by
  linarith

theorem threeBound (v : ℝ) :
    4/27-v^2*(1-v)=(v-2/3)^2*(v+1/3) := by ring

theorem threeOptimal (v : ℝ) (h : 0 ≤ v) : v^2*(1-v) ≤ 4/27 := by
  apply sub_nonneg.mp
  rw [threeBound]
  positivity

theorem threeSquare (v : ℝ) (h : 0 ≤ v) (k : v ≤ 4/27) :
    v^2 ≤ 16/729 := by nlinarith

theorem threeBudget (d t k a : ℝ) :
    8*d+6*k*d+4*t+2*k*(a/t+d)=4*t+2*k*a/t+8*(1+k)*d := by ring

theorem threeOptimize (t a : ℝ) (ht : 0 < t) (h : a=2*t^2) :
    4*t+2*a/t=8*t := by
  rw [h]
  field_simp
  ring

theorem fourCopies (z p c e d : ℝ) (hc : 0 ≤ c)
    (h : z ≤ p+(2+c)*e) (g : e ≤ d+3*d) :
    z ≤ p+4*(2+c)*d := by
  linarith [mul_le_mul_of_nonneg_left g (show 0 ≤ 2+c by linarith)]
end Experiments

section Binning

theorem fourFaces (b : ℝ) : 6*(4*b)=24*b := by ring

theorem totalVariation (a h d : ℝ) (ha : 0 ≤ a) (h₁ : h ≤ 4*d) :
    4*a*h ≤ 16*a*d := by
  linarith [mul_le_mul_of_nonneg_left h₁ ha]

theorem threeBins (d a b c : ℝ) (h : |a| ≤ d/2) (g : |b| ≤ d/2)
    (k : |c| ≤ d/2) : |a+b+c| ≤ 3*d/2 := by
  linarith [abs_add_le a b, abs_add_le (a+b) c]

theorem intervalInside (x z y d : ℝ) (h : |x-z| ≤ 3*d/2) (k : |z-y| ≤ 2*d) :
    |x-y| ≤ 4*d := by
  have hd : 0 ≤ d := by linarith [abs_nonneg (z-y)]
  have e : |x-y| ≤ |x-z|+|z-y| := by
    simpa only [sub_add_sub_cancel] using abs_add_le (x-z) (z-y)
  linarith

theorem areaQuarter (d : ℝ) (h : 0 < d) : (4*d/2)/(8*d)=1/4 := by
  field_simp
  ring

theorem jitterBound (p q b c : ℝ) (h : p/4 ≤ q+b+c) :
    p ≤ 4*(q+b+c) := by linarith

theorem binLower (z q b c a : ℝ) (ha : 0 < a)
    (h : z ≤ a*(4*(q+b+c))) : z/(4*a)-b-c ≤ q := by
  have e : z/(4*a) ≤ q+b+c :=
    (div_le_iff₀ (by positivity : 0 < 4*a)).mpr (by linarith)
  linarith

theorem conditionalTV (d e m : ℝ) (hm : 0 ≤ m)
    (h : e ≤ d+d) : d+m*e ≤ (1+2*m)*d := by
  linarith [mul_le_mul_of_nonneg_left h hm]

theorem twoChanges (d e a h q : ℝ) (ha : 0 ≤ a)
    (g : e ≤ 5*d+h) (b : q ≤ (1+a)*(5*e)) :
    q ≤ 5*(1+a)*(5*d+h) := by
  linarith [mul_le_mul_of_nonneg_left g (show 0 ≤ 5*(1+a) by positivity)]

theorem sharpFraction : ((2/3 : ℝ)^2*(1-2/3))^2=16/729 := by norm_num

theorem isolatedPoint (e q : ℝ) (he : 0 ≤ e) (h : 1 ≤ q) :
    e+(1-e)*q ≤ q := by nlinarith

theorem fourReports (v : ℝ) :
    (1-v)^4+4*v*(1-v)^3=(1-v)^3*(1+3*v) := by ring

theorem criticalValue :
    (1-1/100 : ℝ)^2*((1-1/10)^4+4*(1/10)*(1-1/10)^3+1/10)=102685077/10^8 ∧
    (1 : ℝ) < 102685077/10^8 := by constructor <;> norm_num
end Binning

section Reflection

theorem thirdCopy (a b c : ℝ) : a-b=(a+c)-(b+c) := by ring

theorem twoMarginals (a b c r : ℝ) (ha : |a+c| ≤ r) (hb : |b+c| ≤ r) :
    |a-b| ≤ 2*r := by
  rw [thirdCopy a b c]
  linarith [abs_sub (a+c) (b+c)]

theorem halfProduct (a b : ℝ) :
    4*((1+a)/2*((1+b)/2))-1=a+b+a*b := by ring

theorem quarterBudget (a b c r : ℝ) (ha : |a| ≤ r) (hb : |b| ≤ r)
    (hc : |c| ≤ 2*r) : |a+b+c| ≤ 4*r := by
  linarith [abs_add_le a b, abs_add_le (a+b) c]

theorem twoQuarters (a b r : ℝ) (ha : |a| ≤ 4*r) (hb : |b| ≤ 4*r) :
    |a-b| ≤ 8*r := by linarith [abs_sub a b]

theorem triDecomposition (a b : ℝ) (ha : a*b=|b|) (hs : a^2=1) :
    a=2*b+a*(1-2*|b|) := by
  rw [← ha]
  linarith [congrArg (fun z : ℝ => z*b) hs]

theorem triLeft (t : ℝ) :
    2*((1-4*(1/8-t))+(1-4*(t+1/8))-(1-4*t))=8*t := by ring

theorem triRight (t : ℝ) :
    2*((1-4*(t-1/8))+(1-4*(t+1/8))-(1-4*t))=2-8*t := by ring

theorem tripleShift (a b c r : ℝ) (ha : |a| ≤ r) (hb : |b| ≤ r)
    (hc : |c| ≤ r) : |2*(a+b-c)| ≤ 6*r := by
  rw [abs_mul, abs_of_pos (show (0:ℝ)<2 by norm_num)]
  linarith [abs_add_le a b, abs_sub (a+b) c]

theorem tailPrice (a b c u : ℝ) (h : a ≤ 3*u) (k : b ≤ 2*a)
    (g : c ≤ u+2*b) : c ≤ 13*u := by linarith

theorem tailScale (a b r : ℝ) (ha : |a| ≤ r) (hb : |b| ≤ 24*r) :
    |2*a+b| ≤ 26*r := by
  have e := abs_add_le (2*a) b
  rw [abs_mul, abs_of_pos (show (0:ℝ)<2 by norm_num)] at e
  linarith

theorem radialClip (x m r : ℝ) (hm : 0 < m) (h : m ≤ r) (hx : 0 ≤ x) :
    (min 1 (x/r))^2 ≤ min 1 (x/m)*min 1 (x/r) := by
  rw [sq]
  refine mul_le_mul_of_nonneg_right ?_ (le_min zero_le_one (div_nonneg hx (by linarith)))
  exact min_le_min_left _ (div_le_div_of_nonneg_left hx hm h)

theorem gramLower {ι : Type} (s : Finset ι) (v a : ι → ℝ) (p : ℝ)
    (hn : ∑ i ∈ s, v i ^ 2 = 1) (ha : ∀ i ∈ s, p ≤ a i) :
    p ≤ ∑ i ∈ s, v i^2*a i := by
  have h := sum_le_sum (s := s)
    (fun i hi => mul_le_mul_of_nonneg_left (ha i hi) (sq_nonneg (v i)))
  rwa [← sum_mul, hn, one_mul] at h

theorem disjointParity (v w : ℝ) (h : v = -w) (k : v = w) : v=0 := by linarith

theorem shiftZero (a : ℝ) (h : a = -a) : a = 0 := by linarith

theorem starCorrection {ι : Type} (s : Finset ι) (p q c : ι → ℝ) (b : ℝ)
    (h : ∑ i ∈ s, p i = ∑ i ∈ s, q i) :
    ∑ i ∈ s, c i*(p i-q i) = ∑ i ∈ s, (c i-b)*(p i-q i) := by
  simp_rw [sub_mul, sum_sub_distrib, ← mul_sum, sum_sub_distrib, h, sub_self, mul_zero,
    sub_zero]

theorem starEnergy (l d r : ℝ) (hl : 0 < l) (hr : 0 < r) :
    l^4*(d/(r*l^3))^2=d^2/(r^2*l^2) := by
  field_simp

theorem positiveInner (p a b c : ℝ) (h : p ≤ a+b+c)
    (k : b ≤ p/4) (g : c ≤ p/4) : p/2 ≤ a := by linarith

theorem positiveMass (p a : ℝ) (hp : 0 ≤ p) (h : p/2 ≤ a) :
    p^2/4 ≤ a^2 := by nlinarith
end Reflection

section Periods

theorem shiftTelescope (f : ℕ → ℝ) (n : ℕ) :
    ∑ j ∈ range n, (f j - f (j+1)) = f 0-f n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih]
    ring

theorem antiShift (f : ℕ → ℝ) (n : ℕ) (h : f n = - f 0) :
    ∑ j ∈ range n, (f j - f (j+1)) = 2*f 0 := by
  rw [shiftTelescope, h]
  ring

theorem doubleTelescope (f : ℕ → ℝ) (n : ℕ) (h : ∀ k, f (k+n) = -f k) :
    ∑ j ∈ range n, ∑ i ∈ range n,
      ((f (j+i)-f (j+i+1))-(f (j+i+1)-f (j+i+2))) = 4*f 0 := by
  have e : ∀ j : ℕ, ∑ i ∈ range n,
      ((f (j+i)-f (j+i+1))-(f (j+i+1)-f (j+i+2))) = 2*(f j-f (j+1)) := by
    intro j
    have g := antiShift (fun i => f (j+i)-f (j+i+1)) n (by
      dsimp
      rw [h j, Nat.add_right_comm, h (j+1)]
      ring)
    simpa only [Nat.add_assoc, Nat.zero_add, Nat.add_zero] using g
  simp_rw [e]
  rw [← mul_sum, antiShift f n (by simpa using h 0)]
  ring

theorem numeratorMinus (x : ℝ) : x-2*x^2+x^3=x*(1-x)^2 := by ring

theorem numeratorPlus (x : ℝ) : x+2*x^2+x^3=x*(1+x)^2 := by ring

theorem finiteConvolution (x : ℝ) :
    (1-x)^2*(x+2*x^2+x^3)=(1+x)^2*(x-2*x^2+x^3) := by ring

theorem twoStepInverse (a t f z : ℝ) (h : (1-t)*a=2)
    (k : (1-t)^2*f=(1+t)^2*z) :
    f=((1+t)*a/2)^2*z := by
  have e := congrArg (fun v : ℝ => v^2*f) h
  have g := congrArg (fun v : ℝ => a^2*v) k
  linarith

theorem convolutionWeight (q : ℝ) : ((1+1)/2*(2*q))^2 = 4*q^2 := by ring

theorem interpolationBound (a b t r : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1)
    (ha : |a| ≤ 4*r) (hb : |b| ≤ 4*r) :
    |(1-t)*a+t*b| ≤ 4*r := by
  have e := abs_add_le ((1-t)*a) (t*b)
  rw [abs_mul, abs_mul, abs_of_nonneg (sub_nonneg.mpr hu), abs_of_nonneg ht] at e
  linarith [mul_le_mul_of_nonneg_left ha (sub_nonneg.mpr hu),
    mul_le_mul_of_nonneg_left hb ht]

theorem interpolationError (a b c r : ℝ) (ha : |a| ≤ 4*r) (hb : |b| ≤ r)
    (h : c=a+b) : |c| ≤ 5*r := by
  subst c
  linarith [abs_add_le a b]

theorem foldedTail (p q a r : ℝ)
    (h : p ≤ 2*a+4*q*(4*a+r)) :
    p ≤ (2+16*q)*a+4*q*r := by linarith

theorem foldedScale (q r : ℝ) :
    2*r+4*q^2*(5*r)=(2+20*q^2)*r := by ring

theorem mainPrice (q : ℝ) (h : 1 ≤ q) : 2+20*q^2 ≤ 22*q^2 := by nlinarith

theorem tailErrorRate (q : ℝ) (h : 1 ≤ q) :
    q^3*(2+20*q^2) ≤ 22*q^5 := by
  have e := mul_le_mul_of_nonneg_left (mainPrice q h)
    (show 0 ≤ q^3 by positivity)
  linarith

theorem oneOfTwo (a b p q : ℝ) (hq : 1 ≤ q) (hp : 0 ≤ a+b)
    (h : p ≤ (2+16*q)*(a+b)+p/2) : p ≤ 72*q*max a b := by
  have e : a+b ≤ 2*max a b := by linarith [le_max_left a b, le_max_right a b]
  linarith [mul_nonneg (sub_nonneg.mpr hq) hp,
    mul_le_mul_of_nonneg_left e (show 0 ≤ q by linarith)]

theorem clipIncrement (f g r : ℝ) (h₁ : 0 ≤ g) (h₂ : r*g ≤ f) :
    r*g^2 ≤ f*g := by
  linarith [mul_le_mul_of_nonneg_right h₂ h₁]

theorem shiftByParts (f g f' g' : ℝ) :
    (f'-f)*(g'-g)=f'*g'+f*g-f'*g-f*g' := by ring

theorem boundedDifference (a b : ℝ) (ha : |a| ≤ 1) (hb : |b| ≤ 1) :
    (a-b)^2 ≤ 2*|a-b| := by
  have e : |a-b| ≤ 2 := by linarith [abs_sub a b]
  have k := mul_le_mul_of_nonneg_left e (abs_nonneg (a-b))
  rw [← sq, sq_abs] at k
  linarith

theorem halfShift (p e : ℝ) (h : |p-(-p)| ≤ e) : |p| ≤ e/2 := by
  have g : p-(-p)=2*p := by ring
  rw [g, abs_mul, abs_of_pos (show (0:ℝ)<2 by norm_num)] at h
  linarith

theorem twoPhases (a b c e : ℝ) (h : a=b) (k : |b-c| ≤ e) (g : |c-(-a)| ≤ e) :
    |a| ≤ e := by
  have t : |a-(-a)| ≤ 2*e := by
    have f := abs_add_le (b-c) (c-(-a))
    rw [sub_add_sub_cancel, ← h] at f
    rw [← h] at k
    linarith
  linarith [halfShift a (2*e) t]

theorem gramRow (x d : ℝ) (h : |x| ≤ d) : |x| ≤ d+d^2 := by
  linarith [sq_nonneg d]

theorem angularScale (r q l : ℝ) (hr : 0 < r) (hq : 0 < q) (hl : 0 < l) :
    q*q^2/((r/q^2)^2*l^2)=q^7/(r^2*l^2) := by
  field_simp

theorem geometricRatio (q : ℝ) : (4*q)^7=16384*q^7 := by ring

theorem windowExponent (m l y : ℝ) (hm : 0 < m) (hl : 0 < l) (hy : 0 < y) :
    y^7/((m*y^8)^2*l^2) = 1/(y^9*m^2*l^2) := by
  field_simp

theorem rankFloor (p a b z : ℝ) (h : p=a+b+z) (hp : 7/8 ≤ p)
    (hb : b ≤ 1/4) (hz : z ≤ 1/8) : 1/2 ≤ a := by linarith

theorem highWindow (x u t : ℝ) (hu : 0 < u) (h : u*x ≤ t)
    (k : t ≤ u/4) : x ≤ 1/4 := by
  apply le_of_mul_le_mul_left _ hu
  linarith

theorem timeTail (p z a : ℝ) (hz : 0 ≤ z) (h : 1/2 ≤ p) (k : p*z ≤ a) :
    z/2 ≤ a := by linarith [mul_le_mul_of_nonneg_right h hz]
end Periods

section Comparisons

theorem fluxRatio : ((2:ℝ)^2/3)^3=64/27 := by norm_num

theorem conformal (z : ℝ) : (1+3*z)*(1+3*z^3)-(1+3*z^2)^2=3*z*(1-z)^2 := by ring

theorem twoLoop : 2-40*(1/20 : ℝ)=0 := by norm_num

end Comparisons

section LocalBoxes

theorem hatPartition (t : ℝ) : (1-t)+t=1 := by ring

theorem hatReconstruction (x t a b : ℝ) (h : x=a+t*(b-a)) :
    (1-t)*a+t*b=x := by linarith

theorem opposedMean (a b : ℝ) (h : b= -a) : (a-b)/2=a := by linarith

theorem opposedSum {ι : Type} (s : Finset ι) (u a b : ι → ℝ)
    (h : ∑ i ∈ s, u i * b i = -(∑ i ∈ s, u i*a i)) :
    ∑ i ∈ s, u i*(a i-b i)=2*∑ i ∈ s, u i*a i := by
  simp_rw [mul_sub, sum_sub_distrib, h]
  ring

theorem hatErrorTotal (p z : ℝ) : p^4*(z*p)=z*p^5 := by ring

theorem nearFarSum {ι : Type} (s : Finset ι) (g : ι → ℝ)
    (a : ℝ) (h : ∀ i ∈ s, g i ≤ a) :
    ∑ i ∈ s, g i ≤ s.card*a := by
  simpa using sum_le_sum (s := s) h

theorem clippedSecond (x : ℝ) (h : |x| ≤ 1) : x^2 ≤ 1 := by
  have e := pow_le_pow_left₀ (abs_nonneg _) h 2
  simpa only [sq_abs, one_pow] using e

theorem fourPower (p v e : ℝ) : p^4*(v+p^4*e)=p^4*v+p^8*e := by ring

theorem tailAccounting (x v e f : ℝ) (h : x ≤ 16*v+4*(e+v)+2*f)
    (he : 0 ≤ e) (hf : 0 ≤ f) : x ≤ 20*(v+e+f) := by linarith

theorem boxedLower (x v e : ℝ) (h : x ≤ v+e) (he : e ≤ x/2) :
    x/2 ≤ v := by linarith

theorem localCard (p : ℝ) : (p/8)^3*(p/16)=p^4/(2*8^4) := by ring

theorem frequencyScale (p r l : ℝ) (hp : 0 < p) (hr : 0 < r) (hl : 0 < l) :
    p^4/(p^2*r^2*l^2)=p^2/(r^2*l^2) := by field_simp

theorem diagonalForm {ι : Type} (s : Finset ι) (z v : ι → ℝ) (u : ℝ)
    (hz : ∑ i ∈ s, z i ^ 2 = 1) (hv : ∀ i ∈ s, v i ≤ u) :
    ∑ i ∈ s, (z i)^2*v i ≤ u := by
  have e := sum_le_sum (s := s)
    (fun i hi => mul_le_mul_of_nonneg_left (hv i hi) (sq_nonneg (z i)))
  rwa [← sum_mul, hz, one_mul] at e

theorem localWindow (p d : ℝ) (hd : 0 < d) (hp : p^2 ≤ d) :
    p^2/d^2 ≤ 1/d := by
  rw [div_le_div_iff₀ (by positivity : 0 < d^2) hd]
  linarith [mul_le_mul_of_nonneg_right hp hd.le]

theorem localExponent (q : ℝ) : (q^2)^2=q^4 := by ring

theorem thresholdArea (p y : ℝ) : (p^2*y)^2=p^4*y^2 := by ring

end LocalBoxes
end Twist183

#print axioms Twist183.threeRegions
#print axioms Twist183.halfRow
#print axioms Twist183.missTwice
#print axioms Twist183.missFour
#print axioms Twist183.crossBoth
#print axioms Twist183.crossSquare
#print axioms Twist183.fourCorrect
#print axioms Twist183.lowLow
#print axioms Twist183.lowCell
#print axioms Twist183.truePriorCS
#print axioms Twist183.priorIntegral
#print axioms Twist183.lowCost
#print axioms Twist183.zeroPair
#print axioms Twist183.addTwoTests
#print axioms Twist183.thresholdOptimize
#print axioms Twist183.optimizeSquare
#print axioms Twist183.errorCertificate
#print axioms Twist183.fourPattern
#print axioms Twist183.twoHighColumns
#print axioms Twist183.tangency
#print axioms Twist183.bestLinear
#print axioms Twist183.stability
#print axioms Twist183.stableCells
#print axioms Twist183.stableIntegral
#print axioms Twist183.posteriorCap
#print axioms Twist183.threeEdgeCost
#print axioms Twist183.threeBound
#print axioms Twist183.threeOptimal
#print axioms Twist183.threeSquare
#print axioms Twist183.threeBudget
#print axioms Twist183.threeOptimize
#print axioms Twist183.fourCopies
#print axioms Twist183.fourFaces
#print axioms Twist183.totalVariation
#print axioms Twist183.threeBins
#print axioms Twist183.intervalInside
#print axioms Twist183.areaQuarter
#print axioms Twist183.jitterBound
#print axioms Twist183.binLower
#print axioms Twist183.conditionalTV
#print axioms Twist183.twoChanges
#print axioms Twist183.sharpFraction
#print axioms Twist183.isolatedPoint
#print axioms Twist183.fourReports
#print axioms Twist183.criticalValue
#print axioms Twist183.thirdCopy
#print axioms Twist183.twoMarginals
#print axioms Twist183.halfProduct
#print axioms Twist183.quarterBudget
#print axioms Twist183.twoQuarters
#print axioms Twist183.triDecomposition
#print axioms Twist183.triLeft
#print axioms Twist183.triRight
#print axioms Twist183.tripleShift
#print axioms Twist183.tailPrice
#print axioms Twist183.tailScale
#print axioms Twist183.radialClip
#print axioms Twist183.gramLower
#print axioms Twist183.disjointParity
#print axioms Twist183.shiftZero
#print axioms Twist183.starCorrection
#print axioms Twist183.starEnergy
#print axioms Twist183.positiveInner
#print axioms Twist183.positiveMass
#print axioms Twist183.shiftTelescope
#print axioms Twist183.antiShift
#print axioms Twist183.doubleTelescope
#print axioms Twist183.numeratorMinus
#print axioms Twist183.numeratorPlus
#print axioms Twist183.finiteConvolution
#print axioms Twist183.twoStepInverse
#print axioms Twist183.convolutionWeight
#print axioms Twist183.interpolationBound
#print axioms Twist183.interpolationError
#print axioms Twist183.foldedTail
#print axioms Twist183.foldedScale
#print axioms Twist183.mainPrice
#print axioms Twist183.tailErrorRate
#print axioms Twist183.oneOfTwo
#print axioms Twist183.clipIncrement
#print axioms Twist183.shiftByParts
#print axioms Twist183.boundedDifference
#print axioms Twist183.halfShift
#print axioms Twist183.twoPhases
#print axioms Twist183.gramRow
#print axioms Twist183.angularScale
#print axioms Twist183.geometricRatio
#print axioms Twist183.windowExponent
#print axioms Twist183.rankFloor
#print axioms Twist183.highWindow
#print axioms Twist183.timeTail
#print axioms Twist183.fluxRatio
#print axioms Twist183.conformal
#print axioms Twist183.twoLoop
#print axioms Twist183.hatPartition
#print axioms Twist183.hatReconstruction
#print axioms Twist183.opposedMean
#print axioms Twist183.opposedSum
#print axioms Twist183.hatErrorTotal
#print axioms Twist183.nearFarSum
#print axioms Twist183.clippedSecond
#print axioms Twist183.fourPower
#print axioms Twist183.tailAccounting
#print axioms Twist183.boxedLower
#print axioms Twist183.localCard
#print axioms Twist183.frequencyScale
#print axioms Twist183.diagonalForm
#print axioms Twist183.localWindow
#print axioms Twist183.localExponent
#print axioms Twist183.thresholdArea
