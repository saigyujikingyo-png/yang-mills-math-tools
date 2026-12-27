import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.Ring.Pow
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! 第 233 轮 SWD 的有限核验。球面分部、谱定理和极限由正文负责。 -/
noncomputable section
namespace Sweep233
open Finset
variable {ι : Type*}

/- SWD4–7. The first estimate keeps the complete square. -/
theorem scalarStep (x f h : ℝ) :
    (f - x*h)^2 + (1-x^2)*h^2 = (f-h)^2 + 2*f*(1-x)*h := by ring

theorem cayleyProduct (x f h : ℝ) (hx : 0 ≤ x) :
    (f*(1-x)*h)^2 = ((1-x)/(1+x)*f^2)*((1-x^2)*h^2) := by
  have hd : 0 < 1+x := by positivity
  field_simp
  ring

theorem cayleyBetween (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1) :
    0 ≤ (1-x)/(1+x) ∧ (1-x)/(1+x) ≤ 1-x := by
  constructor
  · exact div_nonneg (sub_nonneg.mpr hu) (by positivity)
  · rw [div_le_iff₀ (by positivity : 0 < 1+x)]
    nlinarith

theorem stepSquare (x f h : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1) :
    (f-x*h)^2 ≤ (f-h)^2 + (1-x)/(1+x)*f^2 := by
  have hd : 0 < 1+x := by positivity
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sq_nonneg (f-(1+x)*h))]

theorem wordPrefix (e p : ℕ → ℝ) (n : ℕ)
    (h : ∀ i < n, e (i+1) ≤ e i + p i) :
    e n ≤ e 0 + ∑ i ∈ range n, p i := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ← add_assoc]
    exact (h n (Nat.lt_succ_self n)).trans (add_le_add_left
      (ih fun i hi => h i (Nat.lt_succ_of_lt hi)) _)

theorem dropBound (e d p : ℝ) (he : 0 ≤ e) (h : e + d^2 ≤ 2*p*d) :
    e + (d-p)^2 ≤ p^2 ∧ d^2 ≤ 4*p^2 := by
  constructor
  · nlinarith
  · nlinarith [sq_nonneg (d-2*p)]

theorem rowBound (x y z : ℝ) :
    (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (y-z), sq_nonneg (z-x)]

theorem sweepMatrix (a b c : ℝ) :
    3*(2*(a+b+c)^2 + (2*b+c)^2 + (3*c)^2) ≤ 18*(a^2+2*b^2+3*c^2) := by
  nlinarith [rowBound a b c, rowBound b b c]

theorem sweepSharp (a : ℝ) :
    3*(2*(a+a+a)^2+(2*a+a)^2+(3*a)^2) = 18*(a^2+2*a^2+3*a^2) := by ring

theorem fourReset (a b c d : ℝ) :
    (a+6*b+6*c+6*d)^2 + (b+6*c+6*d)^2 + (c+6*d)^2 + d^2 ≤
    220*(a^2+b^2+c^2+d^2) := by
  have r1 : (a+6*b+6*c+6*d)^2 ≤ 109*(a^2+b^2+c^2+d^2) := by
    nlinarith [sq_nonneg (6*a-b), sq_nonneg (6*a-c), sq_nonneg (6*a-d),
      sq_nonneg (b-c), sq_nonneg (b-d), sq_nonneg (c-d)]
  have r2 : (b+6*c+6*d)^2 ≤ 73*(b^2+c^2+d^2) := by
    nlinarith [sq_nonneg (6*b-c), sq_nonneg (6*b-d), sq_nonneg (c-d)]
  nlinarith [sq_nonneg (6*c-d), sq_nonneg a, sq_nonneg b, sq_nonneg c]

/- SWD10–13. Tilted spheres and the disk reduction. -/
theorem radialQuotient (d t z : ℝ) :
    (1+d-5*((1+d)/5-z/10))*t*z=t*z^2/2 := by ring

theorem radialCoefficient (c : ℝ) (hl : 1/10 ≤ c) (hu : c ≤ 1/2) :
    9/100 ≤ c*(1-c) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hl) (sub_nonneg.mpr hu)]

theorem radialBound (t z : ℝ) (hz : z^2 ≤ 1) :
    2+t/2 ≤ 3+t*z^2/2 + (9*t^2/100 - t/10)*(1-z^2) := by
  nlinarith [mul_nonneg (sq_nonneg (3*t/10-1)) (sub_nonneg.mpr hz), sq_nonneg z]

theorem chordMatrix (s u v : ℝ) :
    1-((1-s)*u+s*v)^2 - s*(1-s)*(v-u)^2 =
    (1-s)*(1-u^2)+s*(1-v^2) := by ring

theorem chordVelocity (s u v b : ℝ) (hs : 0 ≤ s) (ht : s ≤ 1)
    (hu : u^2 ≤ b) (hv : v^2 ≤ b) :
    s*(1-s)*(v-u)^2 ≤ b-((1-s)*u+s*v)^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr ht) (sub_nonneg.mpr hu),
    mul_nonneg hs (sub_nonneg.mpr hv)]

theorem capParameter (k l s : ℝ) :
    1+k^2+2*k*(-l+s)=(1-k)^2+2*k*(1-l+s) := by ring

theorem ringLength (l s : ℝ) (hl : 3/4 ≤ l) (hs : 0 ≤ s) (hu : s ≤ 1/2) :
    s ≤ s*(2*l-s) := by nlinarith

theorem capWeight (s q w : ℝ) (hs : 0 ≤ s) (hl : s ≤ q) (hw : q ≤ w^2) :
    s^2 ≤ w^2*q := by
  have hq := hs.trans hl
  nlinarith [mul_nonneg (sub_nonneg.mpr hw) hq]

theorem capSlope (w k b : ℝ) (hw : 0 ≤ w) (hu : w ≤ 1/12)
    (hk : 31/32 ≤ k) (hb : 0 < b) (hc : b ≤ 1/32) :
    0 < -5+k/(w+b) := by
  have hk1 : 5 < k/(w+b) := by
    rw [lt_div_iff₀ (by positivity : 0 < w+b)]
    linarith
  linarith

theorem hardy (a b : ℝ) (h : a^2 ≤ 2*a*b) : a^2 ≤ 4*b^2 := by
  nlinarith [sq_nonneg (a-2*b)]

theorem covariance (a b w : ℝ) (h : b^2*w^2 ≤ 2) :
    (a+b)^2*w^2 ≤ 2*a^2*w^2+4 := by nlinarith [sq_nonneg ((a-b)*w)]

theorem diskConstant (p : ℝ) (hp : p ≤ 10) :
    1/2 + 4*(6*p*32^2+8) ≤ 512^2 := by linarith

/- SWD14–17. Integrated square, weak-field cutoff, global coefficients. -/
theorem driftSquare (x d b h z : ℝ) :
    (x+d*h/2+b*z*h)^2-(x+d*h/2)^2 =
    b*z*(2*h*x+d*h^2)+b^2*z^2*h^2 := by ring

theorem integrationCancellation (square base mixed last force : ℝ)
    (hn : 0 ≤ square) (he : square=base+mixed+last)
    (hibp : mixed = -force-last) : force ≤ base := by linarith

theorem traceReduction (c : ℝ) : 4-1-1+c^2=2+c^2 := by ring

theorem driftLower (x y z w : ℝ) (hx : x ≤ w) (hy : y ≤ 6) :
    2/9-3*w ≤ -3*x-y/27+2/9*(2+z^2) := by nlinarith [sq_nonneg z]

theorem weakSupport (w : ℝ) (hw : w ≤ 1/21) : 5/63 ≤ 2/9-3*w := by linarith

theorem rootGap (x y : ℝ) (hx : 0 ≤ x)
    (hl : 5/63 ≤ x^2) (hu : y^2*12288 ≤ 25^2) :
    1/18 ≤ x-y := by
  have a : 20/71 ≤ x := by nlinarith
  have b : y ≤ 7/31 := by nlinarith
  linarith

theorem expCert :
    (20000:ℝ)*87178291200 <
      87178291200+10*87178291200+10^2*43589145600+10^3*14529715200+
      10^4*3632428800+10^5*726485760+10^6*121080960+10^7*17297280+
      10^8*2162160+10^9*240240+10^10*24024+10^11*2184+10^12*182+
      10^13*14+10^14 := by norm_num

theorem cutoffLower (t q : ℝ)
    (ht : 1-1/3+1/18-1/162 ≤ t) (hq : q ≤ 1/20000) :
    7/10 ≤ t-q := by linarith

theorem aggregateCoefficient (q x : ℝ) (hq : q ≤ 1/20000) (hx : 0 ≤ x)
    (hu : x^2 ≤ 2) :
    1+1/9+70/3*q*512*x ≤ 2 := by
  have h : x ≤ 10/7 := by nlinarith
  nlinarith [mul_nonneg (sub_nonneg.mpr hq) hx]

theorem weakBound (a b : ℝ) (ha : 0 ≤ a) (h : 7/10*a/18 ≤ 2*b) :
    a^2 ≤ (360/7)^2*b^2 := by nlinarith [sq_nonneg (a-(360/7)*b)]

theorem budget (weak strong d : ℝ) (hd : 0 ≤ d)
    (hw : weak ≤ (360/7)^2*d) (hs : strong ≤ 1260*d) :
    weak + strong ≤ 4096*d := by linarith

theorem smallBeta (v b d : ℝ) (hv : 0 ≤ v) (hb : b ≤ 12288) (hg : 3*v ≤ d) :
    b*v ≤ 4096*d := by nlinarith

theorem permutedCost (s : Finset ι) (p q : ι → ℝ)
    (h : ∑ i ∈ s, q i = ∑ i ∈ s, p i) :
    ∑ i ∈ s, (p i + q i) = 2*∑ i ∈ s, p i := by
  rw [sum_add_distrib, h]
  ring

/- SWD18–22. Resolvent order, correction, and palindrome. -/
theorem jointBound (r d p : ℝ) (hr : 0 ≤ r) (h : r + d^2 ≤ 2*p*d) :
    3*r + 18*d^2 ≤ 72*p^2 := by
  have hd := (dropBound r d p hr h).2
  nlinarith [sq_nonneg (d-2*p)]

theorem attach (e d q r : ℝ) (hd : 0 ≤ d)
    (h : 3*r + q ≤ 72*e) :
    r + q + 2*(d+r) ≤ 72*(d+e) := by linarith

theorem boundedForm (x y z : ℝ) (hx : 0 ≤ x) :
    (y-z)^2+x*z^2=x/(1+x)*y^2+(1+x)*(z-y/(1+x))^2 := by
  have hp : 0 < 1+x := by positivity
  field_simp
  ring

theorem resolventDual (x y z t : ℝ) (hx : 0 ≤ x) (ht : 0 ≤ t) :
    y^2/(1+t*x) - (2*y*z-z^2-t*x*z^2) = (y-(1+t*x)*z)^2/(1+t*x) := by
  have hp : 0 < 1+t*x := by positivity
  field_simp
  ring

theorem resolventCorrection (x s : ℝ) (hx : 0 ≤ x) (hs : 0 ≤ s) :
    1/(1+s*(x/(1+x))) = 1/(1+s)+s/(1+s)*(1/(1+(1+s)*x)) := by
  have h : 0 < 1+x := by positivity
  have k : 0 < 1+s := by positivity
  have p : 0 < 1+s*(x/(1+x)) := by positivity
  have q : 0 < 1+(1+s)*x := by positivity
  field_simp
  ring

theorem timeOrder (x s t : ℝ) (hx : 0 ≤ x) (hs : 0 ≤ s) (ht : s ≤ t) :
    1/(1+t*x) ≤ 1/(1+s*x) := by
  apply one_div_le_one_div_of_le (by positivity)
  nlinarith

theorem palindrome (mass inner norm err : ℝ)
    (h : 2*inner-2*err ≤ mass+norm) :
    2*inner-norm-2*err ≤ mass := by linarith

end Sweep233

#print axioms Sweep233.scalarStep
#print axioms Sweep233.cayleyProduct
#print axioms Sweep233.cayleyBetween
#print axioms Sweep233.stepSquare
#print axioms Sweep233.wordPrefix
#print axioms Sweep233.dropBound
#print axioms Sweep233.rowBound
#print axioms Sweep233.sweepMatrix
#print axioms Sweep233.sweepSharp
#print axioms Sweep233.fourReset
#print axioms Sweep233.radialQuotient
#print axioms Sweep233.radialCoefficient
#print axioms Sweep233.radialBound
#print axioms Sweep233.chordMatrix
#print axioms Sweep233.chordVelocity
#print axioms Sweep233.capParameter
#print axioms Sweep233.ringLength
#print axioms Sweep233.capWeight
#print axioms Sweep233.capSlope
#print axioms Sweep233.hardy
#print axioms Sweep233.covariance
#print axioms Sweep233.diskConstant
#print axioms Sweep233.driftSquare
#print axioms Sweep233.integrationCancellation
#print axioms Sweep233.traceReduction
#print axioms Sweep233.driftLower
#print axioms Sweep233.weakSupport
#print axioms Sweep233.rootGap
#print axioms Sweep233.expCert
#print axioms Sweep233.cutoffLower
#print axioms Sweep233.aggregateCoefficient
#print axioms Sweep233.weakBound
#print axioms Sweep233.budget
#print axioms Sweep233.smallBeta
#print axioms Sweep233.permutedCost
#print axioms Sweep233.jointBound
#print axioms Sweep233.attach
#print axioms Sweep233.boundedForm
#print axioms Sweep233.resolventDual
#print axioms Sweep233.resolventCorrection
#print axioms Sweep233.timeOrder
#print axioms Sweep233.palindrome
