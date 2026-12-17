import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- NR1–96: finite scalar consequences only. Hypotheses on kernels,
probability measures and limiting estimates are intentionally explicit. -/
noncomputable section
namespace Normal174
open Finset

/-- Pair two real coordinates of the replica-difference plane. -/
theorem skewPair (x y u v a : ℝ) :
    (-a*y)*u + (a*x)*v + x*(-a*v) + y*(a*u) = 0 := by ring

/-- Common skew motion cancels before the quadratic estimate in NR12. -/
theorem skewVariation (x y u v a ex ey eu ev : ℝ) :
    (-a*y+ex)*u + (a*x+ey)*v + x*(-a*v+eu) + y*(a*u+ev)
      = ex*u + ey*v + x*eu + y*ev := by ring

/-- In NR11 the loss h cancels the factor mu. -/
theorem secondVariation (h μ w n z : ℝ) (hh : μ*h=1) :
    (w*n)*(w*z) + (μ*n)*(h*w^2*z) = 2*w^2*n*z := by
  calc
    _ = (1+μ*h)*w^2*n*z := by ring
    _ = _ := by rw [hh]; ring

/-- NR14 in a scalar pairing where r is the adjoint of the reference rotation. -/
theorem dualRemainder (r R e k x d : ℝ) (hr : r*R=1) :
    r*(1-e*k*r)*(R*d+e*x)-d = r*e*(x-k*d)-r*e*k*r*e*x := by
  calc
    _ = (r*R)*(d-r*e*k*d)+r*e*x-r*e*k*r*e*x-d := by ring
    _ = _ := by rw [hr]; ring

theorem transverseJet (e k x d : ℝ) (h : k*d=x) : e*(x-k*d)=0 := by rw [h]; ring

/-- The integer witness of NR16 has nonzero uncorrected first variation. -/
theorem bareWitness (a b : ℝ) :
    (-1/2 : ℝ)*((-1+a)-(1-a)-2*a)=1 ∧
    (-1/2 : ℝ)*(b-(-b)-2*b)=0 ∧
    ((48:ℚ)-7+(48-7)+2*7)/96=1 := by
  constructor
  · ring
  constructor
  · ring
  · norm_num

theorem dualWitness (m a b : ℝ) :
    (-1/2 : ℝ)*m*(a*((-1+a)-(1-a)-2*a)+b*(b-(-b)-2*b))=m*a := by ring

/-- Nonzero coefficient from the actual width-two fixed wall. -/
theorem wallWitness : (1:ℚ)-2*7/48=17/24 ∧ (17:ℚ)/24≠0 := by norm_num

/-- Component form of the exact SU(2) curvature square. -/
theorem realPart (x v : ℝ) (h : x^2+v=1) (hx : 0<1+x) :
    (2/(1+x))*v/2=1-x := by
  field_simp
  nlinarith

/-- NR22 with the scalar projection identity as hypothesis. -/
theorem energySplit (a b q c d h g : ℝ) (hp : a*q=h*g) :
    ((a+b+q)^2-(c+d)^2)/2 =
    (a^2-c^2)/2 + (a*b-c*d) + h*g + ((b+q)^2-d^2)/2 := by
  rw [← hp]
  ring

/-- Finite version of the weighted pairing in NR23–26. -/
theorem weighted {ι : Type*} (s : Finset ι) (f g w : ι → ℝ)
    (hw : ∀ i ∈ s, 0 < w i) :
    (∑ i ∈ s, f i*g i)^2 ≤
       (∑ i ∈ s, w i*(f i)^2) * ∑ i ∈ s, (g i)^2 / w i := by
  apply sum_sq_le_sum_mul_sum_of_sq_le_mul s
  · exact fun i hi => mul_nonneg (hw i hi).le (sq_nonneg _)
  · exact fun i hi => div_nonneg (sq_nonneg _) (hw i hi).le
  · intro i hi
    have hp := hw i hi
    apply le_of_eq
    field_simp

theorem implicitJac (a u z k s : ℝ) (hu : 1+k*u≠0) (ha : a≠0) :
    (a+k*s*z)/(1+k*u)=a*((1+k*s*z/a)/(1+k*u)) := by field_simp

/-- The fixed point estimate in NR21 and NR29 only needs a contraction bound. -/
theorem contraction (u c : ℝ) (h : u≤c+u/4) : u≤4*c/3 := by linarith

/-- NR35 and NR40. Exponents of beta are rational numbers. -/
theorem trialGains :
    (12 : ℚ)-32 ≤ -18 ∧
    (4:ℚ)*(554/1000)+670/1000-3 = -114/1000 ∧
    (2:ℚ)+3*(554/1000)-3-670/1000 = -8/1000 ∧
    (1:ℚ)+2*(54/1000)-2*(554/1000) = 0 ∧
    (2:ℚ)*54/1000-3*(72/1000)/2 = 0 := by norm_num

theorem entropyContradiction (q c n : ℝ) (h : 2*c*n<q) (hc : 0≤c*n)
    (hu : q≤c*n) : False := by linarith

/-- The probability split never divides by the probability of rejection. -/
theorem normalizedSplit (q r : ℝ) (hq : q≤1) (hr : r=1) :
    0≤1-q ∧ q+(1-q)*r=1 := by constructor <;> nlinarith

theorem wallPointGains :
    (1050:ℚ)-2*473-2*360 = -616 ∧
    -(2:ℚ)*473-360 ≤ -1050 ∧
    (4:ℚ)*360-2*473-2000 ≤ -1050 ∧
    (2:ℚ)*473-2000 ≤ -1050 := by norm_num

/-- Scalar parts of NR70, NR71 and NR75. -/
theorem relativeDifference (x y a b : ℝ) (h : (1+x)*a=b*(1+y)) :
    y-x=(1+x)*(a-1)-(b-1)*(1+y) := by linarith

theorem relativeProjection (u v e p b : ℝ)
    (h : v-u+e=b+p*(v-u+e)) :
    u=(1-p)*v+p*u-b+(1-p)*e := by linarith

theorem harmonicPrice (a b r : ℝ) (ha : 0<a) (hr : 0<r) :
    (r*a)*(b/r)+(r*a)^2*b/r/(r*a)=2*b*a := by field_simp; ring

/-- Good and discarded input sets must be paired separately before taking powers. -/
theorem separateSets (x y p q t : ℝ) (ht : 0≤t)
    (h₁ : x^2≤t^2) (h₂ : y^2≤t^2)
    (hp : p≤x) (hq : q≤y) : p+q≤2*t := by
  have a : x≤t := by nlinarith
  have b : y≤t := by nlinarith
  linarith

theorem lowGains :
    (4:ℚ)*473-2000 = -108 ∧ (2:ℚ)*(72-127) ≤ -108 ∧
    (2:ℚ)*(127-182) ≤ -108 ∧ (2:ℚ)*182-473 ≤ -108 ∧
    (473:ℚ)-500-54/2 = -54 ∧ (360:ℚ)-473 ≤ -108 := by norm_num

theorem wallBalance :
    (473:ℚ)-2*464-54 = -509 ∧ (473:ℚ)-464-527 = -518 ∧
    (2:ℚ)*182-464-500 = -600 ∧ (473:ℚ)-1000 = -527 ∧
    (464:ℚ)-473-500 = -509 ∧ (464:ℚ)-1050 < -509 ∧
    (473:ℚ)-2*464-27 = -482 ∧ (509:ℚ)/1000>1/2 := by norm_num

/-- Scalar mode of the normal tent, assuming its two elementary width bounds. -/
theorem tentMode (w q m : ℝ) (hq : 0≤q) (hm : 0≤m)
    (h₁ : 1/w≤2*q) (h₂ : q*w≤4) :
    (1/w+q^2*w)*m ≤ 6*q*m := by
  apply mul_le_mul_of_nonneg_right _ hm
  nlinarith [mul_le_mul_of_nonneg_left h₂ hq]

/-- Arithmetic from the same-box quartic and quadratic Hölder weights in NR77. -/
theorem pairedExponent (r s : ℚ) :
    r-2*(5/8)+(2*r-1-2*s)*(1/4)-4*r*(1/8)=r-3/2-s/2 := by ring

/-- In the old two-term cost, complete the square exactly. -/
theorem oldBalance (d s : ℝ) (hd : 0<d) (hs : 0<s) :
    1/d+d/s^2-2/s=(d-s)^2/(d*s^2) := by field_simp; ring

/-- If beta exponents are r,d and the quadratic gain is g, wall vs quadratic. -/
theorem knifeBound (r d g e : ℝ)
    (hw : d-r-1/2≤ -e) (hg : r-2*d-g≤ -e) :
    3*e≤r+1+g := by linarith

/-- Optimum with the specified good-input gain, keeping both quadratic prices. -/
theorem budgetOptimal (r d g e : ℝ)
    (hw : d-r-1/2≤ -e) (hg : r-2*d-g≤ -e)
    (hb : 3*r-2*d-1≤ -e) : 6*e≤3+g := by linarith

/-- Toy map preserving p+x²/2 after compensation. -/
theorem compensation (p x a : ℝ) :
    p-(a*p*(x+a*p)-(a*p)^2/2)+(x+a*p)^2/2=p+x^2/2 ∧
    (1-a*x-a^2*p)+a^2*p=1-(a*(x+a*p)-a^2*p) := by
  constructor <;> ring

theorem mismatch (loss mass rem : ℝ) (hm : mass≤1/4) (hr : rem≤1)
    (h : 2*(1-mass-loss)≤rem) : 1/4≤loss := by linarith

end Normal174


#print axioms Normal174.skewPair
#print axioms Normal174.skewVariation
#print axioms Normal174.secondVariation
#print axioms Normal174.dualRemainder
#print axioms Normal174.transverseJet
#print axioms Normal174.bareWitness
#print axioms Normal174.dualWitness
#print axioms Normal174.wallWitness
#print axioms Normal174.realPart
#print axioms Normal174.energySplit
#print axioms Normal174.weighted
#print axioms Normal174.implicitJac
#print axioms Normal174.contraction
#print axioms Normal174.trialGains
#print axioms Normal174.entropyContradiction
#print axioms Normal174.normalizedSplit
#print axioms Normal174.wallPointGains
#print axioms Normal174.relativeDifference
#print axioms Normal174.relativeProjection
#print axioms Normal174.harmonicPrice
#print axioms Normal174.separateSets
#print axioms Normal174.lowGains
#print axioms Normal174.wallBalance
#print axioms Normal174.tentMode
#print axioms Normal174.pairedExponent
#print axioms Normal174.budgetOptimal
#print axioms Normal174.oldBalance
#print axioms Normal174.knifeBound
#print axioms Normal174.compensation
#print axioms Normal174.mismatch
