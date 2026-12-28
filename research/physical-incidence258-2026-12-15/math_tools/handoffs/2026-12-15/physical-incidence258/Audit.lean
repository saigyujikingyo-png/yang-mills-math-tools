import Mathlib.Analysis.MeanInequalities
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
namespace Incidence258

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}




/- Two incidence levels and the positive two-class compression. -/
theorem rowSum (ha : (n-1)*a=d-1) :
    1+(n-1)*a^2+(n-1)*(2*a+(n-2)*a^2)=d^2 := by
  linear_combination ((n-1)*a+1+d)*ha

theorem levelGap :
    (1+(n-1)*a^2)-(2*a+(n-2)*a^2)=(1-a)^2 := by ring

theorem rowSquares (hg : x + (n-1)*y=z) :
    n*(x^2+(n-1)*y^2)=z^2+(n-1)*(x-y)^2 := by
  rw [← hg]; ring

theorem offLevel (hn : 2 ≤ n) :
    2*a ≤ 2*a+(n-2)*a^2 := by
  exact le_add_of_nonneg_right (mul_nonneg (by linarith) (sq_nonneg _))

theorem rareBound (hn : 2 ≤ n) (hu : 1+(n-1)*a^2=u) :
    (1-(n-1)*a^2) ≤ u := by
  nlinarith [mul_nonneg (show 0 ≤ n-1 by linarith) (sq_nonneg a)]

theorem uniqueRatio (hx : 0 < x) (hu : 1+x=u) : 1-2*x ≤ (1-x)/u := by
  rw [le_div_iff₀ (by linarith : 0<u)]
  rw [←hu]; nlinarith [sq_nonneg x]

theorem determinant :
    q*(n^2*d^4-2*n*d^4+q)-(n*d^4-q)^2=n^2*d^4*(q-d^4) := by ring

theorem massSum : q+2*(n*d^4-q)+(n^2*d^4-2*n*d^4+q)=n^2*d^4 := by ring

theorem firstMinor (hq : 0 < q) (h : q*s-r^2 > 0) : 0 < s := by
  by_contra! bad
  nlinarith [mul_nonpos_of_nonneg_of_nonpos hq.le bad,sq_nonneg r]

theorem certificate (hq : 0 < q) (h : q*s-r^2 > 0) :
    0 ≤ q*x^2+2*r*x*y+s*y^2 := by
  apply nonneg_of_mul_nonneg_right _ hq
  nlinarith only [sq_nonneg (q*x+r*y),mul_nonneg h.le (sq_nonneg y)]

theorem offMass (hq : 0 < q) (hn : 1<n) :
    0 < q^2+2*r^2/(n-1)+s^2/(n-1)^2 := by
  have ht : 0 < n-1 := by linarith
  positivity

theorem fractionDefect (hx : 0 < x) (hy : 0 ≤ y) :
    1-x/(x+y) ≤ y/x := by
  have hs : 0 < x+y := by linarith
  field_simp
  nlinarith [sq_nonneg y]

theorem rankTwo (hq : 0 < q) (hb : q ≤ b) (hs : 0 ≤ s) :
    s/b ≤ s/q := by
  exact div_le_div_of_nonneg_left hs hq hb

theorem ratioLevel (ha : (n-1)*a=d-1) :
    (n-1)*(1-a)=n-d := by
  linarith

theorem angle (hd : 0 < d) (hn : d<n) (ho : 1<n) :
    (n-1)*d/(n-d)*((n-d)/((n-1)*d))=1 := by
  have h : 0 < n-d := by linarith
  have k : 0 < n-1 := by linarith
  field_simp

theorem negativePower (ht : 0<t) (hu : t<u) :
    1-u/t<0 := by
  rw [sub_neg,one_lt_div ht]
  exact hu

/- Relabeling, products and normalized ring weights. -/
theorem orbitWeight (h : 0 < n) (hc : 0 < c) (hq : 0 < q) :
    (c^2*x/q) / ((c/n)*(c/n)) = n^2*x/q := by
  field_simp

theorem compressedTransfer :
    x*(a*x+b*y)+y*(b*x+c*y)=a*x^2+2*b*x*y+c*y^2 := by ring

theorem secondRoot (hx : x^2=401) :
    ((29+x)/2-15)*((29+x)/2-14)=10^2 := by
  nlinarith

theorem ringDensity (ht : 0<t) (hz : 0<z) (hp : 0<p) (hq : 0<q) :
    (t^2/z)/(t*(p*q))=t/(z*p*q) := by
  field_simp

theorem reverseMoment (ht : 0<t) (hz : 0<z) :
    (p*t*q)^2/(t^2/z)=z*p^2*q^2 := by
  field_simp

theorem cycleSize (hi : 0 < i) (hj : 0 < j) (hz : 0<z) :
    i*j*(a*b*c/(i*j*z))=a*b*c/z := by
  field_simp

theorem cycleVariance (h : 0≤a) (h' : 0≤b) :
    0 ≤ a*x^2+b*y^2 := by positivity

theorem symmetricPower (hp : p^2=p) (hq : q^2=q) :
    (p*q)^2=p*q := by rw [mul_pow,hp,hq]

theorem exchangeDeficit (hy : 0 < y) (hd : |x-y|≤d) :
    |x/y-1| ≤ d/y := by
  rw [← div_self (ne_of_gt hy), ← sub_div, abs_div, abs_of_pos hy]
  exact div_le_div_of_nonneg_right hd hy.le

theorem normBound (hy : d≤a*b) (h : 0 ≤ c) :
    d*c ≤ a*b*c := by exact mul_le_mul_of_nonneg_right hy h

/- The two-letter continuous generator, unmarked path and Pinsker. -/
theorem wallSplit :
    ((1+x/2)*(1+y/2)+(1-x/2)*(1-y/2))/2=1+x*y/4 := by ring

theorem rootFirst (ht : t=(x-1)/8) : 1/4+2*t=x/4 := by linarith

theorem rootSecond (ht : t=(x-1)/8) (hx : x^2=65) :
    2-t/4=x/4*t := by rw [ht]; nlinarith

theorem rootInterval (hx : x^2=65) (hp : 0<x) :
    0<(x-1)/8 ∧ (x-1)/8<1 := by
  have h : 8<x := by nlinarith
  have h' : x<9 := by nlinarith
  constructor <;> linarith

theorem rootGap (hx : x^2=65) (hp : 0<x) :
    3*(1+x/4)<10 := by
  have h : x<9 := by nlinarith
  linarith

theorem psiDet (ht : t=(x-1)/8) (hx : x^2=65) :
    (1-t^2)*x=1+t^2 := by
  rw [ht]
  linear_combination -(x-1)/64 * hx

theorem psiScale (hr : (1-t^2)*x=1+t^2) (hs : 2*z*(1+t^2)=1) :
    (z-z*t^2)*(2*x)=1 := by
  linear_combination 2*z * hr + hs

theorem psiSquare (hx : x^2=65) (hz : z*(2*x)=1) :
    260*z^2 = 1 := by
  have h : (z*(2*x))^2=(1:ℝ)^2 := by rw [hz]
  linear_combination h - 4*z^2*hx

theorem determinantProduct (a b c d p q r s : ℝ) :
    (a*p+b*r)*(c*q+d*s)-(a*q+b*s)*(c*p+d*r)=(a*d-b*c)*(p*s-q*r) := by ring

theorem determinantScale :
    (a*x*b)*(c*y*d)-(a*z*d)*(c*w*b)=a*b*c*d*(x*y-z*w) := by ring

theorem determinantShift (h : a+b+c+d=1) :
    a-(a+b)*(a+c)=a*d-b*c := by linear_combination -a*h

theorem binaryTV (h : a+b+c+d=1) :
    (|a-(a+b)*(a+c)|+|b-(a+b)*(b+d)|+
      |c-(c+d)*(a+c)|+|d-(c+d)*(b+d)|)/2=2*|a*d-b*c| := by
  have h₁ := determinantShift h
  have h₂ : b-(a+b)*(b+d)=-(a*d-b*c) := by linear_combination -b*h
  have h₃ : c-(c+d)*(a+c)=-(a*d-b*c) := by linear_combination -c*h
  have h₄ : d-(c+d)*(b+d)=a*d-b*c := by linear_combination -d*h
  rw [h₁,h₂,h₃,h₄,abs_neg]
  ring

theorem pinskerNumerical :
    (10:ℝ)^(-16:ℤ) < 8/(162*(260*243^2)^2) := by norm_num

theorem pinskerCharge (h : 1/162<p) (ht : (1:ℝ)/(260*243^2)<t) :
    (10:ℝ)^(-16:ℤ) < p*(2*(2*t)^2) := by
  have h₁ := pinskerNumerical
  have h₂ : 0<t := by linarith
  have h₄ := mul_lt_mul_of_pos_right h (show 0<(2*(2*t)^2) by positivity)
  have ht2 := mul_self_lt_mul_self (show 0 ≤ (1:ℝ)/(260*243^2) by positivity) ht
  refine lt_trans h₁ (lt_trans ?_ h₄)
  convert mul_lt_mul_of_pos_left ht2 (show (0:ℝ)<8/162 by positivity) using 1 <;> ring

#print axioms rowSum
#print axioms levelGap
#print axioms rowSquares
#print axioms offLevel
#print axioms rareBound
#print axioms uniqueRatio
#print axioms determinant
#print axioms massSum
#print axioms firstMinor
#print axioms certificate
#print axioms offMass
#print axioms fractionDefect
#print axioms rankTwo
#print axioms ratioLevel
#print axioms angle
#print axioms negativePower
#print axioms orbitWeight
#print axioms compressedTransfer
#print axioms secondRoot
#print axioms ringDensity
#print axioms reverseMoment
#print axioms cycleSize
#print axioms cycleVariance
#print axioms symmetricPower
#print axioms exchangeDeficit
#print axioms normBound
#print axioms wallSplit
#print axioms rootFirst
#print axioms rootSecond
#print axioms rootInterval
#print axioms rootGap
#print axioms psiDet
#print axioms psiScale
#print axioms psiSquare
#print axioms determinantProduct
#print axioms determinantScale
#print axioms determinantShift
#print axioms binaryTV
#print axioms pinskerNumerical
#print axioms pinskerCharge

end Incidence258
