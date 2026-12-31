import Mathlib.Analysis.SpecialFunctions.ExpDeriv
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

noncomputable section
namespace Charge298

open Real


/- Consistency lemmas for the explicitly displayed scalars. The assumptions
   of the probabilistic estimates are not promoted to Lean axioms. -/

theorem polyNorm (x : ℝ) :
    (1+x)*(1-x/2)^2 = 1-3*x^2/4+x^3/4 := by ring

theorem upperNorm {x : ℝ} (h : x ≤ 1) :
    (1+x)*(1-x/2)^2 ≤ 1 := by
  nlinarith [mul_nonneg (sq_nonneg x) (show 0 ≤ 3-x by linarith)]

theorem lowerNorm {x : ℝ} (l : 0 ≤ x) (h : x ≤ 1) :
    1/2 ≤ (1+x)*(1-x/2)^2 := by
  have k : 0 ≤ 2+2*x-x^2 := by nlinarith
  nlinarith [mul_nonneg (sub_nonneg.mpr h) k]

theorem pureVector (x : ℝ) :
    (1-x/2)^2*x = x-x^2+x^3/4 := by ring

theorem adjointTrace {x : ℝ} (l : 0 ≤ x) :
    (1+3*((1-x/3)/(1+x)))/4 = 1/(1+x) := by
  have h : 0 < 1+x := by linarith
  field_simp
  ring

theorem traceLoss {x : ℝ} (l : 0 ≤ x) :
    1-(1-x/3)/(1+x)=4*x/(3*(1+x)) := by
  have h : 0 < 1+x := by linarith
  field_simp
  ring

theorem traceRange {x : ℝ} (l : 0 ≤ x) (h : x ≤ 1) :
    1/3 ≤ (1-x/3)/(1+x) := by
  rw [le_div_iff₀ (by linarith : 0 < 1+x)]
  linarith

theorem adjointProjection {b : ℝ} (h : 0 < 1+3*b) :
    (1+3*b)/4*(1-(1-b)/(1+3*b)) = b := by
  field_simp
  ring

theorem adjointCoefficient {b : ℝ} (h : 0 < 1+3*b) :
    (1+3*b)/4*((1-b)/(1+3*b))*4 = 1-b := by
  field_simp

theorem tracefree (d : ℝ) : 3*d + 3*(-d) = 0 := by ring

theorem haarNorm (r : ℝ) : (16*r^2 - 4 - 4 + 4)/4 = 4*r^2-1 := by ring

theorem pairRemoval (a b t : ℝ) :
    ((3*a^2+3*b^2+2*a*b*t)-3*(a^2+b^2))/2 = a*b*t := by ring

theorem commutatorNorm (a b : ℝ) :
    (2/3)*(3*a/4)*(3*b/4) = (3/8)*a*b := by ring

theorem terminalNorm (a b t : ℝ) :
    (2/3)*(3*(a-b)/4)*t=t/2*(a-b) := by ring

theorem angleProject (a b : ℝ) :
    (a+b)^2 - (a-b)^2 = 4*a*b := by ring

theorem centeredStep (a b l : ℝ) :
    (a-l)*(b-l)=a*b-l*(a+b)+l^2 := by ring

theorem centeredPair (s t a b : ℝ) :
    (s+a)*(t+b)-s*t = s*b+t*a+a*b := by ring

theorem scaleTime (m q β d : ℝ) (h : 6*β*m*d=1) :
    m*d^2*q*β=q*d/6 := by
  linear_combination q*d/6*h

theorem scaleFirst (t j : ℝ) :
    t/6*(2*j/3) = t*j/9 := by ring

theorem scaleSecond (t j : ℝ) :
    t/12*(2*j/3)=t*j/18 := by ring

theorem scaleMean (t j : ℝ) :
    9*(t*j/18)=t*j/2 := by ring

theorem varianceScalar (p q l : ℝ) :
    p*(1-p)*l^2+q*(1-q)*l^2 =
      (p+q-p^2-q^2)*l^2 := by ring

theorem fourthCoeff (x y a : ℝ) :
    ((-x/3)*(-y/3))*a = x*y/9*a := by ring

theorem orderedTrace (x y a : ℝ) :
    (1/2)*(x*y/9)*a = x*y*a/18 := by ring

theorem dirInfo (u s : ℝ) : (u^2/2)*(9*s/9) = u^2*s/2 := by ring

theorem traceInfo (v s : ℝ) : (v*s/18)^2/2 = v^2*s^2/648 := by ring

theorem chiMoment (s : ℝ) :
    (9*3+9*8)*(s/9)^2=(11/9)*s^2 := by ring

theorem infoMoment (v s : ℝ) :
    (9*3+9*8)*(v*(s/9)/18)^2/2 = (11/9)*v^2*s^2/648 := by ring

theorem discardedInfo (v s : ℝ) :
    (11/9)*v^2*s^2/648 - v^2*s^2/648 = v^2*s^2/2916 := by ring

theorem radialRatio (a : ℝ) :
    1/3*(1/2)*a*a = a^2/6 := by ring

theorem radialCap {a u : ℝ} (h : a^2 ≤ 3*u) :
    a^2/6 ≤ u/2 := by linarith

theorem reconnect (a b : ℝ) : (a+b)-(a-b)=2*b := by ring

theorem reconnectMix (a b l : ℝ) : (a+b)*l-(a-b)*l=2*l*b := by ring

theorem normalizedTrace (z : ℝ) : 3*(z/3)^2=z^2/3 := by ring

theorem classPrice (u s : ℝ) :
    u^2/6*(3*(s/9)) = u^2*s/18 := by ring

theorem classRatio (u s : ℝ) :
    u^2*s/18=1/9*(u^2*s/2) := by ring

theorem classNoise (u s r : ℝ) :
    3*r*(u^2/3)*(s/9)=r*u^2*s/9 := by ring

theorem bitNoise (h s r : ℝ) :
    3*r*h^2*(s/9)=r*h^2*s/3 := by ring

theorem bitBound {h u : ℝ} (l : 0 ≤ h) (a : h ≤ u/2) :
    3*h^2 ≤ 3*u^2/4 := by nlinarith

theorem testRadius {c : ℝ} (hc : 0 < c) (n t : ℝ) :
    (n*(1+c)*t/c)*(c/(1+c))=n*t := by
  have ha : 0 < 1+c := by linarith
  field_simp

theorem thresh {c x n l : ℝ} (hc : 0 < c) :
    n*(1+c)*l/c < x ↔ n*l < x*c/(1+c) := by
  rw [div_lt_iff₀ hc,lt_div_iff₀ (by linarith : 0 < 1+c)]
  ring_nf

theorem noiseCost (m d b : ℝ) (h : 6*b*m*d=1) :
    36*b^2*m^2*d^2=1 := by
  linear_combination (6*b*m*d+1)*h

theorem batchDrift {m : ℝ} (d q : ℝ) (h : 0 < m) :
    m*(d^2+q*d^2/m)=m*d^2+(q*d)*d := by
  field_simp

theorem budgetScale {m b : ℝ} (h : 0 < m) (k : 0 < b) :
    m*(1/(6*b*m))=1/(6*b) := by
  field_simp

theorem orderedPenalty (x y : ℝ) :
    x*y ≤ (x^2+y^2)/2 := by nlinarith [sq_nonneg (x-y)]

theorem localKL {x : ℝ} (a : 0 < x) : log x ≤ x-1 := log_le_sub_one_of_pos a

theorem finiteVariance (p : ℝ) :
    p*(1-p) = 1/4-(p-1/2)^2 := by ring

theorem tailVariation {p q : ℝ} (a : 0 < q) :
    (p-q)^2/q = p*(p/q-1)-(p-q) := by
  field_simp

theorem tvScale {x y p : ℝ} (h : 0 ≤ p) :
    |p*x-p*y| = p*|x-y| := by
  rw [←mul_sub,abs_mul,abs_of_nonneg h]

#print axioms polyNorm
#print axioms upperNorm
#print axioms lowerNorm
#print axioms pureVector
#print axioms adjointTrace
#print axioms traceLoss
#print axioms traceRange
#print axioms adjointProjection
#print axioms adjointCoefficient
#print axioms tracefree
#print axioms haarNorm
#print axioms pairRemoval
#print axioms commutatorNorm
#print axioms terminalNorm
#print axioms angleProject
#print axioms centeredStep
#print axioms centeredPair
#print axioms scaleTime
#print axioms scaleFirst
#print axioms scaleSecond
#print axioms scaleMean
#print axioms varianceScalar
#print axioms fourthCoeff
#print axioms orderedTrace
#print axioms dirInfo
#print axioms traceInfo
#print axioms chiMoment
#print axioms infoMoment
#print axioms discardedInfo
#print axioms radialRatio
#print axioms radialCap
#print axioms reconnect
#print axioms reconnectMix
#print axioms normalizedTrace
#print axioms classPrice
#print axioms classRatio
#print axioms classNoise
#print axioms bitNoise
#print axioms bitBound
#print axioms testRadius
#print axioms thresh
#print axioms noiseCost
#print axioms batchDrift
#print axioms budgetScale
#print axioms orderedPenalty
#print axioms localKL
#print axioms finiteVariance
#print axioms tailVariation
#print axioms tvScale

end Charge298
