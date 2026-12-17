import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar steps only. No assertion of the analytic hypotheses. -/
noncomputable section
namespace Shift174

theorem spread (n p u : ℝ) (h : p = n*u) : n*(n*u^2) = p^2 := by
  rw [h]; ring

theorem calibrate (v z a : ℝ) (h : a*v + a*z = v) :
    a*(v+z) - v = 0 := by linarith

theorem implicit (v z a u : ℝ) (h : a*z = (1-u)*v) :
    (u*v+a*z) = v := by linarith

theorem tangent (b ψ L B R O : ℝ) :
    b*L+(1-ψ)*b*R-b*B =
      b*(L-ψ*B)+(ψ-1)*b*(B-O)-(ψ-1)*b*(R-O) := by ring

theorem paired (a b x y : ℝ) :
    (a-b)*(x-y) = 2*(a*x+b*y)-(a+b)*(x+y) := by ring

theorem routed (a d b x o : ℝ) :
    d*(b-x)+(x-o)*d+(a-d)*(b-o)=a*(b-o) := by ring

theorem companions (n : ℝ) (h : 2 ≤ n) :
    n ≤ 2*(n-1) := by linarith

theorem orderedPairs (n : ℝ) (h : 2 ≤ n) :
    n*(n-1) ≤ 2*(n-1)^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ n-1 by linarith)]

theorem lift (A a d r B D R : ℝ) :
    (A-a*B)+(a-d-r)*B+r*(B-R)-(D-d*B) = A-D-r*R := by ring

theorem lineCost (s t n : ℝ) (h : t^2 ≤ n/4) :
    (s+t)^2 ≤ 2*s^2+n/2 := by nlinarith [sq_nonneg (s-t)]

theorem dualScale (k a t i : ℝ) (h : t*a = i) :
    t*i-k*t^2*a = (1-k)*t*i := by
  rw [← h]; ring

theorem ratio (x e : ℝ) : (x+e)^2 ≤ 2*x^2+2*e^2 := by
  nlinarith [sq_nonneg (x-e)]

theorem cauchyPair (a b c d : ℝ) :
    (a*c+b*d)^2 ≤ (a^2+b^2)*(c^2+d^2) := by
  nlinarith [sq_nonneg (a*d-b*c)]

theorem partition (a b c d : ℝ) :
    (a^2+b^2)*(c^2+d^2)-(a*c+b*d)^2=(a*d-b*c)^2 := by ring

theorem capacity (G C R m : ℝ) (h : C*R ≤ m) (g : 0 ≤ G) :
    G*C*R ≤ G*m := by nlinarith [mul_le_mul_of_nonneg_left h g]

theorem tailQuarter (r a s : ℝ) (hr : 0 ≤ r) (ha : 0 ≤ a)
    (h : r ≤ 4*a) (h' : a^2 ≤ s) :
    r^2 ≤ 16*s := by nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ 4*a+r by linarith)]

theorem centered (x a b : ℝ) :
    (a-b)/2 + b + x = (a+b)/2+x := by ring

theorem mgfPair (x a b r : ℝ) (h : 2*x=a-b) :
    a-x-r=(a+b)/2-r ∧ b+x-r=(a+b)/2-r := by constructor <;> linarith

theorem blockFlux (a b c d : ℝ) :
    (a-b)+(b-c)+(c-d)=a-d := by ring

theorem quarter (y : ℝ) : y/4+y/4+y/4+y/4=y := by ring

theorem routing (a d p : ℝ) :
    a - ((1-p)*a+p*(a-d))=p*d := by ring

theorem residue (a e k : ℝ) (h : k*e=1) :
    e*(k*a)=a := by linear_combination a*h

theorem unionSum (x y z : ℝ) :
    (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y),sq_nonneg (x-z),sq_nonneg (y-z)]

theorem netStep (x y z : ℝ) (h : x ≤ y+z) (h' : 2*z ≤ x) :
    x ≤ 2*y := by linarith

theorem absorb (g a b : ℝ) (h : 2*g^2 ≤ a+g*b) :
    3*g^2 ≤ 2*a + b^2 := by nlinarith [sq_nonneg (g-b)]

theorem compareFreq (x r : ℝ) (h : 1 ≤ x*r) :
    x*r+1 ≤ 2*x*r := by linarith

theorem scaleBalance (v r d : ℝ) (h : r^6*d=v) :
    (r^2*d)^3=v*d^2 := by rw [← h]; ring

theorem logSplit (x y : ℝ) : x*y ≤ x^2+y^2/4 := by
  nlinarith [sq_nonneg (x-y/2)]

end Shift174
#print axioms Shift174.spread
#print axioms Shift174.calibrate
#print axioms Shift174.implicit
#print axioms Shift174.tangent
#print axioms Shift174.paired
#print axioms Shift174.routed
#print axioms Shift174.companions
#print axioms Shift174.orderedPairs
#print axioms Shift174.lift
#print axioms Shift174.lineCost
#print axioms Shift174.dualScale
#print axioms Shift174.ratio
#print axioms Shift174.cauchyPair
#print axioms Shift174.partition
#print axioms Shift174.capacity
#print axioms Shift174.tailQuarter
#print axioms Shift174.centered
#print axioms Shift174.mgfPair
#print axioms Shift174.blockFlux
#print axioms Shift174.quarter
#print axioms Shift174.routing
#print axioms Shift174.residue
#print axioms Shift174.unionSum
#print axioms Shift174.netStep
#print axioms Shift174.absorb
#print axioms Shift174.compareFreq
#print axioms Shift174.scaleBalance
#print axioms Shift174.logSplit
