import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Finite scalar audits for PC1–81. No physical hypotheses are axioms. -/
noncomputable section
namespace Count175

theorem runDiff (x y : ℝ) : x^2*y-2*x*y+y = (x-1)^2*y := by ring

theorem ridge (u v w : ℝ) : u*v + u*w = u*(v+w) := by ring

theorem pairCS (a b c d : ℝ) :
    (a*c+b*d)^2 ≤ (a^2+b^2)*(c^2+d^2) := by
  nlinarith [sq_nonneg (a*d-b*c)]

theorem triangle (a b : ℝ) : (a+b)^2 ≤ 2*a^2+2*b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem spread (a b u : ℝ) :
    (a+u)^2-2*(a+u)*b+b^2=(a-b)^2+2*(a-b)*u+u^2 := by ring

theorem margin (c x θ h : ℝ) (hx : x ≤ c) (hc : 1 ≤ c)
    (hh : θ ≤ 1) (h1 : 0 ≤ h) (h2 : h ≤ 1) :
    (x-1)*h ≤ c-θ := by
  nlinarith [mul_le_mul_of_nonneg_right hx h1,
    mul_nonneg (sub_nonneg.mpr hc) (sub_nonneg.mpr h2)]

theorem growth (z : ℝ) (h : 0 ≤ z) :
    1+3*(z-1) ≤ z^3 := by
  nlinarith [mul_nonneg (show 0 ≤ z+2 by linarith) (sq_nonneg (z-1))]

theorem quadraticRamp (x z t T : ℝ) :
  (x+t*z)*(x+(T-t)*z)-x*(x+T*z)=t*(T-t)*z^2 := by ring

theorem gridGap (t u s : ℝ) :
  (t-s)*(1-s-t)-(u-s)*(1-s-u)=(t-u)*(1-t-u) := by ring

theorem centeredRun (x u v t : ℝ) :
  (x+u*t)*(x+v*t)-x^2-x*(u+v)*t=u*v*t^2 := by ring

theorem weightDistance (a b : ℝ) (hb : 0 ≤ b) (h : b ≤ a) :
    (a-b)^2 ≤ a^2-b^2 := by nlinarith

theorem squareTail (a : ℝ) (ha : 0 ≤ a) :
    (a-1)^2 ≤ (a^2-1)^2 := by
  nlinarith [mul_nonneg (sq_nonneg (a-1)) (show 0 ≤ a^2+2*a by nlinarith)]

theorem spectralCount (a : ℝ) : 2*a-a^2=1-(a-1)^2 := by ring

theorem truncation (d w : ℝ) (hw : 0 ≤ w) (h : w ≤ d) :
    w^2 ≤ d*w := by nlinarith

theorem rankLoss (x h r : ℝ) (hx : x ≤ 2*r*h) (hh : 0 ≤ h) :
    h*x ≤ 2*r*h^2 := by nlinarith [mul_le_mul_of_nonneg_left hx hh]

theorem recoverScalar (d a e : ℝ) :
    d^2 - a^2 - 2*a*(d-a) + e = (d-a)^2 + e := by ring

theorem reshape (n q h : ℝ) (hn : n=q*h) :
    (n-h)+h-1+1=q*h := by linarith

theorem blockValue (a b c q n : ℝ) :
    a+(q-1)*b-q*c+n*c=a+(q-1)*b+(n-q)*c := by ring

theorem packing (a b c : ℝ) (h : a+b ≤ c) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    4*a*b ≤ c^2 := by nlinarith [sq_nonneg (a-b)]

theorem coldRows (a r x : ℝ) (h : r*x ≤ a) (hx : 0 ≤ x) :
    r*x^2 ≤ a*x := by nlinarith [mul_le_mul_of_nonneg_right h hx]

theorem splitWeight (a b u v : ℝ) :
    (a-b)^2*(u+v)^2-4*(a-b)^2*u*v=(a-b)^2*(u-v)^2 := by ring

theorem excess (c t : ℝ) (h : 0 ≤ t) (ht : t ≤ c) :
    t^2 ≤ c*t := by nlinarith

theorem outside (a b w x : ℝ) (h : b*w ≤ x) (ha : 0 ≤ a) :
    a*(b*w) ≤ a*x := mul_le_mul_of_nonneg_left h ha

theorem wallLoss (q r a z : ℝ) (h : a^2 ≤ z)
    (hq : 0 ≤ q) (hr : r ≤ q*a^2+a) :
    r ≤ q*z+a := by nlinarith [mul_le_mul_of_nonneg_left h hq]

theorem armTime (u v t : ℝ) :
    u+(v-u)*t = (1-t)*u+t*v := by ring

theorem trPair (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by nlinarith [sq_nonneg (a-b)]

theorem candidateCount (a b x y : ℝ) (h : a*b ≤ x*y) (ha : 1 ≤ a) (hb : 0 ≤ b) :
    b ≤ x*y := by nlinarith

theorem gate (p q d : ℝ) (hp : 0 ≤ p) (h : p ≤ d)
    (hq : q^2=p) : p^2 ≤ q^2*d := by nlinarith [mul_le_mul_of_nonneg_left h hp]

theorem twoWalls (e r : ℝ) (hh : 1 ≤ 4*(e+r)) :
    1/4-e ≤ r := by linarith

theorem pairing (m r u : ℝ) (h : m/4 ≤ u) (h' : u ≤ 2*r) : m/8 ≤ r := by
  linarith

theorem pairRadius (x y d : ℝ) (h : x < d/2) (k : y < d/2) :
    x+y < d := by linarith

theorem pairParity (a b : ℝ) :
    (a-b)^2+(a+b)^2=2*(a^2+b^2) := by ring

end Count175
#print axioms Count175.runDiff
#print axioms Count175.ridge
#print axioms Count175.pairCS
#print axioms Count175.triangle
#print axioms Count175.spread
#print axioms Count175.margin
#print axioms Count175.growth
#print axioms Count175.quadraticRamp
#print axioms Count175.gridGap
#print axioms Count175.centeredRun
#print axioms Count175.weightDistance
#print axioms Count175.squareTail
#print axioms Count175.spectralCount
#print axioms Count175.truncation
#print axioms Count175.rankLoss
#print axioms Count175.recoverScalar
#print axioms Count175.reshape
#print axioms Count175.blockValue
#print axioms Count175.packing
#print axioms Count175.coldRows
#print axioms Count175.splitWeight
#print axioms Count175.excess
#print axioms Count175.outside
#print axioms Count175.wallLoss
#print axioms Count175.armTime
#print axioms Count175.trPair
#print axioms Count175.candidateCount
#print axioms Count175.gate
#print axioms Count175.twoWalls
#print axioms Count175.pairing
#print axioms Count175.pairRadius
#print axioms Count175.pairParity
