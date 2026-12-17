import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Column184


theorem rootCost (a b c : ℝ) :
    (a-b)^2 + a*b*(2-2*c) = a^2 + b^2 - 2*a*b*c := by ring

theorem productSquare (a b : ℝ) : (a+b)^2 ≤ 2*a^2+2*b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem thresholdWeight (p q : ℝ) (h : 3/4 ≤ p) (g : 1/2 ≤ q) :
    (1:ℝ)/4 ≤ p*q := by nlinarith

theorem tiltMixture (p x : ℝ) : (1-p)+p*x=1+p*(x-1) := by ring

theorem tinyTilt (z t e : ℝ) (ht : t=z/16)
    (he : e ≤ t*z/16) : 2*t^2 + 2*e ≤ t*z/4 := by
  subst t
  linarith

theorem contractCost (t z p c : ℝ) (ht : 0 ≤ t) (h : p+z ≤ 1)
    (hc : 2*c ≤ t*z/4) : t*(p-1)+t*z/4+2*c ≤ -(t*z/2) := by
  nlinarith

theorem tiltAccumulation (t z p c : ℝ) (hc : 2*c ≤ t*z/4) :
    t*(p-1)+t*z/4+2*c ≤ t*(p-1+z/2) := by linarith

theorem chernoffExponent (n t p z : ℝ) :
    2*n*t*(1-p-z)+2*n*t*(p-1+z/2) = -(n*t*z) := by ring

theorem exponentSlack (t : ℝ) (h : t ≤ 1/16) :
    -(1:ℝ)/2+2*t ≤ -3/8 := by linarith

theorem telescope (d a b q : ℝ) (hq : q < 1) (hb : b ≤ q*a+d) :
    (1-q)*b-d ≤ q*((1-q)*a-d) := by
  nlinarith only [mul_le_mul_of_nonneg_left hb (sub_nonneg.mpr hq.le)]

theorem lostEndpoint (a b c : ℝ) (ha : 0 ≤ a) (hb : b < a/2)
    (hc : c ≤ b) : a^2 ≤ 4*(a-c)^2 := by nlinarith

theorem twoCosts (x y u v : ℝ) (hu : 0 ≤ u) (hy : 0 ≤ y)
    (hx : x ≤ 2*u) (hv : y ≤ 2*v) : x*y ≤ 4*u*v := by nlinarith

theorem cellMargin (a b p q d : ℝ)
    (h : d < p-q) (ha : p-a ≤ d/8) (hb : b-q ≤ d/8) :
    3*d/4 < a-b := by linarith

theorem positiveVote (a b c d : ℝ) (hd : 0 < d)
    (h : 3*d/4 < a-b) (hf : a-c ≤ d/4) : (a+b)/2 < c := by linarith

theorem negativeVote (a b c d : ℝ) (hd : 0 < d)
    (h : 3*d/4 < a-b) (hf : c-b ≤ d/4) : c < (a+b)/2 := by linarith

theorem manyVotes (x h : ℝ) (hp : 3 ≤ x*(h+1)/2) :
    1-x*((h+1)/2) ≤ -2 := by linarith

theorem capMismatch (a b c d : ℝ) (h : a ≤ b+c) (hb : b ≤ d) (hc : c ≤ d) :
    a ≤ 2*d := by linarith

theorem twoCrosses (p q x y : ℝ) (hx : 0 ≤ x)
    (hp : p ≤ x) (hq : q ≤ y) (hq0 : 0 ≤ q) : p*q ≤ x*y := by nlinarith

theorem ratioScale (u v w : ℝ) :
    (u-w/4)+(v-w/4)-(u+v-w)=w/2 := by ring

theorem ratioSingle (u w : ℝ) :
    ((u-w/4)-(u-w))/2=3*w/8 := by ring

theorem pairDegree (m n q : ℝ) :
    (2*m+n+q)+(4*m-n-q)=6*m := by ring

theorem oneDegree (m n : ℝ) :
    (m+n)+(2*m-n)=3*m := by ring

theorem compareBlind (a b c d : ℝ) (h : a ≤ b+c) (h' : b ≤ d) :
    a ≤ c+d := by linarith

theorem posteriorWeight (q p t r : ℝ) (hq : 0 ≤ q) (hr : t*r ≤ p) :
    t*(q*r) ≤ q*p := by nlinarith

theorem pairMixture (p q r : ℝ) (h : p^2 ≤ r) (h' : q = 1-p^2) :
    1 ≤ q+r := by linarith

theorem charge (p q : ℝ) :
    1-p^2+q^2 = 1+(q-p)*(q+p) := by ring

theorem clippedHigh (a b s v : ℝ) (h : s < a+b) (g : 3*v ≤ s)
    (hv : 0 ≤ v) : v < a ∨ v < b := by
  rcases lt_or_ge v a with h'|h'
  · exact Or.inl h'
  · right
    linarith

theorem clippedLow (a b s v l : ℝ) (h : a+b ≤ s) (g : s ≤ l-v)
    (ha : 0 ≤ a) (hb : 0 ≤ b) : a ≤ l-v ∧ b ≤ l-v := by constructor <;> linarith

theorem lowEndpoint (v u w s : ℝ) (g : s ≤ u) (e : u ≤ w-v) :
    s ≤ w-v := by linarith

theorem shiftPayment (v u w s : ℝ) (e : u ≤ s+3*v) :
    w-s-7*v ≤ w-u*2+s-v := by linarith

theorem highPayment (v u w s : ℝ) (e : s ≤ u+v) :
    w+s-2*v ≤ w+u-v := by linarith

theorem comparisonGap (m s a b : ℝ) (h : a+b < 6*m) (g : a=2*m+s) :
    b < 4*m-s := by linarith

theorem comparisonGapSingle (m s a b : ℝ) (h : a+b < 3*m) (g : a=m+s) :
    b < 2*m-s := by linarith

theorem conditionalCost (x y : ℝ) (h : x-y ≤ 1/3) : 2/3 ≤ 1+y-x := by linarith

theorem sectionMixture (u v w : ℝ) :
    (u-v)^2+2*(u-v)*(v-w)+(v-w)^2=(u-w)^2 := by ring

theorem estimatedRow (p q r e : ℝ) (h : p ≤ q+e)
    (h' : q ≤ r+e) : p ≤ r+2*e := by linarith

theorem jointTransfer (p q a b d k : ℝ) (hk : 0 ≤ k)
    (h : p ≤ a+d) (g : b ≤ q+d) : p-k*q ≤ a-k*b+(1+k)*d := by nlinarith

theorem codeMass (x D n m : ℝ) (hd : 0 < D)
    (h : x*D ≤ n) (g : n ≤ m*D) : 4*x ≤ 4*m := by nlinarith

theorem countedThreshold (x y a b K : ℝ) (h : a < x*K) (h' : b < y*K) : a+b < (x+y)*K := by nlinarith

theorem fourAverage (x y z u : ℝ) (hy : 0 ≤ y) (hz : 0 ≤ z) (hu : 0 ≤ u) :
    x ≤ 4*((x+y+z+u)/4) := by linarith

theorem lostCentre (x y z a b : ℝ) (h : x ≤ a*y) (ha : 0 ≤ a)
    (h' : y ≤ z+b) : x ≤ a*z+a*b := by nlinarith

theorem maxExtra (x p : ℝ) (hp : x ≤ 1) :
    0 ≤ (1-x)*p^2 := mul_nonneg (sub_nonneg.mpr hp) (sq_nonneg _)

theorem triangleCharge (x p q a : ℝ) (h : x ≤ p+q) (hp : p ≤ a) (hq : q ≤ a) :
    x ≤ 2*a := by linarith

theorem bridgeThreshold (x y z : ℝ) (h : x+y ≤ z) : x ≤ z-y := by linarith

theorem simpleCauchy (x y z : ℝ) (h : y ≤ x^2) (g : x^2 ≤ z) :
    y ≤ z := le_trans h g

theorem centreProduct (p q t v : ℝ) (h : p ≤ 4*t) (g : q ≤ 4*v)
    (ha : 0 ≤ t) (hb : 0 ≤ q) : p*q ≤ 16*t*v := by nlinarith

#print axioms rootCost
#print axioms productSquare
#print axioms thresholdWeight
#print axioms tiltMixture
#print axioms tinyTilt
#print axioms contractCost
#print axioms tiltAccumulation
#print axioms chernoffExponent
#print axioms exponentSlack
#print axioms telescope
#print axioms lostEndpoint
#print axioms twoCosts
#print axioms cellMargin
#print axioms positiveVote
#print axioms negativeVote
#print axioms manyVotes
#print axioms capMismatch
#print axioms twoCrosses
#print axioms ratioScale
#print axioms ratioSingle
#print axioms pairDegree
#print axioms oneDegree
#print axioms compareBlind
#print axioms posteriorWeight
#print axioms pairMixture
#print axioms charge
#print axioms clippedHigh
#print axioms clippedLow
#print axioms lowEndpoint
#print axioms shiftPayment
#print axioms highPayment
#print axioms comparisonGap
#print axioms comparisonGapSingle
#print axioms conditionalCost
#print axioms sectionMixture
#print axioms estimatedRow
#print axioms jointTransfer
#print axioms codeMass
#print axioms countedThreshold
#print axioms fourAverage
#print axioms lostCentre
#print axioms maxExtra
#print axioms triangleCharge
#print axioms bridgeThreshold
#print axioms simpleCauchy
#print axioms centreProduct

end Column184
