import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Group
import Mathlib.Data.Real.Basic

/- Elementary identities and scalar implications used in XI1–107.
   Conditional integration, spectral expansions and all limits are in the text. -/

noncomputable section
namespace Intact177

-- XI4–10. Keep the order of the noncommuting factors.
section Frame
variable {G : Type*} [Group G]

theorem treeFixed (r u h : G) :
    (r⁻¹*h*r)*u*((r*u)⁻¹*h*(r*u))⁻¹ = u := by group

theorem prefixStep (r u h k : G) :
    (r⁻¹*h*r)*u*((r*u)⁻¹*(k*h)*(r*u))⁻¹ = r⁻¹*k⁻¹*r*u := by group

theorem prefixProduct (r u h k : G) :
    (h⁻¹*r)*(r⁻¹*k⁻¹*r*u) = (k*h)⁻¹*(r*u) := by group

theorem chordFixed (r s u h k : G) :
    (h⁻¹*r)*((r⁻¹*h*r)*u*(s⁻¹*k*s)⁻¹)*(k⁻¹*s)⁻¹ = r*u*s⁻¹ := by group

theorem endTwist (a v h : G) :
    v*(a⁻¹*h*a)⁻¹ = v*a⁻¹*h⁻¹*a := by group

theorem reconstruct (r u s : G) :
    r⁻¹*(r*u*s⁻¹)*s = u := by group

theorem backtrack (a b c d : G) :
    (a*b)*(c*b)⁻¹*(c*d) = a*d := by group

end Frame

theorem crossingFaces (s a v : ℝ) (h : a ≤ s*a) (hv : v ≤ s*a) :
    48*(s+1)*a+12*v ≤ 108*s*a := by linarith

theorem twoSquares (a b : ℝ) : (a+b)^2 ≤ 2*a^2+2*b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem fourEdges (a b c d : ℝ) :
    (a+b+c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  linarith [twoSquares a b, twoSquares c d, twoSquares (a+b) (c+d)]

theorem rotatedError (a b : ℝ) : (2*a+b)^2 ≤ 8*a^2+2*b^2 := by
  linarith [twoSquares (2*a) b]

theorem sideCost (a b c d : ℝ) :
    (a+b+c+d)^2 / 2 ≤ 2*(a^2+b^2+c^2+d^2) := by
  linarith [fourEdges a b c d]

theorem weightBudget (r : ℝ) (h : 1 ≤ r) :
    108*(2+4*64*(3*r)^2) ≤ 2^20*r^2 := by
  nlinarith

theorem arcBudget (p : ℝ) (h : p^2 ≤ 10) :
    108*4*8*p^2 ≤ 2^20 := by linarith

-- XI11–18. A single Haar component suffices.
theorem hits (a b : ℝ) :
    1-(1-a)*(1-b)=a+(1-a)*b := by ring

theorem tailExponent (c n : ℝ) :
    c*n/6-(c+12)*n/6 = -2*n := by ring

theorem mixDeviation (d p : ℝ) :
    (1-d)+d*p-1=d*(p-1) := by ring

theorem densitySquare (d b : ℝ) (hd : 0 ≤ d) (hd' : d ≤ 1) :
    (b*d)^2 ≤ b^2*d := by
  rw [mul_pow]
  exact mul_le_mul_of_nonneg_left (by nlinarith) (sq_nonneg b)

theorem mixtureVariance (m c v : ℝ) (h : 0 ≤ m) :
    m*v ≤ m*(v+c^2) := by
  exact mul_le_mul_of_nonneg_left (by nlinarith) h

theorem optimizedSide (a r t s : ℝ) (h : 0 ≤ a) (hr : 0 ≤ r)
    (h1 : s*r ≤ t+2*r^2) (h2 : 0 ≤ t) :
    s*a*r^2 ≤ 2*a*r*(t+r^2) := by
  have h3 : s*r ≤ 2*(t+r^2) := by linarith
  have h4 := mul_le_mul_of_nonneg_left h3 (mul_nonneg h hr)
  linarith

-- XI19–33. Track rare tests using the tilted law.
theorem binarySplit (p n : ℝ) : 2*p-(p+n)=p-n := by ring

theorem signOdd (s t x : ℝ) (h : t = -s) : t*x = -(s*x) := by
  rw [h, neg_mul]

theorem framePair (a b q z : ℝ) (h : z=a*b-q) : q=a*b-z := by linarith

theorem rotationTriple (a b c ab ac bc v z : ℝ)
    (h : z=a*b*c-c*ab-a*bc-b*ac-v) :
    v=a*b*c-c*ab-a*bc-b*ac-z := by linarith

theorem conditionalSquare (d u v r : ℝ) (hd : 0 ≤ d) (hd' : d ≤ 1)
    (hu : 0 ≤ u) (hv : r^2 ≤ v) :
    (d*r)^2 ≤ d*((1-d)*u+d*v) := by
  have h := mul_le_mul_of_nonneg_left hv (sq_nonneg d)
  have h' := mul_nonneg (mul_nonneg hd (sub_nonneg.mpr hd')) hu
  nlinarith

theorem swappedSquare (a b c d : ℝ) :
    (a*b+c*d)^2 ≤ (a^2+c^2)*(b^2+d^2) := by
  nlinarith [sq_nonneg (a*d-b*c)]

theorem tiltEndpoint (x b d p : ℝ) (hx : 0 ≤ x) (h : d ≤ b+p) :
    x*d ≤ b*x+x*p := by
  linarith [mul_le_mul_of_nonneg_left h hx]

theorem tiltedFactor (p : ℝ) :
    1+(1-p)*p ≤ 1+p := by linarith [sq_nonneg p]

theorem tiltedEntropy (n k m b p : ℝ) (h : n*m ≤ b+k*p) :
    n*m-k*p ≤ b := by linarith

theorem reflectedPair (a b : ℝ) :
    a*b ≤ (a^2+b^2)/2 := by nlinarith [sq_nonneg (a-b)]

theorem halfTransfer (a b c : ℝ) (h : 0 ≤ c) :
    c*(a*b) ≤ (c*a^2+c*b^2)/2 := by
  linarith [mul_le_mul_of_nonneg_left (reflectedPair a b) h]

theorem centeredVariance (m u p : ℝ) (h : u^2 ≤ p*m) :
    (1-p)*m ≤ m-u^2 := by linarith

theorem rareTest (p : ℝ) (h : 0 < p) : p/p=1 := div_self h.ne'

-- XI35–45. Orbit and reconstruction arithmetic.
theorem brierRegret (p q : ℝ) :
    p^2-(2*q*p-q^2)=(p-q)^2 := by ring

theorem brierMax (p q : ℝ) : 2*q*p-q^2 ≤ p^2 := by
  nlinarith [sq_nonneg (p-q)]

theorem posteriorBound (a : ℝ) (h : 0 ≤ a) (h' : a ≤ 1) : a^2 ≤ a := by
  nlinarith

theorem orbitCount (m x o : ℝ) (h : 8*o=x+7*(x-8*m)) : o=x-7*m := by
  linarith

theorem movedOrbit (u m : ℝ) (h : 2*u ≤ 8*m) : u ≤ 4*m := by linarith

theorem fixedOrbit (u m x : ℝ) (h : u+(x-8*m)/4 ≤ x-7*m) :
    u ≤ 3*x/4-5*m := by linarith

theorem quotientLoss (u m x : ℝ) (h : u ≤ 4*m) (h' : u ≤ 3*x/4-5*m) :
    max (3*m) (12*m-3*x/4) ≤ x-(x-7*m+u) := by
  apply max_le <;> linarith

theorem quotientCutoffs :
    (7:ℝ)*(1/28)=1/4 ∧ (3:ℝ)*(1/60)=1/20 ∧ (3:ℝ)*(1/36)=1/12 := by
  norm_num

theorem sharpTable :
    (7:ℝ)/12-4/12=1/4 ∧ (12:ℝ)/12-3/4=1/4 ∧ (12:ℝ)/8-3/4=3/4 := by
  norm_num

-- XI46–60. Endpoint restriction, row tests, and tensorisation.
theorem splitTrace (a b e r : ℝ) (h : a ≤ e) (h' : b ≤ e*r) :
    a+b ≤ e*(1+r) := by linarith

theorem traceCut (m p t : ℝ) (h : m*p ≤ t) (hp : 0 < p) :
    m ≤ t/p := (le_div_iff₀ hp).mpr h

theorem totalTime (g q r b : ℝ) (h : g=1-q*r*b) : g+q*r*b=1 := by
  linarith

theorem positiveGap (g b r : ℝ) (h : r*b ≤ g/8) :
    7*g/8 ≤ g-r*b := by linarith

theorem squarePenalty (x : ℝ) :
    (x+(1-x)/8)^2-(x+(1-x)/64)=49*x*(x-1)/64 := by ring

theorem testSplit (a b : ℝ) :
    (a-b)*a-(a-b)*b=(a-b)^2 := by ring

theorem rootDifference (a b : ℝ) (h : 0 ≤ a) (h' : 0 ≤ b) :
    (a-b)^2*(a^2+b^2) ≤ (a^2-b^2)^2 := by
  nlinarith [mul_nonneg (sq_nonneg (a-b)) (mul_nonneg h h')]

theorem varianceAbsorb (d v e : ℝ) (h : d ≤ 17*(1/64)*v+e) (hv : v ≤ d) :
    d ≤ (64/47)*e := by linarith

theorem tensorCost (d e : ℝ) (hd : 0 ≤ d) (he : 0 ≤ e) :
    2*(1-(1-d/2)*(1-e/2)) ≤ d+e := by nlinarith

theorem threeSteps (a b c : ℝ) :
    (a+b+c)^2 ≤ 3*(a^2+b^2+c^2) := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (b-c), sq_nonneg (a-c)]

theorem conditionalBudget (q d t : ℝ) (h : 1 ≤ q) (hd : 0 ≤ d) (ht : 0 ≤ t) :
    (1+q)*d+2*q*(1+t)*d ≤ 4*q*(1+t)*d := by
  have h1 := mul_nonneg (mul_nonneg (by linarith : 0 ≤ q) ht) hd
  have h2 := mul_le_mul_of_nonneg_right h hd
  linarith

theorem collisionComplement (a b : ℝ) (h : a+b=1) :
    1-(a^2+b^2)=2*a*b := by
  calc
    1-(a^2+b^2)=(a+b)^2-(a^2+b^2) := by rw [h]; ring
    _=2*a*b := by ring

theorem geoPosterior (a b : ℝ) (h : 0 ≤ a) (h' : 0 ≤ b) (hab : a+b ≤ 1) :
    (a*b)^2 ≤ a*b := by
  have hp : 0 ≤ a*b := mul_nonneg h h'
  have hq : a*b ≤ 1 := by nlinarith
  nlinarith

-- XI61–73. Amplification, persistence, and controls.
theorem windowTwo :
    (2:ℝ)/3+1-5/3=0 ∧ (2:ℝ)/3+2/3=4/3 ∧ 2*((1:ℝ)/3)=2/3 := by norm_num

theorem windowThree :
    (3:ℝ)/3+1-2*(4/3)<0 ∧ (3:ℝ)/3+1/3=4/3 ∧ 2*((1:ℝ)/2)=1 := by norm_num

theorem leakage (p w d q : ℝ) (h : p-w ≤ q*d) (hq : 0 < q) :
    p/q-w/q ≤ d := by
  rw [← sub_div]
  exact (div_le_iff₀ hq).mpr (by linarith)

theorem saturationTest (d m b e : ℝ) (h : 1/4 ≤ 1-d) (h' : 1-7*m-b-e ≤ d) :
    1/4 ≤ 7*m+b+e := by linarith

theorem haarSquare : 2*((1:ℝ)/4)-1 = -(1/2) := by norm_num

theorem fluxLimit : ((4:ℝ)/3)^3=64/27 := by norm_num

theorem distinctRoots (p q x y : ℝ) :
    (p*x+q*y)*(p*x^3+q*y^3)-(p*x^2+q*y^2)^2=p*q*x*y*(x-y)^2 := by ring

theorem twoVariances (p x y : ℝ) :
    p*x^2+(1-p)*y^2-(p*x+(1-p)*y)^2=p*(1-p)*(x-y)^2 := by ring

theorem tiltedSlope (m n : ℝ) :
    -2*n-m*(-2*m) = -2*(n-m^2) := by ring

-- XI74–93. Seam, weighted change of law and the packing estimate.
theorem seamProduct (a b t : ℝ) (ha : a^2=t) (hb : b^2=t) :
    a*b ≤ t := by linarith [reflectedPair a b]

theorem dualFirst (a b c d : ℝ) :
    a*d+b*(-c)=a*d-b*c ∧ c*d+d*(-c)=0 := by constructor <;> ring

theorem dualSecond (a b c d : ℝ) :
    a*(-b)+b*a=0 ∧ c*(-b)+d*a=a*d-b*c := by constructor <;> ring

theorem gridMargin (l q r : ℝ) (h : l/2 ≤ q*r) :
    l ≤ 2*q*r := by linarith

theorem weightedLog (a t z : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 1)
    (ht : 0 ≤ t) (hz : z ≤ t) : a*z ≤ t := by
  exact (mul_le_mul_of_nonneg_left hz ha).trans (mul_le_of_le_one_left ht ha')

theorem weightedVariance (a d v : ℝ) (ha : 0 ≤ a) (h : v ≤ d) :
    a*v ≤ a*d := mul_le_mul_of_nonneg_left h ha

theorem smallerRatio (r p q : ℝ) (hr : 0 ≤ r) (hp : 0 < p) (hq : 0 < q) :
    min (r/p) (r/q)=r/max p q := by
  rcases le_total p q with h|h
  · rw [max_eq_right h, min_eq_right (div_le_div_of_nonneg_left hr hp h)]
  · rw [max_eq_left h, min_eq_left (div_le_div_of_nonneg_left hr hq h)]

theorem overlapProduct (r p q : ℝ) : r*(r/max p q)=r^2/max p q := by
  rw [← mul_div_assoc, sq]

theorem minDepletion (a b : ℝ) (ha : a ≤ 1) (hb : b ≤ 1) :
    1-min a b ≤ (1-a)+(1-b) := by
  rcases le_total a b with h|h
  · rw [min_eq_left h]; linarith
  · rw [min_eq_right h]; linarith

theorem surpriseCap (w p s z : ℝ) (hw : w ≤ p) (hs : 0 ≤ s) (hz : p*s ≤ z) :
    w*s ≤ z := (mul_le_mul_of_nonneg_right hw hs).trans hz

theorem normalizedRow (p a b : ℝ) (h : a+b=p) (hp : p ≠ 0) :
    a/p+b/p=1 := by rw [← add_div, h, div_self hp]

theorem weightCompletion (g u : ℝ) (hg : g ≤ 1) (hu : u ≤ 2) :
    u ≤ g*u+2*(1-g) := by nlinarith

theorem riskSplit (g j k x y : ℝ) (hj : g ≤ j) (hk : g ≤ k)
    (hx : 0 ≤ x) (hy : 0 ≤ y) : g*(x+y) ≤ j*x+k*y := by
  linarith [mul_le_mul_of_nonneg_right hj hx, mul_le_mul_of_nonneg_right hk hy]

theorem separatedCenters (x d a b : ℝ) (h : x ≤ d+a+b)
    (ha : a ≤ x/4) (hb : b ≤ x/4) : x/2 ≤ d := by linarith

theorem disjointBalls (x d a b : ℝ) (hx : 0 < x) (h : x ≤ d)
    (ha : a ≤ x/4) (hb : b ≤ x/4) : a+b < d := by linarith

theorem boundaryInterval (lo hi a b d : ℝ)
    (hl : a ≤ lo) (hr : hi ≤ b) (ht : b ≤ a+d) : hi-lo ≤ d := by linarith

theorem radiusLength (r : ℝ) : r/4-r/8=r/8 := by ring

theorem ballGram (p d e m : ℝ) (h : p-e ≤ m*d) (hm : 1 ≤ m) (he : 0 ≤ e) :
    p ≤ m*(d+e) := by nlinarith

theorem ballCount (n t e : ℝ) (h : n-e ≤ t) (ht : t ≤ 3/4) :
    n ≤ 3/4+e := by linarith

theorem packedWeight (n s d t : ℝ) (h : n-s ≤ d) (ht : s ≤ 3/4+t) :
    n ≤ 3/4+d+t := by linarith

theorem packedOrbits (s m d : ℝ) (h : 1-7*m-s ≤ 3/4+d) :
    1/4 ≤ 7*m+s+d := by linarith

theorem listCost (a b u v : ℝ) (ha' : a ≤ 1)
    (hb : 0 ≤ b) (hu : a*u ≤ v) : a*(u+b) ≤ v+b := by nlinarith

-- XI94–104. Raw conditional reads and independent-set counting.
theorem overlapPerturb (a b c d : ℝ) (h : a ≤ b+c+d) :
    1-b ≤ 1-a+c+d := by linarith

theorem closeThreshold (r a b c : ℝ) (ha : a ≤ r/8)
    (hb : b < r/4) (hc : c ≤ r/8) : a+b+c < r/2 := by linarith

theorem taperOne (t : ℝ) (h : t ≤ 1/2) :
    min (1:ℝ) (max 0 (2-2*t))=1 := by
  exact min_eq_left ((show (1:ℝ) ≤ 2-2*t by linarith).trans (le_max_right _ _))

theorem taperZero (t : ℝ) (h : 1 ≤ t) :
    min (1:ℝ) (max 0 (2-2*t))=0 := by
  rw [max_eq_left (by linarith : 2-2*t ≤ 0), min_eq_right (by norm_num : (0:ℝ) ≤ 1)]

theorem reciprocalBudget (a b x : ℝ) (ha : 0 < a) (hx : 0 < x) (h : a ≤ b) :
    min 1 (1/(x*b)) ≤ 1/(x*a) := by
  exact (min_le_right _ _).trans
    (one_div_le_one_div_of_le (mul_pos hx ha) (mul_le_mul_of_nonneg_left h hx.le))

theorem raceContribution (w t x g : ℝ) :
    w*t*(1/(x*g))=(1/x)*(w*(t/g)) := by ring

theorem rawUnused (g f : ℝ) (hg : g ≤ 1) (hf : f ≤ 1) :
    f ≤ g*f+(1-g) := by nlinarith

theorem independentEdges (m a n : ℝ) (h : m-n ≤ a) : m-a ≤ n := by linarith

theorem orderedClose (e d : ℝ) (he : 0 ≤ e) (h : 1-e ≤ 3/4+d) :
    1+2*max (1/4-d) 0 ≤ 1+2*e := by
  have b : max (1/4-d) 0 ≤ e := max_le (by linarith) he
  linarith

theorem orbitSelf (q : ℝ) (h : q=1 ∨ 2 ≤ q) :
    2*(q-1) ≤ q^2-q := by
  rcases h with h|h
  · rw [h]; norm_num
  · nlinarith

theorem orbitBaseline (m q s : ℝ) (h : q ≥ 1+2*(1-s)) (hs : s=1-7*m) :
    q ≥ 1+14*m := by linarith

theorem twoDraws (y d : ℝ) (h : 1+2*max (1/4-d) 0 ≤ y) :
    3/2 ≤ y+2*d := by linarith [le_max_left (1/4-d) (0:ℝ)]
-- XI105–107. The same odd grid is used in each basis.
theorem outsideBasis (n h g d e : ℝ) (hn : n=2*(n-h)) (hh : h < n)
    (hg : (n-h)*(1-g) ≤ d) (hd : d ≤ n*e) : 1-g ≤ 2*e := by
  apply le_of_mul_le_mul_left _ (sub_pos.mpr hh)
  linarith [congrArg (fun a : ℝ => a*e) hn]

theorem outsideDraws (n d e : ℝ)
    (hn : 3/2 ≤ n+2*d) (hd : d ≤ 2*e) : 3/2 ≤ n+4*e := by linarith

#print axioms treeFixed
#print axioms prefixStep
#print axioms prefixProduct
#print axioms chordFixed
#print axioms endTwist
#print axioms reconstruct
#print axioms backtrack
#print axioms crossingFaces
#print axioms twoSquares
#print axioms fourEdges
#print axioms rotatedError
#print axioms sideCost
#print axioms weightBudget
#print axioms arcBudget
#print axioms hits
#print axioms tailExponent
#print axioms mixDeviation
#print axioms densitySquare
#print axioms mixtureVariance
#print axioms optimizedSide
#print axioms binarySplit
#print axioms signOdd
#print axioms framePair
#print axioms rotationTriple
#print axioms conditionalSquare
#print axioms swappedSquare
#print axioms tiltEndpoint
#print axioms tiltedFactor
#print axioms tiltedEntropy
#print axioms reflectedPair
#print axioms halfTransfer
#print axioms centeredVariance
#print axioms rareTest
#print axioms brierRegret
#print axioms brierMax
#print axioms posteriorBound
#print axioms orbitCount
#print axioms movedOrbit
#print axioms fixedOrbit
#print axioms quotientLoss
#print axioms quotientCutoffs
#print axioms sharpTable
#print axioms splitTrace
#print axioms traceCut
#print axioms totalTime
#print axioms positiveGap
#print axioms squarePenalty
#print axioms testSplit
#print axioms rootDifference
#print axioms varianceAbsorb
#print axioms tensorCost
#print axioms threeSteps
#print axioms conditionalBudget
#print axioms collisionComplement
#print axioms geoPosterior
#print axioms windowTwo
#print axioms windowThree
#print axioms leakage
#print axioms saturationTest
#print axioms haarSquare
#print axioms fluxLimit
#print axioms distinctRoots
#print axioms twoVariances
#print axioms tiltedSlope
#print axioms seamProduct
#print axioms dualFirst
#print axioms dualSecond
#print axioms gridMargin
#print axioms weightedLog
#print axioms weightedVariance
#print axioms smallerRatio
#print axioms overlapProduct
#print axioms minDepletion
#print axioms surpriseCap
#print axioms normalizedRow
#print axioms weightCompletion
#print axioms riskSplit
#print axioms separatedCenters
#print axioms disjointBalls
#print axioms boundaryInterval
#print axioms radiusLength
#print axioms ballGram
#print axioms ballCount
#print axioms packedWeight
#print axioms packedOrbits
#print axioms listCost
#print axioms overlapPerturb
#print axioms closeThreshold
#print axioms taperOne
#print axioms taperZero
#print axioms reciprocalBudget
#print axioms raceContribution
#print axioms rawUnused
#print axioms independentEdges
#print axioms orderedClose
#print axioms orbitSelf
#print axioms orbitBaseline
#print axioms twoDraws
#print axioms outsideBasis
#print axioms outsideDraws
end Intact177
