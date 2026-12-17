import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- XT1–107. Scalar steps only. The Wilson conditional integrals, operator
   estimates, choices of limits and probabilistic arguments are in README. -/

noncomputable section
namespace Towers178

-- XT6–13. Short-scale costs and the masked spectral comparison.
theorem shortPower (r b C : ℝ) (h : 2*C*r^3 ≤ b^4) :
    C*r^3 ≤ (b/2)*b^3 := by linarith

theorem hotRows (n t B : ℝ) (ht : 0 < t)
    (h : n*t ≤ B*t) : n ≤ B := le_of_mul_le_mul_right h ht

theorem scaleMargin : (1024:ℝ) * (1/4) = 256 := by norm_num

theorem maskedForm (x y : ℝ) :
    2*(x^2/64 + 2*y^2/64) ≤ (x^2+y^2)/16 := by
  nlinarith [sq_nonneg x]

theorem splitForm (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  linarith [sq_nonneg (x-y)]

theorem threeTerms (a b c : ℝ) :
    (a+b+c)^2 ≤ 3*(a^2+b^2+c^2) := by
  linarith [sq_nonneg (a-b), sq_nonneg (b-c), sq_nonneg (a-c)]

theorem fourTerms (a b c d : ℝ) :
    (a+b+c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  linarith [splitForm a b, splitForm c d, splitForm (a+b) (c+d)]

theorem compareGap (x y : ℝ) (hx : 3/4 ≤ x) (hy : y ≤ 1/16) :
    y ≤ x/2 := by linarith

theorem scalarRoot (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (x-y)^2 ≤ (x+y)^2 := by linarith [mul_nonneg hx hy]

-- XT15–22. Odd half-turn, clipping and the self-normalized estimate.
theorem differenceFlips (x y : ℝ) : y-x = -(x-y) := by ring

theorem stationaryMean (x : ℝ) (hx : x = -x) : x = 0 := by linarith

theorem clippedMean (x : ℝ) :
    ((x-x^2)/2+((-x)-(-x)^2)/2)/2 = -(x^2)/2 := by ring

theorem clippedBound (x : ℝ) (lo : -1 ≤ x) (hi : x ≤ 1) :
    ((x-x^2)/2)^2 ≤ x^2 := by
  have hp : 0 ≤ (1+x)*(3-x) := mul_nonneg (by linarith) (by linarith)
  linarith [mul_nonneg (sq_nonneg x) hp]

theorem clippedRange (x : ℝ) (lo : -1 ≤ x) (hi : x ≤ 1) :
    -1 ≤ (x-x^2)/2 ∧ (x-x^2)/2 ≤ 1 := by
  constructor
  · linarith [mul_nonneg (show 0 ≤ x+1 by linarith) (show 0 ≤ 2-x by linarith)]
  · linarith [sq_nonneg (2*x-1)]

theorem clipTop (x : ℝ) : x-1 ≤ x^2 := by linarith [sq_nonneg (2*x-1)]

theorem clipBottom (x : ℝ) : -x-1 ≤ x^2 := by linarith [sq_nonneg (2*x+1)]

theorem costMargin : (1:ℝ)/128 - 17/4096 = 15/4096 := by norm_num

theorem varianceBudget (v m : ℝ) (h : v ≤ m) :
    15*m/4096 ≤ m/128 - 17*v/4096 := by linarith

theorem clipTransfer (s c H T : ℝ) (h : s-c ≤ T) (hc : c ≤ H+T) :
    s ≤ H+2*T := by linarith

theorem selectDyadic (s h z : ℝ) (hs : 0 ≤ s)
    (hl : h ≤ 4*z) (hu : z ≤ h) (hb : s ≤ h+2*z) :
    s^2 ≤ 36*h*z := by
  have hh : 0 ≤ h := by linarith
  have ha : s^2 ≤ (3*h)^2 := by
    linarith [mul_nonneg (show 0 ≤ 3*h-s by linarith)
                         (show 0 ≤ 3*h+s by linarith)]
  linarith [mul_nonneg hh (show 0 ≤ 4*z-h by linarith)]

theorem scaleCancel (l s h t : ℝ) (hl : 0 < l)
    (ha : (l*s)^2 ≤ 36*h*(l^2*t)) : s^2 ≤ 36*h*t := by
  apply le_of_mul_le_mul_left _ (pow_pos hl 2)
  linarith

theorem differenceMoment (z m : ℝ) : z+z-2*m^2 = 2*(z-m^2) := by ring

theorem halfRow (u v e : ℝ) (hu : 2*u ≤ 2*v+e) :
    u ≤ v+e/2 := by linarith

theorem geometricCost (q c : ℝ) (h : c ≤ 2*q) : q + 2*c ≤ 5*q := by linarith

theorem composeRows (v w y a b e f : ℝ) (hb : 0 ≤ b)
    (h : w ≤ a*v+e) (k : y ≤ b*w+f) :
    y ≤ b*a*v+b*e+f := by
  linarith [mul_le_mul_of_nonneg_left h hb]

-- XT23–25. Conditional seed variance and the two-law contrast.
theorem samplingVariance (S m a : ℝ) :
    S-2*a*m+a^2 = S-m^2+(m-a)^2 := by ring

theorem withReplacement (V B b : ℝ) :
    B*b^2+(V-B)*b = b*V + b*(b-1)*B := by ring

theorem seededSum (s t a : ℝ) :
    s*t+a*(1-t)=a+t*(s-a) := by ring

theorem midpointIdentity (x y : ℝ) :
    2*((x-(x+y)/2)^2 + (y-(x+y)/2)^2) = (x-y)^2 := by ring

theorem rootDifference (x y : ℝ) : x^2-y^2 = (x-y)*(x+y) := by ring

theorem contrastLower (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (x-y)^2*(x^2+y^2) ≤ (x^2-y^2)^2 := by
  linarith [mul_nonneg (sq_nonneg (x-y)) (mul_nonneg hx hy)]

theorem contrastUpper (x y : ℝ) :
    (x^2-y^2)^2 ≤ 2*(x-y)^2*(x^2+y^2) := by
  linarith [sq_nonneg ((x-y)^2)]

theorem contrastSecond (p q f : ℝ) (hf : f*(p+q)=p-q) :
    (p-q)*f = p*f^2+q*f^2 := by
  linear_combination -f * hf

theorem meanLoss (d a e : ℝ) (he : 2*e ≤ d) (ha : d-e ≤ a) :
    d ≤ 2*a := by linarith

theorem absorbSecond (u h V : ℝ) (hu : 0 ≤ u)
    (hh : h ≤ 1/2) (hb : u ≤ h*(2*V+u)) :
    u ≤ 4*h*V := by linarith [mul_le_mul_of_nonneg_right hh hu]

theorem varianceToDistance (d V h b C : ℝ) (hd : 0 < d) (hb : 0 ≤ b)
    (hh : 0 ≤ h) (ha : d^2 ≤ 16*h*V) (hc : b*V ≤ C*d) :
    b*d ≤ 16*C*h := by
  apply le_of_mul_le_mul_right _ hd
  linarith [mul_le_mul_of_nonneg_left ha hb, mul_le_mul_of_nonneg_left hc hh]

-- XT26–41. Detector costs, majority gates and the dynamic quadratic form.
theorem pairMargin (d v : ℝ) (hv : v ≤ d) :
    d/(2*64)-17*v/(64^2) ≥ 15*d/4096 := by linarith

theorem shiftedScale (a b e : ℝ) (h : a=b+e) :
    a^2 ≤ 2*b^2+2*e^2 := by linarith [splitForm b e, congrArg (fun x : ℝ => x^2) h]

theorem discardedExponent (s a : ℝ) (ha : 0 < a) (h : s < a/2) :
    3*s/2-2*a < -a := by linarith

theorem priorityTail (s t d : ℝ) (hs : 4096*s ≤ d) (ht : 4096*t ≤ d) :
    3*s/2 - 15*d/4096 ≤ -6*s-15*t/2 := by linarith

theorem directEncounter (a b c : ℝ) (h : a ≤ b) (k : b ≤ c) :
    a ≤ c := le_trans h k

theorem gateUniqueness (z u s n : ℝ) (hn : 4*n < s)
    (hz : s-2*n < z) (hu : s-2*n < u) (h : z+u ≤ s) : False := by linarith

theorem ballMajority (p q r : ℝ) (h : p ≤ q+r) (k : q ≤ r) :
    p ≤ 2*r := by linarith

theorem hodgeSplit (g h a b : ℝ) :
    g*(a+b)+h*b = g*a+(g+h)*b := by ring

theorem pairEnergy (p u a : ℝ) :
    p*u^2+p*a^2-2*p*u*a=p*(u-a)^2 := by ring

theorem endpointCost (Y z c : ℝ) (h : Y ≤ z*c) (hz : z^2 ≤ Y) :
    Y ≤ c^2 := by linarith [sq_nonneg (z-c)]

theorem twoEndpoints (v w g : ℝ) (h : v = w) :
    v+w-2*g = 2*(v-g) := by linarith

theorem exponentialGram (a b c : ℝ) : -(a+b)/2+c = -(a+b-2*c)/2 := by ring

theorem clippedSquare (b t d : ℝ) (hb : 0 ≤ b) (ht : 0 ≤ t) (h : t ≤ d) :
    b*t^2 ≤ b*d^2 := by
  exact mul_le_mul_of_nonneg_left (by nlinarith) hb

-- XT42–49. Separate masks, translated prototypes and multi-scale annuli.
theorem gateDecompose (a b c : ℝ) :
    a*b*(1-c)+a*c*(1-b)+b*c*(1-a) = a*b+a*c+b*c-3*a*b*c := by ring

theorem weightedPair (p q x y : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    (p*x+q*y)^2 ≤ (p+q)*(p*x^2+q*y^2) := by
  linarith [mul_nonneg (mul_nonneg hp hq) (sq_nonneg (x-y))]

theorem unityHats (a b c : ℝ) :
    (a+(1-a))*(b+(1-b))*(c+(1-c))=1 := by ring

theorem unionHats (a b c : ℝ) :
    1-(1-a)*(1-b)*(1-c) = a+b+c-a*b-a*c-b*c+a*b*c := by ring

theorem coveredWall (a b : ℝ) :
    1-(1-1)*(1-a)*(1-b)=1 := by ring

theorem radialCost (a b c d : ℝ) :
    a*b-c*d = a*(b-d)+d*(a-c) := by ring

theorem meshCount (k : ℝ) :
    3*(25*k)^2+(25*k)^2=2500*k^2 := by ring

theorem meshAbsorb (z : ℝ) (h : 0 ≤ z) (k : z ≤ 1) :
    z+z^2 ≤ 2*z := by nlinarith

theorem goodAnnuli (n k : ℝ) (h : n ≤ k) : k+1 ≤ 2*k+1-n := by linarith

theorem averageAnnuli (k : ℝ) : 2*k+1 < 2*(k+1) := by linarith

theorem wallExponent (k D : ℝ) : k^2*(2*(2*k+1))*D = (4*k^3+2*k^2)*D := by ring

theorem wallPrice (k : ℝ) (h : 1 ≤ k) :
    4*k^3+2*k^2 ≤ 6*k^3 := by
  linarith [mul_nonneg (sq_nonneg k) (show 0 ≤ k-1 by linarith)]

-- XT50–55. Static alignment and conditional testing.
theorem twoAxes (x y z : ℝ) :
    (x-y)^2 ≤ 2*(x-z)^2+2*(z-y)^2 := by
  linarith [splitForm (x-z) (z-y)]

theorem unionTail : (512:ℝ)/64-2 = 6 := by norm_num

theorem conditionalAbsorb (D V e : ℝ)
    (h : D ≤ 17*V/64+e) (hv : V ≤ D) : 47*D ≤ 64*e := by linarith

theorem resolveCutoff (b h e : ℝ) (he : e < 1)
    (h0 : min 1 (b*h) ≤ e) : b*h ≤ e := by
  rcases le_total 1 (b*h) with hp | hp
  · rw [min_eq_left hp] at h0
    linarith
  · rwa [min_eq_right hp] at h0

-- XT56–64. Strict gap, independent centers and Gram counting.
theorem strictReserve (a b : ℝ) (ha : 1/4 ≤ a) (hb : b ≤ 1/32+1/16) :
    1/8 < a-b := by linarith

theorem spectralIncrement (x : ℝ) : x-x^2=x*(1-x) := by ring

theorem squareProfile (x y : ℝ) (h : y^2=x) :
    (x-x^2)-(y-x)^2 = 2*x*(y-x) := by
  linear_combination -h

theorem separationTent (d a b : ℝ)
    (ha : 3*a < d) (hb : 3*b < d) (hd : 0 < d)
    (h : d ≤ a+b) : False := by linarith

theorem tentDifference (a b t : ℝ) (h : a^2 ≤ 9*t^2) (k : b^2 ≤ 9*t^2) :
    a^2+b^2 ≤ 18*t^2 := by linarith

theorem thresholdCost (a b : ℝ) : (3*(a+b))^2 ≤ 18*(a^2+b^2) := by
  linarith [splitForm a b]

theorem blockTrace (a b c : ℝ) (h : 0 ≤ a-2*c+b) :
    (a+b+2*c)/2 ≤ a+b := by linarith

theorem goodField (x t d : ℝ) (h : x ≤ d+t/8) (hd : d < t/4) (ht : 0 < t) :
    x < t/2 := by linarith

theorem weightedRace (u s t r : ℝ) (ht : 0 ≤ t) (hr : 0 ≤ r)
    (h : u ≤ s) : u*t*r ≤ s*t*r :=
  mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right h ht) hr

theorem independentEdges (n e u g : ℝ) (hn : 1-u ≤ n)
    (h : n-e ≤ 3/4-g) : 1/4+g-u ≤ e := by linarith

theorem doubledEdges (n e u g : ℝ) (hn : 1-u ≤ n)
    (h : 1/4+g-u ≤ e) : 3/2+2*g-3*u ≤ n+2*e := by linarith

theorem orbitCount (a b c d : ℝ) :
    a+2*b+4*c+8*d-(b+3*c+7*d)=a+b+c+d := by ring

theorem orbitSquares (a b c d : ℝ) :
    a+4*b+16*c+64*d-(a+2*b+4*c+8*d)=2*b+12*c+56*d := by ring

theorem orbitExcess (M m A g : ℝ) (h : M-7*m-A ≤ 3*M/4-g) :
    M/4+g-7*m ≤ A := by linarith

-- XT65–70. Power checks, adaptive products and the two-mode controls.
theorem powerTable :
    (4:ℝ)/3 + 2/3 + 1 = 3 ∧
    ((4:ℝ)/3 + 1 + 1)/2 = 5/3 ∧
    ((4:ℝ)/3 + 4 + 1)/2 = 19/6 := by norm_num

theorem productAffinity (a b : ℝ) (ha : a ≤ 1) (hb : b ≤ 1) :
    2-2*a*b ≤ (2-2*a)+(2-2*b) := by
  linarith [mul_nonneg (show 0 ≤ 1-a by linarith) (show 0 ≤ 1-b by linarith)]

theorem adaptiveCost (n L r b x : ℝ) (h : L*n ≤ r*b) (hx : 0 ≤ x) :
    L*(n*x) ≤ r*(b*x) := by linarith [mul_le_mul_of_nonneg_right h hx]

theorem fluxRatio : (2:ℝ)^6/3^3 = 64/27 := by norm_num

theorem magneticLoss (a b : ℝ) :
    (a+b)^2 - 4*a*b = (a-b)^2 := by ring

theorem conformalContribution (p q x y : ℝ) :
    (p*x+q*y)*(p*x^3+q*y^3)-(p*x^2+q*y^2)^2 = p*q*x*y*(x-y)^2 := by ring

theorem formalRoot : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem uvMode : (8:ℝ)*(1/2)=4 := by norm_num

theorem slopeNumerator (p q a b : ℝ) :
    (-2)*(p*a^2+q*b^2)*(p+q)+2*(p*a+q*b)^2 = -2*p*q*(a-b)^2 := by ring


-- XT71–87. Shared signs, conditional projection and the column test.
theorem collisionDefect (p : ℝ) : 1-(p^2+(1-p)^2) = 2*p*(1-p) := by ring

theorem traceTransfer (p q g e : ℝ) (hp : p-q ≤ e) (hq : q ≤ g) :
    1-g-e ≤ 1-p := by linarith

theorem discrepancyReserve (p g e : ℝ) (hp : p ≤ 3/4-g+e) :
    1/4+g-e ≤ 1-p := by linarith

theorem privateHaar (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    1-(1-a)*(1-b) ≤ a+b := by linarith [mul_nonneg ha hb]

theorem centralSigns (u v s : ℝ) (hs : s*s=1) : (u*s)*(v*s) = u*v := by
  linear_combination u*v*hs

theorem wrongPosterior (x y : ℝ) (h : x ≤ y) :
    1/2 ≤ (1-x)^2+y^2 := by
  linarith [sq_nonneg (x+y-1), sq_nonneg (x-y)]

theorem endpointMismatch (a b c e : ℝ) (ha : a ≤ e) (hb : b ≤ e)
    (h : c ≤ a+b) : c ≤ 2*e := by linarith

theorem permutedMargin (s t u : ℝ) (h : s^2=1) :
    (s*t-s*u)^2=(t-u)^2 := by
  linear_combination (t-u)^2*h

theorem collisionSweep (d p q e : ℝ) (hp : 1-e ≤ p)
    (hq : q ≤ 1-d) : d-e ≤ p-q := by linarith

theorem centeredDiameter (x y z : ℝ) (h : x ≤ 1) (j : y ≤ 1) (k : 0 ≤ z) :
    x+y-2*z ≤ 2 := by linarith

theorem centeredTrace (x t : ℝ) : x-x*t = x*(1-t) := by ring

theorem rankWindow (N theta M d e : ℝ)
    (h : d ≤ N+theta*M+e) : d-theta*M-e ≤ N := by linarith

theorem rankIntersection (N K theta X d : ℝ)
    (h : d-2*theta*X ≤ N) (hk : K ≤ theta*X) :
    d-3*theta*X ≤ N-K := by linarith

theorem transferCore (a b t c X : ℝ) (ht : 0 ≤ t)
    (ha : t*a ≤ b) (hc : c*X ≤ a) : t*c*X ≤ b := by
  linarith [mul_le_mul_of_nonneg_left hc ht]

theorem retainedFraction (g t : ℝ) (hg : 0 < g) (ht : t < g/4) :
    1/4 < 1/4+g-3*t := by linarith

theorem productCorrelation (a b : ℝ) (ha : 0 ≤ a) (hb : b ≤ 1) :
    a*b ≤ a := by linarith [mul_le_mul_of_nonneg_left hb ha]

theorem powerStep (a t : ℝ) (ht : t ≤ 1) (ha : a ≤ 1) :
    1-a*t ≤ (1-a)+(1-t) := by
  linarith [mul_nonneg (show 0 ≤ 1-a by linarith) (show 0 ≤ 1-t by linarith)]

theorem projectionSplit (a b c : ℝ) : a-b=(a-c)+(c-b) := by ring

theorem conditionedPower (a b c d t : ℝ)
    (h : a = b+c) (hb : b ≤ d) (hc : c ≤ t) : a ≤ d+t := by linarith

theorem columnsPrice (d u r s e m n : ℝ) (hm : 0 ≤ m)
    (hd : d ≤ m*u+r) (hu : u ≤ n*e+s) : d ≤ r+m*s+m*n*e := by
  linarith [mul_le_mul_of_nonneg_left hu hm]

theorem exceptionalColumns (d p q A B e m : ℝ) (hm : 0 ≤ m)
    (h : d ≤ A+m*B+e) (ha : A ≤ p+e) (hb : B ≤ q+e) :
    d-(m+2)*e ≤ p+m*q := by
  linarith [mul_le_mul_of_nonneg_left hb hm]


-- XT88–107. Entropy algebra, exact cost of the missing center bits and the
-- monotone information balance. Entropies here are scalar placeholders.
theorem stabilizerMass (s q : ℝ) (h : s*q=8) : (s/8)*q = 1 := by linarith

theorem orbitEntropy (a b c d : ℝ) (h : a=b+c) (k : c=d) :
    b=a-d := by linarith

theorem privatePrediction (e f c : ℝ) (he : e ≤ c) (hf : f ≤ c) :
    e+f ≤ 2*c := by linarith

theorem conditionalKL (t b r e : ℝ) (h : t ≤ b+e) (hr : r ≤ e) :
    t-b+r ≤ 2*e := by linarith

theorem joinedSignEntropy (a b c u d : ℝ) :
    (a+u)+(b+u)-(c+u+d)=a+b-c+u-d := by ring

theorem conditioningCorrection (t u a b d r : ℝ)
    (h : a ≤ d) (k : b ≤ d) (l : d ≤ u) :
    t+a+b-d-r ≤ t+u-r := by linarith

theorem transcriptLower (x i h e t : ℝ)
    (h1 : x ≤ i+e) (h2 : i ≤ h+t) :
    x-h-e ≤ t := by linarith

theorem twoFano (a b u v e : ℝ) (hu : u ≤ e) (hv : v ≤ e)
    (h : b-u-v ≤ a) : b-2*e ≤ a := by linarith

theorem conditionalDifference (q i e f d : ℝ)
    (h : q-i=e-f) (he : e ≤ d) (hf : 0 ≤ f) : q-i ≤ d := by linarith

theorem binaryVariance (x : ℝ) :
    2*(1-((1+x)/2)^2-((1-x)/2)^2)=1-x^2 := by ring

theorem entropySplit (p a b : ℝ) :
    1-p^2*a-(1-p)^2*b=2*p*(1-p)+p^2*(1-a)+(1-p)^2*(1-b) := by ring

theorem splitWeight (p a : ℝ) (hp : 0 ≤ p) (hq : p ≤ 1) (ha : 0 ≤ a) :
    p^2*a ≤ p*a := by linarith [mul_nonneg (mul_nonneg hp (sub_nonneg.mpr hq)) ha]

theorem halfBit (g a b : ℝ) (ha : 1/4+g ≤ a) (hb : 2*a ≤ b) :
    1/2+2*g ≤ b := by linarith

theorem interactiveDrop (a b t : ℝ) (h : a=b+t) (ht : 0 ≤ t) : b ≤ a := by linarith

theorem towerDifference (x y a b l r s : ℝ)
    (hx : x=l-a+r) (hy : y=l-b+s) :
    x-y = b-a+r-s := by linarith

theorem recoverOrbit (H b J J0 : ℝ) :
    (H-b-J0)+(b-J+J0)=H-J := by ring

theorem neutralReserve (a b g : ℝ) (h : 1/2+2*g ≤ a+b) :
    1/2-b+2*g ≤ a := by linarith


#print axioms shortPower
#print axioms hotRows
#print axioms scaleMargin
#print axioms maskedForm
#print axioms splitForm
#print axioms threeTerms
#print axioms fourTerms
#print axioms compareGap
#print axioms scalarRoot
#print axioms differenceFlips
#print axioms stationaryMean
#print axioms clippedMean
#print axioms clippedBound
#print axioms clippedRange
#print axioms clipTop
#print axioms clipBottom
#print axioms costMargin
#print axioms varianceBudget
#print axioms clipTransfer
#print axioms selectDyadic
#print axioms scaleCancel
#print axioms differenceMoment
#print axioms halfRow
#print axioms geometricCost
#print axioms composeRows
#print axioms samplingVariance
#print axioms withReplacement
#print axioms seededSum
#print axioms midpointIdentity
#print axioms rootDifference
#print axioms contrastLower
#print axioms contrastUpper
#print axioms contrastSecond
#print axioms meanLoss
#print axioms absorbSecond
#print axioms varianceToDistance
#print axioms pairMargin
#print axioms shiftedScale
#print axioms discardedExponent
#print axioms priorityTail
#print axioms directEncounter
#print axioms gateUniqueness
#print axioms ballMajority
#print axioms hodgeSplit
#print axioms pairEnergy
#print axioms endpointCost
#print axioms twoEndpoints
#print axioms exponentialGram
#print axioms clippedSquare
#print axioms gateDecompose
#print axioms weightedPair
#print axioms unityHats
#print axioms unionHats
#print axioms coveredWall
#print axioms radialCost
#print axioms meshCount
#print axioms meshAbsorb
#print axioms goodAnnuli
#print axioms averageAnnuli
#print axioms wallExponent
#print axioms wallPrice
#print axioms twoAxes
#print axioms unionTail
#print axioms conditionalAbsorb
#print axioms resolveCutoff
#print axioms strictReserve
#print axioms spectralIncrement
#print axioms squareProfile
#print axioms separationTent
#print axioms tentDifference
#print axioms thresholdCost
#print axioms blockTrace
#print axioms goodField
#print axioms weightedRace
#print axioms independentEdges
#print axioms doubledEdges
#print axioms orbitCount
#print axioms orbitSquares
#print axioms orbitExcess
#print axioms powerTable
#print axioms productAffinity
#print axioms adaptiveCost
#print axioms fluxRatio
#print axioms magneticLoss
#print axioms conformalContribution
#print axioms formalRoot
#print axioms uvMode
#print axioms slopeNumerator
#print axioms collisionDefect
#print axioms traceTransfer
#print axioms discrepancyReserve
#print axioms privateHaar
#print axioms centralSigns
#print axioms wrongPosterior
#print axioms endpointMismatch
#print axioms permutedMargin
#print axioms collisionSweep
#print axioms centeredDiameter
#print axioms centeredTrace
#print axioms rankWindow
#print axioms rankIntersection
#print axioms transferCore
#print axioms retainedFraction
#print axioms productCorrelation
#print axioms powerStep
#print axioms projectionSplit
#print axioms conditionedPower
#print axioms columnsPrice
#print axioms exceptionalColumns
#print axioms stabilizerMass
#print axioms orbitEntropy
#print axioms privatePrediction
#print axioms conditionalKL
#print axioms joinedSignEntropy
#print axioms conditioningCorrection
#print axioms transcriptLower
#print axioms twoFano
#print axioms conditionalDifference
#print axioms binaryVariance
#print axioms entropySplit
#print axioms splitWeight
#print axioms halfBit
#print axioms interactiveDrop
#print axioms towerDifference
#print axioms recoverOrbit
#print axioms neutralReserve

end Towers178
