import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum

/- Scalar parts of the four-axis and unconditioned shell estimates.
   Probabilistic, operator and limiting statements are in README.md. -/
namespace Thermal181

section Transfer

theorem freeFace (b j d : ℝ) :
    j + (b+d)/2 = j+ b/2+d/2 := by ring

theorem spliceVariation (m a b : ℝ) :
    (a-m)*(b-m) = a*b - m*(a+b) + m^2 := by ring

theorem subtractPlateau (a b z : ℝ) (h : b ≤ a) (hz : z ≤ 1) :
    (a-b)*z ≤ a-b := by nlinarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hz)]

theorem foldedMonotone (x y u v : ℝ) (h : x ≤ y) (k : u ≤ v) :
    0 ≤ (x-y)*(u-v) := mul_nonneg_of_nonpos_of_nonpos
      (sub_nonpos.mpr h) (sub_nonpos.mpr k)

theorem squaredDifference (x : ℝ) :
    (x-1)^2-2*x^2+(x+1)^2 = 2 := by ring

theorem circularOrigin (n : ℝ) :
    2*(n-1)^2-2*n^2=2-4*n := by ring

theorem correctedSum (n : ℝ) :
    (2*n^3+n)/3-(2*n-1)=(2*n^3-5*n+3)/3 := by ring

theorem baseFourier (n : ℝ) (hn : 4 ≤ n) :
    0 ≤ 2*n^3-35*n+15 := by
  have ha := sub_nonneg.mpr hn
  have hb := mul_nonneg ha (sq_nonneg (n-4))
  linarith only [ha, hb, sq_nonneg (n-4)]

theorem halfCosine (n p : ℝ) (hn : 4 ≤ n) (hp : 2*n^3/5 ≤ p) :
    (2*n^3-5*n+3)/3 ≤ 2*(p-2*n+1) := by
  linarith only [baseFourier n hn, hp]

theorem contactRestored (w x d : ℝ) (hd : 0 ≤ d) (h : w ≤ 2*x) :
    w+d ≤ 2*(x+d) := by linarith

theorem twoBridgeSum (a b : ℝ) :
    (a+b)^2-(a-b)^2=4*a*b := by ring

theorem nonzeroContact (a s m e : ℝ) (h : s ≤ a-m)
    (k : a-m ≤ 2*s) (l : a ≤ e) : m+s ≤ e ∧ a ≤ m+2*s := by
  constructor <;> linarith

theorem mixedHeatWeight (p q l b g : ℝ) (hp : 0 ≤ p)
    (h : p ≤ l*g) (k : (l-1)*p ≤ l*b*q)
    (hl' : 1 ≤ l) : (l-1)*p^2 ≤ l^2*g*b*q := by
  have hm := mul_nonneg (sub_nonneg.mpr hl') hp
  have hk := mul_le_mul_of_nonneg_right h hm
  have hg := mul_le_mul_of_nonneg_left k (le_trans hp h)
  linarith only [hk, hg]

theorem doubledUpper (x z v n c : ℝ) (hn : 1 < n) (hc : 0 ≤ c)
    (hz : v ≤ n*z) (h : (n-1)*x ≤ c*n*(v-z)) : x ≤ c*v := by
  apply le_of_mul_le_mul_left _ (sub_pos.mpr hn)
  nlinarith only [h, mul_le_mul_of_nonneg_left hz hc]

theorem cosineOrder (a b c d : ℝ) :
    ((1+a*b)*c-a-b)*(1-2*a*d+a^2) -
    ((1+a*b)*d-a-b)*(1-2*a*c+a^2) =
    (c-d)*(1-a^2)*(1-a*b) := by ring

theorem cosinePositive (a b c d : ℝ) (ha : a^2 ≤ 1)
    (hb : a*b ≤ 1) (hd : d ≤ c) :
    ((1+a*b)*d-a-b)*(1-2*a*c+a^2) ≤
    ((1+a*b)*c-a-b)*(1-2*a*d+a^2) := by
  apply sub_nonneg.mp
  rw [cosineOrder]
  exact mul_nonneg (mul_nonneg (sub_nonneg.mpr hd) (sub_nonneg.mpr ha))
    (sub_nonneg.mpr hb)

theorem freqDenominator (a c : ℝ) (ha : 0 ≤ a) (hc : c < 1) :
    0 < 1-2*a*c+a^2 := by
  rcases ha.eq_or_lt with e | p
  · rw [← e]
    norm_num
  · nlinarith only [sq_nonneg (1-a), mul_pos p (sub_pos.mpr hc)]

theorem cellOwnership (p : ℝ) :
    4*(p/4)=p ∧ 2*(p/4)=p/2 := by constructor <;> ring

theorem spatialWeight (f : ℝ) (hf : 0 < f) :
    f*(1/f-1)^2+(1-f)*(-1)^2=1/f-1 := by field_simp; ring

theorem twoWeights (f g : ℝ) (hf : 0 < f) (hg : 0 < g) :
    f*(1/f)^2 + g*(-1/g)^2 = 1/f + 1/g := by field_simp

theorem rectangularReadout : 2*(1/(1/16:ℝ))=32 ∧ 2*(1/(1/256:ℝ))=512 :=
  by norm_num

theorem frequencyCost (r : ℝ) (hr : 0 < r) :
    8 * ((1/2:ℝ) / (r/4)^2) = 64/r^2 := by field_simp; ring

end Transfer

section Exchange

theorem crossCancel (a b c d u v w z : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) (hw : 0 < w) (hz : 0 < z) :
    (a*c*u)*(b*d*v)/((a*d*w)*(b*c*z))=u*v/(w*z) := by field_simp

theorem exchangeProduct (x y u v : ℝ) :
    (x-u)^2*(y-v)^2 = ((x-u)*(y-v))^2 := by ring

theorem affinitySymmetry (p q z : ℝ) (hp : 0 < p) (hq : 0 < q) :
    (p*(2*z/(p+q))+q*(2*z/(p+q)))/2=z := by
  have h := add_pos hp hq
  field_simp


theorem overlapToAffinity (f h : ℝ) (k : f^2 ≤ h*(2-h)) : f^2/2 ≤ h :=
  by nlinarith [sq_nonneg h]

theorem twoTruePairs (p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    1-(1-p)*(1-q) ≤ p+q := by nlinarith

theorem matchedSigns (x y a b d : ℝ) (h : a-x ≤ d) (k : y-b ≤ d)
    (l : b-a ≤ 2*d) : y-x ≤ 4*d := by linarith

theorem decoderConflict (u v r : ℝ) (hr : 0 < r) (hu : u < r/4)
    (hv : v < r/4) : u+v < r := by linarith

theorem bayesPair (q c l a : ℝ) (k : q-c ≤ a*l) (hc : c ≤ q/2) :
    q/2 ≤ a*l := by linarith

theorem singleCut (h q p b a t : ℝ) (k : h ≤ 2*b+2*q+a+t^2)
    (hg : 0 ≤ t) (hp : t ≤ p) : h-2*p-p^2 ≤ 2*b+2*(q-p)+a := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hp) (show 0 ≤ p+t by linarith)]

theorem clippedSuccess (h e b : ℝ)
    (he : e ≤ h/2) (hk : h ≤ 2*b+e) : h/4 ≤ b := by linarith

theorem rootSubmeasure (a b : ℝ) (hb : 0 ≤ b) (h : b ≤ a) :
    (a-b)^2 ≤ a^2-b^2 := by nlinarith [mul_nonneg hb (sub_nonneg.mpr h)]

theorem localWeight (x y a b r : ℝ) (h : x-a ≤ r) (k : a-b ≤ 2*r)
    (l : b ≤ y) : x-y ≤ 3*r := by linarith

theorem spectralThreshold (x y e m : ℝ) (h : x ≤ 2*y+2*e)
    (k : y ≤ m) (he : 0 ≤ e) : max (x/2-m) 0 ≤ e := by
  exact max_le (by linarith) he

theorem plotArea (q a d : ℝ) (ha : 0 < a) (hd : 0 < d) :
    ((q-2*a)*d/(12*a))*((q-2*a)/2)/2 = d*(q-2*a)^2/(48*a) := by
  field_simp
  ring

theorem momentArea (q a d : ℝ) (ha : 0 < a) (hd : 0 < d) :
    ((q-2*a)*d/(12*a))^2*((q-2*a)/2)/6 = d^2*(q-2*a)^3/(1728*a^2) := by
  field_simp
  ring

theorem plateauSplit (x a : ℝ) (hx : 0 ≤ x) (ha : 0 ≤ a) :
    x^2-(max (x-2*a) 0)^2 ≤ 4*a*x := by
  rcases le_total (x-2*a) 0 with h | h
  · rw [max_eq_right h]
    nlinarith
  · rw [max_eq_left h]
    nlinarith [sq_nonneg a]

theorem fourthTriangle (x y f : ℝ) (hf : 0 ≤ f)
    (h : f ≤ x^2+2*x*y+y^2) : f^2 ≤ (x+y)^4 := by
  have hp : f ≤ (x+y)^2 := by linarith
  have ha := mul_le_mul_of_nonneg_left hp hf
  have hb := mul_le_mul_of_nonneg_right hp (sq_nonneg (x+y))
  linarith only [ha,hb]

end Exchange

section Scales

theorem binCharge (p a d x e : ℝ) (hp : 0 < p) (hd : 0 < d) (ha : 0 < a)
    (h : p ≤ a*(1+x/d+2*(p*d/(4*a))/d)+e/(p*d/(4*a))) :
    p^2 ≤ 2*a*(1+x/d)*p+8*a*e/d := by
  field_simp at h ⊢
  linarith

theorem trueTrim (a b e : ℝ) (h : a ≤ b+e) (he : e ≤ 2*b) : a ≤ 3*b := by linarith

theorem shellExpansion (x y z w : ℝ)
    (h : x-y ≤ w) (k : y-z ≤ 2*w) : x-z ≤ 3*w := by linarith

theorem crossedDensity (x q e s : ℝ) (hs : 0 < s) (he : 0 < e)
    (h : s^2/e^3*x ≤ q) (k : q ≤ s^2/e^2) : x ≤ e := by
  have hh := le_trans h k
  field_simp at hh
  linarith

theorem correctDensity (a b c : ℝ)
    (h : c ≤ a*b) (k : a*b ≤ 2*a) : c ≤ 2*a := by linarith

theorem unionFour (a b c d l h : ℝ)
    (ha : a ≤ l) (hb : b ≤ l) (hc : c ≤ h) (hd : d ≤ h) :
    a+b+c+d ≤ 2*(l+h) := by linarith

theorem pairedLikelihood (a b c d t u : ℝ) (hc : 0 < c)
    (hd : 0 < d) (ht : 0 < t) (ha : t < a) (hb : t < b)
    (h1 : c < u) (h2 : d < u) : t^2/u^2 < a*b/(c*d) := by
  have hu := lt_trans hc h1
  have h3 := mul_lt_mul ha (le_of_lt hb) ht (lt_trans ht ha).le
  have h4 := mul_lt_mul h1 h2.le hd hu.le
  apply (div_lt_div_iff₀ (sq_pos_of_pos hu) (mul_pos hc hd)).mpr
  calc
    t^2*(c*d) < t^2*u^2 := by
        rw [pow_two u]
        exact mul_lt_mul_of_pos_left h4 (sq_pos_of_pos ht)
    _ < (a*b)*u^2 := by
        rw [pow_two t]
        exact mul_lt_mul_of_pos_right h3 (sq_pos_of_pos hu)

theorem ninthPower (e a s : ℝ) (he : 0 < e) (ha : 0 < a) (hs : 0 < s) :
    (e^3/a)^2 / (s^2/e^6)^2 = (e^2)^9/(a^2*s^4) := by
  field_simp


theorem twoRegimes (p r : ℝ) :
    (p+r)^2*r^4 ≤ 2*(p^2*r^4+r^6) := by
  linarith only [mul_nonneg (sq_nonneg (p-r)) (show 0 ≤ r^4 by positivity)]

theorem eitherRegime (x y k : ℝ) (h : k ≤ 2*(x+y)) :
    k/4 ≤ x ∨ k/4 ≤ y := by
  rcases le_total x y with u | u
  · exact Or.inr (by linarith)
  · exact Or.inl (by linarith)

theorem finiteExample (n z : ℝ) (hn : 0 < n) :
    ((1-z)/n+z/n^2)*n^2 = n*(1-z)+z := by field_simp

theorem fullLikelihood (n z : ℝ) (hn : 0 < n) (hz : 0 < z) :
    (((1-z)/n+z/n^2)/(z/n^2))^2=((n*(1-z)+z)/z)^2 := by
  field_simp


theorem boxTolerance (b p h a : ℝ) (hb : 0 ≤ b) (hp : 0 ≤ p)
    (hq : 0 ≤ a) (k : a ≤ p+b) :
    h-4*b-2*(p+b)-(p+b)^2 ≤ h-2*a-a^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr k) (show 0 ≤ p+b+a by linarith)]

end Scales

section Controls

theorem scalarSpin (r s : ℝ) : ((1+r)/2)*((1+s)/2)+((1-r)/2)*((1-s)/2)
    = (1+r*s)/2 := by ring

theorem oddResponse (a : ℝ) (h : a = -a) : a = 0 := by linarith

theorem sawHalf (r a : ℝ) :
    r*(1-a)^2+r*(1-a)^2=2*r*(1-a)^2 := by ring

theorem covarianceBound (x : ℝ) (hx : 0 ≤ x) :
    (1-x)^2 ≤ 1+x^2 := by linarith

theorem chainScale (j d m : ℝ) (hj : 0 < j) (hm : 1 < m)
    (h : j*m^4 = d) : j*m < d/m := by
  have hm0 : 0 < m := by linarith
  have hs : 1 < m^2 := by nlinarith
  apply (lt_div_iff₀ hm0).mpr
  rw [← h]
  have h1 := mul_lt_mul_of_pos_left hs (show 0 < j*m^2 by positivity)
  linarith only [h1]

theorem oscillator (u : ℝ) : 8*u^2 = 2*(4*u^2) := by ring

theorem magneticStrict (a b : ℝ) (ha : 0 < a) (hb : 0 < b) (h : a ≠ b) :
    4*a*b/(a+b)^2 < 1 := by
  apply (div_lt_one (by positivity)).mpr
  nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr h)]

theorem fluxRatio : (2:ℝ)^6/3^3=64/27 := by norm_num

theorem loopZero : 2-40*(1/20:ℝ)=0 := by norm_num

theorem tracePair (x : ℝ) :
    (1+3*x)*(1+3*x^3)-(1+3*x^2)^2 = 3*x*(1-x)^2 := by ring

theorem twoClockDerivative (p q a b : ℝ) (h : p+q=1) :
    -2*(p*a^2+q*b^2-(p*a+q*b)^2) = -2*p*q*(a-b)^2 := by
  have hp : q = 1-p := by linarith
  rw [hp]
  ring

end Controls
section Local

theorem tentSplit (x k n : ℝ) (hn : 0 < n) :
    (1-(x-k)/n) + (1-(k+n-x)/n) = 1 := by field_simp; ring

theorem eightSteps (a b c d e f g h : ℝ) :
    (a-b)+(b-c)+(c-d)+(d-e)+(e-f)+(f-g)+(g-h)+(h-a)=0 := by ring

theorem amplitudeGain (p e m : ℝ) (hp : p ≤ 128*e) (he : e ≤ m) :
    p/128 ≤ m := by linarith

theorem tailBound (p q h z : ℝ) (hp : 0 ≤ p) (hk : p ≤ 1)
    (k : h ≤ 2*p+p^2+q) (hz : q ≤ z) : (h-z)/3 ≤ p := by nlinarith

theorem signedTruncation (a b : ℝ) (h : 0 ≤ b) (g : b ≤ a) :
    b^2 ≤ a*b := by nlinarith

theorem pairVariation (a b c d : ℝ) (h : 0 ≤ c) (h1 : c ≤ a)
    (h2 : b ≤ 0) (h3 : d ≤ 0) : c^2 ≤ (a-b)*(c-d) := by
  have hh : c ≤ a-b := by linarith
  have hk : c ≤ c-d := by linarith
  rw [pow_two]
  exact mul_le_mul hh hk h (le_trans h hh)

theorem eighthResolvent (a b c d e f g h : ℝ) :
    (7*a+6*b+5*c+4*d+3*e+2*f+g)/8 -
    (7*b+6*c+5*d+4*e+3*f+2*g+h)/8 =
    a-(a+b+c+d+e+f+g+h)/8 := by ring

theorem eighthNorm : (7+6+5+4+3+2+1:ℝ)/8=7/2 := by norm_num

theorem finiteCovariance (a b c d e f g h i j k l m n o p : ℝ) :
    let x := (i+j+k+l+m+n+o+p)/8
    (a*(i-x)+b*(j-x)+c*(k-x)+d*(l-x)+e*(m-x)+f*(n-x)+g*(o-x)+h*(p-x))/8 =
    (a*i+b*j+c*k+d*l+e*m+f*n+g*o+h*p)/8 -
    ((a+b+c+d+e+f+g+h)/8)*x := by
  dsimp
  ring

theorem clippedPairing (x p z : ℝ) (hz : p ≤ 128*x) (h : x/16 ≤ 2*z) :
    p/4096 ≤ z := by linarith

theorem firstWindow (p low hi zero : ℝ)
    (h : p ≤ low+hi+zero) (k : hi+zero ≤ p/2) :
    p/2 ≤ low := by linarith

theorem secondWindow (p low hi zero : ℝ)
    (h : p ≤ (7/2)*low+hi+zero) (k : hi+zero ≤ p/2) :
    p/7 ≤ low := by linarith

theorem frequencyTail (x y n c : ℝ) (kn : 0 < n) (h : 16*x^2*n^2 ≤ y^2)
    (h1 : y^2 ≤ c^2) : x^2 ≤ c^2/(16*n^2) := by
  apply (le_div_iff₀ (by positivity)).mpr
  linarith

end Local

section Growing

theorem twoTailTerms (x y h : ℝ) (g : h ≤ 2*x+y) : h/4 ≤ x ∨ h/2 ≤ y := by
  rcases le_total (h/4) x with a | a
  · exact Or.inl a
  · exact Or.inr (by linarith)

theorem massAfterWitness (u a : ℝ) (ha : 0 < a)
    (h : a^2 ≤ 1024*u*a) : a/1024 ≤ u := by
  have hh : a ≤ 1024*u := by
    apply le_of_mul_le_mul_right _ ha
    nlinarith only [h]
  linarith

theorem successSubmeasure (p q k x : ℝ) (h : x ≤ p) (g : x ≤ k*q) :
    x ≤ min p (k*q) := le_min h g

theorem clippedThresholdCost (k h x c : ℝ) (hx : 0 ≤ x) (h0 : 1 ≤ k)
    (g : h ≤ c+2*x+k*x^2) : h-c ≤ 2*(k*x)+(k*x)^2 := by
  have hm : x ≤ k*x := by nlinarith only [mul_nonneg hx (sub_nonneg.mpr h0)]
  have hs := mul_le_mul_of_nonneg_left hm (le_trans hx hm)
  linarith only [g,hm,hs]

end Growing

end Thermal181


#print axioms Thermal181.freeFace
#print axioms Thermal181.spliceVariation
#print axioms Thermal181.subtractPlateau
#print axioms Thermal181.foldedMonotone
#print axioms Thermal181.squaredDifference
#print axioms Thermal181.circularOrigin
#print axioms Thermal181.correctedSum
#print axioms Thermal181.baseFourier
#print axioms Thermal181.halfCosine
#print axioms Thermal181.contactRestored
#print axioms Thermal181.twoBridgeSum
#print axioms Thermal181.nonzeroContact
#print axioms Thermal181.mixedHeatWeight
#print axioms Thermal181.doubledUpper
#print axioms Thermal181.cosineOrder
#print axioms Thermal181.cosinePositive
#print axioms Thermal181.freqDenominator
#print axioms Thermal181.cellOwnership
#print axioms Thermal181.spatialWeight
#print axioms Thermal181.twoWeights
#print axioms Thermal181.rectangularReadout
#print axioms Thermal181.frequencyCost
#print axioms Thermal181.crossCancel
#print axioms Thermal181.exchangeProduct
#print axioms Thermal181.affinitySymmetry
#print axioms Thermal181.overlapToAffinity
#print axioms Thermal181.twoTruePairs
#print axioms Thermal181.matchedSigns
#print axioms Thermal181.decoderConflict
#print axioms Thermal181.bayesPair
#print axioms Thermal181.singleCut
#print axioms Thermal181.clippedSuccess
#print axioms Thermal181.rootSubmeasure
#print axioms Thermal181.localWeight
#print axioms Thermal181.spectralThreshold
#print axioms Thermal181.plotArea
#print axioms Thermal181.momentArea
#print axioms Thermal181.plateauSplit
#print axioms Thermal181.fourthTriangle
#print axioms Thermal181.binCharge
#print axioms Thermal181.trueTrim
#print axioms Thermal181.shellExpansion
#print axioms Thermal181.crossedDensity
#print axioms Thermal181.correctDensity
#print axioms Thermal181.unionFour
#print axioms Thermal181.pairedLikelihood
#print axioms Thermal181.ninthPower
#print axioms Thermal181.twoRegimes
#print axioms Thermal181.eitherRegime
#print axioms Thermal181.finiteExample
#print axioms Thermal181.fullLikelihood
#print axioms Thermal181.boxTolerance
#print axioms Thermal181.scalarSpin
#print axioms Thermal181.oddResponse
#print axioms Thermal181.sawHalf
#print axioms Thermal181.covarianceBound
#print axioms Thermal181.chainScale
#print axioms Thermal181.oscillator
#print axioms Thermal181.magneticStrict
#print axioms Thermal181.fluxRatio
#print axioms Thermal181.loopZero
#print axioms Thermal181.tracePair
#print axioms Thermal181.twoClockDerivative
#print axioms Thermal181.tentSplit
#print axioms Thermal181.eightSteps
#print axioms Thermal181.amplitudeGain
#print axioms Thermal181.tailBound
#print axioms Thermal181.signedTruncation
#print axioms Thermal181.pairVariation
#print axioms Thermal181.eighthResolvent
#print axioms Thermal181.eighthNorm
#print axioms Thermal181.finiteCovariance
#print axioms Thermal181.clippedPairing
#print axioms Thermal181.firstWindow
#print axioms Thermal181.secondWindow
#print axioms Thermal181.frequencyTail
#print axioms Thermal181.twoTailTerms
#print axioms Thermal181.massAfterWitness
#print axioms Thermal181.successSubmeasure
#print axioms Thermal181.clippedThresholdCost
