import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/- Finite algebra for the energy readouts. No model of the continuum limit. -/
namespace Energy180
open Finset

section Original

theorem exchangeSign (p q : ℝ) : (p - q) - (q - p) = 2 * (p - q) := by ring

theorem separatePairs (a b c d x y : ℝ) :
    (a+x)+(b-x)=a+b ∧ (c-y)+(d+y)=c+d := by constructor <;> ring

theorem globalOnly (a b c d x : ℝ) (hx : x ≠ 0) :
    (a+x)+b+(c-x)+d=a+b+c+d ∧ (a+x)+b ≠ a+b := by
  constructor
  · ring
  · intro h
    exact hx (by linarith)

theorem peakError (q z : ℝ) (h : z ≤ q) (k : q^2 ≤ z) :
    1-q ≤ 1-z ∧ 1-z ≤ 2*(1-q) := by
  constructor
  · linarith
  · nlinarith [sq_nonneg (1-q)]

theorem additiveSquare (x y : ℝ) :
    (x-y)^2 = x^2+y^2-2*x*y := by ring

theorem recoverSignal (q c l z : ℝ) (h : q-c ≤ z*l) (hc : c ≤ q/2) :
    q/2 ≤ z*l := by linarith

theorem commonCost (s d m q : ℝ) (h : 0 < m) (k : s ≤ m*q/d) (hd : 0 < d) :
    s*d/m ≤ q := by
  apply (div_le_iff₀ h).mpr
  have g := (le_div_iff₀ hd).mp k
  nlinarith

theorem reflectedCenter (t : ℝ) (ht : 0 ≤ t) (k : t ≤ 1) :
    2*(1-t) ≤ 2*(1-t^2) := by nlinarith

theorem symmRms (a b c : ℝ) :
    (a-c)^2 ≤ 2*((a-b)^2+(b-c)^2) := by nlinarith [sq_nonneg (a-2*b+c)]

theorem fixedCount (m e f : ℝ) (h : m ≤ e+f) (he : e ≤ m/2) :
    m ≤ 2*f := by linarith

theorem derivativeCovariance (m x y : ℝ) :
    (x-m)*y - x*(y-1/2) = x/2-m*y := by ring

theorem giniContribution (x y : ℝ) (h : y ≤ x) :
    x - (x+y)/2 = (x-y)/2 ∧ 0 ≤ x-y := by constructor <;> linarith

theorem centeredProduct (x y u v : ℝ) :
    (x-u)*(y-v) = x*y-u*y-v*x+u*v := by ring

theorem qRadius (m e k w d : ℝ) (hm : 0 < m)
    (h : k+w/d ≤ m*e) : (k+w/d)/m ≤ e := by
  apply (div_le_iff₀ hm).mpr
  nlinarith

end Original

section Harmonics

theorem cosineNumerator (a b c : ℝ) :
    (1-a*b)*(1-a*c)-(1-2*a*c+a^2) =
       a*((1+a*b)*c-a-b) := by ring

theorem frequencyGap (a b c d : ℝ) :
    ((1+a*b)*c-a-b)*(1-2*a*d+a^2) -
    ((1+a*b)*d-a-b)*(1-2*a*c+a^2) =
      (c-d)*(1-a^2)*(1-a*b) := by ring

theorem frequencyOrder (a b c d : ℝ) (ha : a^2 ≤ 1) (hb : a*b ≤ 1)
    (h : d ≤ c) (hc : 0 < 1-2*a*c+a^2) (hd : 0 < 1-2*a*d+a^2) :
    ((1+a*b)*d-a-b)/(1-2*a*d+a^2) ≤ ((1+a*b)*c-a-b)/(1-2*a*c+a^2) := by
  apply (div_le_div_iff₀ hd hc).mpr
  have hp := mul_nonneg (mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr ha))
    (sub_nonneg.mpr hb)
  linarith only [frequencyGap a b c d, hp]

theorem denominatorPositive (a c : ℝ) (ha : 0 ≤ a) (hc : c < 1) :
    0 < 1-2*a*c+a^2 := by
  by_cases h : a = 0
  · rw [h]
    norm_num
  · have g : 0 < a := lt_of_le_of_ne ha (Ne.symm h)
    nlinarith only [sq_nonneg (1-a), mul_pos g (sub_pos.mpr hc)]

theorem equalModes (c : ℝ) (h : c < 1) :
    (2*c-1-1)/(1-2*c+1^2) = -1 := by
  have hp : 0 < 1-2*c+1^2 := by linarith
  apply (div_eq_iff hp.ne').mpr
  ring

theorem zeroModeRemoved {ι : Type*} (s : Finset ι) (f w : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, f i ≤ b) (k : ∀ i ∈ s, 0 ≤ w i) :
    ∑ i ∈ s, f i * w i ≤ b * ∑ i ∈ s, w i := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_right (h i hi) (k i hi))

theorem quarterWeights (n : ℝ) :
    n*3^2+(3*n)*(-1)^2 = 3*(4*n) := by ring

theorem pairWeights (n : ℝ) :
    n*4^2+n*(-4)^2 = 8*(4*n) := by ring

theorem splitFaces (a b c d : ℝ) :
    (a+b)/2+(b+c)/2+(c+d)/2+(d+a)/2 = a+b+c+d := by ring

theorem maskedShift (a b c d z : ℝ) (h : a+b = c+d) :
    z*(a-c)+z*(b-d)=0 := by
  calc
    _ = z*(a+b-(c+d)) := by ring
    _ = 0 := by rw [h]; ring

theorem firstHalfVariance (a b c d : ℝ) :
    ((a+b)-(c+d))^2 + ((a+c)-(b+d))^2 =
    2*((a-d)^2+(b-c)^2) := by ring

theorem angularThreshold (q e u r : ℝ) (hu : 0 < u) (h : e ≤ q*u/4)
    (hr : r ≤ e/u) : r ≤ q/4 := by
  have g := (le_div_iff₀ hu).mp hr
  nlinarith

theorem clockMass (x y l q : ℝ) (h : y ≤ q/4) (k : x ≤ q/4)
    (t : q = x+y+l) : q/2 ≤ l := by linarith

theorem retainedPower (u : ℝ) (hu : u ≤ 1/2) (h : 0 ≤ u) :
    1 ≤ (1-u)*(1+2*u) := by nlinarith

theorem lowLoss (x : ℝ) (h : 0 ≤ x) : x/(1+x) ≤ 1 := by
  have hp : 0 < 1+x := by linarith
  apply (div_le_iff₀ hp).mpr
  linarith

end Harmonics

section QuarterKernels

theorem squareSign (a b c d p q : ℝ) :
    ((a-b)*p)*((d-c)*q) = (a-b)*(d-c)*p*q := by ring

theorem oppositeCharges (a b c d p q : ℝ) :
    2*((a-b)*p)*((d-c)*q) ≤ ((a-b)*p)^2+((d-c)*q)^2 := by
  nlinarith only [sq_nonneg ((a-b)*p-(d-c)*q)]

theorem splitComm (a b f : ℝ) : a*f-f*b = (a-b)*f := by ring

theorem gapCost (g a b f : ℝ) (hg : 0 ≤ g) (h : b+g ≤ a) :
    g^2*f^2 ≤ (a*f-f*b)^2 := by
  have k : g^2 ≤ (a-b)^2 := by nlinarith
  nlinarith only [mul_le_mul_of_nonneg_right k (sq_nonneg f)]

theorem averageSplice {ι : Type*} (s : Finset ι)
    (h f g k : ι → ℝ) :
    ∑ i ∈ s, (f i*g i-h i*k i) =
    ∑ i ∈ s, f i*g i - ∑ i ∈ s, h i*k i := by
  rw [Finset.sum_sub_distrib]

theorem conjugateRows (u a z t y : ℝ) (h : a*t=u) :
    a*(t*z-u*y)=u*z-a*u*y := by
  calc
    _ = a*t*z-a*u*y := by ring
    _ = _ := by rw [h]

theorem averageProduct (x y : ℝ) : 2*x*y = x^2+y^2-(x-y)^2 := by ring

theorem translatedNorm (r d t : ℝ) (h : 2*(1-r) ≤ d*t) :
    1-r ≤ d*t/2 := by linarith

theorem diagonalDefect (x y : ℝ) (h : 0 ≤ x) (k : x ≤ y) : x^2 ≤ x*y := by
  nlinarith

theorem rowClamp (x y z : ℝ) (h : x^2 ≤ y+z*x) :
    x^2 ≤ 2*y+z^2 := by nlinarith [sq_nonneg (x-z)]

theorem markedError (a z y t w : ℝ) :
    (a-t)*z = a*z-y+(y-w)+(w-t*z) := by ring

theorem tripleCost (a b c : ℝ) :
    (a+b+c)^2 ≤ 3*(a^2+b^2+c^2) := by
  nlinarith only [sq_nonneg (a-b),sq_nonneg (a-c),sq_nonneg (b-c)]

theorem integratedCutoff {ι : Type*} (s : Finset ι)
    (x y : ι → ℝ) (m : ℝ) (hx : ∑ i ∈ s, (x i)^2=m)
    (hy : ∑ i ∈ s, (y i)^2=m) :
    ∑ i ∈ s, x i*y i ≤ m := by
  have h : ∑ i ∈ s, 2*(x i*y i) ≤ ∑ i ∈ s, ((x i)^2+(y i)^2) := by
    apply Finset.sum_le_sum
    intro i _
    nlinarith only [sq_nonneg (x i-y i)]
  rw [← Finset.mul_sum,Finset.sum_add_distrib,hx,hy] at h
  linarith

theorem overlapRadius (x y z r : ℝ) (h : -r ≤ x-z) (k : x-z ≤ r) :
    (z-y)^2 ≤ 2*(x-y)^2+2*r^2 := by
  have h1 : (x-z)^2 ≤ r^2 := by nlinarith
  nlinarith only [h1,sq_nonneg (2*x-y-z)]

theorem joiningCost (x y z : ℝ) :
    (x-z)^2 ≤ 2*((x-y)^2+(y-z)^2) := by nlinarith [sq_nonneg (x-2*y+z)]

theorem badMass (r q e : ℝ) (hr : 0 < r) (h : q*r^2 ≤ e) :
    q ≤ e/r^2 := (le_div_iff₀ (sq_pos_of_pos hr)).mpr h

theorem balancedScale (a t d : ℝ) (hd : 0 < d) (ht : 0 < t) (h : a*d^2=t^3) :
    a/t=t^2/d^2 := by
  apply (div_eq_div_iff ht.ne' (sq_pos_of_pos hd).ne').mpr
  nlinarith

theorem generatorDefect (g t q v : ℝ)
    (l : (1-t)^2 ≤ g^2*q^2) : (v-t*v)^2 ≤ (g*q*v)^2 := by
  nlinarith only [mul_le_mul_of_nonneg_right l (sq_nonneg v)]

theorem squaredOverlap (a b p : ℝ) : (a-b)^2*p^2 = (a*p-p*b)^2 := by ring

theorem slopeBlock (h a f : ℝ) (hp : 0 < h) (k : f = h*a) :
    f/h = a := by rw [k, mul_div_cancel_left₀ a hp.ne']

theorem oddDerivative (a b z : ℝ) :
    z*b-a*z = (b-a)*z := by ring

theorem skewSwap (a b z : ℝ) : z*(b-a)=(-z)*(a-b) := by ring

theorem shiftRotator (a b z m : ℝ) :
    z*(b-m)-(a-m)*z = z*b-a*z := by ring

theorem rankLoss (m r k p : ℝ) (hm : 0 ≤ m) (hr : r ≤ m/8)
    (hk : k ≤ m/8) (hp : p ≤ m/8) : m/2 ≤ m-r-k-p := by linarith

theorem splitTail (g k c t u : ℝ) (h : g ≤ k+c*t) (h' : k ≤ u/2)
    (g' : u ≤ g) : u/2 ≤ c*t := by linarith

end QuarterKernels

section BoundedScore

theorem clipRate (x y c : ℝ) (h : 0 ≤ x) (hx : x ≤ c) (hy : 0 ≤ y)
    (h' : y ≤ c) : -c ≤ x-y ∧ x-y ≤ c := by constructor <;> linarith

theorem triangularPartition (x : ℝ) : (8*x)+8*(1-x)=8 := by ring

theorem triangularDifference (i j b : ℝ) :
    (8*(i+1/2)/b - 8*(j+1/2)/b) = 8*(i-j)/b := by ring

theorem smoothedCut (u p r : ℝ) (hr : 0 < r)
    (h : r*u ≤ p/2) : u ≤ p/(2*r) := by
  apply (le_div_iff₀ (by linarith : 0 < 2*r)).mpr
  nlinarith

theorem cyclicMean {ι : Type*} (s : Finset ι) (f : ι → ℝ) (b : ℝ) :
    ∑ i ∈ s, (f i-b) = ∑ i ∈ s, f i - (s.card:ℝ)*b := by
  simp only [Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul]

theorem medianBound (a b c m : ℝ) (h : a ≤ c) (g : c ≤ b) :
    (c-m)^2 ≤ (a-m)^2+(b-m)^2 := by
  rcases le_total c m with hm | hm
  · nlinarith [sq_nonneg (b-m)]
  · nlinarith [sq_nonneg (a-m)]

theorem transferBound (x c m a b : ℝ) (h : a ≤ c) (g : c ≤ b) :
    (x-c)^2 ≤ 2*(x-m)^2+2*((a-m)^2+(b-m)^2) := by
  nlinarith only [medianBound a b c m h g,sq_nonneg (x-2*m+c)]

theorem momentCheck : (1:ℝ)/3 - (1/2)^2 = 1/12 := by norm_num

theorem plateauOrder (a b d : ℝ) (hab : a ≤ b) (hd : 0 ≤ d) :
    a-d ≤ b+d := by linarith

theorem probabilityRepair (p x y e t : ℝ) (h : p ≤ x+e) (k : x ≤ y+t) :
    p ≤ y+e+t := by linarith

theorem denseFailure (a x t e q : ℝ) (h : a ≤ x+t+e) (k : x ≤ q)
    (he : e ≤ a/4) (ht : t ≤ a/4) : a/2 ≤ q := by linarith

theorem heatWeight (m c q : ℝ) (h : m ≤ c*q/4) (hc : 0 < c) : m/c ≤ q/4 := by
  apply (div_le_iff₀ hc).mpr
  nlinarith

theorem crossTime (a b m n : ℝ) (ha : 0 ≤ a) (hb : a ≤ b) (h : m ≤ n)
    (hm : 0 ≤ m) : a*m ≤ b*n := by
  exact le_trans (mul_le_mul_of_nonneg_right hb hm)
    (mul_le_mul_of_nonneg_left h (le_trans ha hb))

end BoundedScore

section RedTeam

theorem spectralSplit (x a b : ℝ) :
    (x-a)*(x-b) = x^2-(a+b)*x+a*b := by ring

theorem offDiagonal (x a : ℝ) :
    (x-a)*(x+a) = x^2-a^2 := by ring

theorem tinyTail (n p : ℝ) (k : p*n=1) : p*n^2=n := by
  calc
    _ = p*n*n := by ring
    _ = n := by rw [k]; ring

theorem doubleAxis (b : ℝ) : (b+(-b))/2=0 := by ring

theorem twoLoop : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem strictTrace (z : ℝ) :
    (1+3*z)*(1+3*z^3)-(1+3*z^2)^2=3*z*(1-z)^2 := by ring

theorem oscillatorCount (v n : ℝ) (hv : 0 < v) (hn : 0 < n) :
    3*n*(v-1)/(2*v) < 3*n/2 := by
  apply (div_lt_div_iff₀ (by linarith : 0 < 2*v) (by norm_num : (0:ℝ)<2)).mpr
  linarith

end RedTeam

section Density

theorem centeredKernel (j w z m : ℝ) (hz : z ≠ 0) :
    (j/z-m*(w/z))^2*z^2=(j-m*w)^2 := by
  field_simp

theorem doubledVariance (a b : ℝ) : ((a+b)^2-(a-b)^2)/4=a*b := by ring

theorem scoreVariance (a b m : ℝ) :
    (a-m)*(b-m)=(a-b)^2*(-1/4)+((a+b)/2-m)^2 := by ring

theorem finiteVariation (p x y z : ℝ)
    (h : p ≤ z) (hx : z-x ≤ p/2) (hy : y-x ≤ p/2) :
    p/2 ≤ x ∧ y ≤ 2*x := by constructor <;> linarith

theorem cutCount (m k c p v : ℝ) (hp : 0 < p)
    (h : k ≤ 1+2*v/p) (hv : 4*v ≤ p*(c*m)) (hm : 2 ≤ c*m) :
    k ≤ c*m := by
  have g : 2*v/p ≤ c*m/2 := by
    apply (div_le_iff₀ hp).mpr
    nlinarith
  linarith

theorem unionLength (p w : ℝ) (hp : 0 < p)
    (h : w*(p/2) ≤ 1) : w ≤ 2/p := by
  apply (le_div_iff₀ hp).mpr
  linarith

theorem supportRepair (a e t b : ℝ) (ha : 0 ≤ a)
    (he : e ≤ a/100) (ht : t ≤ a/100) (h : a ≤ b + 5*e + t + a/16) :
    a/2 ≤ b := by linarith

theorem discardedDensity (a m r : ℝ) (hm : m ≠ 0) (hr : r ≠ 0) :
    6*m*r*(a/(96*m*r))=a/16 := by
  field_simp
  ring

theorem prefixFloor (b p y z : ℝ) (hb : 0 < b)
    (h : p ≤ z) (g : z ≤ b*y) : p/b ≤ y := by
  apply (div_le_iff₀ hb).mpr
  nlinarith

theorem fixedCost (r v d c : ℝ) (hr : 0 < r) (hc : 0 ≤ c)
    (h : c/r ≤ v) (hd : v^2 ≤ d) : c^2/r^2 ≤ d := by
  rw [← div_pow]
  have hu : 0 ≤ c/r := div_nonneg hc (le_of_lt hr)
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (add_nonneg hu (le_trans hu h))]

theorem cyclicPair (a b u v : ℝ) :
    (a-b)*(u-v)=a*u+b*v-a*v-b*u := by ring

theorem separatedSigns (u v : ℝ) (hu : u ≤ 0) (hv : v ≤ 0) :
    1 ≤ (1-u)*(1-v) := by
  nlinarith [mul_nonneg_of_nonpos_of_nonpos hu hv]

theorem positiveWindow (s hi lo z : ℝ)
    (h : s ≤ hi + lo + z) (hh : hi ≤ s/4) (hz : z ≤ s/4) :
    s/2 ≤ lo := by linarith

theorem valleys (p r g v : ℝ) (hp : 0 < p) (hg : 0 < g)
    (h : v*g ≤ p*r) : v/p ≤ r/g := by
  apply (div_le_div_iff₀ hp hg).mpr
  nlinarith

end Density

section Polar

theorem singularDefect (s : ℝ) (hs : 0 ≤ s) :
    (s-1)^2 ≤ (s^2-1)^2 := by
  have h : 0 ≤ s*(s+2)*(s-1)^2 :=
    mul_nonneg (mul_nonneg hs (by linarith)) (sq_nonneg _)
  nlinarith only [h]

theorem smallSingular (s : ℝ) (hs : 0 ≤ s) (he : s ≤ 1/2) :
    9/16 ≤ (s^2-1)^2 := by
  have h : s^2 ≤ 1/4 := by nlinarith
  nlinarith only [h,sq_nonneg (s^2-1/4)]

theorem polarSum (u v a b : ℝ) :
    (a*v-u*b)+(a*u-v*b)=(u+v)*(a-b) := by ring

theorem polarCross (s t d a x y : ℝ) (hs : 1/2 ≤ s+t)
    (h : x+y=(s+t)*(d-a)) :
    (d-a)^2 ≤ 8*(x^2+y^2) := by
  have k : 1/4 ≤ (s+t)^2 := by nlinarith
  have e : (x+y)^2=(s+t)^2*(d-a)^2 := by rw [h,mul_pow]
  nlinarith only [e, sq_nonneg (x-y), mul_le_mul_of_nonneg_right k (sq_nonneg (d-a))]

theorem truncatedCost (w j d r z : ℝ) (hz : 0 ≤ z)
    (hd : z ≤ d^2) (hr : z ≤ r^2) :
    w^2*z ≤ 2*(d*j)^2 + 2*r^2*(w-j)^2 := by
  have q : w^2 ≤ 2*j^2+2*(w-j)^2 := by nlinarith [sq_nonneg (w-2*j)]
  nlinarith only [mul_le_mul_of_nonneg_right q hz,
    mul_le_mul_of_nonneg_right hd (sq_nonneg j),
    mul_le_mul_of_nonneg_right hr (sq_nonneg (w-j))]

theorem discardPairs (n r c e : ℝ) (hr : 0 < r) (he : 0 ≤ e)
    (h : n*r^2+e ≤ c*r^2) : n ≤ c := by
  exact le_of_mul_le_mul_right (by linarith : n*r^2 ≤ c*r^2) (sq_pos_of_pos hr)

theorem trimEstimate (y a t : ℝ) :
    (y-t)^2 ≤ 2*(y-a)^2+2*(a-t)^2 := by
  nlinarith [sq_nonneg (y-2*a+t)]

end Polar
end Energy180

#print axioms Energy180.exchangeSign
#print axioms Energy180.separatePairs
#print axioms Energy180.globalOnly
#print axioms Energy180.peakError
#print axioms Energy180.additiveSquare
#print axioms Energy180.recoverSignal
#print axioms Energy180.commonCost
#print axioms Energy180.reflectedCenter
#print axioms Energy180.symmRms
#print axioms Energy180.fixedCount
#print axioms Energy180.derivativeCovariance
#print axioms Energy180.giniContribution
#print axioms Energy180.centeredProduct
#print axioms Energy180.qRadius
#print axioms Energy180.cosineNumerator
#print axioms Energy180.frequencyGap
#print axioms Energy180.frequencyOrder
#print axioms Energy180.denominatorPositive
#print axioms Energy180.equalModes
#print axioms Energy180.zeroModeRemoved
#print axioms Energy180.quarterWeights
#print axioms Energy180.pairWeights
#print axioms Energy180.splitFaces
#print axioms Energy180.maskedShift
#print axioms Energy180.firstHalfVariance
#print axioms Energy180.angularThreshold
#print axioms Energy180.clockMass
#print axioms Energy180.retainedPower
#print axioms Energy180.lowLoss
#print axioms Energy180.squareSign
#print axioms Energy180.oppositeCharges
#print axioms Energy180.splitComm
#print axioms Energy180.gapCost
#print axioms Energy180.averageSplice
#print axioms Energy180.conjugateRows
#print axioms Energy180.averageProduct
#print axioms Energy180.translatedNorm
#print axioms Energy180.diagonalDefect
#print axioms Energy180.rowClamp
#print axioms Energy180.markedError
#print axioms Energy180.tripleCost
#print axioms Energy180.integratedCutoff
#print axioms Energy180.overlapRadius
#print axioms Energy180.joiningCost
#print axioms Energy180.badMass
#print axioms Energy180.balancedScale
#print axioms Energy180.generatorDefect
#print axioms Energy180.squaredOverlap
#print axioms Energy180.slopeBlock
#print axioms Energy180.oddDerivative
#print axioms Energy180.skewSwap
#print axioms Energy180.shiftRotator
#print axioms Energy180.rankLoss
#print axioms Energy180.splitTail
#print axioms Energy180.clipRate
#print axioms Energy180.triangularPartition
#print axioms Energy180.triangularDifference
#print axioms Energy180.smoothedCut
#print axioms Energy180.cyclicMean
#print axioms Energy180.medianBound
#print axioms Energy180.transferBound
#print axioms Energy180.momentCheck
#print axioms Energy180.plateauOrder
#print axioms Energy180.probabilityRepair
#print axioms Energy180.denseFailure
#print axioms Energy180.heatWeight
#print axioms Energy180.crossTime
#print axioms Energy180.spectralSplit
#print axioms Energy180.offDiagonal
#print axioms Energy180.tinyTail
#print axioms Energy180.doubleAxis
#print axioms Energy180.twoLoop
#print axioms Energy180.strictTrace
#print axioms Energy180.oscillatorCount
#print axioms Energy180.centeredKernel
#print axioms Energy180.doubledVariance
#print axioms Energy180.scoreVariance
#print axioms Energy180.finiteVariation
#print axioms Energy180.cutCount
#print axioms Energy180.unionLength
#print axioms Energy180.supportRepair
#print axioms Energy180.discardedDensity
#print axioms Energy180.prefixFloor
#print axioms Energy180.fixedCost
#print axioms Energy180.cyclicPair
#print axioms Energy180.separatedSigns
#print axioms Energy180.positiveWindow
#print axioms Energy180.valleys
#print axioms Energy180.singularDefect
#print axioms Energy180.smallSingular
#print axioms Energy180.polarSum
#print axioms Energy180.polarCross
#print axioms Energy180.truncatedCost
#print axioms Energy180.discardPairs
#print axioms Energy180.trimEstimate
