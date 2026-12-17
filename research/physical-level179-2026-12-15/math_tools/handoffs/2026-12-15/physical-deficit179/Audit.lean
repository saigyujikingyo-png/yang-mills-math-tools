import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/- Deficit 179. Finite algebra, including the sign, the moving pair,
   the scalar projection costs and the two compression losses. -/
namespace Deficit179
open Finset

section Original

theorem orderedAndSwapped (a b : ℝ) : (a-b)-(b-a)=2*(a-b) := by ring

theorem resolventMinimum (u x t : ℝ) (ht : 0 ≤ t) :
    (u-x)^2+t*u^2=t*x^2/(1+t)+(1+t)*(u-x/(1+t))^2 := by
  have h : 0 < 1+t := by linarith
  field_simp
  ring

theorem velocitySum {ι : Type*} (s : Finset ι) (f : ι → ℝ) (t : ℝ)
    (ht : 0 < t) (hf : ∑ i ∈ s, (f i)^2=t) :
    ∑ i ∈ s, (f i/t)*f i=1 := by
  have h : ∑ i ∈ s, (f i/t)*f i = (∑ i ∈ s, (f i)^2)/t := by
    rw [div_eq_mul_inv, Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro i _
    ring
  rw [h, hf, div_self ht.ne']

theorem exactCross (r f t g : ℝ) (h : r*f=1) (k : t*g=1) :
    r*t*(g-f)=r-t := by
  calc
    _ = r*(t*g)-t*(r*f) := by ring
    _ = _ := by rw [h,k]; ring

theorem gramLower (x y z a : ℝ) :
    x^2+y^2+z^2 ≤ (2+a^2)*(x^2+y^2+z^2) - (x^2+y^2+(a*z)^2) := by
  nlinarith only [sq_nonneg (a*x),sq_nonneg (a*y),sq_nonneg z]

theorem scalarHighCost (a u : ℝ) (hu : 0 ≤ u) (hu' : u ≤ 1) (h : u ≤ a) :
    u/2 ≤ a/(1+a) := by
  have hp : 0 < 1+a := by linarith
  apply (le_div_iff₀ hp).mpr
  nlinarith [mul_le_mul_of_nonneg_right hu' (show 0 ≤ a by linarith)]

theorem palLoss (a : ℝ) (ha : 0 ≤ a) (h : a ≤ 1) :
    1-a ≤ 2*(1-a)/(1+(1-a)) := by
  have hp : 0 < 1+(1-a) := by linarith
  apply (le_div_iff₀ hp).mpr
  nlinarith

theorem DPintervalCount (a : ℝ) (ha : 0 ≤ a) :
    a/4 ≤ 7*a/20-a/32 := by linarith

theorem DPlostMass (a : ℝ) (ha : 0 ≤ a) :
    a/2 ≤ a-a/32-a/16-a/32 := by linarith

theorem DPseparation (x y : ℝ) (hx : 7/8 ≤ x) (hy : y ≤ 1/8) :
    3/4 ≤ x-y := by linarith

theorem DPprojection (q x c : ℝ) (hq : q ≤ x+c) (hx : x ≤ q/4) :
    3*q/4 ≤ c := by linarith

theorem DPtail (a d : ℝ) (h : a^2 ≤ d^2) :
    a^2*d^2 ≤ d^4 := by
  nlinarith only [mul_le_mul_of_nonneg_right h (sq_nonneg d)]

theorem DPgeometric (x : ℝ) (h : 0 ≤ x) :
    x/(1+x) ≤ 1 := by
  have hp : 0 < 1+x := by linarith
  apply (div_le_iff₀ hp).mpr
  linarith

end Original

section Pair

theorem boxMass (a m r s : ℝ) (hm : a/4 ≤ m)
    (hr : r ≤ a/16) (hs : s ≤ a/16) : a/8 ≤ m-r-s := by linarith

theorem partnerStays (u v z t start : ℝ) (hu : u ≤ v)
    (h : v-u ≤ t) (hz : start+t ≤ z) :
    start ≤ z+u-v ∧ z+u-v ≤ z := by constructor <;> linarith

theorem partnerSum (u v z : ℝ) : u+z=v+(z+u-v) := by ring

theorem innerPoint (u v z y : ℝ) (hu : u ≤ y) (hv : y ≤ v) :
    z+u-v ≤ u+z-y ∧ u+z-y ≤ z := by constructor <;> linarith

theorem startMarginal (r t q B : ℝ) (hr : 0 ≤ r)
    (hq : 0 < q) (hB : 1 ≤ B) (h : t ≤ q) : r*t/(B*q) ≤ r := by
  have hq' : 0 < B*q := mul_pos (by linarith) hq
  apply (div_le_iff₀ hq').mpr
  apply mul_le_mul_of_nonneg_left _ hr
  nlinarith

theorem endMarginal (q t z w B : ℝ) (hq : 0 < q)
    (hB : 0 < B) (h : z ≤ B*w) (hz : 0 ≤ z) (ht : t ≤ q) :
    t*z/(B*q) ≤ w := by
  apply (div_le_iff₀ (mul_pos hB hq)).mpr
  nlinarith only [mul_le_mul_of_nonneg_right ht hz, mul_le_mul_of_nonneg_left h hq.le]

theorem crossingDensity (v z p q B : ℝ) (hv : v ≤ B*p) (hz : z ≤ B*q)
    (h : 0 ≤ v) (hk : 0 ≤ B*q) : v*z ≤ B^2*p*q := by
  nlinarith only [mul_le_mul_of_nonneg_left hz h, mul_le_mul_of_nonneg_right hv hk]

theorem collision {ι : Type*} (s : Finset ι) (m : ι → ℝ) (r q : ℝ)
    (h : ∀ j ∈ s, 0 ≤ m j ∧ m j ≤ r)
    (ht : ∑ j ∈ s, m j=q) (hq : 0 < q) :
    (∑ j ∈ s, (m j)^2)/q ≤ r := by
  apply (div_le_iff₀ hq).mpr
  rw [← ht, Finset.mul_sum]
  apply Finset.sum_le_sum
  intro j hj
  nlinarith [(h j hj).1,(h j hj).2]

theorem signalRemains (a m z e : ℝ)
    (hm : a/8 ≤ m) (hz : z ≤ a/32) (he : e ≤ a/32) :
    a/16 ≤ m-z-e := by linarith

theorem maximalPosterior (z p : ℝ) (h : z^2 ≤ p) (hk : p ≤ z) :
    1-z ≤ 1-p ∧ 1-p ≤ 2*(1-z) := by
  constructor
  · linarith
  · nlinarith [sq_nonneg (1-z)]

theorem crossingCost (t q a : ℝ) (ht : 0 ≤ t) (hq : 0 < q)
    (h : t ≤ a*q) : t^2/q ≤ a^2*q := by
  apply (div_le_iff₀ hq).mpr
  nlinarith only [mul_le_mul_of_nonneg_left h ht,
    mul_le_mul_of_nonneg_right h (show 0 ≤ a*q by linarith)]

theorem scoreSign (p r d e f df : ℝ) :
    -((-p*d)*r*f-p*(-r*e)*f+p*r*df)=p*r*((d-e)*f-df) := by ring

theorem localizeInverse (I lo hi L : ℝ) (hI : L ≤ I)
    (h : I ≤ lo+hi) (hk : hi ≤ L/2) : L/2 ≤ lo := by linarith

theorem absorbTail (u v w : ℝ) (h : w ≤ u+v) (k : v ≤ w/2) :
    w/2 ≤ u := by linarith

theorem inverseWindow (u n e : ℝ) (hn : 0 < n) (hu : u ≤ n*e) :
    u/n ≤ e := by
  apply (div_le_iff₀ hn).mpr
  nlinarith

end Pair

section Static

theorem timeLower (b y : ℝ) (h : 1/2 ≤ b+y) (hb : b ≤ 1/4) :
    1/16 ≤ y^2 := by nlinarith

theorem conditionalVariance (a b c : ℝ) :
    (a-c)^2=(a-b)^2+2*(a-b)*(b-c)+(b-c)^2 := by ring

theorem rootCenter (f q v : ℝ) :
    f*(v-q)=(f-q)*(v-q)+q*(v-q) := by ring

theorem rootDecomposition (a f s u : ℝ) :
    a*f=(a-u)*f+u*(f-s)+u*s := by ring

theorem adjointTransport (d e p q r t : ℝ) :
    (d-e)*p-(-q+(r-t)*p)=q+p*((d-r)-(e-t)) := by ring

theorem truncationEstimate (r w R : ℝ) (_hr : 0 ≤ r) (hw : 0 ≤ w) (h : r ≤ R) :
    r*w ≤ R*w := by exact mul_le_mul_of_nonneg_right h hw

theorem staticAbsorb (q f e t : ℝ) (ht : t < 1)
    (h : q ≤ f+e) (he : e ≤ t*q) : q ≤ f/(1-t) := by
  apply (le_div_iff₀ (show 0 < 1-t by linarith)).mpr
  nlinarith

theorem staticContradiction (a t e : ℝ) (ha : 0 < a)
    (h : a ≤ t+e) (he : e ≤ a/2) : 0 < t := by linarith

theorem perturbationCancellation (n u s : ℝ) (hn : 0 < n) :
    2*u*s+n*((u/n-s)^2-(u/n)^2)=n*s^2 := by
  field_simp
  ring

theorem perturbationSum {ι : Type*} (s : Finset ι) (a b : ι → ℝ) :
    ∑ i ∈ s, ((a i+b i)^2-(a i)^2) =
      2*(∑ i ∈ s, a i*b i)+∑ i ∈ s, (b i)^2 := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  ring

theorem lowerMinimum (x n y z : ℝ) (hn : 0 ≤ n) (h : y=x+n*z^2) :
    x ≤ y := by
  nlinarith only [h,mul_nonneg hn (sq_nonneg z)]

theorem rareFirst (n : ℝ) (hn : 0 < n) :
    n^2/n^3=1/n ∧ (n^2)^2/n^3=n := by
  constructor <;> field_simp

theorem transportLower (e a c z : ℝ) (h : a ≤ e+c*z) (he : e ≤ a/2) :
    a/2 ≤ c*z := by linarith

end Static

section Density

theorem tiltCancel (t u : ℝ) (ht : 0 ≤ t) :
    (1/(1+t))*(u*t)+(t/(1+t))*(-u)=0 := by
  have h : 0 < 1+t := by linarith
  field_simp
  ring

theorem holderWeights (t : ℝ) (ht : 0 ≤ t) :
    1/(1+t)+t/(1+t)=1 := by
  have h : 0 < 1+t := by linarith
  field_simp

theorem gaussianCurvature (a y t : ℝ) (ht : 0 ≤ t) :
    ((y-t-a)^2+t*(y+1-a)^2)/(1+t)=(y-a)^2+t := by
  have h : 0 < 1+t := by linarith
  field_simp
  ring

theorem componentVariance (p q : ℝ) :
    p*(1-p)+q*(1-q)-(p+q)*(1-(p+q))=2*p*q := by ring

theorem componentLower (p r t : ℝ) (ht : 0 ≤ t) (h : t ≤ r) (hp : p ≤ 1/2) :
    t/2 ≤ r*(1-p) := by nlinarith

theorem enoughMass (a q e c : ℝ) (ha : 0 ≤ a) (hq : q ≤ a/64)
    (he : e ≤ a/16) (hc : c ≤ a/8) :
    a/2 ≤ a-e-4*q-a/8-c := by linarith

theorem firstHalf (p r s B : ℝ) (h : p/2 ≤ r) (hs : s ≤ B*p)
    (hb : 0 ≤ B) : s ≤ 2*B*r := by nlinarith

theorem marginCount (a k n : ℝ) (ha : a ≤ k) (hn : 2*n ≤ a/2) :
    a/2 ≤ k-2*n := by linarith

theorem unitLost (r a : ℝ) (h : r ≤ 1/2) (ha : 0 ≤ a) :
    a/2 ≤ a*(1-r) := by nlinarith

theorem twoMeans (a b m : ℝ) :
    (a-b)^2/2 ≤ (a-m)^2+(b-m)^2 := by
  nlinarith only [sq_nonneg (a+b-2*m)]

theorem coordinateRetained (t s : ℝ) (ht : 1/3 ≤ t) (hs : s ≤ 2/12) :
    1/6 ≤ t-s := by linarith

theorem sumThreshold (x y d : ℝ) (h : d ≤ x+y) :
    d/2 ≤ x ∨ d/2 ≤ y := by
  by_cases hx : d/2 ≤ x
  · exact Or.inl hx
  · exact Or.inr (by linarith)

theorem projectedTail (s t n a : ℝ) (h : a ≤ s) (k : s ≤ t*n) (hn : 0 < n) :
    a/n ≤ t := by
  apply (div_le_iff₀ hn).mpr
  linarith

theorem doubleCompression (g a b t : ℝ)
    (hg : t ≤ g) (ha : 0 ≤ a) (hb : 0 ≤ b) (h : a+b ≤ t/2) :
    t/2 ≤ g-a ∧ t/2 ≤ g-b := by constructor <;> linarith

theorem traceDiscard {ι : Type*} (s : Finset ι) (a : ι → ℝ) (c : ℝ)
    (h : ∀ i ∈ s, c ≤ a i) :
    (s.card : ℝ)*c ≤ ∑ i ∈ s, a i := by
  calc
    _ = ∑ _i ∈ s, c := by simp
    _ ≤ _ := Finset.sum_le_sum h

theorem conditionalDerivative (p h d f m : ℝ) (hp : 0 < p) :
    (p*f-p*h)/p - (p*m)*(-p*d)/p^2 = f-(h-m*d) := by
  field_simp
  ring

theorem windowSignal (a b c t : ℝ) (h : 3/4 ≤ a+b+c+t)
    (ha : a ≤ 1/16) (hb : b ≤ 1/16) (hc : c ≤ 1/8) :
    1/2 ≤ t := by linarith

theorem oneDensityPayment (m a d : ℝ) (h : 1/4 ≤ a*(m*d)) (hm : 0 < m*d) :
    (1/4)/(m*d) ≤ a := by
  apply (div_le_iff₀ hm).mpr
  exact h

theorem staticArea (a g t : ℝ) (h : a ≤ g+t) (hg : g ≤ a/4) :
    3*a/4 ≤ t := by linarith

end Density

section Controls

theorem compactGram (x : ℝ) : x^2-x^2=0 := by ring

theorem traceConvex (z : ℝ) :
    (1+3*z)*(1+3*z^3)-(1+3*z^2)^2=3*z*(1-z)^2 := by ring

theorem twoLoop : (2:ℝ)-40*(1/20)=0 := by ring

theorem uvDiagonal (x y v : ℝ) (h : x^2+y^2=1) :
    v*x^2+v*y^2=v := by
  rw [← mul_add,h,mul_one]

end Controls
end Deficit179


#print axioms Deficit179.orderedAndSwapped
#print axioms Deficit179.resolventMinimum
#print axioms Deficit179.velocitySum
#print axioms Deficit179.exactCross
#print axioms Deficit179.gramLower
#print axioms Deficit179.scalarHighCost
#print axioms Deficit179.palLoss
#print axioms Deficit179.DPintervalCount
#print axioms Deficit179.DPlostMass
#print axioms Deficit179.DPseparation
#print axioms Deficit179.DPprojection
#print axioms Deficit179.DPtail
#print axioms Deficit179.DPgeometric
#print axioms Deficit179.boxMass
#print axioms Deficit179.partnerStays
#print axioms Deficit179.partnerSum
#print axioms Deficit179.innerPoint
#print axioms Deficit179.startMarginal
#print axioms Deficit179.endMarginal
#print axioms Deficit179.crossingDensity
#print axioms Deficit179.collision
#print axioms Deficit179.signalRemains
#print axioms Deficit179.maximalPosterior
#print axioms Deficit179.crossingCost
#print axioms Deficit179.scoreSign
#print axioms Deficit179.localizeInverse
#print axioms Deficit179.absorbTail
#print axioms Deficit179.inverseWindow
#print axioms Deficit179.timeLower
#print axioms Deficit179.conditionalVariance
#print axioms Deficit179.rootCenter
#print axioms Deficit179.rootDecomposition
#print axioms Deficit179.adjointTransport
#print axioms Deficit179.truncationEstimate
#print axioms Deficit179.staticAbsorb
#print axioms Deficit179.staticContradiction
#print axioms Deficit179.perturbationCancellation
#print axioms Deficit179.perturbationSum
#print axioms Deficit179.lowerMinimum
#print axioms Deficit179.rareFirst
#print axioms Deficit179.transportLower
#print axioms Deficit179.tiltCancel
#print axioms Deficit179.holderWeights
#print axioms Deficit179.gaussianCurvature
#print axioms Deficit179.componentVariance
#print axioms Deficit179.componentLower
#print axioms Deficit179.enoughMass
#print axioms Deficit179.firstHalf
#print axioms Deficit179.marginCount
#print axioms Deficit179.unitLost
#print axioms Deficit179.twoMeans
#print axioms Deficit179.coordinateRetained
#print axioms Deficit179.sumThreshold
#print axioms Deficit179.projectedTail
#print axioms Deficit179.doubleCompression
#print axioms Deficit179.traceDiscard
#print axioms Deficit179.conditionalDerivative
#print axioms Deficit179.windowSignal
#print axioms Deficit179.oneDensityPayment
#print axioms Deficit179.staticArea
#print axioms Deficit179.compactGram
#print axioms Deficit179.traceConvex
#print axioms Deficit179.twoLoop
#print axioms Deficit179.uvDiagonal

namespace Deficit179

theorem pairCount (a m s k : ℝ) (ha : 0 ≤ a) (hm : 7*a/20 ≤ m)
    (hs : s ≤ a/32) (hk : m-s ≤ 2*k) : a/8 ≤ k := by linarith

theorem complementCut (n a t : ℝ) (ht : 0 < t) (ht' : t ≤ 1)
    (h : t ≤ n*a) : t/2 ≤ (n*a)/(1+n*a) := by
  apply scalarHighCost _ _ ht.le ht' h

theorem retainedSwap (a : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1) :
    (1-a)^2 ≤ 1-a := by nlinarith

theorem intervalPairEnergy (B M D h l : ℝ) (hM : 0 < M) :
    (M*B)*(l/(h*M))*D=B*D*l/h := by
  by_cases hh : h = 0
  · rw [hh]
    simp
  · field_simp

theorem endpointError (x : ℝ) (hx : x^2=2) :
    x/4+1/8 < 1/2 := by nlinarith

theorem traceThree (k a b c : ℝ)
    (ha : a ≤ k/4) (hb : b ≤ k/4) (hc : c ≤ k/4) :
    a+b+c ≤ 3*k/4 := by linarith

theorem commonDimension (k b : ℝ) (h : b ≤ 3*k/4) :
    k/4 ≤ k-b := by linarith

theorem signedLower (s err norm v : ℝ) (he : err ≤ norm)
    (hv : s*norm-err ≤ v) : (s-1)*norm ≤ v := by nlinarith

theorem positiveConstant (x : ℝ) (hx : 0 ≤ x) (h : x^2=2) : 0 < x-1 := by
  nlinarith

theorem signedCompression (x y q b : ℝ) (hx : 0 < x) (hb : 0 ≤ b)
    (h : b*x ≤ y) (hu : y^2 ≤ q*x) : b^2*x ≤ q := by
  have he : (b*x)^2 ≤ y^2 := by
    nlinarith [mul_nonneg hb hx.le]
  apply (mul_le_mul_iff_left₀ hx).mp
  nlinarith

end Deficit179

#print axioms Deficit179.pairCount
#print axioms Deficit179.complementCut
#print axioms Deficit179.retainedSwap
#print axioms Deficit179.intervalPairEnergy
#print axioms Deficit179.endpointError
#print axioms Deficit179.traceThree
#print axioms Deficit179.commonDimension
#print axioms Deficit179.signedLower
#print axioms Deficit179.positiveConstant
#print axioms Deficit179.signedCompression

