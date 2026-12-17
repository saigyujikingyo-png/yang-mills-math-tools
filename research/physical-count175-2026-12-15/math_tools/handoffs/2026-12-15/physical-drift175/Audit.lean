import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- ED1–160. Only the finite scalar arguments are formalized. -/
noncomputable section
namespace Drift175
open Finset

theorem commonCenter (fPos f₀ fNeg a t : ℝ) :
    (fPos - f₀ + a*t) + (fNeg - f₀ - a*t) = fPos + fNeg - 2*f₀ := by ring

theorem markedStep (B d p : ℝ) (hd : d ≤ B) (hp : p ≤ -128*B) :
    d + p/16 ≤ -7*B := by linarith

theorem markedTrace (x y : ℝ) : x^4 + y^4 ≤ (x^2 + y^2)^2 := by
  nlinarith [sq_nonneg (x*y)]

theorem clipped (x t : ℝ) (ht : 0 ≤ t) :
    max (x - t) 0 ≤ 3*t + max (x - 4*t) 0 := by
  have h₁ := le_max_left (x-4*t) (0:ℝ)
  have h₂ := le_max_right (x-4*t) (0:ℝ)
  exact max_le (by linarith) (by linarith)

theorem startScale (u t a : ℝ) (h : u ≤ 48*a*t) (hp : 0 ≤ a*t) :
    3*a*t*u ≤ 144*a^2*t^2 := by
  nlinarith [mul_le_mul_of_nonneg_left h hp]

theorem splitWeights (w : ℝ) : 3/4*w+w/4=w := by ring

theorem effectiveTilt (a t u v w B u₀ : ℝ)
    (hu : u*v*u = B) (hw : w*u=3/4*u₀) (hp : 0 < u₀) (hd : 0 < w) :
    9*a*t*u*v/w = 12*a*t/u₀*B := by
  rw [← hu]
  field_simp
  linear_combination -12*a*t*u*v * hw

theorem wholeCircle (a t E D DPos DNeg : ℝ)
    (ha : 1 ≤ a) (hE : E ≤ t^2)
    (hd : D ≤ DPos+DNeg+2*E)
    (hp : DPos ≤ 144*a^2*t^2+E) (hm : DNeg ≤ 144*a^2*t^2+E) :
    D ≤ 292*a^2*t^2 := by
  have h : (1:ℝ) ≤ a^2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right h (sq_nonneg t)]

theorem twoWindows (r t x a b : ℝ) (hr : r ≠ 0) :
    r*(x+a*(t/r))+(1-r)*b = r*x+(1-r)*b+a*t := by
  field_simp
  ring

theorem fourWindows (r : ℝ) : (1-r)*(1+r+r^2+r^3) = 1-r^4 := by ring

theorem secantIdentity (x y z c : ℝ) :
    c*z+(1-c)*x-y = c*(z-y)-(1-c)*(y-x) := by ring

theorem windowBalance (K ψ r h : ℝ)
    (hr : 0 < r) (hh : 0 < h) (hk : K=ψ*r^4) :
    K/(h*r^3)+r/h*ψ=2*r*ψ/h := by
  rw [hk]
  field_simp
  ring

theorem tiltExponents :
    (-1:ℚ) + 3/4*(-1/2) = -11/8 ∧
    (-1:ℚ) + 5/4*(4/5) = 0 ∧
    (4:ℚ)-2*(1/2) = 3 ∧
    (4:ℚ)-2*(3/2) = 1 := by norm_num

theorem terminalLayer (A θ u v B : ℝ)
    (hp : 0 ≤ u*v) (hq : u ≤ 48*A*θ) (hB : B = u^2*v) :
    -2*A*u*θ*v ≤ -B/24 := by
  nlinarith [mul_le_mul_of_nonneg_right hq hp]

theorem affinity (fPos f₀ fNeg V : ℝ) :
    -2*(V*f₀ - (V*fPos + V*fNeg)/2) = V*(fPos+fNeg-2*f₀) := by ring

theorem offsetFee (h l lam t D : ℝ) (hD : D ≤ h + 2*l)
    (hl : l ≤ lam*t^2) : D-2*lam*t^2 ≤ h := by linarith

theorem pairCharge (s : ℝ) (hs : 2 ≤ s) :
    (2*s-1)/s ≤ 2 ∧ (2*s-1)/(s*(s-1)) ≤ 3/s := by
  have hp : 0 < s := by linarith
  have hq : 0 < s-1 := by linarith
  constructor
  · field_simp
    linarith
  · field_simp
    linarith

theorem crossWork (b c : ℝ) : c*b + (-b)*c=0 := by ring

theorem crossForm (b c w r : ℝ) :
    (c*w-b*r)^2 = c^2*w^2+b^2*r^2-2*b*c*w*r := by ring

theorem crossCost (b c w r : ℝ) :
    (c*w-b*r)^2 ≤ 2*c^2*w^2+2*b^2*r^2 := by
  nlinarith [sq_nonneg (c*w+b*r)]

theorem response (m Q r b v T U : ℝ) (_hm : 0<m) (hq : 0<Q) (hr : 0<r) :
    (1+v/(r*(Q^2/m)))*T+b*U*Q/(r*(Q^2/m)) =
          (1+m*v/(r*Q^2))*T+m*b*U/(r*Q) := by
  field_simp

theorem gramBound (z G B Q m : ℝ) (hB : 0 < B) (hm : 0 < m) (hG : 0 < G)
    (hz : m*B*z^2 ≤ G*Q) : z^2/G ≤ Q/(m*B) := by
  field_simp
  nlinarith

theorem resolventScale (D x : ℝ) (hd : 1 ≤ D) (hx : 0 ≤ x) :
    x/(1+x) ≤ D*(x/(D+x)) := by
  have hd' : 0 < D := by linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right hd (sq_nonneg x)]

theorem tangent (x y a : ℝ) : a*(y*x-x*y) = 0 := by ring

theorem source (j k φ ψ q p dφ dψ x y : ℝ) :
    -( (-j*q*φ+j*dφ)*k*ψ*y - j*φ*(-k*p*ψ+k*dψ)*x )
    = j*k*((q*φ-dφ)*ψ*y-φ*x*(p*ψ-dψ)) := by ring

theorem pairScale (x y : ℝ) (hx : 0 ≤ x) (hy : x ≤ y) :
    x^2+y^2 ≤ 2*y^2 := by nlinarith

theorem pairedTest (A C L : ℝ) (ha : 0 ≤ A) (hc : 0 ≤ C) (hl : 0 ≤ L)
    (ht : (A/2)^2 ≤ C*A*L) : A ≤ 4*C*L := by
  by_cases hz : A=0
  · rw [hz]
    positivity
  · have hp := lt_of_le_of_ne ha (Ne.symm hz)
    apply le_of_mul_le_mul_left _ hp
    nlinarith

theorem orderedPair (u v tie p : ℝ) (h : u+v-tie=p^2) (he : u=v)
    (ht : 0 ≤ tie) : p^2/2 ≤ u := by linarith

theorem obstacleGap (x p h : ℝ) (hh : 0<h) :
    x^2/h-(2*p*x-h*p^2)=(x-h*p)^2/h := by field_simp; ring

theorem obstacleBound (x p h : ℝ) (hh : 0<h) :
    2*p*x-h*p^2 ≤ x^2/h := by
  apply sub_nonneg.mp
  rw [obstacleGap x p h hh]
  positivity

theorem obstaclePrice (y z a p : ℝ) (hu : z ≤ y+a) (hl : y-a ≤ z) :
    p*y-a*|p| ≤ p*z := by
  rcases le_total 0 p with hp | hp
  · rw [abs_of_nonneg hp]
    nlinarith [mul_le_mul_of_nonneg_left hl hp]
  · rw [abs_of_nonpos hp]
    nlinarith [mul_le_mul_of_nonpos_left hu hp]

theorem obstacleSum {ι : Type*} (s : Finset ι) (d h p : ι → ℝ)
    (hh : ∀ i ∈ s, 0<h i) :
    (∑ i ∈ s, (2*p i*d i-h i*(p i)^2)) ≤ ∑ i ∈ s, (d i)^2/h i := by
  apply sum_le_sum
  exact fun i hi => obstacleBound (d i) (p i) (h i) (hh i hi)

theorem obstacleEnds (p q a b c : ℝ) :
    p*(b-a)+q*(c-b) = -p*a+(p-q)*b+q*c := by ring

theorem crossingPrice (r t : ℝ) : (2*r)^2/t=4*r^2/t := by ring

theorem rankOne (a b k : ℝ) (hb : 0 ≤ b) (hk : 0 ≤ k) :
    -k*a*(a*b) ≤ 0 := by nlinarith [mul_nonneg (mul_nonneg hk hb) (sq_nonneg a)]

theorem varianceLift (x y : ℝ) :
    ((x+y)^2+(x-y)^2)/2=x^2+y^2 := by ring

theorem timePrimitive (m a d : ℝ) :
    -(m*a-a^2)/d = (a-m)*a/d := by ring

theorem frequencyCut (a n j c : ℝ) (ha : 0 ≤ a) (hj : 0<j) (hc : j^2 ≤ c*n) :
    a ≤ c*n*(a/j^2) := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right hc ha]

theorem phaseAverage {ι : Type*} (s : Finset ι) (a b : ℝ) (u : ι → ℝ)
    (hz : ∑ i ∈ s, u i = 0) :
    (∑ i ∈ s, (a+b*u i)^2) = (∑ _i ∈ s, a^2) + ∑ i ∈ s, b^2*(u i)^2 := by
  calc
    _ = ∑ i ∈ s, (a^2 + (2*a*b)*u i + b^2*(u i)^2) := by
        apply sum_congr rfl
        intro i _
        ring
    _ = _ := by rw [sum_add_distrib, sum_add_distrib, ← mul_sum, hz]; ring

theorem reserveCharge (n s k : ℝ) (hs : 2 ≤ s) (hk : 0 ≤ k) (hn : n ≤ 2*s) :
    n*s*(s-1)*k/(s^2*(s-1)^2) ≤ 4*k/s := by
  have hp : 0 < s := by linarith
  have hq : 0 < s-1 := by linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right hn hk,
             mul_le_mul_of_nonneg_right hs hk]

theorem centeredTilt (u v x y : ℝ) (h : u+v = x+y) :
    (u+v)^2 ≤ 2*x^2+2*y^2 := by rw [h]; nlinarith [sq_nonneg (x-y)]

theorem threeErrors (x y z : ℝ) :
    (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (x-z), sq_nonneg (y-z)]

theorem carrierWeights (d c C : ℝ) (hc : 0<c) (hC : 0<C) :
    (d/(c+C))^2*(C+c)=d^2/(c+C) := by field_simp; ring

theorem aggregate (j p : ℝ) (hj : 0≤j) (hp : 0≤p) :
    (j*p+j^2*p^2)/(1+j*p)^2=j*p/(1+j*p) := by
  field_simp

theorem increasingFraction (x y : ℝ) (hx : 0≤x) (h : x≤y) :
    x/(1+x) ≤ y/(1+y) := by
  have hy := hx.trans h
  field_simp
  linarith

theorem orderedCarrier (A C c k : ℝ) (hc : 0<c) (h : c≤C) (hk : 0<k)
    (hb : C≤k*A) : 1/(2*k) ≤ A/(c+C) := by
  have hC := lt_of_lt_of_le hc h
  field_simp
  linarith

theorem quantileLoss (p K : ℝ) (hp : 0≤p) (h : p≤1) (hk : 1≤K) :
    p/(2*K) ≤ (p/K)/(1+p/K) := by
  have hpK : 0<K := by linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left (h.trans hk) hp]


theorem unscaledJac (l t a : ℝ) (hl : 0 < l) :
    l*((t-a)/l) = t-a := by field_simp

theorem signVariance (p : ℝ) : 1-(p-(1-p))^2 = 4*p*(1-p) := by ring

theorem integralSignal (p q x : ℝ) (h : x=p-q) :
    (1-x)*p+(-1-x)*(-q)=p+q-x^2 := by rw [h]; ring

theorem tripleCover (x y a b : ℝ) (h₂ : b-a ≤ y-x)
    (h₃ : a ≤ y) (h₄ : x ≤ b) : 2*x-y ≤ a ∧ b ≤ 2*y-x := by
  constructor
  · linarith
  · linarith

theorem rescaledSpeed (x l t : ℝ) (hl : 0<l) (ht : 0<t) :
    x^2/(t/l) = l*(x^2/t) := by field_simp

theorem windowLoss (d p q u : ℝ) (hd : 0<d) (h : d*p ≤ q) (hq : q ≤ u) :
    p ≤ u/d := by field_simp; linarith


theorem modulateSigns (x y : ℝ) :
    ((x-y)^2 + (x+y)^2 + (-x-y)^2 + (-x+y)^2)/4 = x^2+y^2 := by ring

theorem phaseDifference (x y u v : ℝ) (ha : x^2+y^2=1) (hb : u^2+v^2=1) :
    ((x-u)^2+(y-v)^2+(x+u)^2+(y+v)^2)/2=2 := by nlinarith

theorem rankTraceCost (k s V M L Z : ℝ) (hs : 0<s) (hM : 0<M)
    (hv : V=256*M) :
    k*L^2*V*(k*M)*Z^2/(s*M)^2 = 256*L^2*(k/s)^2*Z^2 := by
  rw [hv]
  field_simp

theorem totalMode (k s x : ℝ) (hk : 0≤k) (hs : 0<s) (h : k≤s) :
    (k/s)^2*x^2 ≤ x^2 := by
  have hr : 0 ≤ k/s := by positivity
  have hu : k/s ≤ 1 := (div_le_one hs).mpr h
  have hr2 : (k/s)^2 ≤ 1 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right hr2 (sq_nonneg x)]

theorem absorbTotal (x a b : ℝ) (h : x^2≤a^2+x*a+b*x^2) (hb : b≤1/4) :
    x^2≤6*a^2 := by
  nlinarith [mul_le_mul_of_nonneg_right hb (sq_nonneg x), sq_nonneg (x-2*a)]

theorem absorbSpatial (x a : ℝ) (h : x^2 ≤ a^2+x*a) :
    x^2 ≤ 3*a^2 := by nlinarith [sq_nonneg (x-a)]

end Drift175
#print axioms Drift175.commonCenter
#print axioms Drift175.markedStep
#print axioms Drift175.markedTrace
#print axioms Drift175.clipped
#print axioms Drift175.startScale
#print axioms Drift175.splitWeights
#print axioms Drift175.effectiveTilt
#print axioms Drift175.wholeCircle
#print axioms Drift175.twoWindows
#print axioms Drift175.fourWindows
#print axioms Drift175.secantIdentity
#print axioms Drift175.windowBalance
#print axioms Drift175.tiltExponents
#print axioms Drift175.terminalLayer
#print axioms Drift175.affinity
#print axioms Drift175.offsetFee
#print axioms Drift175.pairCharge
#print axioms Drift175.crossWork
#print axioms Drift175.crossForm
#print axioms Drift175.crossCost
#print axioms Drift175.response
#print axioms Drift175.gramBound
#print axioms Drift175.resolventScale
#print axioms Drift175.tangent
#print axioms Drift175.source
#print axioms Drift175.pairScale
#print axioms Drift175.pairedTest
#print axioms Drift175.orderedPair
#print axioms Drift175.obstacleGap
#print axioms Drift175.obstacleBound
#print axioms Drift175.obstaclePrice
#print axioms Drift175.obstacleSum
#print axioms Drift175.obstacleEnds
#print axioms Drift175.crossingPrice
#print axioms Drift175.rankOne
#print axioms Drift175.varianceLift
#print axioms Drift175.timePrimitive
#print axioms Drift175.frequencyCut
#print axioms Drift175.phaseAverage
#print axioms Drift175.reserveCharge
#print axioms Drift175.centeredTilt
#print axioms Drift175.threeErrors
#print axioms Drift175.carrierWeights
#print axioms Drift175.aggregate
#print axioms Drift175.increasingFraction
#print axioms Drift175.orderedCarrier
#print axioms Drift175.quantileLoss
#print axioms Drift175.unscaledJac
#print axioms Drift175.signVariance
#print axioms Drift175.integralSignal
#print axioms Drift175.tripleCover
#print axioms Drift175.rescaledSpeed
#print axioms Drift175.windowLoss
#print axioms Drift175.modulateSigns
#print axioms Drift175.phaseDifference
#print axioms Drift175.rankTraceCost
#print axioms Drift175.totalMode
#print axioms Drift175.absorbTotal
#print axioms Drift175.absorbSpatial
