import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Window199

/- Open rectangle tests. -/







theorem massScale (n k t u : ℝ) :
    n*(k*t*u/5120)/2 = n*k*t*u/10240 := by ring

theorem dualBound (w s t : ℝ) (h : w^2 ≤ s*t) (ht : t = 1) :
    w^2 ≤ s := by simpa [ht] using h

theorem shiftJoint (j a b D u : ℝ) (hj : j ≥ D-4*u) (ha : a+b-j ≥ -u) :
    a+b ≥ D-5*u := by linarith

theorem bothMiss (a b D u : ℝ) (hu : 0 < u)
    (ha : a < D/2-3*u) (hb : b < D/2-3*u) : a+b < D-5*u := by linarith

theorem densityTelescope (j x y xy : ℝ) (a : j = x+y-xy) :
    x+y = j+xy := by linarith

theorem oddsEliminate (v11 v12 v21 v22 x1 x2 y1 y2 : ℝ) :
    (v11-x1-y1)+(v22-x2-y2)-(v12-x1-y2)-(v21-x2-y1)
     = v11+v22-v12-v21 := by ring

theorem pairing (f g h k D u : ℝ) (a : f ≥ D/2-3*u)
    (b : g ≥ D/2-3*u) (c : h ≤ u) (d : k ≤ u) :
    f+g-h-k ≥ D-8*u := by linarith

theorem lowerReference (m n x y : ℝ) (hx : m ≤ n) :
    x-y-m ≥ x-y-n := by linarith

theorem anchoredError (t s d : ℝ) (a : t ≥ d) (b : s ≤ 1) :
    t-s ≥ d-1 := by linarith

theorem finiteDeletion (a b n c : ℝ) (x : a ≤ n*c) (y : b ≤ n*c) :
    n-a-b ≥ (1-2*c)*n := by linarith

theorem subtableScale (n d D u : ℝ) (a : n ≤ D/2-5*u) (b : d = D/2-3*u) :
    n+u-d ≤ -u := by linarith

theorem noisyAssignment (n d u t : ℝ) (a : n+u-d ≤ -u) (b : t < u/2) :
    n+u-d+2*t < 0 := by linarith

theorem strictlyDominant (n d u l h : ℝ)
    (a : n < d-u-(h-l)) : n+u+h < d+l := by linarith

theorem rankThreshold (v e c h l : ℝ)
    (a : e*l ≤ v) (b : v ≤ h*c) : e*l ≤ h*c := by linarith

theorem eliminateBridge (p m q v n b bx bybase mu : ℝ)
    (hv : 0 < v) (hm : 0 < m) (hn : 0 < n) (hb : 0 < b)
    (hx : 0 < bx) (hy : 0 < bybase) (hmu : 0 < mu) :
    (p*m*q/v) * ((v/(n*b))/(bx*m/(mu*bybase))) =
      (p*mu/(n*bx)) * (bybase*q/b) := by field_simp

theorem eliminateOne (p m v n b bx mu : ℝ) (hv : 0 < v) (hm : 0 < m)
    (hn : 0 < n) (hb : 0 < b) (hx : 0 < bx) (hmu : 0 < mu) :
    (p*m/v) * ((v/(n*b))/(bx*m/(mu*b))) = p*mu/(n*bx) := by field_simp

theorem averageBack (m bx : ℝ) (hx : 0 < bx) :
    bx*(m/bx) = m := by field_simp

theorem massNormal (bybase m : ℝ) (h : 0 < bybase) : bybase*m/bybase = m := by
  field_simp

theorem scoreAcross (t w d u : ℝ) (a : t ≥ d/2-3*u) (b : t-w ≤ u) :
    w ≥ d/2-4*u := by linarith

theorem trueLog (r t d u : ℝ) (a : t ≥ d/2-4*u) (b : r-t ≥ -u) :
    r ≥ d/2-5*u := by linarith

theorem internalCheck (f g h k D u : ℝ) (a : f ≥ D/2-4*u)
    (b : g ≥ D/2-4*u) (c : h ≤ u) (d : k ≤ u) :
    f+g-h-k ≥ D-10*u := by linarith

theorem nestedInformation (a b c d t u : ℝ) (h : t ≥ d/2-5*u)
    (ha : a ≥ -u) (hb : b ≥ -u) (hc : c ≥ -u) :
    t+a+b+c ≥ d/2-8*u := by linarith

theorem pushLeft (ai aj w u v t k : ℝ) (hj : 0 < aj) (hk : 0 < k)
    (hu : 0 < u) (ht : 0 < t) :
    u*v/k * (ai*w/(aj*u)) = (ai*t/(aj*k)) * (w*v/t) := by field_simp

theorem changeRight (ai aj a b r s t : ℝ) (hj : 0 < aj)
    (hb : 0 < b) (hr : 0 < r) (hs : 0 < s) :
    (ai*a/r)*t/((aj*b/s)*s) = ai/aj*(a/b)*(t/r) := by field_simp

theorem pushRight (ai aj a b p r t k : ℝ) (hj : 0 < aj)
    (ha : 0 < a) (hb : 0 < b) (hr : 0 < r) (hk : 0 < k) :
    p*r/a*(ai/aj*(a/b)*(t/r)) = (ai*k/(aj*b))*(p*t/k) := by field_simp

theorem colorBudget (l r c u v : ℝ) (hc : 0 ≤ c)
    (h : u+v ≤ 1) (hl : l ≤ c*u) (hr : r ≤ c*v) :
    l+r ≤ c := by nlinarith

theorem jointCost (a b c d k : ℝ) (h : a+b ≤ c) (hd : d ≤ k) :
    a+b+d ≤ c+k := by linarith

theorem tinySquares (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    x^2+y^2 ≤ (x+y)^2 := by nlinarith

theorem powerCost (t : ℝ) (h : t ≤ 1/2) : 1 ≤ 2*(1-t) := by linarith

theorem uncoveredRank (k n h e a : ℝ) (h1 : (k-n)*h^2 ≤ a)
    (h2 : a ≤ e) : (k-n)*h^2 ≤ e := by linarith

theorem diagonalTail (x y d : ℝ) (h : y ≤ x) (hd : 0 ≤ d) :
    d*y ≤ d*x := mul_le_mul_of_nonneg_left h hd

theorem cylinderError (a b c d x : ℝ) (ha : a ≤ x) (hb : b ≤ x)
    (hc : -x ≤ c) (hd : -x ≤ d) : a+b-c-d ≤ 4*x := by linarith

theorem anchoredSuppression (q y m z c a : ℝ) (h : y ≥ m-c)
    (hz : z ≤ m+a) (hx : q = y-a) : q ≥ z-c-2*a := by linarith


open Finset

theorem disjointColors {α : Type*} (s : Finset α) (a b : α → ℝ)
    (p : α → ℝ) (c : ℝ)
    (h : ∀ i ∈ s, a i + b i ≤ c * p i) (hp : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, a i) + (∑ i ∈ s, b i) ≤ c := by
  calc
    _ = ∑ i ∈ s, (a i + b i) := (sum_add_distrib).symm
    _ ≤ ∑ i ∈ s, c * p i := sum_le_sum h
    _ = c := by rw [← mul_sum, hp, mul_one]

theorem carryRows {α : Type*} (s : Finset α) (L R U V : α → ℝ)
    (h : ∀ i ∈ s, L i + R i ≤ U i + V i) :
    (∑ i ∈ s, L i) + (∑ i ∈ s, R i) ≤
    (∑ i ∈ s, U i) + (∑ i ∈ s, V i) := by
  rw [← sum_add_distrib, ← sum_add_distrib]
  exact sum_le_sum h

theorem stoppingLoss {α : Type*} (s : Finset α)
    (old left right : α → ℝ) (h : ∀ i ∈ s, left i + right i ≤ old i)
    (budget : ℝ) (p : (∑ i ∈ s, old i) ≤ budget) :
    (∑ i ∈ s, left i) + (∑ i ∈ s, right i) ≤ budget := by
  rw [← sum_add_distrib]
  exact le_trans (sum_le_sum h) p

theorem priceExpansion (z y h u x : ℝ) :
    (z+(h-1))/2 + y*h*u + (x-y)*(u/2+4*y)*h^2 =
    ((z+h-1)/2+4*y*(x-y)*h^2) + (y*h+(x-y)/2*h^2)*u := by ring

theorem harmonicPredictor (v y : ℝ) :
    (1+4*y)^2*v - 8*y*(1+4*y)*v + 16*y^2*v = v := by ring

theorem localMoment (u v : ℝ) : (u+v)^2 ≤ 2*(u^2+v^2) := by
  nlinarith only [sq_nonneg (u-v)]

theorem covarianceSign (u v : ℝ) : 4*u*v ≤ (u+v)^2 := by
  nlinarith only [sq_nonneg (u-v)]

theorem harmonicPrice (s y q : ℝ) (hq : 0 < q) (h : q=1+4*y) :
    (1/q-1)/2+4*y*(s-y)/q^2+2*(y/q+(s-y)/(2*q^2))=(s-y)/q := by
  subst q
  field_simp
  ring

theorem optimizerCost (s : ℝ) (hs : 1/4 < s) :
    (s-(4*s-1)/8)/((1+4*s)/2) = 1/4 := by
  have h : 0 < 1+4*s := by linarith
  field_simp
  ring

theorem twoSeparate (a b D u : ℝ) (ha : a ≤ D/8-2*u)
    (hb : b ≤ D/8-2*u) : a+b ≤ D/4-4*u := by linarith

theorem fourRows (a b D u : ℝ) (h : a+b ≤ D/4-4*u) :
    4*(a+b) ≤ D-16*u := by linarith

theorem roundingPrice (a b x y D u : ℝ) (ha : x ≤ a+u) (hb : y ≤ b+u)
    (h : a+b ≤ D/4-6*u) : x+y ≤ D/4-4*u := by linarith

theorem failureThreshold (D u z p w : ℝ) (hz : z ≤ u)
    (h : (D-5*u-z)*p ≤ u) (hw : w ≤ u) :
    (D-5*u-z)*(1-p)-w ≥ D-8*u := by linarith

theorem costContradiction (D u p q : ℝ)
    (hu : 0 < u) (hp : p ≥ D-8*u) (hq : q ≤ D-15*u) : q < p := by linarith

theorem afterSelection (d u p : ℝ)
    (h : (d/4-6*u)*p ≤ u) : (d/4-6*u)*(1-p) ≥ d/4-7*u := by linarith

theorem rootStep :
    (4:ℝ)*2048^2*((2:ℝ)^28)/(2:ℝ)^64 < 1/768 := by norm_num

theorem twoCopies (a b : ℝ) :
    2*a*b ≤ a^2 + b^2 := by nlinarith [sq_nonneg (a-b)]

theorem diagonalRoot (t h c : ℝ) (ht : 0 < t) (hh : h ≤ t)
    (hc : c*t^2 ≤ h) : c*t ≤ 1 := by
  apply le_of_mul_le_mul_right _ ht
  nlinarith

theorem rootMarkov (t h c : ℝ) (ht : 1 < t) (hc : h*(1-1/t) ≤ c) :
    h ≤ c/(1-1/t) := by
  have hp : 0 < t := by linarith
  have hn : 0 < 1-1/t := sub_pos.mpr ((div_lt_iff₀ hp).mpr (by linarith))
  exact (le_div_iff₀ hn).mpr hc

theorem keepMass (p d e z : ℝ) (hp : 1-d-e ≤ p) (h : 0 ≤ 1-d-e)
    (hz : p^2 ≤ z) : (1-d-e)^2 ≤ z := by
  nlinarith

theorem keepSquare (c d p f h t : ℝ) (hp : p^2 ≤ f) (ht : 0 ≤ t)
    (hf : f-h ≤ c) (hd : c*t ≤ d) : t*(p^2-h) ≤ d := by
  nlinarith

theorem lostAxes (x y z r : ℝ) (hx : 0 ≤ x) (hy : x+y ≤ r)
    (hz : x+z ≤ r) : x+y+z ≤ 2*r := by linarith

theorem rowPrice (p a b d e : ℝ) (h : p ≤ a+b) (ha : a ≤ d)
    (hb : b ≤ e) : p ≤ d+e := by linarith

#print axioms massScale
#print axioms dualBound
#print axioms shiftJoint
#print axioms bothMiss
#print axioms densityTelescope
#print axioms oddsEliminate
#print axioms pairing
#print axioms lowerReference
#print axioms anchoredError
#print axioms finiteDeletion
#print axioms subtableScale
#print axioms noisyAssignment
#print axioms strictlyDominant
#print axioms rankThreshold
#print axioms eliminateBridge
#print axioms eliminateOne
#print axioms averageBack
#print axioms massNormal
#print axioms scoreAcross
#print axioms trueLog
#print axioms internalCheck
#print axioms nestedInformation
#print axioms pushLeft
#print axioms changeRight
#print axioms pushRight
#print axioms colorBudget
#print axioms jointCost
#print axioms tinySquares
#print axioms powerCost
#print axioms uncoveredRank
#print axioms diagonalTail
#print axioms cylinderError
#print axioms anchoredSuppression
#print axioms disjointColors
#print axioms carryRows
#print axioms stoppingLoss
#print axioms priceExpansion
#print axioms harmonicPredictor
#print axioms localMoment
#print axioms covarianceSign
#print axioms harmonicPrice
#print axioms optimizerCost
#print axioms twoSeparate
#print axioms fourRows
#print axioms roundingPrice
#print axioms failureThreshold
#print axioms costContradiction
#print axioms afterSelection
#print axioms rootStep
#print axioms twoCopies
#print axioms diagonalRoot
#print axioms rootMarkov
#print axioms keepMass
#print axioms keepSquare
#print axioms lostAxes
#print axioms rowPrice

end Window199
