import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- TU. Finite scalar identities for the proof in README.md.
   No physical transfer, integral or limit is presupposed in this file. -/
noncomputable section
namespace Tube181


-- TU6-8. Counts and energy envelopes.
theorem referenceBudget (v g n j : ℝ) (hv : 0 ≤ v) (hn : 0 ≤ n)
    (hj : 1 ≤ j) (hg : g ≤ (j+1)*n) :
    g*v ≤ 2*(n*v)*j := by
  have h := mul_le_mul_of_nonneg_right hg hv
  nlinarith [mul_nonneg (sub_nonneg.mpr hj) (mul_nonneg hn hv)]

theorem goodHalf (n b t p : ℝ) (hp : 0 < p) (hl : 4*p*b ≤ t)
    (hu : t ≤ 2*p*n) : b ≤ n/2 := by
  nlinarith

theorem dilation (a b : ℝ) : (a+b)^2 ≤ 2*a^2+2*b^2 := by
  linarith [sq_nonneg (a-b)]

theorem dilationCut (β a b : ℝ) (hb : 0 ≤ β) :
    β*(a+b)^2/2 ≤ 2*(β*a^2/2)+β*b^2 := by
  linarith [mul_le_mul_of_nonneg_left (dilation a b) hb]

theorem smallBall (β a b : ℝ) (hp : 0 ≤ β) (hb : β*b^2 ≤ 16) :
    β*(a+b)^2/2 ≤ 2*(β*a^2/2)+16 := by
  linarith [dilationCut β a b hp]

theorem boundaryCost (β n v : ℝ) (hb : β ≤ n) (hv : 0 ≤ v) :
    2*β*v ≤ 2*n*v := by
  linarith [mul_le_mul_of_nonneg_right hb hv]

theorem matchingPower (a b x : ℝ) (m : ℕ) :
    (a*x)^m*b^m=(b*x)^m*a^m := by
  rw [mul_pow, mul_pow]
  ring

theorem energyLedger (u l b c e z : ℝ)
    (hu : u ≤ z+b) (hl : z-c ≤ l) (he : e ≤ 2*(u-l)) :
    e ≤ 2*(b+c) := by linarith

-- TU9-15. Forest differences, relative gauge, and common seam.
theorem twoPaths (p q x y : ℝ) (h : p ≤ x+y) (k : q ≤ x+y) :
    p+q ≤ 2*(x+y) := by linarith

theorem pairRow (r x y : ℝ) (hr : 0 ≤ r) :
    r*(x+y)^2 ≤ 2*r*(x^2+y^2) := by
  linarith [mul_le_mul_of_nonneg_left (dilation x y) hr]

theorem relativeGauge (g h u v : ℝ) (hu : h ≤ g+u) (hv : g ≤ v)
    (h' : u ≤ v) : h ≤ 2*v := by linarith

theorem radialRow (s d f b : ℝ) (hs : 0 ≤ s) (hd : 0 ≤ d)
    (hf : 0 ≤ f) (h : b ≤ d*f) (hsd : s ≤ d) :
    4*s*b ≤ 4*d^2*f := by
  linarith [mul_le_mul_of_nonneg_left h hs,
    mul_le_mul_of_nonneg_right hsd (mul_nonneg hd hf)]

theorem transverseSum (s d f : ℝ) (hs : 0 ≤ s) (h : s ≤ d) (hf : 0 ≤ f) :
    s^2*d*f ≤ d^3*f := by
  have hd : 0 ≤ d := hs.trans h
  have h2 : s^2 ≤ d^2 := by nlinarith
  linarith [mul_le_mul_of_nonneg_right h2 (mul_nonneg hd hf)]

theorem smoothGain (s r d : ℝ) (hs : 0 ≤ s) (hsr : s ≤ r) (hrd : r ≤ d) :
    r^2+s^2 ≤ 2*r*d := by
  have hr := hs.trans hsr
  nlinarith [mul_le_mul_of_nonneg_left hrd hr]

theorem longestAxis (s r d f : ℝ) (hs : 0 ≤ s) (hsr : s ≤ r)
    (hrd : r ≤ d) (hf : 0 ≤ f) :
    (r^2+s^2)*d*f ≤ 2*r*d^2*f := by
  have hd := (hs.trans hsr).trans hrd
  linarith [mul_le_mul_of_nonneg_right (smoothGain s r d hs hsr hrd)
    (mul_nonneg hd hf)]

theorem fifthPower (d β f c : ℝ) (h : β*f ≤ c*d^3) :
    β*(d^2*f) ≤ c*d^5 := by
  linarith [mul_le_mul_of_nonneg_left h (sq_nonneg d)]

theorem sixthPower (d β f c : ℝ) (hd : 0 ≤ d) (h : β*f ≤ c*d^3) :
    β*(d^3*f) ≤ c*d^6 := by
  linarith [mul_le_mul_of_nonneg_left h (pow_nonneg hd 3)]

theorem commonSeam {ι : Type*} (s : Finset ι) (f : ι → ℝ) (z : ℝ)
    (hs : s.Nonempty) (h : ∑ i ∈ s, f i ≤ ∑ _i ∈ s, z) :
    ∃ i ∈ s, f i ≤ z := by
  by_contra h'
  have hi : ∀ i ∈ s, z < f i := by
    intro i hj
    exact lt_of_not_ge (fun k => h' ⟨i, hj, k⟩)
  exact (not_lt_of_ge h) (Finset.sum_lt_sum_of_nonempty hs hi)

theorem commonMass (p cost cutoff : ℝ) (h : 0 < cutoff)
    (hu : cost ≤ cutoff/2) (hl : (1-p)*cutoff ≤ cost) : 1/2 ≤ p := by
  nlinarith

theorem seamIncrease (new old rest charge : ℝ)
    (h : new ≤ 2*old+2*charge) :
    (new+rest)-(old+rest) ≤ old+2*charge := by linarith

theorem swapInvolution {G : Type*} [Group G] (c d r : G) :
    ((c*r)*r⁻¹, (d*r⁻¹)*r)=(c,d) := by simp

theorem crossedLinks {G : Type*} [Group G] (c u d r s : G) :
    (c*r)*u*(d*s)⁻¹=c*(r*u*s⁻¹)*d⁻¹ := by
  simp [mul_assoc]

-- TU16-21. Relative weights, oscillations, and posterior votes.
theorem safeMass (p a m : ℝ) (hp : 0 ≤ p) (hm : 0 ≤ m) (ha : 1/2 ≤ a) :
    p*m/2 ≤ p*(a*m) := by
  linarith [mul_le_mul_of_nonneg_left ha (mul_nonneg hp hm)]

theorem cancelEnds (a b c d x y u v : ℝ) :
    (a*x*c)*(b*y*d)*(u*v)=(a*u*d)*(b*v*c)*(x*y) := by ring

theorem rowMinorant {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (c x y : ℝ)
    (h : ∀ i ∈ s, c*y*p i ≤ x*q i) :
    c*y*(∑ i ∈ s, p i) ≤ x*(∑ i ∈ s, q i) := by
  rw [Finset.mul_sum, Finset.mul_sum]
  exact Finset.sum_le_sum h

theorem oscillation (u v m z c : ℝ)
    (h : u ≤ c*v+(1-c)*z) (hv : m ≤ v) (hc' : c ≤ 1) :
    u-v ≤ (1-c)*(z-m) := by
  linarith [mul_le_mul_of_nonneg_left hv (sub_nonneg.mpr hc')]

theorem contractionStep (u v m m' c r : ℝ)
    (hr : 0 ≤ r) (hc : c ≤ 1) (hm : m ≤ m')
    (h : u ≤ (1-c)*v) (h' : v ≤ r*m) :
    u ≤ (1-c)*r*m' := by
  have hl : 0 ≤ 1-c := sub_nonneg.mpr hc
  have h1 := mul_le_mul_of_nonneg_left hm hr
  linarith [mul_le_mul_of_nonneg_left (h'.trans h1) hl]

theorem contractionChain (x y t : ℝ) (n : ℕ) (ht : 0 ≤ t)
    (hy : y ≤ t^n*x) : t*y ≤ t^(n+1)*x := by
  rw [pow_succ]
  linarith [mul_le_mul_of_nonneg_left hy ht]

theorem crossToProduct {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (t x : ℝ) (h : ∀ i ∈ s, x*p i ≤ t*q i) :
    x*(∑ i ∈ s, p i) ≤ t*(∑ i ∈ s, q i) := by
  rw [Finset.mul_sum, Finset.mul_sum]
  exact Finset.sum_le_sum h

theorem posteriorVote {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (m : ℝ)
    (hp : ∀ i ∈ s, p i ≤ m) (hq : ∀ i ∈ s, 0 ≤ q i)
    (ht : ∑ i ∈ s, q i = 1) :
    ∑ i ∈ s, p i*q i ≤ m := by
  calc
    _ ≤ ∑ i ∈ s, m*q i := Finset.sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_right (hp i hi) (hq i hi)
    _ = m := by rw [← Finset.mul_sum, ht, mul_one]

theorem repeatLoss (m h : ℝ) (hh : m^2 ≤ h) : 1-h ≤ 2*(1-m) := by
  linarith [sq_nonneg (1-m)]

-- TU22-25. Positive open majorant and the two comparisons.
theorem openMass (a b t : ℝ) (h : a ≤ b) (ht : 0 ≤ t) :
    a*t ≤ b*t := mul_le_mul_of_nonneg_right h ht

theorem excessTV (x y z : ℝ) (hy : x ≤ y)
    (hz : 1 ≤ z) : z*x-y ≤ (z-1)*y := by
  linarith [mul_le_mul_of_nonneg_left hy (show 0 ≤ z by linarith)]

theorem openComparison (e b a t r d : ℝ)
    (h : e ≤ a+b+t) (h' : b ≤ r+t+d) (h'' : r ≤ d+t) :
    e ≤ a+2*d+3*t := by linarith

theorem openVote (e a t b z y r : ℝ) (h : e ≤ a+t+b)
    (hb : b ≤ y+z+t) (hy : y ≤ r+t) :
    e ≤ a+r+z+3*t := by linarith

theorem ballotCost (e h p : ℝ) (he : h ≤ 2*e) :
    h+h+p ≤ 4*e+p := by linarith

-- TU26-30. Four-corner tests and their normalization.
theorem minGeometric (u a b : ℝ) (hu : 0 ≤ u) (ha : u ≤ a) (hb : u ≤ b) :
    u^2 ≤ a*b := by
  rw [sq]
  exact mul_le_mul ha hb hu (hu.trans ha)

theorem voteCross (p u k a b : ℝ) (hp : 0 ≤ p) (hk : 0 ≤ k)
    (hu : 0 ≤ u) (ha : u ≤ p^2) (hb : u ≤ k^2*(a*b))
    (h : 0 ≤ a+b) : u ≤ k*p*(a+b)/2 := by
  have h0 := minGeometric u (p^2) (k^2*(a*b)) hu ha hb
  have h1 := mul_nonneg (sq_nonneg (k*p)) (sq_nonneg (a-b))
  have h2 : u^2 ≤ (k*p*(a+b)/2)^2 := by linarith
  have h3 : 0 ≤ k*p*(a+b)/2 :=
    div_nonneg (mul_nonneg (mul_nonneg hk hp) h) (by norm_num)
  nlinarith

theorem squareRootLoss (a b : ℝ) (ha : 0 ≤ a) (h : a ≤ b) :
    (a-b)^2 ≤ b^2-a^2 := by
  linarith [mul_nonneg ha (sub_nonneg.mpr h)]

theorem purityTrace (a b m r : ℝ) (h : b = a+1/m-2*(1-r)/m) :
    a=b+1/m-2*r/m := by
  rw [h]
  simp only [div_eq_mul_inv]
  ring

theorem squaredBias (p q u : ℝ) :
    (q-u)^2 ≤ 2*(p-u)^2+2*(p-q)^2 := by
  linarith [sq_nonneg (2*p-q-u)]

theorem priorSquares (p m : ℝ) :
    (m*p-1)^2=m^2*p^2-2*m*p+1 := by ring

theorem scaledRank (a b p q : ℝ) (h : a ≤ b+q) (h' : 1-p ≤ a+q) :
    1-p-2*q ≤ b := by linarith

theorem doubleTV (t r : ℝ) (h : r ≤ 2*t) : t+r+r ≤ 5*t := by linarith

theorem slitLedger (a b c p t e q : ℝ)
    (ha : c-p ≤ a) (hb : 1-c-t-e-q ≤ b) :
    1-p-t-e-q ≤ a+b := by linarith

theorem sharpCounterexample (m : ℝ) :
    (m*(m-1)^2)^2=(m-1)^4*m^2 := by ring

theorem fluxRatio : ((4:ℝ)/3)^3=64/27 := by norm_num

theorem magneticDefect (x y : ℝ) : (x+y)^2-4*x*y=(x-y)^2 := by ring

theorem banksZaks : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem positiveTrace (p q x y : ℝ) :
    (p*x+q*y)*(p*x^3+q*y^3)-(p*x^2+q*y^2)^2=p*q*x*y*(x-y)^2 := by ring

theorem tiltVariance (p q x y : ℝ) (h : p+q=1) :
    p*x^2+q*y^2-(p*x+q*y)^2=p*q*(x-y)^2 := by
  linear_combination -(p*x^2+q*y^2)*h


-- TU31-36. Eight center images and exact one-link arithmetic.
theorem orbitLoss (a b p : ℝ) (h : a ≤ 8*p) (k : b ≤ p) :
    2*a+2*a+8*b ≤ 32*p+8*p := by linarith

theorem centerMass {ι : Type*} (s : Finset ι) (q : ι → ℝ)
    (p : ℝ) (h : ∀ i ∈ s, q i ≤ p) :
    ∑ i ∈ s, q i ≤ (s.card:ℝ)*p := by
  calc
    _ ≤ ∑ _i ∈ s, p := Finset.sum_le_sum h
    _ = _ := by simp

theorem seriesRatio (x n : ℝ) :
    4*(n+1)*(n+2)-4*n*(n+1)=8*(n+1) ∧
      (n+1)*((n+2)*x) = x*((n+1)*(n+2)) := by
  constructor <;> ring

theorem sixDirections (a b c : ℝ) : a+b+c+(-a)+(-b)+(-c)=0 := by ring

theorem kernelSquare (a b z : ℝ) (ha : a ≤ z) (hb : b ≤ z)
    (ha' : 0 ≤ a) (hb' : 0 ≤ b) :
    a*b ≤ z^2 := by
  rw [sq]
  exact mul_le_mul ha hb hb' (ha'.trans ha)

theorem twoEvents (u v : ℝ) :
    (1+u-v)^2=4*u*(1-v)+(1-u-v)^2 ∧
    (1-u+v)^2=4*v*(1-u)+(1-u-v)^2 := by
  constructor <;> ring

theorem sharpenedRoot (u v z : ℝ) (hz : 1 ≤ z)
    (h : u*(1-v) ≤ z^2*v*(1-u)) :
    (1+u-v)^2 ≤ (z*(1-u+v))^2 := by
  have hz2 : 0 ≤ z^2-1 := by nlinarith
  have a := mul_nonneg hz2 (sq_nonneg (1-u-v))
  linarith

theorem sharpContraction (u v z : ℝ) (hu : u ≤ 1) (hv : 0 ≤ v) (hz : 1 ≤ z)
    (h : u*(1-v) ≤ z^2*v*(1-u)) :
    (u-v)*(z+1) ≤ z-1 := by
  have h1 := sharpenedRoot u v z hz h
  have h2 : 0 ≤ z*(1-u+v) :=
    mul_nonneg (by linarith) (by linarith)
  have h3 : 1+u-v ≤ z*(1-u+v) := by nlinarith
  linarith

theorem sharpPair (u v z : ℝ) (h : u*(1+z)=z) (k : v*(1+z)=1) :
    (u-v)*(z+1)=z-1 := by linarith

theorem twoScale (d n : ℝ) :
    (d^3)*(n^3)=(d*n)^3 := by ring


-- TU37-39. Density blocks, truncation and cell errors.
theorem densityBlock (a b c m x : ℝ) (ha : a ≠ 0) (hm : m ≠ 0)
    (h : x*a*m=b*c) : x=b*c/(a*m) := by
  rw [eq_div_iff (mul_ne_zero ha hm), ← mul_assoc, h]

theorem removedSquares (a b p : ℝ) (h : b ≤ a) (k : a-b ≤ p) :
    (a-b)^2 ≤ p*(a-b) := by
  rw [sq]
  exact mul_le_mul_of_nonneg_right k (sub_nonneg.mpr h)

theorem massTail (a b c d : ℝ) (h : a ≤ b+c) (k : c ≤ d) :
    a ≤ b+d := by linarith

theorem rectangleDifference (a b c d : ℝ) :
    b*c-a*d = (b-1)*c+(c-1)-(a-1)*d-(d-1) := by ring

theorem rankBracket (e f p x : ℝ) (h : 1-p-x ≤ e)
    (k : e ≤ f) (g : f ≤ 1-p+x) :
    -x ≤ f-(1-p) ∧ e-(1-p) ≤ x := by constructor <;> linarith

theorem marginalLogs (j p q h : ℝ) (hj : j ≤ 2*h)
    (hp : -2*h ≤ p) (hq : -2*h ≤ q) : j-p-q ≤ 6*h := by linarith

theorem crossingLogs (a b c d h : ℝ) (ha : a ≤ 2*h) (hb : b ≤ 2*h)
    (hc : -2*h ≤ c) (hd : -2*h ≤ d) : a+b-c-d ≤ 8*h := by linarith

theorem cappedTubeError (e p x a h : ℝ) (he : e ≤ p+4*x)
    (hp : p ≤ a) (hx : x ≤ 6*h) : e ≤ a+24*h := by linarith


-- TU40-44. All commuting switches and their parity.
theorem reverseRelative {G : Type*} [Group G] (a b h : G) :
    (a⁻¹*h*b)⁻¹=b⁻¹*h⁻¹*a := by simp [mul_assoc]

theorem switchOrder {G : Type*} [Group G] (c d r : G) :
    (d*r⁻¹, c*(r⁻¹)⁻¹)=(d*r⁻¹, c*r) := by simp

theorem parityAdd (e o r : ℝ) :
    (e+r*o)+(o+r*e)=(e+o)*(1+r) := by ring

theorem paritySubtract (e o r : ℝ) :
    (e+r*o)-(o+r*e)=(e-o)*(1-r) := by ring

theorem parityProducts {ι : Type*} (s : Finset ι) (r : ι → ℝ) :
    ∏ i ∈ s, ((1-r i)/(1+r i)) =
    (∏ i ∈ s, (1-r i))/(∏ i ∈ s, (1+r i)) := by
  rw [Finset.prod_div_distrib]

theorem parityCross (e o v : ℝ) (h : e-o=v*(e+o)) :
    e*(1-v)=o*(1+v) := by linarith

theorem parityLower (e o v u : ℝ) (h : e-o=v*(e+o))
    (hu : v ≤ u) (hs : 0 ≤ e+o) :
    e*(1-u) ≤ o*(1+u) := by
  linarith [mul_le_mul_of_nonneg_right hu hs]

theorem switchGood (e r : ℝ) (he : e ≤ r) (he' : e*r ≤ 1)
    (ha : 0 ≤ e) (hb : e ≤ 1) :
    1-r ≤ (1-e)*(1+r) ∧ r-1 ≤ (1-e)*(1+r) := by
  have h := mul_nonneg (sub_nonneg.mpr hb) (ha.trans he)
  constructor <;> linarith

theorem subsetAverage (n x y : ℝ) (hn : 0 < n) (h : n*x=n*y) :
    x=y := mul_left_cancel₀ hn.ne' h

theorem tailCount (n b t p : ℝ) (hp : 0 < p) (hn : 4 ≤ n)
    (ht : 4*b*p ≤ t) (h : t ≤ n*p) : n/2 ≤ n-1-b := by
  nlinarith


theorem seamThreshold (k v : ℝ) (h : k*(1-v) < 1+v) :
    k-1 < v*(k+1) := by linarith

theorem parityJensen {ι : Type*} (s : Finset ι) (r t : ι → ℝ) (k : ℝ)
    (h : ∀ i ∈ s, 1-k*r i ≤ t i) :
    ∑ i ∈ s, (1-k*r i) ≤ ∑ i ∈ s, t i := Finset.sum_le_sum h

theorem defectFactor (a b : ℝ) (h : 1+a=b) :
    (1-2/b)*b=a-1 ∨ b=0 := by
  by_cases hb : b=0
  · exact Or.inr hb
  left
  rw [sub_mul, one_mul, div_mul_cancel₀ _ hb]
  linarith

theorem highThreshold (k v p : ℝ) (hv : v ≤ p)
    (hk : 1 ≤ k) (h : k-1 < v*(k+1)) :
    k-1 < p*(k+1) := by
  exact h.trans_le (mul_le_mul_of_nonneg_right hv (show 0 ≤ k+1 by linarith))

end Tube181

#print axioms Tube181.referenceBudget
#print axioms Tube181.goodHalf
#print axioms Tube181.dilation
#print axioms Tube181.dilationCut
#print axioms Tube181.smallBall
#print axioms Tube181.boundaryCost
#print axioms Tube181.matchingPower
#print axioms Tube181.energyLedger
#print axioms Tube181.twoPaths
#print axioms Tube181.pairRow
#print axioms Tube181.relativeGauge
#print axioms Tube181.radialRow
#print axioms Tube181.transverseSum
#print axioms Tube181.smoothGain
#print axioms Tube181.longestAxis
#print axioms Tube181.fifthPower
#print axioms Tube181.sixthPower
#print axioms Tube181.commonSeam
#print axioms Tube181.commonMass
#print axioms Tube181.seamIncrease
#print axioms Tube181.swapInvolution
#print axioms Tube181.crossedLinks
#print axioms Tube181.safeMass
#print axioms Tube181.cancelEnds
#print axioms Tube181.rowMinorant
#print axioms Tube181.oscillation
#print axioms Tube181.contractionStep
#print axioms Tube181.contractionChain
#print axioms Tube181.crossToProduct
#print axioms Tube181.posteriorVote
#print axioms Tube181.repeatLoss
#print axioms Tube181.openMass
#print axioms Tube181.excessTV
#print axioms Tube181.openComparison
#print axioms Tube181.openVote
#print axioms Tube181.ballotCost
#print axioms Tube181.minGeometric
#print axioms Tube181.voteCross
#print axioms Tube181.squareRootLoss
#print axioms Tube181.purityTrace
#print axioms Tube181.squaredBias
#print axioms Tube181.priorSquares
#print axioms Tube181.scaledRank
#print axioms Tube181.doubleTV
#print axioms Tube181.slitLedger
#print axioms Tube181.sharpCounterexample
#print axioms Tube181.fluxRatio
#print axioms Tube181.magneticDefect
#print axioms Tube181.banksZaks
#print axioms Tube181.positiveTrace
#print axioms Tube181.tiltVariance
#print axioms Tube181.orbitLoss
#print axioms Tube181.centerMass
#print axioms Tube181.seriesRatio
#print axioms Tube181.sixDirections
#print axioms Tube181.kernelSquare
#print axioms Tube181.twoEvents
#print axioms Tube181.sharpenedRoot
#print axioms Tube181.sharpContraction
#print axioms Tube181.sharpPair
#print axioms Tube181.twoScale
#print axioms Tube181.densityBlock
#print axioms Tube181.removedSquares
#print axioms Tube181.massTail
#print axioms Tube181.rectangleDifference
#print axioms Tube181.rankBracket
#print axioms Tube181.marginalLogs
#print axioms Tube181.crossingLogs
#print axioms Tube181.cappedTubeError
#print axioms Tube181.reverseRelative
#print axioms Tube181.switchOrder
#print axioms Tube181.parityAdd
#print axioms Tube181.paritySubtract
#print axioms Tube181.parityProducts
#print axioms Tube181.parityCross
#print axioms Tube181.parityLower
#print axioms Tube181.switchGood
#print axioms Tube181.subsetAverage
#print axioms Tube181.tailCount
#print axioms Tube181.seamThreshold
#print axioms Tube181.parityJensen
#print axioms Tube181.defectFactor
#print axioms Tube181.highThreshold
