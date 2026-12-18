import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite parts of FMC. Conditional laws and limiting inputs are in the text. -/
noncomputable section
namespace Conduit188

-- FMC5-9. Two conditional labels and their common mass.
theorem priceMin (q x u v : ℝ) :
    min (q*u) (x*v) = if q*u ≤ x*v then q*u else x*v := by
  split
  next h => exact min_eq_left h
  next h => exact min_eq_right (le_of_not_ge h)

theorem priceMono (q r x u v : ℝ) (h : q ≤ r) (hu : 0 ≤ u) :
    min (q*u) (x*v) ≤ min (r*u) (x*v) :=
  min_le_min (mul_le_mul_of_nonneg_right h hu) le_rfl

theorem commonMass {ι : Type} (s : Finset ι) (u v : ι → ℝ) :
    (∑ i ∈ s, min (u i) (v i)) ≤ ∑ i ∈ s, u i :=
  Finset.sum_le_sum fun _ _ => min_le_left _ _

theorem oddsCancel (x y a b : ℝ) (hx : 0 < x) (hy : 0 < y)
    (ha : 0 < a) (hb : 0 < b) :
    (a/x)/(a/x+b/y) = (a*y)/(x*b+a*y) := by
  field_simp
  ring

theorem complementary (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x/(x+y)+y/(y+x)=1 := by
  rw [add_comm y x, ← add_div]
  exact div_self (by positivity)

theorem twoTickets (p a b : ℝ) (h : (1-p)*a = p*b) :
    a=p*(a+b) ∧ b=(1-p)*(a+b) := by
  constructor <;> linarith

theorem flipBound (x y a b : ℝ) (hy : 0 < y) (hx : 0 ≤ x)
    (ha : a ≤ 1) (hb : b ≤ 1) (h : y*a=x*b) :
    a ≤ min 1 (x/y) := by
  apply le_min ha
  rw [le_div_iff₀ hy]
  nlinarith

theorem ticketCovariance (p a b : ℝ) (h : (1-p)*a = p*b) :
    p*(1-b)-p^2=p*(1-p)*(1-a-b) := by
  linear_combination p*h

theorem positiveContraction (p a b : ℝ) (hp : 0 < p) (hq : p < 1)
    (h : 0 ≤ p*(1-p)*(1-a-b)) : a+b ≤ 1 := by
  have hz : 0 < p*(1-p) := mul_pos hp (by linarith)
  have hu : 0 ≤ 1-a-b := nonneg_of_mul_nonneg_right h hz
  linarith

-- FMC10-15. Exact fibre weights, incomplete refresh, two-state compression.
theorem sameDenominator (A B d : ℝ) (h : 0 < d) :
    (B/d)/(A/d+B/d) = B/(A+B) := by
  rw [← add_div, div_div_div_cancel_right₀ h.ne']

theorem localBalance (x y : ℝ) :
    x * (y/(x+y)) = y * (x/(x+y)) := by
  rw [← mul_div_assoc, ← mul_div_assoc, mul_comm x y]

theorem bridgeSum {ι : Type} (s : Finset ι) (w x y : ι → ℝ) :
    (∑ i ∈ s, w i * (x i * (y i/(x i+y i)))) =
    ∑ i ∈ s, w i * (y i * (x i/(x i+y i))) := by
  apply Finset.sum_congr rfl
  exact fun i _ => congrArg (fun t => w i*t) (localBalance _ _)

theorem localCompression (x y A B : ℝ) (hA : 0 < A) (hB : 0 < B)
    (h : x=y) : x/A + y/B = (1/A+1/B)*x := by
  rw [← h]
  field_simp

theorem twoFaceBound (d a b : ℝ) (h : |a| ≤ 12*d) (g : |b| ≤ 12*d) :
    |a+b| ≤ 24*d := by linarith [abs_add_le a b]

theorem restartFlow (p d : ℝ) :
    (1-p)*((1-d)*p)=p*((1-d)*(1-p)) := by ring

theorem restartRate (p d : ℝ) :
    (1-d)*p+(1-d)*(1-p)=1-d := by ring

theorem rejectionRecurrence (p t d : ℝ) :
    t*p+(1-t)*((1-d)*p)=(1-(1-t)*d)*p := by ring

theorem restartGuarantee (d : ℝ) (h : d ≤ 1/2) : 1/2 ≤ 1-d := by linarith

theorem localFloor (A B C : ℝ) (ha : 0 < A) (hb : 0 < B) (hc : 0 ≤ C)
    (h : A ≤ C*B) : 1/(1+C) ≤ B/(A+B) := by
  field_simp
  linarith

theorem compressedPower (p d a : ℝ) :
    (1-(1-d)*p)*((1-a)*p)+(1-d)*p*(1-(1-a)*(1-p)) =
    (1-d*a)*p := by ring

theorem spectralRemainder (b r x y : ℝ) (h : x ≤ b) (g : y ≤ (1-b)*r) :
    (1-b)*(1-r) ≤ 1-(x+y) := by linarith

-- FMC16-20. Both directions in the population estimate.
theorem splitErrors (r x y : ℝ) (h : r=x+y) : x*y ≤ r^2/4 := by
  rw [h]
  nlinarith [sq_nonneg (x-y)]

theorem falsePair (a s t x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (ht : 0 < t) (h : a ≤ s/t) :
    x*(t*y)*a ≤ s*x*y := by
  have hz := (le_div_iff₀ ht).mp h
  have hu := mul_le_mul_of_nonneg_right hz (mul_nonneg hx hy)
  linear_combination hu

theorem factorRect {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (f : ι → ℝ) (g : κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, f i*g j) = (∑ i ∈ s, f i)*(∑ j ∈ t, g j) := by
  simp only [Finset.mul_sum, Finset.sum_mul]
  exact Finset.sum_comm

theorem rectDomination {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (f : ι → ℝ) (g : κ → ℝ) (w : ι → κ → ℝ)
    (h : ∀ i ∈ s, ∀ j ∈ t, w i j ≤ f i*g j) :
    (∑ i ∈ s, ∑ j ∈ t, w i j) ≤ (∑ i ∈ s, f i)*(∑ j ∈ t, g j) := by
  rw [← factorRect]
  exact Finset.sum_le_sum fun i hi => Finset.sum_le_sum (h i hi)

theorem harmonicFloor (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    min x y / 2 ≤ x*y/(x+y) := by
  rw [le_div_iff₀ (by positivity : 0 < x+y)]
  have h := mul_le_mul_of_nonneg_right (min_le_left x y) hy.le
  have g := mul_le_mul_of_nonneg_right (min_le_right x y) hx.le
  linarith

theorem overlapProduct (s t u v : ℝ) (hs : 0 ≤ s) (ht : 0 ≤ t)
    (hu : 0 ≤ u) (hv : 0 ≤ v) :
    min s t * min u v ≤ min (s*v) (t*u) := by
  have hx : 0 ≤ min s t := le_min hs ht
  have hy : 0 ≤ min u v := le_min hu hv
  exact le_min (mul_le_mul (min_le_left _ _) (min_le_right _ _) hy hs)
    (mul_le_mul (min_le_right _ _) (min_le_left _ _) hy ht)

theorem positiveResidual (r c x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h : r-c ≤ x) (g : r-c ≤ y) :
    (max (r-c) 0)^2 ≤ x*y := by
  rw [pow_two]
  exact mul_le_mul (max_le h hx) (max_le g hy) (le_max_right _ _) hx

theorem commonFloor (m r c d : ℝ) (hd : 0 ≤ d) (h : d ≤ 1) (hc : 0 ≤ c)
    (g : d^2*(max (r-c) 0)^2 ≤ m) :
    d*r ≤ c + Real.sqrt m := by
  have hx : 0 ≤ max (r-c) 0 := le_max_right _ _
  have hm : 0 ≤ m := le_trans (by positivity) g
  have hr : d*max (r-c) 0 ≤ Real.sqrt m := by
    rw [← mul_pow] at g
    nlinarith [Real.sq_sqrt hm, Real.sqrt_nonneg m]
  nlinarith [mul_le_mul_of_nonneg_left (le_max_left (r-c) (0 : ℝ)) hd]

theorem commonCeiling (m r : ℝ) (hr : 0 ≤ r) (h : m ≤ r^2/4) :
    r+Real.sqrt m ≤ 3*r/2 := by
  have ht : Real.sqrt m ≤ Real.sqrt (r^2/4) := Real.sqrt_le_sqrt h
  have hs : 0 ≤ r^2/4 := by positivity
  nlinarith [Real.sq_sqrt hs]

-- FMC21-23. Shared rows do not require independence for the upper bound.
theorem markedVariance (p u C : ℝ) (hp : 0 ≤ p) (hu : 0 ≤ u) (h : u ≤ C) :
    u^2*p*(1-p) ≤ C*(u*p) := by
  nlinarith [mul_le_mul_of_nonneg_right h (mul_nonneg hu hp), sq_nonneg (u*p)]

theorem addCostSquare (x m : ℝ) (hm : 0 ≤ m) :
    (x+Real.sqrt m)^2 ≤ 2*x^2+2*m := by
  nlinarith [sq_nonneg (x-Real.sqrt m), Real.sq_sqrt hm]

theorem secondMoment (c m r p : ℝ) (h : c ≤ r^2+p*r) (g : m ≤ r^2/4) :
    2*c+2*m ≤ 5*r^2/2+2*p*r := by linarith

theorem crossingUpper (a b x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h : a ≤ x ∨ b ≤ y) : min a b ≤ x+y := by
  rcases h with h|h
  · linarith [min_le_left a b]
  · linarith [min_le_right a b]

theorem crossingSquare (a b x y : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : a ≤ x ∨ b ≤ y) : (min a b)^2 ≤ x^2+y^2 := by
  have hz := le_min ha hb
  rcases h with h|h
  · nlinarith [min_le_left a b, sq_nonneg y]
  · nlinarith [min_le_right a b, sq_nonneg x]

theorem crossingExpectation (r a b : ℝ) (h : a ≤ 3*r/2) (g : b ≤ 3*r/2) :
    a+b ≤ 3*r := by linarith

theorem testTail (x r h p : ℝ) (hh : 0 < h) (hx : p*h ≤ x) (hr : x ≤ 3*r) :
    p ≤ 3*r/h := (le_div_iff₀ hh).mpr (hx.trans hr)

-- FMC24-28. Thinning and the lower bound for all deletions.
theorem thinning (g x q : ℝ) (hg : 0 ≤ g) (hx : 0 < x) (hq : 0 < q)
    (h : g ≤ q*x) :
    0 ≤ g/(q*x) ∧ g/(q*x) ≤ 1 ∧ x*(g/(q*x))=g/q := by
  exact ⟨by positivity, (div_le_one (by positivity)).mpr h, by field_simp⟩

theorem thinSum {ι : Type} (s : Finset ι) (g x : ι → ℝ)
    (q : ℝ) (hq : 0 < q) (hx : ∀ i ∈ s, 0 < x i) :
    (∑ i ∈ s, x i*(g i/(q*x i))) = (∑ i ∈ s, g i) / q := by
  conv_rhs => rw [div_eq_mul_inv, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i hi
  have h := hx i hi
  field_simp

theorem swapAverage {ι : Type} (s : Finset ι) (g : ι → ℝ) (p : ι → ι → ℝ)
    (h : ∀ i ∈ s, ∀ j ∈ s, p i j + p j i = 1) :
    2*(∑ i ∈ s, ∑ j ∈ s, g i*g j*p i j) = (∑ i ∈ s, g i)^2 := by
  rw [two_mul, pow_two, ← factorRect s s g g]
  conv_lhs => rhs; rw [Finset.sum_comm]
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i hi
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro j hj
  linear_combination (g i*g j)*(h i hi j hj)

theorem symmetricRate (x y r c : ℝ) (hr : 0 < r) (h : 2*y=r^2)
    (g : c*y ≤ x) : c ≤ 2*x/r^2 := by
  rw [le_div_iff₀ (by positivity : 0 < r^2), ← h]
  linarith

theorem ticketAverage (g : ℝ) : 1-g/2+(g/2)/2=1-g/4 := by ring

theorem exponentialPrice (l r : ℝ) (hl : l ≤ 3/4) (hr : 0 ≤ r) :
    l*r/2-r/2 ≤ -r/8 := by nlinarith

theorem matchingPrice (l g d : ℝ) (hl : l ≤ 3/4) (hg : 0 ≤ g) (hd : 0 ≤ d) :
    l*g*d/4-g*d/4 ≤ -(g*d)/16 := by
  linarith [mul_le_mul_of_nonneg_right hl (mul_nonneg hg hd)]

theorem matchingCount (g d r z : ℝ) (hz : 0 < z) (hg : 0 ≤ g)
    (h : r/(2*z) ≤ d) : g*r/(32*z) ≤ g*d/16 := by
  field_simp at h ⊢
  nlinarith

theorem weightedHalf (a u v r : ℝ) (ha : 0 ≤ a) (hu : u ≤ v)
    (hv : 0 < v) (h : r/2 ≤ u*a) : r/(2*v) ≤ a := by
  field_simp
  nlinarith

theorem deletedRow (a b r u : ℝ) (ha : 0 < a) (hb : 0 ≤ b)
    (hr : 0 < r) (h : r/2 ≤ u*a) : b/a ≤ 2*(u*b)/r := by
  field_simp
  nlinarith

theorem smallDeletion (x y c d r g : ℝ) (hr : 0 < r)
    (h : x ≤ 2*c/r) (k : y ≤ 2*d/r) (hcd : c+d < g*r/16) :
    x+y < g/8 := by
  field_simp at h k
  apply lt_of_mul_lt_mul_right _ hr.le
  linarith

theorem remainingShare (h z r g : ℝ) (hh : g/4 ≤ h) (hz : z ≤ g/8)
    (hr : h ≤ r+z) : g/8 ≤ r := by linarith

theorem residualMass (g r x y m : ℝ) (hg : 0 ≤ g) (hr : 0 ≤ r)
    (hx : r/2 ≤ x) (hy : r/2 ≤ y) (hm : g/8*x*y ≤ m) :
    g*r^2/32 ≤ m := by
  have p := mul_le_mul hx hy (by linarith) (by linarith)
  have h := mul_le_mul_of_nonneg_left p hg
  linarith

theorem residualRoot (g r m : ℝ) (hg : 0 ≤ g) (hu : g ≤ 1)
    (h : g*r^2/32 ≤ m) : g*r/16 ≤ Real.sqrt m := by
  have hz : 0 ≤ m := le_trans (by positivity) h
  have hb : g^2 ≤ 8*g := by nlinarith
  have ht := mul_le_mul_of_nonneg_right hb (sq_nonneg r)
  nlinarith [Real.sq_sqrt hz, Real.sqrt_nonneg m]

theorem coverOrPay (g r c m : ℝ) (hg : 0 ≤ g) (hu : g ≤ 1) (hc : 0 ≤ c)
    (h : c < g*r/16 → g*r^2/32 ≤ m) :
    g*r/16 ≤ c+Real.sqrt m := by
  rcases lt_or_ge c (g*r/16) with f|f
  · linarith [residualRoot g r m hg hu (h f)]
  · linarith [Real.sqrt_nonneg m]

theorem weightedRectangle (f r c u v : ℝ) (hr : 0 ≤ r) (hc : 0 ≤ c)
    (h : f ≤ r*c) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    u*v*f ≤ (u*r)*(v*c) ∧ 0 ≤ (u*r)*(v*c) := by
  constructor
  · linarith [mul_le_mul_of_nonneg_left h (mul_nonneg hu hv)]
  · positivity

-- FMC29-30. Discretizing the allocation and certifying minimum cuts.
theorem dyadicRounding (a b u v : ℝ) (hb : 0 ≤ b)
    (h : a ≤ 2*u) (k : b ≤ v) : min a b / 2 ≤ min u v := by
  apply le_min
  · linarith [min_le_left a b]
  · linarith [min_le_right a b]

theorem minimumRate (a b g r : ℝ) (ha : g*r/16 ≤ a) (hb : g*r/16 ≤ b) :
    g*r/32 ≤ min a b /2 := by linarith [le_min ha hb]

theorem highValue (g v h : ℝ) (hg : 1/2 ≤ g) (hv : 64*h ≤ v)
    (hh : 0 ≤ h) : h ≤ g*v/32 := by nlinarith

theorem highExponent (g v h n x : ℝ) (hg : 1/2 ≤ g) (hv : 64*h ≤ v)
    (hh : 0 ≤ h) (hn : 0 ≤ n) (hx : 0 < x) :
    n*h/x ≤ n*g*v/(32*x) := by
  have k := mul_le_mul_of_nonneg_left (highValue g v h hg hv hh) hn
  field_simp
  linarith

theorem cutTangent (k l : ℝ) (hk : 0 ≤ k) (hl : 0 < l) :
    Real.sqrt k ≤ (k+l)/(2*Real.sqrt l) := by
  rw [le_div_iff₀ (by positivity : 0 < 2*Real.sqrt l)]
  nlinarith [Real.sq_sqrt hk, Real.sq_sqrt hl.le,
    sq_nonneg (Real.sqrt k - Real.sqrt l)]

theorem cutEquality (k : ℝ) (hk : 0 < k) :
    Real.sqrt k = (k+k)/(2*Real.sqrt k) := by
  rw [eq_div_iff (by positivity : 2*Real.sqrt k ≠ 0)]
  nlinarith [Real.sq_sqrt hk.le]

theorem zeroPiece (k : ℝ) (h : k = 0 ∨ 1 ≤ k) : Real.sqrt k ≤ k := by
  rcases h with h|h
  · rw [h, Real.sqrt_zero]
  · rw [Real.sqrt_le_left (by linarith : 0 ≤ k)]
    nlinarith

theorem cutCapacity (u v b r c k l : ℝ) (hl : 0 < l) :
    u*r+v*c+b*((k+l)/(2*Real.sqrt l)) =
    u*r+v*c+(b/(2*Real.sqrt l))*k+b*Real.sqrt l/2 := by
  have h : 0 < Real.sqrt l := Real.sqrt_pos.mpr hl
  field_simp
  nlinarith [congrArg (fun z => b*z) (Real.sq_sqrt hl.le)]

theorem cutTruth (r c d : ℝ) (hr : r=0 ∨ r=1) (hc : c=0 ∨ c=1) :
    (1-r)*(1-c)*d = if r=1 ∨ c=1 then 0 else d := by
  rcases hr with h|h <;> rcases hc with g|g <;> simp [h,g]

-- FMC31-36. Narrow mixtures, unobserved coordinates and error budgets.
theorem spikeFloor (s t r : ℝ) (h : r ≤ s) (g : r ≤ t) : r ≤ min s t :=
  le_min h g

theorem spikeCeiling (r x u : ℝ) (hr : 0 ≤ r) (hu : 0 ≤ u) :
    (1-u)*r+u*x ≤ r+u*x := by nlinarith

theorem reverseFibre (x y a b : ℝ) (hy : 0 ≤ y) (hb : b ≤ 1)
    (h : x*a=y*b) : x*a ≤ y := by nlinarith

theorem sparseScale (n e h : ℝ) :
    n*(e+h)+n^2*e*h = n*e+n*h+(n*e)*(n*h) := by ring

theorem hiddenOverlap (d x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h : x=0 ∨ y=0) : min (d+x) (d+y) = d := by
  rcases h with h|h
  · rw [min_eq_left (by linarith)]
    linarith
  · rw [min_eq_right (by linarith)]
    linarith

theorem projectedOverlap {ι : Type} (s : Finset ι) (p q : ι → ℝ) :
    (∑ i ∈ s, min (p i) (q i)) ≤ min (∑ i ∈ s, p i) (∑ i ∈ s, q i) :=
  le_min (commonMass s p q) (Finset.sum_le_sum fun _ _ => min_le_right _ _)

theorem perTable (a b c n m u v w : ℝ)
    (h : a ≤ n*u) (k : b ≤ m*v) (g : c ≤ n*m*w) :
    a+b+c ≤ n*u+m*v+n*m*w := by linarith

theorem conformalTrace (p q u v : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2 = p*q*u*v*(u-v)^2 := by ring

-- FMC37-44. Majority, pivot separation, depth and hidden labels.
theorem correctTicket (x y : ℝ) (hx : 0 < x) (hy : 0 < y) (h : 4*y ≤ x) :
    4/5 ≤ x/(x+y) := by
  rw [le_div_iff₀ (by positivity : 0 < x+y)]
  linarith

theorem majorityLoss (p : ℝ) (h : 4/5 ≤ p) :
    2*(1-3*p/4) ≤ 4/5 := by linarith

theorem separatedPair (s t z : ℝ) (h : z ≤ 4*s) (g : t ≤ 4*z) :
    t ≤ 16*s := by linarith

theorem smallSide (l r : ℝ) (hl : 0 ≤ l) (hr : 0 ≤ r) (h : 0 < l+r) :
    l*r/(l+r) ≤ min l r := by
  apply le_min <;> rw [div_le_iff₀ h] <;> nlinarith

theorem pivotIdentity (m : ℝ) (hm : 2 ≤ m) :
    m-1-(m*(m-1)*(m-2)/6)/(m*(m-1))=(5*m-4)/6 := by
  have a : 0 < m := by linarith
  have b : 0 < m-1 := by linarith
  field_simp
  ring

theorem depthContraction (m e : ℝ) (h : e ≤ (5*m-4)/6) :
    e ≤ 5*m/6 := by linarith

theorem compareBudget (m d z p : ℝ) (hm : 0 < m) (hd : 0 < d)
    (h : p ≤ z/(2*m*d)) : 2*m*d*p ≤ z := by
  rw [le_div_iff₀ (by positivity : 0 < 2*m*d)] at h
  linarith

theorem rankedErrors (x : ℝ) (hx : 0 ≤ x) :
    (if 1/4 ≤ x then (1 : ℝ) else 0) + (if x < 4 then x else 0) ≤
      5*min 1 x := by
  rcases le_total 1 x with h|h
  · rw [min_eq_left h]
    split_ifs <;> linarith
  · rw [min_eq_right h]
    split_ifs <;> linarith

theorem priorErrors (a b q x : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hq : 0 < q)
    (hx : 0 ≤ x) (h : q*a ≤ 5*x) (g : q*b ≤ 5*x) :
    q*(a+b) ≤ 10*x ∧ 0 ≤ q*(a+b)+x := by
  constructor
  · linarith
  · positivity

theorem noReplacement (n k j : ℝ) (h : 2*k ≤ n)
    (hj : 0 ≤ j) (hn : j < n) : (k-j)/(n-j) ≤ 1/2 := by
  rw [div_le_iff₀ (by linarith : 0 < n-j)]
  linarith

theorem hiddenBase : ((3:ℝ)/2)^4/2^3 ≤ 2/3 := by norm_num

theorem hiddenQuarter (a b r u v : ℝ) (h : r/2 ≤ u*a) (g : r/2 ≤ v*b) :
    r/8 ≤ min (u*(a/4)) (v*(b/4)) := by apply le_min <;> linarith

theorem depthTail (r h n x : ℝ) (h1 : 16*h ≤ r) (hn : 0 ≤ n)
    (hx : 0 < x) : 2*n*h/(3*x) ≤ n*r/(24*x) := by
  field_simp
  nlinarith


-- A rational min-cut criterion for a fixed requested threshold.
theorem thresholdSufficient (m c h : ℝ) (hm : 0 ≤ m)
    (f : 2*(max (h-c) 0)*h - (max (h-c) 0)^2 ≤ 2*(max (h-c) 0)*c+m) :
    h ≤ c+Real.sqrt m := by
  rcases le_total h c with g|g
  · linarith [Real.sqrt_nonneg m]
  · rw [max_eq_left (by linarith : 0 ≤ h-c)] at f
    nlinarith [Real.sqrt_nonneg m, Real.sq_sqrt hm]

theorem thresholdNecessary (m c h t : ℝ) (hm : 0 ≤ m) (ht : 0 ≤ t)
    (f : h ≤ c+Real.sqrt m) : 2*t*h-t^2 ≤ 2*t*c+m := by
  have g := mul_le_mul_of_nonneg_left f ht
  nlinarith [sq_nonneg (t-Real.sqrt m), Real.sq_sqrt hm]

theorem scaledCut (u v a b k t : ℝ) :
    2*t*(u*a+v*b)+u*v*k=(2*t*u)*a+(2*t*v)*b+(u*v)*k := by ring

#print axioms priceMin
#print axioms priceMono
#print axioms commonMass
#print axioms oddsCancel
#print axioms complementary
#print axioms twoTickets
#print axioms flipBound
#print axioms ticketCovariance
#print axioms positiveContraction
#print axioms sameDenominator
#print axioms localBalance
#print axioms bridgeSum
#print axioms localCompression
#print axioms twoFaceBound
#print axioms restartFlow
#print axioms restartRate
#print axioms rejectionRecurrence
#print axioms restartGuarantee
#print axioms localFloor
#print axioms compressedPower
#print axioms spectralRemainder
#print axioms splitErrors
#print axioms falsePair
#print axioms factorRect
#print axioms rectDomination
#print axioms harmonicFloor
#print axioms overlapProduct
#print axioms positiveResidual
#print axioms commonFloor
#print axioms commonCeiling
#print axioms markedVariance
#print axioms addCostSquare
#print axioms secondMoment
#print axioms crossingUpper
#print axioms crossingSquare
#print axioms crossingExpectation
#print axioms testTail
#print axioms thinning
#print axioms thinSum
#print axioms swapAverage
#print axioms symmetricRate
#print axioms ticketAverage
#print axioms exponentialPrice
#print axioms matchingPrice
#print axioms matchingCount
#print axioms weightedHalf
#print axioms deletedRow
#print axioms smallDeletion
#print axioms remainingShare
#print axioms residualMass
#print axioms residualRoot
#print axioms coverOrPay
#print axioms weightedRectangle
#print axioms dyadicRounding
#print axioms minimumRate
#print axioms highValue
#print axioms highExponent
#print axioms cutTangent
#print axioms cutEquality
#print axioms zeroPiece
#print axioms cutCapacity
#print axioms cutTruth
#print axioms spikeFloor
#print axioms spikeCeiling
#print axioms reverseFibre
#print axioms sparseScale
#print axioms hiddenOverlap
#print axioms projectedOverlap
#print axioms perTable
#print axioms conformalTrace
#print axioms correctTicket
#print axioms majorityLoss
#print axioms separatedPair
#print axioms smallSide
#print axioms pivotIdentity
#print axioms depthContraction
#print axioms compareBudget
#print axioms rankedErrors
#print axioms priorErrors
#print axioms noReplacement
#print axioms hiddenBase
#print axioms hiddenQuarter
#print axioms depthTail
#print axioms thresholdSufficient
#print axioms thresholdNecessary
#print axioms scaledCut

end Conduit188
