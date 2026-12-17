import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Algebra, finite probability, and spectral accounting in DMM1–100.
   The original kernel estimates, disintegration, analytic inversion, and
   passage to the physical history are proved or referenced in README.md. -/
namespace Moment185
open Finset

section Geometry

theorem massComplement (u v x : ℝ) (h : x = u+v) :
    x^2+(u-v)^2 = 2*(u^2+v^2) := by rw [h]; ring

theorem halfLength (m b r L : ℝ) (h : L/2 = m*b+r) :
    2*((m-1)*b+(b+r)) = L := by linarith

theorem minimumArc (m b r L : ℝ) (hm : 1 ≤ m) (hr : 0 ≤ r)
    (h : L/2 = m*b+r) (hb : 3*r ≤ b) : L ≤ 4*m*(b-r) := by
  nlinarith [mul_le_mul_of_nonneg_left hb (show 0 ≤ m by linarith)]

theorem widthCost (m b r L : ℝ) (hr : 0 ≤ r) (h : L/2 = m*b+r) :
    2*m*b ≤ L := by linarith

theorem priorCollision {ι : Type} (s : Finset ι) (p : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hm : ∀ i ∈ s, p i ≤ a)
    (ht : ∑ i ∈ s, p i = 1) : ∑ i ∈ s, p i ^ 2 ≤ a := by
  calc
    _ ≤ ∑ i ∈ s, p i*a := by
      apply sum_le_sum
      intro i hi
      rw [sq]
      exact mul_le_mul_of_nonneg_left (hm i hi) (hp i hi)
    _ = a := by rw [← sum_mul, ht, one_mul]

theorem posterior (p q : ℝ) (hi : p^2 ≤ q) (hl : q ≤ p) :
    1-p ≤ 1-q ∧ 1-q ≤ 2*(1-p) := by
  constructor <;> nlinarith [sq_nonneg (1-p)]

theorem normResidual (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem residualPair (a b c d : ℝ) :
    (a+c)^2+(b+d)^2 ≤ 2*((a^2+b^2)+(c^2+d^2)) := by
  linarith [normResidual a c, normResidual b d]

theorem weightedSchur (x y f g : ℝ) (hf : 0 < f) (hg : 0 < g) :
    2*(x*y) ≤ x^2*(g/f)+y^2*(f/g) := by
  field_simp
  nlinarith [sq_nonneg (x*g-y*f)]

theorem removeBadMass {ι : Type} (s : Finset ι) (p f : ι → ℝ) (η : ℝ)
    (h : ∀ i ∈ s, η*p i ≤ f i^2) :
    η*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, f i^2 := by
  rw [mul_sum]
  exact sum_le_sum h

theorem topGap (q z e : ℝ) (hz : 0 ≤ z) (hq : q ≤ 1/4)
    (he : (1-q)*z ≤ e) : z ≤ 4*e/3 := by nlinarith

theorem normalizingError (a : ℝ) (ha : |a-1| ≤ 1/2) : 1/2 ≤ a ∧ a ≤ 3/2 := by
  rw [abs_le] at ha
  constructor <;> linarith

theorem denominatorSquare (z a e : ℝ) (h : |z-a^2| ≤ e)
    (ha : |a-1| ≤ e) (he : e ≤ 1) : |z-1| ≤ 4*e := by
  rw [abs_le] at h ha ⊢
  constructor <;> nlinarith [sq_nonneg (a-1)]

theorem conditionVariation (a b z e : ℝ) (ha : 1/2 ≤ a)
    (he : 0 ≤ e) (h1 : a-z ≤ e) (h2 : b-z ≤ e) :
    1-z/max a b ≤ 2*e := by
  have hm : 1/2 ≤ max a b := ha.trans (le_max_left _ _)
  have h : max a b ≤ z+e := max_le (by linarith) (by linarith)
  rw [sub_le_comm]
  apply (le_div_iff₀ (show 0 < max a b by linarith)).mpr
  nlinarith

end Geometry


section Probability

theorem weightedSquare {ι : Type} (s : Finset ι) (p f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*f i)^2 ≤ ∑ i ∈ s, p i*(f i)^2 := by
  have h := sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (f := p) (g := fun i => p i*f i^2) (r := fun i => p i*f i)
    hp (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
    (fun _ _ => by ring_nf; exact le_rfl)
  rwa [ht, one_mul] at h

theorem centering {ι : Type} (s : Finset ι) (p f : ι → ℝ) (m a : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hm : ∑ i ∈ s, p i*f i = m) :
    (∑ i ∈ s, p i*(f i-a)^2) =
       (∑ i ∈ s, p i*(f i)^2)-m^2+(a-m)^2 := by
  calc
    _ = ∑ i ∈ s, (p i*(f i)^2-2*a*(p i*f i)+a^2*p i) := by
      apply sum_congr rfl
      intro i _
      ring
    _ = _ := by rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hm, hp]; ring

theorem boundedVariance (v u : ℝ) (h : u ≤ v) :
    u-v^2 ≤ v := by nlinarith [sq_nonneg v]

theorem covarianceBudget (v c j : ℝ) (hv : 0 ≤ v) (hc : c ≤ 4*v/3)
    (hj : j ≤ v^2+v+2*c) : j ≤ v^2+4*v := by linarith

theorem capPoint (x : ℝ) (hx : 0 ≤ x) :
    x^2 ≤ min 1 x*(x+x^2) := by
  rcases le_total x 1 with h|h
  · rw [min_eq_right h]
    nlinarith [mul_nonneg hx (sq_nonneg x)]
  · rw [min_eq_left h]
    linarith

theorem capCauchy {ι : Type} (s : Finset ι) (p f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hf : ∀ i ∈ s, 0 ≤ f i) :
    (∑ i ∈ s, p i*f i)^2 ≤
      (∑ i ∈ s, p i*min 1 (f i))*(∑ i ∈ s, p i*(f i+f i^2)) := by
  apply sum_sq_le_sum_mul_sum_of_sq_le_mul
  · intro i hi
    exact mul_nonneg (hp i hi) (le_min (by norm_num) (hf i hi))
  · intro i hi
    exact mul_nonneg (hp i hi) (add_nonneg (hf i hi) (sq_nonneg _))
  · intro i hi
    have h := mul_le_mul_of_nonneg_left (capPoint _ (hf i hi)) (sq_nonneg (p i))
    linarith

theorem capMoment (v j p : ℝ) (hv : 0 ≤ v) (hp : 0 ≤ p)
    (hj : j ≤ v^2+4*v) (hc : v^2 ≤ p*(v+j)) : v/(5+v) ≤ p := by
  rcases hv.eq_or_lt with h|h
  · rw [← h, zero_div]
    exact hp
  · apply (div_le_iff₀ (by positivity : 0 < 5+v)).mpr
    apply le_of_mul_le_mul_left _ h
    nlinarith [mul_le_mul_of_nonneg_left hj hp]

theorem cappedSumLower {ι : Type} (s : Finset ι) (p f : ι → ℝ) (v : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hf : ∀ i ∈ s, 0 ≤ f i)
    (hv : ∑ i ∈ s, p i*f i = v)
    (hj : ∑ i ∈ s, p i*(f i)^2 ≤ v^2+4*v) :
    v/(5+v) ≤ ∑ i ∈ s, p i*min 1 (f i) := by
  have h := capCauchy s p f hp hf
  simp only [mul_add, sum_add_distrib, hv] at h
  rw [← mul_add] at h
  apply capMoment v _ _ _ _ hj h
  · rw [← hv]
    exact sum_nonneg (fun i hi => mul_nonneg (hp i hi) (hf i hi))
  · exact sum_nonneg (fun i hi => mul_nonneg (hp i hi) (le_min (by norm_num) (hf i hi)))

theorem cappedCost (v e : ℝ) (hv : 0 ≤ v) (he : e ≤ 3*v) :
    min 1 e ≤ 16*(v/(5+v)) := by
  rw [← mul_div_assoc]
  apply (le_div_iff₀ (by positivity : 0 < 5+v)).mpr
  rcases le_total e 1 with h|h
  · rw [min_eq_right h]
    nlinarith
  · rw [min_eq_left h]
    linarith

theorem aggregateCap {ι : Type} (s : Finset ι) (p e v b : ι → ℝ) (δ : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∑ i ∈ s, p i = 1)
    (hv : ∀ i ∈ s, 0 ≤ v i) (he : ∀ i ∈ s, e i ≤ 3*v i)
    (hb : ∀ i ∈ s, v i/(5+v i) ≤ b i+δ) :
    (∑ i ∈ s, p i*min 1 (e i)) ≤ 16*((∑ i ∈ s, p i*b i)+δ) := by
  calc
    _ ≤ ∑ i ∈ s, 16*(p i*b i+p i*δ) := by
      apply sum_le_sum
      intro i hi
      have h : min 1 (e i) ≤ 16*(b i+δ) := by
        linarith [cappedCost _ _ (hv i hi) (he i hi), hb i hi]
      linarith [mul_le_mul_of_nonneg_left h (hp i hi)]
    _ = _ := by rw [← mul_sum, sum_add_distrib, ← sum_mul, ht, one_mul]

theorem medianComparison (p v c : ℝ) (hp : 1/2 ≤ p)
    (hv : 0 ≤ v) (hc : p*v ≤ c) : v ≤ 2*c := by nlinarith

theorem clippedVariance (mass v y r e s : ℝ) (hm : 0 ≤ mass)
    (hc : v ≤ y) (hy : mass*y ≤ 2*(r+s^2*e)) :
    mass*v ≤ 2*r+2*s^2*e := by
  linarith [mul_le_mul_of_nonneg_left hc hm]

theorem medianTail (x s v : ℝ) (hs : 0 < s) (hx : s ≤ x)
    (hv : x ≤ v) : min 1 (v^2/s^2) = 1 := by
  rw [min_eq_left]
  apply (le_div_iff₀ (by positivity : 0 < s^2)).mpr
  nlinarith

theorem capTruncate (x s : ℝ) (hs : 0 < s) :
    s^2*min 1 (x^2/s^2) = min (s^2) (x^2) := by
  rcases le_total (x^2) (s^2) with h|h
  · rw [min_eq_right h, min_eq_right ((div_le_one (by positivity : 0 < s^2)).mpr h)]
    field_simp
  · rw [min_eq_left h, min_eq_left ((one_le_div (by positivity : 0 < s^2)).mpr h),
        mul_one]

end Probability


section Phase

theorem projectionError (x y p q : ℝ) :
    (x-p)^2+(y-q)^2 = x^2+y^2-2*(x*p+y*q)+(p^2+q^2) := by ring

theorem rotationNorm (x y a b : ℝ) (h : a^2+b^2 = 1) :
    (a*x-b*y)^2+(a*y+b*x)^2 = x^2+y^2 := by
  linarith [congrArg (fun t => t*(x^2+y^2)) h]

theorem doubleStep (x y a b u v c d : ℝ) (h : a^2+b^2 = 1) :
    ((a^2-b^2)*x-2*a*b*y-c)^2+((a^2-b^2)*y+2*a*b*x-d)^2 ≤
      2*((a*x-b*y-u)^2+(a*y+b*x-v)^2+(a*u-b*v-c)^2+(a*v+b*u-d)^2) := by
  let r := a*x-b*y-u
  let s := a*y+b*x-v
  have r1 : (a^2-b^2)*x-2*a*b*y-c = a*r-b*s+(a*u-b*v-c) := by
    unfold r s
    ring
  have r2 : (a^2-b^2)*y+2*a*b*x-d = a*s+b*r+(a*v+b*u-d) := by
    unfold r s
    ring
  rw [r1, r2]
  have t := residualPair (a*r-b*s) (a*s+b*r) (a*u-b*v-c) (a*v+b*u-d)
  rw [rotationNorm r s a b h] at t
  unfold r s at t
  linarith

theorem phaseNormLoss (x y ε : ℝ) (hr : x ≤ 1-y) (hs : y ≤ 1)
    (he : ε = 1-y) : x ≤ ε ∧ 0 ≤ ε := by constructor <;> linarith

theorem collapseResidual (u v a b c : ℝ)
    (ha : a = 1-u) (hb : b = u-v) (hc : c ≤ 2*(a+b)) :
    c ≤ 2*(1-v) := by linarith

theorem magnitudeDefect (x ε : ℝ) (hx : 0 ≤ x) (hm : x ≤ 1)
    (h : 1-ε ≤ (1:ℝ)/16+15/16*x^2) :
    2-2*x ≤ 32*ε/15 := by nlinarith

theorem erasePhase (x y a b m u v : ℝ) (h : x^2+y^2 = 1)
    (ha : a = x*m-u) (hb : b = y*m-v) :
    (x-u)^2+(y-v)^2 ≤ 2*((m-1)^2+a^2+b^2) := by
  have ht := residualPair (x*(1-m)) (y*(1-m)) a b
  have hu : x*(1-m)+a = x-u := by linarith
  have hv : y*(1-m)+b = y-v := by linarith
  rw [hu, hv] at ht
  linarith [congrArg (fun z => z*(1-m)^2) h]

theorem phaseEndpoint (a b e z : ℝ) (he : 0 ≤ e)
    (ha : a ≤ 2*e) (hb : b ≤ 32*e/15) (hz : z ≤ 2*(a+b)) :
    z ≤ 10*e := by linarith

theorem reversibleDiff (e u v r : ℝ) (hu : u ≤ 10*e) (hv : v ≤ 10*e)
    (hr : r ≤ 2*(u+v)) : r ≤ 40*e := by linarith

theorem phaseDirichlet (v e d : ℝ) (he : 0 ≤ e)
    (hd : 2*(1-1/4)*v ≤ d) (hu : d ≤ 40*e) : v ≤ 40*e := by linarith

theorem phaseVariance (u v e r : ℝ) (hu : u ≤ 10*e)
    (hv : v ≤ 40*e) (hr : r ≤ 2*(u+v)) : r ≤ 100*e := by linarith

theorem phasePenalty (x q : ℝ) (h : q ≤ 100*(1-x^2)) :
    x ≤ 1-q/200 := by nlinarith [sq_nonneg (x-1)]

theorem phaseLoss (x a z g e u v d r : ℝ) (hx : 0 ≤ a) (hm : a ≤ 1)
    (he : e = 1-x^2) (he' : 0 ≤ e) (ha : 1-e ≤ (1:ℝ)/16+15/16*a^2)
    (hg : g ≤ 2*e) (hz : z ≤ 2*(g+(2-2*a))) (hu : u ≤ 4*z)
    (hd : 2*(1-1/4)*v ≤ d) (hd' : d ≤ u) (hr : r ≤ 2*(z+v)) :
    x ≤ 1-r/200 := by
  have hz' := phaseEndpoint _ _ _ _ he' hg (magnitudeDefect _ _ hx hm ha) hz
  have hd'' : d ≤ 40*e := by linarith
  have hv := phaseDirichlet _ _ _ he' hd hd''
  apply phasePenalty
  linarith [phaseVariance _ _ _ _ hz' hv hr]

theorem independentPhase {ι : Type} (s : Finset ι) (p x y : ι → ℝ)
    (hp : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, ∑ j ∈ s, p i*p j*(1-(x i*x j+y i*y j))) =
      1-((∑ i ∈ s, p i*x i)^2+(∑ i ∈ s, p i*y i)^2) := by
  have h (i j : ι) :
      p i*p j*(1-(x i*x j+y i*y j)) =
       p i*p j-((p i*x i)*(p j*x j)+(p i*y i)*(p j*y j)) := by ring
  simp only [h, sum_sub_distrib, sum_add_distrib, ← mul_sum, ← sum_mul, hp, one_mul,
             sq]

theorem keepPairs (m n l q : ℝ) (hm : 20 ≤ m)
    (hn : m/2-1 ≤ n) (hl : n/2-1 ≤ l) (hq : 0 ≤ q) :
    m*q/2000 ≤ l*q/200 := by
  have h : m/10 ≤ l := by linarith
  linarith [mul_le_mul_of_nonneg_right h hq]

theorem phaseResonance : (1:ℝ)/2+(-1)/2 = 0 ∧
    (1:ℝ)/2+1/2 = 1 ∧ (1:ℝ)-(1/2+(-1)/2)^2 = 1 := by norm_num

theorem parityIdempotent (x y : ℝ) :
    ((x-y)/2-(y-x)/2)/2 = (x-y)/2 := by ring

end Phase

section Remainder

theorem splitExponent (a b c : ℝ) :
    c*(1+a*b)-c*(a+b) = c*(1-a)*(1-b) := by ring

theorem factorPositive (a b c : ℝ) (ha : a ≤ 1) (hb : b ≤ 1)
    (hc : 0 ≤ c) : 0 ≤ c*(1-a)*(1-b) :=
  mul_nonneg (mul_nonneg hc (by linarith)) (by linarith)

theorem fastDifference (a b c : ℝ) (ha : a ≤ 1/2)
    (hb : b ≤ 1/2) (hc : 0 ≤ c) : c ≤ 4*(c*(1-a)*(1-b)) := by
  have h : 1/4 ≤ (1-a)*(1-b) := by
    nlinarith [mul_nonneg (show 0 ≤ 1/2-a by linarith) (show 0 ≤ 1/2-b by linarith)]
  linarith [mul_le_mul_of_nonneg_left h hc]

theorem symmetricMonotone (a b t : ℝ) (ht : t ≤ 1) (h : b ≤ a) :
    a*t+b ≤ a+b*t := by nlinarith

theorem slowPair (a b : ℝ) : (a-b)^2 ≤ 2*a^2+2*b^2 := by
  nlinarith [sq_nonneg (a+b)]

theorem commonCost (p a b : ℝ) (hp : 0 ≤ p) (h : a ≤ 4*b) :
    p+a ≤ 4*(p+b) := by linarith

theorem incrementCancel (x y z : ℝ) :
    x-z = (x+y)-(y+z) := by ring

theorem throughOpposite (f g k : ℝ) (hf : f ≤ k) (hg : g ≤ k) :
    2*(f+g) ≤ 4*k := by linarith

theorem mergeRemainder (d h v e : ℝ) (h1 : h ≤ 4*d+e)
    (h2 : v ≤ 2*(d+h)) : v ≤ 10*d+2*e := by linarith

theorem integratedCap (p a b e : ℝ)
    (hp : p ≤ 5*a) (ha : a ≤ 10*b+2*e) :
    p ≤ 50*b+10*e := by linarith

end Remainder


section Analytic

theorem densityInterior (c u : ℝ) (hc : 0 ≤ c) (hu : u ≤ 1/4) :
    3*c/4 ≤ c*(1-u) := by nlinarith

theorem retainFit (a k e w : ℝ) (ha : 0 ≤ a) (hk : k ≤ a/4)
    (he : e ≤ a/4) (hw : a-k-e ≤ w) : a/2 ≤ w ∧ a/4 ≤ 3*w/4 := by
  constructor <;> linarith

theorem fittedError (x u k p : ℝ) (hp : p ≤ u+k)
    (hx : x ≤ 2*p) : x ≤ 2*u+2*k := by linarith

theorem phaseWindow (v a b : ℝ) (ha : (2*v)^2/4 ≤ 1-a)
    (hb : b ≤ v^2) : b ≤ 1-a := by nlinarith

theorem badLength (τ u w : ℝ) (ht : 0 < τ) (hu : 0 < u)
    (hw : 2*u/τ*w ≤ u) : w ≤ τ/2 := by
  rw [div_mul_eq_mul_div] at hw
  have h := (div_le_iff₀ ht).mp hw
  nlinarith

theorem interpolationPoints (τ d : ℝ) (hd : 0 < d) :
    d*(2*(τ/(8*d))) = τ/4 := by field_simp; ring

theorem interpolationMass (τ R A u r B : ℝ) (ht : 0 < τ) (hr : 0 < R)
    (hA : 0 < A) (hB : τ/(2*R) ≤ B) (he : r ≤ τ/(4*R))
    (hu : B ≤ A*u+r) : 0 < u := by
  have h : τ/(4*R) < τ/(2*R) := by
    apply (div_lt_div_iff₀ (by positivity) (by positivity)).mpr
    nlinarith
  by_contra! hn
  linarith [mul_nonpos_of_nonneg_of_nonpos hA.le hn]

theorem shortInterval (r w c H R : ℝ) (hr : 0 ≤ r)
    (ha : R ≤ H) (hb : H*r < w) (hc : -R*r ≤ c) (hd : c ≤ w+R*r) :
    -2*w ≤ c-H*r ∧ c+H*r ≤ 3*w := by
  constructor <;> nlinarith

theorem shortAllocation (τ r H : ℝ) (ht : τ ≤ H) (hr : 0 ≤ r) :
    H*r ≤ 2*H*r-τ*r := by nlinarith

theorem middleInterval (r w c H R S : ℝ) (hr : 0 ≤ r)
    (ha : H+R ≤ S) (hb : w ≤ H*r) (hc : -R*r ≤ c) (hd : c ≤ w+R*r) :
    c-S*r ≤ 0 ∧ w ≤ c+S*r := by
  constructor <;> nlinarith

theorem middleLoss (τ H r w : ℝ) (ht : 0 ≤ τ) (hh : τ*H ≤ 1/4)
    (hw : 0 ≤ w) (hr : r ≤ H*w) : τ*r ≤ w/4 := by
  linarith [mul_le_mul_of_nonneg_left hr ht, mul_le_mul_of_nonneg_right hh hw]

theorem atMostOne (a b w : ℝ) (hw : 0 < w) (ha : 3*w/4 ≤ a)
    (hb : 3*w/4 ≤ b) (hc : a+b ≤ w) : False := by linarith

theorem broadDensity (C w r H : ℝ) (hc : 0 ≤ C) (hr : 0 < r)
    (hh : 0 < H) (hw : H*w ≤ r) : C/r*w ≤ C/H := by
  rw [div_mul_eq_mul_div]
  apply (div_le_div_iff₀ hr hh).mpr
  linarith [mul_le_mul_of_nonneg_left hw hc]

theorem rangePacking {ι : Type} (s : Finset ι) (w p : ι → ℝ) (a b M : ℝ)
    (ha : 0 ≤ a) (hw : ∑ i ∈ s, w i ≤ M)
    (hp : ∀ i ∈ s, p i ≤ a*w i+b) :
    ∑ i ∈ s, p i ≤ a*M+s.card*b := by
  calc
    _ ≤ ∑ i ∈ s, (a*w i+b) := sum_le_sum hp
    _ ≤ _ := by
      rw [sum_add_distrib, ← mul_sum, sum_const, nsmul_eq_mul]
      exact add_le_add_left (mul_le_mul_of_nonneg_left hw ha) _

theorem widenRange (m k w s : ℝ) (hs : 0 ≤ s) (hk : k ≤ m)
    (hw : w ≤ m*s) : w+2*k*s ≤ 3*m*s := by nlinarith

end Analytic

section Concentration

theorem capTail (v s : ℝ) (hs : 0 < s) : 0 ≤ min 1 (v^2/s^2) :=
  le_min (by norm_num) (by positivity)

theorem capBound (v s h : ℝ) (hs : 0 < s) (hv : |v| ≤ h) :
    min 1 (v^2/s^2) ≤ h^2/s^2 := by
  apply (min_le_right _ _).trans
  apply div_le_div_of_nonneg_right _ (by positivity)
  rw [abs_le] at hv
  nlinarith

theorem capThreshold (x s v : ℝ) (hs : 0 < s) (hv : 0 < v) (hx : v ≤ |x|) :
    1 ≤ (1+s^2/v^2)*min 1 (x^2/s^2) := by
  rcases le_total 1 (x^2/s^2) with h|h
  · rw [min_eq_left h, mul_one]
    linarith [show 0 < s^2/v^2 by positivity]
  · rw [min_eq_right h, add_mul, one_mul]
    have h1 : s^2/v^2*(x^2/s^2) = x^2/v^2 := by field_simp
    rw [h1]
    have h2 : 1 ≤ x^2/v^2 := by
      apply (one_le_div (by positivity : 0 < v^2)).mpr
      nlinarith [sq_abs x, mul_self_le_mul_self hv.le hx]
    linarith [show 0 ≤ x^2/s^2 by positivity]

theorem fourTerms (a b c d v : ℝ) (ha : |a| ≤ v/4) (hb : |b| ≤ v/4)
    (hc : |c| ≤ v/4) (hd : |d| ≤ v/4) :
    |a+b+c+d| ≤ v ∧ |a+b-(c+d)| ≤ v := by
  rw [abs_le] at ha hb hc hd
  constructor <;> rw [abs_le] <;> constructor <;> linarith

theorem broadTail (s v r R : ℝ) (hs : 0 ≤ s) (hr : 0 < r) (hR : 0 < R)
    (he : v = R*r) (hc : s ≤ v) :
    r^2/v^2 = 1/R^2 ∧ 1+s^2/v^2 ≤ 2 := by
  have hv : 0 < v := by rw [he]; positivity
  constructor
  · rw [he]
    field_simp
  · have h : s^2/v^2 ≤ 1 := (div_le_one (by positivity : 0 < v^2)).mpr (by nlinarith)
    linarith

theorem narrowTail (r α a s : ℝ) (hr : 0 ≤ r) (ha : 0 < a)
    (hs : 0 < s) (hu : r ≤ α*s) :
    r^2/(a*s/3)^2 ≤ 9*α^2/a^2 := by
  apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
  have h := mul_le_mul_of_nonneg_right (mul_self_le_mul_self hr hu) (sq_nonneg a)
  linarith

theorem eraseIntervals (m a s : ℝ) : m*(2*(a*s/2)) = a*m*s := by ring

theorem missingMass (a d c e h : ℝ) (hd : a ≤ d) (hc : 0 ≤ c)
    (hh : c*(1-a)-e ≤ h) : c*(1-d)-e ≤ h := by nlinarith

theorem concentrationAlternative (a k B C t W : ℝ)
    (h : a ≤ k+C*B+a/4+W*t) (hk : k ≤ a/4)
    (hb : C*B ≤ a/4) (hw : 0 < W) :
    a/(4*W) ≤ t := by
  apply (div_le_iff₀ (by positivity : 0 < 4*W)).mpr
  linarith

theorem rareEvent (v a z : ℝ) (hv : a ≤ v) (hz : v ≤ a/2+z) :
    a/2 ≤ z := by linarith

theorem fourthTail (x s h : ℝ) (hs : 0 < s) (hh : 0 < h) (hx : h ≤ |x|) :
    min 1 (x^2/s^2) ≤ x^4/(s^2*h^2) := by
  apply (min_le_right _ _).trans
  apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
  have h1 : h^2 ≤ x^2 := by nlinarith [mul_self_le_mul_self hh.le hx, sq_abs x]
  linarith [mul_le_mul_of_nonneg_left h1 (show 0 ≤ x^2*s^2 by positivity)]

theorem fourthScale (m s D C : ℝ) (hm : 0 < m) (hs : 0 < s)
    (h : D ≤ C*s^4/m^2) : m*D/s^2 ≤ C*s^2/m := by
  apply (div_le_div_iff₀ (by positivity) hm).mpr
  have h1 := (le_div_iff₀ (by positivity : 0 < m^2)).mp h
  linarith

end Concentration


section Tents

theorem slopePair (i b : ℝ) (hb : 0 < b) :
    (1-(i+1/2)/b)+(1-(b-1-i+1/2)/b) = 1 := by field_simp; ring

theorem rampIdentity (x y z m : ℝ) :
    2*x-m = (x+y-m)+(x+z-m)-(y+z-m) := by ring

theorem tripleSquare (x y z : ℝ) :
    (x+y-z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (x+z), sq_nonneg (y+z)]

theorem capTriple (x y z : ℝ) :
    min 1 ((x+y-z)^2) ≤ 3*(min 1 (x^2)+min 1 (y^2)+min 1 (z^2)) := by
  have h (v : ℝ) : 0 ≤ min 1 (v^2) := le_min (by norm_num) (sq_nonneg _)
  rcases le_total 1 (x^2) with a|a
  · rw [min_eq_left a]
    linarith [h y, h z, min_le_left 1 ((x+y-z)^2)]
  rcases le_total 1 (y^2) with b|b
  · rw [min_eq_left b]
    linarith [h x, h z, min_le_left 1 ((x+y-z)^2)]
  rcases le_total 1 (z^2) with c|c
  · rw [min_eq_left c]
    linarith [h x, h y, min_le_left 1 ((x+y-z)^2)]
  rw [min_eq_right a, min_eq_right b, min_eq_right c]
  exact (min_le_right _ _).trans (tripleSquare x y z)

theorem rampCap (x y z m : ℝ) :
    min 1 ((2*x-m)^2) ≤
      3*(min 1 ((x+y-m)^2)+min 1 ((x+z-m)^2)+min 1 ((y+z-m)^2)) := by
  rw [rampIdentity x y z m]
  exact capTriple _ _ _

theorem pairCenter (x y a : ℝ) :
    x-y = ((2*x-a)-(2*y-a))/2 := by ring

theorem antisymmetricShift (u v p : ℝ) (h : |u-v| ≤ 2*p) (hv : v = -u) :
    |u| ≤ p := by
  rw [abs_le] at h ⊢
  constructor <;> linarith

theorem projectionPair (x y v w : ℝ)
    (hx : x^2 ≤ v) (hy : y^2 ≤ w) : (x*y)^2 ≤ v*w := by
  rw [mul_pow]
  exact mul_le_mul hx hy (sq_nonneg _) ((sq_nonneg x).trans hx)

theorem rowBudget {ι : Type} (s : Finset ι) (r : ι → ι → ℝ)
    (x : ι → ℝ) (δ : ℝ) (hr : ∀ i ∈ s, ∑ j ∈ s, r i j ≤ δ) :
    (∑ i ∈ s, ∑ j ∈ s, r i j*(x i)^2) ≤ δ*∑ i ∈ s, (x i)^2 := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [← sum_mul]
  exact mul_le_mul_of_nonneg_right (hr i hi) (sq_nonneg _)

theorem columnBudget {ι : Type} (s : Finset ι) (r : ι → ι → ℝ)
    (x : ι → ℝ) (δ : ℝ) (hr : ∀ i ∈ s, ∑ j ∈ s, r j i ≤ δ) :
    (∑ i ∈ s, ∑ j ∈ s, r i j*(x j)^2) ≤ δ*∑ i ∈ s, (x i)^2 := by
  rw [sum_comm]
  exact rowBudget s (fun i j => r j i) x δ hr

theorem rowGram {ι : Type} (s : Finset ι) (r : ι → ι → ℝ)
    (x : ι → ℝ) (δ : ℝ)
    (hr : ∀ i ∈ s, ∑ j ∈ s, |r i j| ≤ δ)
    (hc : ∀ i ∈ s, ∑ j ∈ s, |r j i| ≤ δ) :
    |∑ i ∈ s, ∑ j ∈ s, r i j*x i*x j| ≤ δ*∑ i ∈ s, (x i)^2 := by
  have p : |∑ i ∈ s, ∑ j ∈ s, r i j*x i*x j| ≤
      ∑ i ∈ s, ∑ j ∈ s, |r i j*x i*x j| := by
    apply (abs_sum_le_sum_abs _ _).trans
    exact sum_le_sum (fun _ _ => abs_sum_le_sum_abs _ _)
  have h : (∑ i ∈ s, ∑ j ∈ s, 2*|r i j*x i*x j|) ≤
      ∑ i ∈ s, ∑ j ∈ s, (|r i j| *(x i)^2+|r i j| *(x j)^2) := by
    apply sum_le_sum
    intro i _
    apply sum_le_sum
    intro j _
    rw [abs_mul, abs_mul]
    have h0 : 2*|x i| *|x j| ≤ (x i)^2+(x j)^2 := by
      nlinarith [sq_nonneg (|x i|-|x j|), sq_abs (x i), sq_abs (x j)]
    linarith [mul_le_mul_of_nonneg_left h0 (abs_nonneg (r i j))]
  simp only [← mul_sum, sum_add_distrib] at h
  have hr' := rowBudget s (fun i j => |r i j|) x δ hr
  have hc' := columnBudget s (fun i j => |r i j|) x δ hc
  linarith

theorem GramLower (u e : ℝ) (h : |e| ≤ 1/4) (hu : u = 1+e) :
    3/4 ≤ u ∧ u ≤ 5/4 := by
  rw [abs_le] at h
  constructor <;> linarith

theorem tentMaximum (m a v : ℝ) (h : a/m ≤ (2*m)^3*v)
    (hm : 0 < m) : a/(8*m^4) ≤ v := by
  apply (div_le_iff₀ (by positivity : 0 < 8*m^4)).mpr
  linarith [(div_le_iff₀ hm).mp h]

theorem rootCost (s b L : ℝ) (hs : 0 < s) (hb : 0 < b) (hL : 0 < L) :
    b^4*(1/(s*b*L^2))^2 = b^2/(s^2*L^4) := by field_simp

theorem angularScale (b L m v s : ℝ) (hm : 0 < m) (hv : 0 < v)
    (hs : 0 < s) (hL : 0 < L) (hb : 0 ≤ b) (hw : b*m ≤ L)
    (hl : 1 ≤ v*m^4) :
    b^2/(s^2*L^4)/v ≤ m^2/(s^2*L^2) := by
  have h : b^2*m^2 ≤ L^2 := by
    linarith [mul_self_le_mul_self (mul_nonneg hb hm.le) hw]
  have h' := mul_le_mul_of_nonneg_left hl (show 0 ≤ L^2 by positivity)
  have he : b^2 ≤ L^2*v*m^2 := by
    apply le_of_mul_le_mul_right _ (show 0 < m^2 by positivity)
    linarith
  field_simp
  linarith

theorem upperTail {ι : Type} (s : Finset ι) (p a : ι → ℝ) (Λ : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, Λ ≤ a i) :
    Λ*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, p i*a i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [mul_comm Λ]
  exact mul_le_mul_of_nonneg_left (ha i hi) (hp i hi)

theorem positiveWindow (total zero low high energy Λ : ℝ)
    (ht : total = zero+low+high) (hn : 3/4 ≤ total) (hz : zero ≤ 1/8)
    (hh : Λ*high ≤ energy) (he : energy ≤ Λ/8) (hl : 0 < Λ) :
    1/2 ≤ low := by
  have h : high ≤ 1/8 := by nlinarith
  linarith

theorem persistence (v r t : ℝ) (hv : 1/2 ≤ v) (hr : t ≤ r)
    (ht : 0 ≤ t) : t/2 ≤ v*r := by nlinarith

end Tents


section Exchange

theorem retainedPieces (m d : ℝ) :
    (m-2*d)+(d-1)+d+1 = m := by ring

theorem pairShift (m d a t : ℝ) :
    (m-2*d)*a+((2*d-1)*a+t) = (m-1)*a+t := by ring

theorem shiftCost (x y : ℝ) :
    min 1 ((x+y)^2) ≤ 2*(min 1 (x^2)+min 1 (y^2)) := by
  rcases le_total 1 (x^2) with a|a
  · rw [min_eq_left a]
    have h : 0 ≤ min 1 (y^2) := le_min (by norm_num) (sq_nonneg _)
    linarith [min_le_left 1 ((x+y)^2)]
  rcases le_total 1 (y^2) with b|b
  · rw [min_eq_left b]
    have h : 0 ≤ min 1 (x^2) := le_min (by norm_num) (sq_nonneg _)
    linarith [min_le_left 1 ((x+y)^2)]
  rw [min_eq_right a, min_eq_right b]
  exact (min_le_right _ _).trans (normResidual x y)

theorem trimVariance (d m p v s : ℝ) (hd : 0 ≤ d)
    (hm : 0 < m) (hs : 0 < s) (hv : m*v ≤ 2*s^2*m*p) :
    4*d*v/s^2 ≤ 8*d*p := by
  have h : v ≤ 2*s^2*p := by
    apply le_of_mul_le_mul_left _ hm
    linarith
  apply (div_le_iff₀ (by positivity : 0 < s^2)).mpr
  linarith [mul_le_mul_of_nonneg_left h hd]

theorem sumSupport (m H x y v : ℝ) (hm : 1 ≤ m) (hh : 0 ≤ H)
    (hx : |x| ≤ 2*m*H) (hy : |y| ≤ 2*m*H) (hv : |v| ≤ H) :
    |x+y+v| ≤ 5*m*H := by
  rw [abs_le] at hx hy hv ⊢
  constructor <;> nlinarith

theorem centralTV (m H c : ℝ) (hh : 0 < H) :
    10*m*H*(c/H) = 10*m*c := by field_simp

theorem smoothError (a b f h x z : ℝ) (ha : a ≤ h+x)
    (hb : b ≤ h+x) (hf : f ≤ a+b+z) : f ≤ 2*(h+x)+z := by linarith

theorem decodeTransfer (p q a e : ℝ) (ha : p ≤ a) (he : q-p ≤ e) :
    q ≤ a+e := by linarith

theorem tensorAffinity {ι : Type} (s : Finset ι) (f : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, f i*f j) = (∑ i ∈ s, f i)^2 := by
  simp only [← mul_sum, ← sum_mul, sq]

theorem affinityPart {ι : Type} (s : Finset ι) (u v : ι → ℝ) (e : ℝ)
    (hu : ∑ i ∈ s, u i^2 ≤ 1) (hv : ∑ i ∈ s, v i^2 ≤ e) :
    (∑ i ∈ s, u i*v i)^2 ≤ e := by
  apply (sum_mul_sq_le_sq_mul_sq s u v).trans
  simpa only [one_mul] using mul_le_mul hu hv
    (sum_nonneg (fun _ _ => sq_nonneg _)) zero_le_one

theorem separatedLabels (a b u v f : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (ha : a^2 ≤ u^2) (hb : b^2 ≤ v^2) (hf : f^2 = a+b) :
    f^2 ≤ u+v := by
  have h1 : a ≤ u := by by_contra! h; nlinarith
  have h2 : b ≤ v := by by_contra! h; nlinarith
  linarith

theorem weightedAffinity {ι : Type} (s : Finset ι) (p u : ι → ℝ) (a : ι → ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∑ i ∈ s, p i = 1)
    (ha : ∀ i ∈ s, ∀ j ∈ s, a i j ≤ u i+u j) :
    (∑ i ∈ s, ∑ j ∈ s, p i*p j*a i j) ≤ 2*∑ i ∈ s, p i*u i := by
  calc
    _ ≤ ∑ i ∈ s, ∑ j ∈ s, (p i*u i*p j+p i*(p j*u j)) := by
      apply sum_le_sum
      intro i hi
      apply sum_le_sum
      intro j hj
      linarith [mul_le_mul_of_nonneg_left (ha i hi j hj) (mul_nonneg (hp i hi) (hp j hj))]
    _ = _ := by
      simp only [sum_add_distrib, ← mul_sum, ← sum_mul, ht, mul_one, one_mul]
      ring

theorem geometricOverlap (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (min a b)^2 ≤ a*b := by
  rcases le_total a b with h|h
  · rw [min_eq_left h, sq]
    exact mul_le_mul_of_nonneg_left h ha
  · rw [min_eq_right h, sq]
    exact mul_le_mul_of_nonneg_right h hb

theorem labelTransfer (x y z e : ℝ) (ha : x ≤ e) (hb : y ≤ e)
    (hc : z ≤ e) : x+y+z ≤ 3*e := by linarith

theorem projectionCost (p q r k δ : ℝ) (hk : 0 ≤ k)
    (hp : p ≤ 6*δ) (hq : q ≤ 6*δ) (hr : r ≤ p+k*q) :
    r ≤ 6*(1+k)*δ := by nlinarith

theorem overlapBudget (h π c e f : ℝ) (hh : h ≤ π+c+2*f)
    (hc : π+c ≤ h/2) (he : f^2 ≤ e) (hp : 0 ≤ h) :
    h^2/16 ≤ e := by
  have hu : h/4 ≤ f := by linarith
  nlinarith [mul_self_le_mul_self (show 0 ≤ h/4 by linarith) hu]

theorem squareCost (m d H w r u : ℝ) (hm : 0 < m) (hh : 0 < H)
    (hd : 0 ≤ d) (hr : r ≤ w/H^2) (hu : u ≤ w/(m*H)^2) :
    d*r+m*u ≤ (d+1/m)*w/H^2 := by
  calc
    _ ≤ d*(w/H^2)+m*(w/(m*H)^2) :=
      add_le_add (mul_le_mul_of_nonneg_left hr hd) (mul_le_mul_of_nonneg_left hu hm.le)
    _ = _ := by field_simp

theorem capRescale (d m x : ℝ) (hd : 0 ≤ d) (hm : 0 < m) (hle : d ≤ m) :
    d*min 1 x ≤ m*min 1 (x*d/m) := by
  rw [mul_min_of_nonneg _ _ hm.le, mul_one, mul_div_cancel₀ _ hm.ne']
  apply le_min
  · linarith [mul_le_mul_of_nonneg_left (min_le_left 1 x) hd]
  · linarith [mul_le_mul_of_nonneg_left (min_le_right 1 x) hd]

theorem cutoffWindow (m d x y z : ℝ) (hd : 0 ≤ d) (hm : 0 < m)
    (hle : d ≤ m) (hy : y ≤ z) (hz : z = min 1 (x*d/m)) :
    d*min 1 x+m*y ≤ 2*m*z := by
  linarith [mul_le_mul_of_nonneg_left hy hm.le, capRescale d m x hd hm hle,
    congrArg (fun t => m*t) hz]

theorem reciprocalScale (m d t s : ℝ) (hm : 0 < m) (hd : 0 < d)
    (ht : 0 < t) (hs : s^2 = m*t/d) : m^2/s^2 = m*d/t := by
  rw [hs]
  field_simp

end Exchange

section Renewal

theorem firstReturn {α : Type} [Semiring α] (A B C : α) (h : A = B+C) (n : ℕ) :
    A^n = B^n+∑ i ∈ range n, B^i*C*A^(n-1-i) := by
  induction n with
  | zero => simp
  | succ n ih =>
    have hB : B^n*A = B^(n+1)+B^n*C := by rw [h, mul_add, pow_succ]
    have hs :
        (∑ i ∈ range n, B^i*C*A^(n-1-i)*A) =
        ∑ i ∈ range n, B^i*C*A^(n+1-1-i) := by
      apply sum_congr rfl
      intro i hi
      have hi' : i < n := mem_range.mp hi
      have hr : n+1-1-i = (n-1-i)+1 := by omega
      rw [hr, pow_succ, mul_assoc]
    rw [pow_succ A, ih, add_mul, hB, sum_mul, hs, sum_range_succ]
    have he : n+1-1-n = 0 := by omega
    rw [he, pow_zero, mul_one, add_assoc, add_comm (B^n*C)]

theorem firstReturnRight {α : Type} [Semiring α] (A B C : α)
    (h : A = B+C) (n : ℕ) :
    A^n = B^n+∑ i ∈ range n, A^(n-1-i)*C*B^i := by
  induction n with
  | zero => simp
  | succ n ih =>
    have hB : A*B^n = B^(n+1)+C*B^n := by rw [h, add_mul, pow_succ']
    have hs :
        (∑ i ∈ range n, A*(A^(n-1-i)*C*B^i)) =
        ∑ i ∈ range n, A^(n+1-1-i)*C*B^i := by
      apply sum_congr rfl
      intro i hi
      have hi' : i < n := mem_range.mp hi
      have hr : n+1-1-i = (n-1-i)+1 := by omega
      rw [hr, pow_succ']
      simp only [mul_assoc]
    rw [pow_succ' A, ih, mul_add, hB, mul_sum, hs, sum_range_succ]
    have he : n+1-1-n = 0 := by omega
    rw [he, pow_zero, one_mul, add_assoc, add_comm (C*B^n)]

theorem projectReturn {α : Type} [Semiring α] (A P Q : α) (h : P+Q = 1) (n : ℕ) :
    A^n = (Q*A)^n+∑ i ∈ range n, (Q*A)^i*(P*A)*A^(n-1-i) := by
  apply firstReturn
  rw [← add_mul, add_comm Q, h, one_mul]

theorem projectReturnRight {α : Type} [Semiring α] (A P Q : α)
    (h : P+Q = 1) (n : ℕ) :
    A^n = (A*Q)^n+∑ i ∈ range n, A^(n-1-i)*(A*P)*(A*Q)^i := by
  apply firstReturnRight
  rw [← mul_add, add_comm Q, h, mul_one]

theorem traceSeams {α : Type} [Semiring α] (tr : α → ℝ)
    (add : ∀ x y, tr (x+y) = tr x+tr y)
    (cyc : ∀ x y, tr (x*y) = tr (y*x)) (A P Q : α) :
    tr ((A*(P+Q))^2) =
      tr ((A*P)^2)+2*tr ((A*P)*(A*Q))+tr ((A*Q)^2) := by
  simp only [sq, mul_add, add_mul, add]
  rw [cyc (A*Q) (A*P)]
  ring

theorem seamRemainder {α : Type} [Semiring α] (tr : α → ℝ)
    (add : ∀ x y, tr (x+y) = tr x+tr y)
    (cyc : ∀ x y, tr (x*y) = tr (y*x)) (A D S : α) :
    tr (((A+D)*S)^2)-tr ((A*S)^2) =
      2*tr ((A*S)*(D*S))+tr ((D*S)^2) := by
  simp only [sq, add_mul, mul_add, add]
  rw [cyc (D*S) (A*S)]
  ring

theorem doubleCross {ι : Type} (s : Finset ι) (f : ι → ℝ) (g : ι → ι → ℝ)
    (h : ∀ i ∈ s, ∀ j ∈ s, g i j ≤ f i*f j) :
    (∑ i ∈ s, ∑ j ∈ s, g i j) ≤ (∑ i ∈ s, f i)^2 := by
  rw [← tensorAffinity]
  apply sum_le_sum
  intro i hi
  exact sum_le_sum (h i hi)

theorem cyclicCost (x y b : ℝ) (hx : x ≤ b) (hy : y ≤ b^2) :
    2*x+y ≤ 2*b+b^2 := by linarith

theorem defectBlock (w ρ B q e : ℝ) (hq : q ≤ ρ/16)
    (hB : 4/B ≤ ρ/4) (he : 2*B^2*e ≤ ρ/4) (hρ : 0 ≤ ρ)
    (hw : w ≤ 5*q+4/B+2*B^2*e) : w ≤ ρ := by linarith

theorem localCost (u v a s z r : ℝ)
    (ha : 0 ≤ a) (hz : 0 ≤ z) (hr : 0 ≤ r)
    (h : u ≤ a*s*z*r) (hc : s ≤ 2) (hp : a*r ≤ 4*v) :
    u ≤ 8*v*z := by
  have h1 := mul_le_mul_of_nonneg_left hc (show 0 ≤ a*z*r by positivity)
  have h2 := mul_le_mul_of_nonneg_right hp hz
  linarith

theorem signedMass {ι : Type} (s : Finset ι) (p q : ι → ℝ) (a : ℝ)
    (h : ∑ i ∈ s, p i = 0) :
    (∑ i ∈ s, p i*q i) = ∑ i ∈ s, p i*(q i-a) := by
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, h, zero_mul, sub_zero]

theorem signedMoment {ι : Type} (s : Finset ι) (f : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, |f i| ≤ a) : |∑ i ∈ s, f i| ≤ s.card*a := by
  apply (abs_sum_le_sum_abs _ _).trans
  simpa only [sum_const, nsmul_eq_mul] using
    (sum_le_sum h : (∑ i ∈ s, |f i|) ≤ ∑ _i ∈ s, a)

theorem spectralCore (A ρ : ℝ) (n : ℕ) (h : A*ρ = 1/4) :
    A^n*ρ^n = ((1:ℝ)/4)^n := by rw [← mul_pow, h]

theorem spectralTail (d : ℝ) (n : ℕ) (h : d = 4) :
    2^n/d^n = ((1:ℝ)/2)^n := by rw [← div_pow, h]; norm_num

theorem farTranslation (x R : ℝ) (hr : 0 < R) (hx : R/2 ≤ |x|) :
    2 ≤ 4*|x|/R := by
  apply (le_div_iff₀ hr).mpr
  linarith

theorem supportGrowth (x m r : ℝ) (hr : 0 ≤ r)
    (h : |x| ≤ 2*(m-1)*r) : |x| ≤ 2*m*r := by nlinarith

theorem firstMomentCap (x m : ℝ) (hm : 1 ≤ m) (hx : 0 ≤ x) :
    min 1 (x^2) ≤ min m x := by
  apply le_min
  · exact (min_le_left _ _).trans hm
  · rcases le_total x 1 with h|h
    · exact (min_le_right _ _).trans (by nlinarith)
    · exact (min_le_left _ _).trans h

theorem optimizeFirst (w r : ℝ) (hr : 0 < r) (h : w = r^7) :
    w/r = (r^3)^2 := by rw [h]; field_simp

theorem optimizeSecond (w r : ℝ) (hr : 0 < r) (h : w = r^8) :
    w/r^2 = (r^3)^2 := by rw [h]; field_simp

theorem firstToQuadratic (x m : ℝ) (hx : 1 ≤ x) :
    min m x ≤ min m (x^2) := by
  apply min_le_min le_rfl
  nlinarith


theorem capMonotone (u v : ℝ) (h : u ≤ v) : min 1 u ≤ min 1 v :=
  min_le_min le_rfl h

theorem outerBudget (p b a : ℝ) (hb : p ≤ b) (ha : a ≤ 1)
    (hp : p ≤ a) : p ≤ min 1 b := le_min (hp.trans ha) hb

theorem singleFromPath (m n p v : ℝ) (hm : 0 < m) (hn : m ≤ 3*n)
    (hp : 0 ≤ p) (hv : n*p ≤ m*v) : p ≤ 3*v := by
  apply le_of_mul_le_mul_left _ hm
  linarith [mul_le_mul_of_nonneg_right hn hp]

theorem amplitudeError (v w e c : ℝ) (hc : c ≤ 1) (he : 0 ≤ e)
    (h : v ≤ (1+e)*c+w) : 1-v ≥ 1-c-e-w := by nlinarith

theorem averageChord (u a v t : ℝ) (hu : 0 < u) (ha : 0 ≤ a)
    (hv : u/8 ≤ v) (ht : a/(2*u)*v ≤ t) : a/16 ≤ t := by
  rw [div_mul_eq_mul_div] at ht
  have h := (div_le_iff₀ (by positivity : 0 < 2*u)).mp ht
  apply le_of_mul_le_mul_left _ hu
  linarith [mul_le_mul_of_nonneg_left hv ha]

theorem lowerPath (p q b a e : ℝ) (ha : 0 ≤ a)
    (hp : b ≤ p+e) (hq : a*p ≤ q+e) : a*b-(1+a)*e ≤ q := by
  linarith [mul_le_mul_of_nonneg_left hp ha]

theorem tailFromCap (p q d a : ℝ) (hp : p ≤ a^2+q)
    (hd : d ≤ p) (ha : a^2 ≤ d/2) : d/2 ≤ q := by linarith

theorem quantileLower (R m a T : ℝ) (hm : 0 < m) (ha : 0 < a)
    (h : a*m*T ≤ R^2) : T ≤ R^2/(a*m) := by
  apply (le_div_iff₀ (by positivity : 0 < a*m)).mpr
  linarith

end Renewal

section Checks

theorem transferTilt (a b c d x y : ℝ) :
    (a^2+b^2)*x^2+2*(a*c+b*d)*x*y+(c^2+d^2)*y^2 =
      (a*x+c*y)^2+(b*x+d*y)^2 := by ring

theorem traceProduct (m a b : ℝ) :
    (1+(m-1)*a)*(1+(m^2-1)*b)-m =
      (m-1)*(a-1)+(1+(m-1)*a)*(m^2-1)*b := by ring

theorem fillerNoCarry (m : ℝ) (hm : 2 ≤ m) :
    3*m^2+2*m^4*m^2 < m^9 := by
  have h3 : 8 ≤ m^3 := by nlinarith [mul_nonneg (show 0 ≤ m-2 by linarith) (sq_nonneg m)]
  have h4 : 1 ≤ m^4 := by nlinarith [sq_nonneg (m^2-1)]
  have h : m^2 ≤ m^6 := by linarith [mul_le_mul_of_nonneg_right h4 (sq_nonneg m)]
  have hp : 0 < m^6 := pow_pos (by linarith) _
  linarith [mul_le_mul_of_nonneg_right h3 hp.le]

theorem parityBuffer (C b r q : ℝ) (h : C = b+2*q) :
    C+2*r = b+2*(r+q) := by linarith

theorem countFlag (x j : ℝ) (hx : 0 < x) : x*j/x = j := by field_simp

theorem maskMaximum (x : ℝ) (hx : 0 ≤ x) (hx' : x ≤ 1) :
    (x^2*(1-x))^2 ≤ 16/729 := by
  have h : x^2*(1-x) ≤ 4/27 := by
    nlinarith [mul_nonneg (sq_nonneg (x-2/3)) (show 0 ≤ x+1/3 by linarith)]
  have hp := mul_nonneg (sq_nonneg x) (show 0 ≤ 1-x by linarith)
  nlinarith [mul_self_le_mul_self hp h]

theorem exchangeConstant : (((2:ℝ)/3)^2*(1/3))^2 = 16/729 := by norm_num

theorem fixedShape (x : ℝ) :
    (1+3*x)*(1+3*x^3)-(1+3*x^2)^2 = 3*x*(1-x)^2 := by ring

theorem MaxwellRatio : ((4:ℝ)/3)^3 = 64/27 := by norm_num

theorem fixedPoint : 2-40*((1:ℝ)/20) = 0 := by norm_num

theorem heatWidth (n a : ℝ) (hn : 0 < n) (ha : 0 < a) :
    n*(a/2) < n*a := by nlinarith

theorem pairedModes (x y V : ℝ) (h : x^2+y^2 = 1) :
    (2/V)*x^2+(2/V)*y^2 = 2/V := by rw [← mul_add, h, mul_one]

end Checks
end Moment185

#print axioms Moment185.massComplement
#print axioms Moment185.halfLength
#print axioms Moment185.minimumArc
#print axioms Moment185.widthCost
#print axioms Moment185.priorCollision
#print axioms Moment185.posterior
#print axioms Moment185.normResidual
#print axioms Moment185.residualPair
#print axioms Moment185.weightedSchur
#print axioms Moment185.removeBadMass
#print axioms Moment185.topGap
#print axioms Moment185.normalizingError
#print axioms Moment185.denominatorSquare
#print axioms Moment185.conditionVariation
#print axioms Moment185.weightedSquare
#print axioms Moment185.centering
#print axioms Moment185.boundedVariance
#print axioms Moment185.covarianceBudget
#print axioms Moment185.capPoint
#print axioms Moment185.capCauchy
#print axioms Moment185.capMoment
#print axioms Moment185.cappedSumLower
#print axioms Moment185.cappedCost
#print axioms Moment185.aggregateCap
#print axioms Moment185.medianComparison
#print axioms Moment185.clippedVariance
#print axioms Moment185.medianTail
#print axioms Moment185.capTruncate
#print axioms Moment185.projectionError
#print axioms Moment185.rotationNorm
#print axioms Moment185.doubleStep
#print axioms Moment185.phaseNormLoss
#print axioms Moment185.collapseResidual
#print axioms Moment185.magnitudeDefect
#print axioms Moment185.erasePhase
#print axioms Moment185.phaseEndpoint
#print axioms Moment185.reversibleDiff
#print axioms Moment185.phaseDirichlet
#print axioms Moment185.phaseVariance
#print axioms Moment185.phasePenalty
#print axioms Moment185.phaseLoss
#print axioms Moment185.independentPhase
#print axioms Moment185.keepPairs
#print axioms Moment185.phaseResonance
#print axioms Moment185.parityIdempotent
#print axioms Moment185.splitExponent
#print axioms Moment185.factorPositive
#print axioms Moment185.fastDifference
#print axioms Moment185.symmetricMonotone
#print axioms Moment185.slowPair
#print axioms Moment185.commonCost
#print axioms Moment185.incrementCancel
#print axioms Moment185.throughOpposite
#print axioms Moment185.mergeRemainder
#print axioms Moment185.integratedCap
#print axioms Moment185.densityInterior
#print axioms Moment185.retainFit
#print axioms Moment185.fittedError
#print axioms Moment185.phaseWindow
#print axioms Moment185.badLength
#print axioms Moment185.interpolationPoints
#print axioms Moment185.interpolationMass
#print axioms Moment185.shortInterval
#print axioms Moment185.shortAllocation
#print axioms Moment185.middleInterval
#print axioms Moment185.middleLoss
#print axioms Moment185.atMostOne
#print axioms Moment185.broadDensity
#print axioms Moment185.rangePacking
#print axioms Moment185.widenRange
#print axioms Moment185.capTail
#print axioms Moment185.capBound
#print axioms Moment185.capThreshold
#print axioms Moment185.fourTerms
#print axioms Moment185.broadTail
#print axioms Moment185.narrowTail
#print axioms Moment185.eraseIntervals
#print axioms Moment185.missingMass
#print axioms Moment185.concentrationAlternative
#print axioms Moment185.rareEvent
#print axioms Moment185.fourthTail
#print axioms Moment185.fourthScale
#print axioms Moment185.slopePair
#print axioms Moment185.rampIdentity
#print axioms Moment185.tripleSquare
#print axioms Moment185.capTriple
#print axioms Moment185.rampCap
#print axioms Moment185.pairCenter
#print axioms Moment185.antisymmetricShift
#print axioms Moment185.projectionPair
#print axioms Moment185.rowBudget
#print axioms Moment185.columnBudget
#print axioms Moment185.rowGram
#print axioms Moment185.GramLower
#print axioms Moment185.tentMaximum
#print axioms Moment185.rootCost
#print axioms Moment185.angularScale
#print axioms Moment185.upperTail
#print axioms Moment185.positiveWindow
#print axioms Moment185.persistence
#print axioms Moment185.retainedPieces
#print axioms Moment185.pairShift
#print axioms Moment185.shiftCost
#print axioms Moment185.trimVariance
#print axioms Moment185.sumSupport
#print axioms Moment185.centralTV
#print axioms Moment185.smoothError
#print axioms Moment185.decodeTransfer
#print axioms Moment185.tensorAffinity
#print axioms Moment185.affinityPart
#print axioms Moment185.separatedLabels
#print axioms Moment185.weightedAffinity
#print axioms Moment185.geometricOverlap
#print axioms Moment185.labelTransfer
#print axioms Moment185.projectionCost
#print axioms Moment185.overlapBudget
#print axioms Moment185.squareCost
#print axioms Moment185.capRescale
#print axioms Moment185.cutoffWindow
#print axioms Moment185.reciprocalScale
#print axioms Moment185.firstReturn
#print axioms Moment185.firstReturnRight
#print axioms Moment185.projectReturn
#print axioms Moment185.projectReturnRight
#print axioms Moment185.traceSeams
#print axioms Moment185.seamRemainder
#print axioms Moment185.doubleCross
#print axioms Moment185.cyclicCost
#print axioms Moment185.defectBlock
#print axioms Moment185.localCost
#print axioms Moment185.signedMass
#print axioms Moment185.signedMoment
#print axioms Moment185.spectralCore
#print axioms Moment185.spectralTail
#print axioms Moment185.farTranslation
#print axioms Moment185.supportGrowth
#print axioms Moment185.firstMomentCap
#print axioms Moment185.optimizeFirst
#print axioms Moment185.optimizeSecond
#print axioms Moment185.firstToQuadratic
#print axioms Moment185.capMonotone
#print axioms Moment185.outerBudget
#print axioms Moment185.singleFromPath
#print axioms Moment185.amplitudeError
#print axioms Moment185.averageChord
#print axioms Moment185.lowerPath
#print axioms Moment185.tailFromCap
#print axioms Moment185.quantileLower
#print axioms Moment185.transferTilt
#print axioms Moment185.traceProduct
#print axioms Moment185.fillerNoCarry
#print axioms Moment185.parityBuffer
#print axioms Moment185.countFlag
#print axioms Moment185.maskMaximum
#print axioms Moment185.exchangeConstant
#print axioms Moment185.fixedShape
#print axioms Moment185.MaxwellRatio
#print axioms Moment185.fixedPoint
#print axioms Moment185.heatWidth
#print axioms Moment185.pairedModes
