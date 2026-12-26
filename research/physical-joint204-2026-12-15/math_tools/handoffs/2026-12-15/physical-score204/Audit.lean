import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite sums and real scalar arguments from NS. The measure, gauge and
   differential operator statements require the proofs in the text. -/
noncomputable section
namespace Score204
open Finset
variable {ι : Type*}

theorem objective (x b h : ℝ) :
    (b-h)^2+x*h^2 = b^2-2*b*h+(1+x)*h^2 := by ring

theorem resolvent (x b h : ℝ) (hx : 0 ≤ x) :
    (b-h)^2+x*h^2-b^2*x/(1+x) = (b-(1+x)*h)^2/(1+x) := by
  have h1 : 0 < 1+x := by linarith
  field_simp
  ring

theorem flowNorm (x : ℝ) (hx : 0 ≤ x) : x/(1+x)^2 ≤ 1/4 := by
  apply (div_le_iff₀ (by positivity : 0 < (1+x)^2)).2
  nlinarith [sq_nonneg (x-1)]

theorem conditionalSplit (p : Finset ι) (w u : ι → ℝ) (a b : ℝ)
    (hc : ∑ i ∈ p, w i * (u i - a) = 0) :
    ∑ i ∈ p, w i * (u i - b)^2 =
    (∑ i ∈ p, w i * (u i - a)^2) + (∑ i ∈ p, w i)*(a-b)^2 := by
  calc
    _ = ∑ i ∈ p, ((w i * (u i - a)^2 + w i*(a-b)^2) +
           w i * (u i-a)*(2*(a-b))) := by
      exact sum_congr rfl fun i _ => by ring
    _ = _ := by rw [sum_add_distrib, sum_add_distrib, ← sum_mul,
                     ← sum_mul, hc, zero_mul, add_zero]

theorem ridgeWhite (y d e x : ℝ) (hd : 0 ≤ d) (he : 0 < e)
    (hy : 0 ≤ y) (h : x^2 ≤ d*y) : x^2/(d+e) ≤ y := by
  apply (div_le_iff₀ (by positivity : 0 < d+e)).2
  nlinarith

theorem sensorEnergy (a d v m t b : ℝ) (hb : 0 < b)
    (h : a+v=m) (he : t*d ≤ b*v) : a+t*d/b ≤ m := by
  have : t*d/b ≤ v := (div_le_iff₀ hb).2 (by linarith)
  linarith

theorem commonTrial (q a s n x t m r : ℝ)
    (ht : 0 < t) (hx : 0 ≤ x) (ha : 0 ≤ a)
    (hs : 0 < s) (hn : 0 < n) (hq : 0 < q)
    (hr : q*r ≤ q*a + s*n*x) (hm : a+t*x ≤ m) :
    min 1 (q*t/(s*n)) * r ≤ m := by
  rcases le_total (q*t) (s*n) with h | h
  · rw [min_eq_right ((div_le_iff₀ (by positivity : 0 < s*n)).2 (by linarith)),
        div_mul_eq_mul_div]
    apply (div_le_iff₀ (by positivity : 0 < s*n)).2
    linarith [mul_le_mul_of_nonneg_left hr ht.le, mul_le_mul_of_nonneg_right h ha,
      mul_le_mul_of_nonneg_right hm (by positivity : 0 ≤ s*n)]
  · rw [min_eq_left ((le_div_iff₀ (by positivity : 0 < s*n)).2 (by linarith)),
        one_mul]
    apply (mul_le_mul_iff_right₀ hq).mp
    linarith [mul_le_mul_of_nonneg_right h hx, mul_le_mul_of_nonneg_left hm hq.le]

theorem meanTilt (v v' h h' : ℝ) (hdec : (v-v')*(h-h') ≤ 0) :
    v*h+v'*h' ≤ v*h'+v'*h := by linarith

theorem siteCost (l x y b : ℝ) (hb : 0 < b) (hx : x ≤ l^2*y)
    (hy : b*y ≤ 3) : x ≤ 3*l^2/b := by
  apply (le_div_iff₀ hb).2
  linarith [mul_le_mul_of_nonneg_left hx hb.le,
    mul_le_mul_of_nonneg_left hy (sq_nonneg l)]

theorem conditionalFactor (n b k : ℝ) (hn : 1 ≤ n) (hk : 0 < k)
    (hb : 36*k < b) : 0 ≤ 1-(1-36*k/b)/n ∧ 1-(1-36*k/b)/n < 1 := by
  have hn' : 0 < n := by linarith
  have hb' : 0 < b := by linarith
  have h : 36*k/b < 1 := (div_lt_iff₀ hb').2 (by linarith)
  have h' : 0 ≤ 36*k/b := by positivity
  have hu : (1-36*k/b)/n ≤ 1 := (div_le_iff₀ hn').2 (by linarith)
  have hl : 0 < (1-36*k/b)/n := div_pos (by linarith) hn'
  exact ⟨by linarith, by linarith⟩

theorem geometricBudget (b k n : ℝ) (hn : 0 < n) (hk : 0 < k)
    (hb : 36*k < b) :
    3/(b*n) / (1-(1-(1-36*k/b)/n)) = 3/(b-36*k) := by
  have hb' : 0 < b := by linarith
  rw [sub_sub_cancel]
  have ha : 0 < 1-36*k/b := sub_pos.mpr ((div_lt_iff₀ hb').2 (by linarith))
  have hc : 0 < b-36*k := by linarith
  field_simp

theorem pinCovariance (t k b : ℝ) (ht : 0 < t) (hb : 0 < b)
    (hk : t*k=b) (hu : 84*t ≤ 1) : 3/(k-42*b) ≤ 6*t/b := by
  have he := mul_le_mul_of_nonneg_right hu hb.le
  have hp : 0 < k-42*b := by
    by_contra! h
    linarith [mul_nonpos_of_nonneg_of_nonpos ht.le h]
  apply (div_le_div_iff₀ hp hb).2
  linarith

theorem pairEnergy (d e b t v : ℝ) (hb : 0 < b)
    (h : d ≤ 2*e) (he : e ≤ 6*t*b*v) : d/b ≤ 12*t*v := by
  apply (div_le_iff₀ hb).2
  linarith

theorem spectralTail (p : Finset ι) (w l : ι → ℝ) (a : ℝ)
    (hw : ∀ i ∈ p, 0 ≤ w i) (hl : ∀ i ∈ p, a ≤ l i) :
    a*(∑ i ∈ p, w i) ≤ ∑ i ∈ p, l i * w i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hl i hi) (hw i hi)

theorem lowWindow (u x v d e m t : ℝ) (hu : 0 < u) (ht : 0 ≤ t)
    (hm : m=x+v+e) (hd : v ≤ d) (he : u*e ≤ 12*t*v) :
    m-(1+12*t/u)*d ≤ x := by
  have h : e ≤ 12*t/u*d := by
    rw [div_mul_eq_mul_div]
    apply (le_div_iff₀ hu).2
    linarith [mul_le_mul_of_nonneg_left hd (by positivity : 0 ≤ 12*t)]
  linarith

theorem staticBound (m d t c a : ℝ)
    (hm : m-d ≤ 6*t*c) (hd : d ≤ a) : m ≤ a+6*t*c := by linarith

theorem staticGate (m q t s n c d y : ℝ)
    (hm : m ≤ d+6*t*c) (hn : 0 < n) (hs : 0 < s) (ht : 0 < t)
    (hq : 0 < q) (hy : q*t*y ≤ s*n*m) :
    y ≤ s*n/q*(d/t+6*c) := by
  apply (mul_le_mul_iff_right₀ (by positivity : 0 < q*t)).mp
  have e : q*t*(s*n/q*(d/t+6*c)) = s*n*(d+6*t*c) := by
    field_simp
  rw [e]
  exact hy.trans (mul_le_mul_of_nonneg_left hm (by positivity))

theorem linearPrediction (c r x : ℝ) (hc : 0 ≤ c) (hr : 0 < r) :
    c*(1-r*x)^2+r*x^2-c/(1+r*c) = r*(1+r*c)*(x-c/(1+r*c))^2 := by
  have hp : 0 < 1+r*c := by positivity
  field_simp
  ring

theorem observationCap (c r : ℝ) (hc : 0 ≤ c) (hr : 0 < r) :
    c/(1+r*c) ≤ 1/r := by
  apply (div_le_div_iff₀ (by positivity) hr).2
  linarith

theorem centeredMass (a b x y : ℝ) :
    (a-x)*(b-y) = a*b-x*y-x*(b-y)-y*(a-x) := by ring

theorem heatProduct (a b c x y z : ℝ) (hc : 0 < c) :
    x*y/c-(x*b+a*y)*z/c^2+a*b*z^2/c^3 =
      c*((x*c-a*z)/c^2)*((y*c-b*z)/c^2) := by
  field_simp
  ring

theorem squaredResidual (a b k : ℝ) (hk : 0 ≤ k)
    (h : (a-b)^2 ≤ k^2) : a-k ≤ b ∧ b ≤ a+k := by
  constructor
  · by_contra! h'
    nlinarith
  · by_contra! h'
    nlinarith

theorem normalizedLoss (s n d q r : ℝ) (hq : 0 < q) (hr : 0 < r) :
    (s*n/q^2)*(d*q/(4*r)) = s*n*d/(4*r*q) := by field_simp

theorem productBarrier (x y k z : ℝ) (hh : z-k ≤ x)
    (hc : x^2 ≤ y) : (max 0 (z-k))^2 ≤ y := by
  rcases le_total (z-k) 0 with h | h
  · rw [max_eq_left h]
    nlinarith
  · rw [max_eq_right h]
    nlinarith

theorem boundedSignal (x y z c : ℝ) (hx : 0 ≤ x) (hc : 0 < c)
    (hy : y ≤ c) (h : z ≤ x*y) : z/c ≤ x := by
  apply (div_le_iff₀ hc).2
  exact h.trans (mul_le_mul_of_nonneg_left hy hx)

theorem twoFilters {V : Type*} [AddCommGroup V] (P L : V →+ V) (x : V) :
    x - P (L x) = (x-P x) + P (x-L x) ∧
    x - L (P x) = (x-L x) + L (x-P x) := by
  constructor <;> rw [map_sub, sub_add_sub_cancel]

theorem liftedDifference (d h x y : ℝ) :
    (d-h)*(x-y) = d*x-d*y-h*x+h*y := by ring

theorem projectedMass (q a v w : ℝ) (ha : 0 ≤ a)
    (hv : v ≤ q/4) (hw : w ≤ a*v) : w ≤ a*q/4 := by
  linarith [mul_le_mul_of_nonneg_left hv ha]

theorem exteriorTail (q b x y : ℝ) (hb : 0 < b)
    (hx : b*x ≤ y) (hy : y ≤ q/2) : x ≤ q/(2*b) := by
  apply (le_div_iff₀ (by positivity : 0 < 2*b)).2
  linarith

theorem dualTest (t s n x y q : ℝ) (ht : 0 < t) (hq : 0 < q) :
    (n/t*x)*(s*t/q^2*y) = s*n/q^2*(x*y) := by field_simp

theorem survivingHalf (x y z : ℝ) (hz : 0 ≤ z)
    (h : z ≤ x+y) (hy : y ≤ z/2) : z^2/4 ≤ x^2 := by nlinarith

theorem rankAverage (p : Finset ι) (x : ι → ℝ) (m : ℝ)
    (h : ∑ i ∈ p, x i = p.card*m) :
    (p.card:ℝ)*m^2 ≤ ∑ i ∈ p, (x i)^2 := by
  have h0 : 0 ≤ ∑ i ∈ p, (x i - m)^2 :=
    sum_nonneg fun _ _ => sq_nonneg _
  have h1 : (∑ i ∈ p, (x i-m)^2) =
      (∑ i ∈ p, (x i)^2) - 2*m*(∑ i ∈ p, x i) + p.card*m^2 := by
    calc
      _ = ∑ i ∈ p, ((x i)^2 - 2*m*x i + m^2) := by
        exact sum_congr rfl fun i _ => by ring
      _ = _ := by rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, sum_const,
                         nsmul_eq_mul]
  rw [h1,h] at h0
  linarith

theorem shiftTail (z u : ℝ) (h : z ≤ 1+u) (hz : 0 ≤ z) :
    z^2 ≤ 2+2*u^2 := by nlinarith [sq_nonneg (1-u)]

theorem slabBudget (a v w : ℝ) (h : a ≤ 4*w) (hw : w ≤ 1/4)
    (hv : 3-a ≤ 4*v) : 1/2 ≤ v := by linarith

theorem gaugePrice (c n a b : ℝ)
    (hb : 0 < b) (hu : b*n ≤ 2*c^2) (ha : c^2/2 ≤ a) :
    c^2*n/64 ≤ a^2/(8*b) := by
  apply (le_div_iff₀ (by positivity : 0 < 8*b)).2
  have h1 := mul_le_mul_of_nonneg_left hu (sq_nonneg c)
  have h2 : c^4/4 ≤ a^2 := by nlinarith [sq_nonneg (a-c^2/2)]
  linarith

theorem sixTerms (x a b c d e f : ℝ) (h : x=a+b+c+d+e+f) :
    x^2 ≤ 6*(a^2+b^2+c^2+d^2+e^2+f^2) := by
  rw [h]
  have hh : 0 ≤ (a-b)^2+(a-c)^2+(a-d)^2+(a-e)^2+(a-f)^2+
      (b-c)^2+(b-d)^2+(b-e)^2+(b-f)^2+(c-d)^2+(c-e)^2+(c-f)^2+
      (d-e)^2+(d-f)^2+(e-f)^2 := by positivity
  linarith

theorem entropyCharge (x a b : ℝ) (hx : x ≤ 6*a) (ha : a ≤ 192*b) :
    x ≤ 1152*b := by linarith

theorem electricCancellation (a u v r b : ℝ) (hr : 0 < r) :
    b^2*u*v-a*(b/r*u+b*r*v)^2/2 =
      (1-a)*b^2*u*v-a*((b/r*u)^2+(b*r*v)^2)/2 := by
  field_simp
  ring

theorem explainedRoot (u v x y k z : ℝ)
    (hk : 0 ≤ k) (hu : x^2 ≤ u) (hv : y^2 ≤ v)
    (hz : z ≤ k*(x*y)) : 2*z ≤ (u+v)*k := by
  have he : 2*(x*y) ≤ u+v := by nlinarith [sq_nonneg (x-y)]
  linarith [mul_le_mul_of_nonneg_left he hk]

theorem covarianceResidue (v w h d e : ℝ) (hc : v+w-2*h=e)
    (he : e ≤ d) : v+w ≤ 2*h+d := by linarith

theorem signedIntegration (v h d x y : ℝ) (hv : 0 < v) (hy : 0 ≤ y)
    (he : v ≤ 2*h+d) (hc : 2*x ≤ y) : 2*x/(2*h+d) ≤ y/v := by
  apply (div_le_div_iff₀ (by linarith : 0 < 2*h+d) hv).2
  exact (mul_le_mul_of_nonneg_right hc hv.le).trans
    (mul_le_mul_of_nonneg_left he hy)

theorem ratioGate (s n q t d m e x : ℝ)
    (ht : 0 < t) (hq : 0 < q) (hs : 0 < s) (hn : 0 < n)
    (hd : 0 < d) (hm : q*t*x ≤ s*n*m)
    (he : 1+2*m/d ≤ e) : x ≤ s*n*d/(2*q*t)*(e-1) := by
  have hu : 2*m ≤ (e-1)*d :=
    (div_le_iff₀ hd).1 (by linarith : 2*m/d ≤ e-1)
  rw [div_mul_eq_mul_div]
  apply (le_div_iff₀ (by positivity : 0 < 2*q*t)).2
  linarith [mul_le_mul_of_nonneg_left hu (by positivity : 0 ≤ s*n)]

theorem softError (t c : ℝ) (ht : 0 < t) (hc : 0 ≤ c)
    (h : t^2+c^2=1) : (1-c)/t=t/(1+c) := by
  have : 0 < 1+c := by linarith
  field_simp
  nlinarith

theorem signPair (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (x+y)/2 * (1-((x-y)/(x+y))^2) = 2*x*y/(x+y) := by
  have : 0 < x+y := by positivity
  field_simp
  ring

theorem freeEnvelope (p t x y : ℝ) (hp : 0 ≤ p) (ht : 0 < t)
    (hx : x ≤ 1) (hy : y ≤ 2) :
    x+y/(p+1/t) ≤ 1+2*t := by
  have h : y/(p+1/t) ≤ 2*t := by
    apply (div_le_iff₀ (by positivity : 0 < p+1/t)).2
    have h1 : 2*t*(p+1/t)=2*t*p+2 := by field_simp
    rw [h1]
    nlinarith
  linarith

#print axioms objective
#print axioms resolvent
#print axioms flowNorm
#print axioms conditionalSplit
#print axioms ridgeWhite
#print axioms sensorEnergy
#print axioms commonTrial
#print axioms meanTilt
#print axioms siteCost
#print axioms conditionalFactor
#print axioms geometricBudget
#print axioms pinCovariance
#print axioms pairEnergy
#print axioms spectralTail
#print axioms lowWindow
#print axioms staticBound
#print axioms staticGate
#print axioms linearPrediction
#print axioms observationCap
#print axioms centeredMass
#print axioms heatProduct
#print axioms squaredResidual
#print axioms normalizedLoss
#print axioms productBarrier
#print axioms boundedSignal
#print axioms twoFilters
#print axioms liftedDifference
#print axioms projectedMass
#print axioms exteriorTail
#print axioms dualTest
#print axioms survivingHalf
#print axioms rankAverage
#print axioms shiftTail
#print axioms slabBudget
#print axioms gaugePrice
#print axioms sixTerms
#print axioms entropyCharge
#print axioms electricCancellation
#print axioms explainedRoot
#print axioms covarianceResidue
#print axioms signedIntegration
#print axioms ratioGate
#print axioms softError
#print axioms signPair
#print axioms freeEnvelope

end Score204
