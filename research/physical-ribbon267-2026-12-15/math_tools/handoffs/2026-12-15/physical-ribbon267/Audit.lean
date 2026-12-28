import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Ribbon267

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



/- Conditional rank, the order envelope, the off-diagonal ideal. -/
theorem empiricalSquare (hu : 0 ≤ u) (he : 0 ≤ e)
    (ht : x ≤ d + e) (hx : 0 ≤ x) (hs : d ≤ u) :
    x ^ 2 ≤ u ^ 2 + 2 * u * e + e ^ 2 := by
  have hz : x ≤ u + e := by linarith
  nlinarith [mul_nonneg (sub_nonneg.mpr hz) (show 0 ≤ u+e+x by positivity)]

theorem rootControl (hz : 0 ≤ z) (hgz : g ≤ z)
    (hz1 : z ≤ 1) : g ≤ Real.sqrt z := by
  have hs := Real.sq_sqrt hz
  nlinarith [Real.sqrt_nonneg z, mul_nonneg hz (sub_nonneg.mpr hz1)]

theorem dropNegativePart (hm : 0 ≤ m) (hd : d ≤ u) :
    (max d m - m)^2 ≤ (max d m - m)*u := by
  rcases le_total d m with h|h
  · rw [max_eq_right h]; simp
  · rw [max_eq_left h]
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ u-(d-m) by linarith)]

theorem orderPair (hd : 0 ≤ d) (hu : d ≤ u) : d*d ≤ d*u :=
  mul_le_mul_of_nonneg_left hu hd

theorem envelopeBound
    (hl : d*d ≤ x) (hu : x ≤ r*d) (hr : 0 ≤ r) : x ≤ r^2 := by
  have h : d ≤ r := by
    by_contra! hg
    nlinarith [mul_pos (sub_pos.mpr hg) (show 0 < d by linarith)]
  nlinarith [mul_nonneg hr (sub_nonneg.mpr h)]

theorem disjointSameColumn (hw : w < 1) (ht : 0 ≤ t)
    (h : t = w*t) : t = 0 := by
  by_contra hx
  nlinarith [mul_pos (sub_pos.mpr hw) (lt_of_le_of_ne ht (Ne.symm hx))]

theorem mergedOtherLeg (hx : 0 < x) (hy : 0 < y)
    (h : 0 ≤ d) (hz : x*y*d ≤ 0) : d = 0 := by
  by_contra ht
  exact (not_lt_of_ge hz) (mul_pos (mul_pos hx hy) (lt_of_le_of_ne h (Ne.symm ht)))

theorem infimumOrder (hm : 0 ≤ m) (h : m ≤ a) : m^2 ≤ a^2 := by
  have ha := hm.trans h
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (add_nonneg hm ha)]

theorem envelopeProduct (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hx : a ≤ x) (hy : b ≤ y) : a*b ≤ x*y :=
  mul_le_mul hx hy hb (ha.trans hx)

theorem sumEnvelope {ι : Type} (s : Finset ι) (r p u : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hr : ∀ i ∈ s, 0 ≤ r i)
    (hu : ∀ i ∈ s, r i ≤ u i) :
    ∑ i ∈ s, p i * (r i)^2 ≤ ∑ i ∈ s, p i * (u i)^2 := by
  apply Finset.sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_left (infimumOrder (hr i hi) (hu i hi)) (hp i hi)

theorem positiveColumnSum {ι : Type} (s : Finset ι) (r : ι → ℝ)
    (hr : ∀ i ∈ s, 0 ≤ r i) (h0 : ∑ i ∈ s, r i = 0) (i : ι)
    (hi : i ∈ s) : r i = 0 := by
  have hle := Finset.single_le_sum hr hi
  linarith [hr i hi]

theorem orderZeno (hq : 0 ≤ q) (hp : q ≤ 1)
    (h : q*q ≥ q) : q * q = q := by
  nlinarith [mul_nonneg hq (sub_nonneg.mpr hp)]

theorem uniquenessTrace (hp : p = x) (hq : q = x)
    (h : x ≤ y) (ht : 0 ≤ p + q - 2*y) : p+q-2*y = 0 := by
  linarith

/- Posterior chains, inset events, and the two-wall score. -/
theorem splitIdentity (h : j = a + b + c - d - e - f - g) :
    a+b+c=j+d+e+f+g := by linarith

theorem threeWallTail (hi : j = a+b+c-d-e-f-g)
    (hc : c ≤ v) (hd : -d ≤ v) (he : -e ≤ v) (hf : -f ≤ v)
    (hg : -g ≤ v) : j ≤ a+b+5*v := by linarith

theorem twoWallTail (hi : a = j - x + b - y)
    (hx : -x ≤ v) (hb : b ≤ 4*v) (hy : -y ≤ v) :
    a ≤ j + 6*v := by linarith

theorem outerUnion (ha : a ≤ u+v-z) (hu : u ≤ d)
    (hv : v ≤ d) (hz : x ≤ z) : a ≤ d+(d-x) := by linarith

theorem nearbyWindows (hx : a ≤ c) (hy : b ≤ c) :
    a+b-2*z ≤ 2*(c-z) := by linarith

theorem pairCount (n : ℕ) : (n:ℝ) ≤ 1 + n * ((n:ℝ)-1)/2 := by
  rcases n with _|n
  · norm_num
  rcases n with _|n
  · norm_num
  have h : 2 ≤ ((n+2:ℕ):ℝ) := by simp
  nlinarith [mul_nonneg (sub_nonneg.mpr h)
    (show 0 ≤ ((n+2:ℕ):ℝ)-1 by linarith)]

theorem weightedLow (hn : 0 < n) (h : n*p ≤ n*(1-a)+a+x) :
    p ≤ 1-a + (a+x)/n := by
  rw [← sub_le_iff_le_add', le_div_iff₀ hn]
  linarith

theorem projectionGate (h : c ≤ k*e) (hk : 0 ≤ k) (he : e ≤ u) :
    c ≤ k*u := h.trans (mul_le_mul_of_nonneg_left he hk)

theorem seamProjection (hd : 0 ≤ d) (hx : x ≤ a) (hy : y ≤ b)
    (hc : b ≤ c) : d * (x+y) ≤ d * (a+c) := by
  exact mul_le_mul_of_nonneg_left (by linarith) hd


/- Real Wilson deletion and the one-sided reflection test. -/
theorem fourMarginals (ha : -e ≤ a ∧ a ≤ e) (hb : -e ≤ b ∧ b ≤ e)
    (hc : -e ≤ c ∧ c ≤ e) (hd : -e ≤ d ∧ d ≤ e) :
    -4*e ≤ a + b - c - d ∧ a+b-c-d ≤ 4*e := by
  constructor <;> linarith [ha.1, ha.2, hb.1, hb.2, hc.1, hc.2, hd.1, hd.2]

theorem geometricFourier (h : t ≠ 1) :
    (1+t)/(1-t)^3-1 = t*(4-3*t+t^2)/(1-t)^3 := by
  have hz : 1-t≠0 := sub_ne_zero.mpr (Ne.symm h)
  field_simp
  ring

theorem deletionWidth (hx : 0 ≤ x) (hq : 1 ≤ q)
    (h : (1+x)*q ≤ t) : x ≤ t := by
  nlinarith [mul_nonneg hx (sub_nonneg.mpr hq)]

theorem angularCover (ha : a ≤ b+c+d+e)
    (hb : b ≤ m) (hc : c ≤ m) (hd : d ≤ m) (he : e ≤ m) :
    a/4 ≤ m := by linarith

theorem reflectionLoss (hp : t ≤ e) (hx : x = t-(1-t)) :
    x ≤ -1+2*e := by linarith

theorem reflectionSubmeasure (hp : x ≤ e) (hr : 0 ≤ x-y) :
    x+y ≤ 2*e := by linarith

theorem reflectionMarginal (hx : u*v ≤ x^2) (ht : 0 ≤ x) (he : x ≤ e) :
    u*v ≤ e^2 := hx.trans (infimumOrder ht he)

theorem pathMoment (hx : 0 ≤ x) (hs : 0 ≤ s)
    (hu : x ≤ 2) (hv : s ≤ 2) :
    (x+s-x*s)^2+x*(2-x)*s*(2-s)/2 ≤ x^2+s^2+4*x*s := by
  have h1 := mul_nonneg (mul_nonneg hx hs)
    (mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hv))
  have h2 := mul_nonneg (mul_nonneg hx hs)
    (show 0 ≤ x+s-x*s by nlinarith [mul_nonneg hx (sub_nonneg.mpr hv),
                                      mul_nonneg hs (sub_nonneg.mpr hu)])
  have h3 := mul_nonneg (mul_nonneg hx hs) (mul_nonneg hx hs)
  nlinarith only [h1,h2,h3, mul_nonneg (mul_nonneg hx hs) (add_nonneg hx hs)]

theorem conditionalFidelity (ha : 0 < a) (he : x = u/a+e*a/2)
    (hu : a^2*e=2*u) : x = e*a := by
  have h : u / a = e * a / 2 := by
    apply (div_eq_iff ha.ne').mpr
    linarith
  linarith

theorem additiveRankError (h1 : x ≤ f+e) (h2 : 0 ≤ x) : x^2 ≤ 2*(f^2+e^2) := by
  have hc := infimumOrder h2 h1
  nlinarith [sq_nonneg (f-e)]

#print axioms empiricalSquare
#print axioms rootControl
#print axioms dropNegativePart
#print axioms orderPair
#print axioms envelopeBound
#print axioms disjointSameColumn
#print axioms mergedOtherLeg
#print axioms infimumOrder
#print axioms envelopeProduct
#print axioms sumEnvelope
#print axioms positiveColumnSum
#print axioms orderZeno
#print axioms uniquenessTrace
#print axioms splitIdentity
#print axioms threeWallTail
#print axioms twoWallTail
#print axioms outerUnion
#print axioms nearbyWindows
#print axioms pairCount
#print axioms weightedLow
#print axioms projectionGate
#print axioms seamProjection
#print axioms fourMarginals
#print axioms geometricFourier
#print axioms deletionWidth
#print axioms angularCover
#print axioms reflectionLoss
#print axioms reflectionSubmeasure
#print axioms reflectionMarginal
#print axioms pathMoment
#print axioms conditionalFidelity
#print axioms additiveRankError

end Ribbon267
