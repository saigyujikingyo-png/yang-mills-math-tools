import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite sums and real polynomial identities for NJ209.
   No infinite-volume or analytic assertions are formalized. -/
noncomputable section
namespace Inner209
open Finset

theorem squareSum (s : Finset ℕ) (x : ℕ → ℝ) :
    (∑ i ∈ s, x i)^2 ≤ (s.card:ℝ) * ∑ i ∈ s, (x i)^2 := by
  have hu : 0 ≤ ∑ i ∈ s, ∑ j ∈ s, (x i - x j)^2 :=
    sum_nonneg fun _ _ => sum_nonneg fun _ _ => sq_nonneg _
  simp_rw [sub_sq, sum_add_distrib, sum_sub_distrib, ← mul_sum,
    sum_const, nsmul_eq_mul, ← sum_mul] at hu
  simp_rw [← mul_sum] at hu
  linarith

theorem mergeMeans (a b x y : ℝ) (ha : 0 < a) (hb : 0 < b) :
    a*(x-(a*x+b*y)/(a+b))^2+b*(y-(a*x+b*y)/(a+b))^2 =
    a*b/(a+b)*(x-y)^2 := by
  field_simp
  ring

theorem twoBlocks (a b m : ℝ) (hm : 0 < m) (ha : m ≤ a) (hb : m ≤ b) :
    m/2 ≤ a*b/(a+b) := by
  have hp : 0 < a+b := by linarith
  rw [le_div_iff₀ hp]
  nlinarith [mul_nonneg (sub_nonneg.mpr ha) (show 0 ≤ b by linarith),
             mul_nonneg (sub_nonneg.mpr hb) (show 0 ≤ a by linarith)]

theorem stepCost (m a b : ℝ) (hm : 0 < m) :
    m^2 * (m * ((a-b)/m)^2) = m * (a-b)^2 := by
  field_simp

theorem dampedFit (x y z : ℝ) (hz : 0 < z) :
    (x-y)^2+z*y^2 = z*x^2/(1+z)+(1+z)*(y-x/(1+z))^2 := by
  field_simp
  ring

theorem graphLower (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : (3*a)^2 ≤ b*(96*a)) : 3/32*a ≤ b := by
  rcases ha.eq_or_lt with hz|hp
  · rw [← hz]; linarith
  · apply le_of_mul_le_mul_right _ hp
    linarith

theorem upperJump (x y z : ℝ) :
    (x-y)^2 ≤ 2*((x-z)^2+(y-z)^2) := by
  nlinarith [sq_nonneg (x+y-2*z)]

theorem oneModeInverse (g a : ℝ) (ha : 0 < a) :
    1-g^2/(a+g^2) = 1/(1+g^2/a) := by field_simp; ring

theorem massComparison (v x : ℝ) (hv : 0 < v) (hv' : v ≤ 1)
    (hx : 0 ≤ x) : 1 ≤ 1/(v+x)+x := by
  have hp : 0 < v+x := by positivity
  field_simp
  nlinarith [sq_nonneg (x+v-1), mul_nonneg (sub_nonneg.mpr hv') hx]

theorem weightedEnergy (v x : ℝ) (hv : 0 < v) (hx : 0 ≤ x) :
    (v/(v+x))^2 + v*x/(v+x)^2 = v/(v+x) := by field_simp

theorem bochnerSum (b a h n v : ℝ)
    (hb : b ≤ a + (h+24*a) + (h+18*a)) (ha : a ≤ n)
    (hh : h ≤ n + 13*v) : b ≤ 45*n + 26*v := by linarith

theorem updateInvariant (s : Finset ℕ) (k l : ℕ → ℝ) (m : ℝ)
    (h : ∀ i ∈ s, k i = m * l i) (hl : ∑ i ∈ s, l i = 1) :
    ∑ i ∈ s, k i = m := by
  calc
    _ = ∑ i ∈ s, m*l i := sum_congr rfl h
    _ = m := by rw [← mul_sum, hl, mul_one]

theorem tiltBounds (a b : ℝ) (ha : 6 ≤ a)
    (h : b ≤ 1/(a/2)) : b ≤ 1/3 := by
  have hi : 0 < a/2 := by linarith
  apply h.trans
  rw [div_le_div_iff₀ hi (by norm_num)]
  linarith

theorem velocityBudget (c v h d : ℝ)
    (hc : c ≤ d/3) (hv : v ≤ c/3) (hh : h ≤ c+18*v) :
    v+h ≤ (22/9)*d := by linarith

theorem tiltComposition (t h s b : ℝ) (ht : 0 < t)
    (hh : h ≤ b/t) (hs : s ≤ t^2*h) : s ≤ t*b := by
  have h' := (le_div_iff₀ ht).mp hh
  nlinarith [mul_le_mul_of_nonneg_left h' ht.le]

theorem bracketIBP (a b c : ℝ) (h : c = a-b) :
    a-b-c = 0 := by linarith

theorem crossBound (x y z a b c : ℝ) :
    (y*c-z*b)^2+(z*a-x*c)^2+(x*b-y*a)^2 ≤
    (x^2+y^2+z^2)*(a^2+b^2+c^2) := by
  nlinarith [sq_nonneg (x*a+y*b+z*c)]

theorem shellSum (m : ℕ) :
    ∑ i ∈ range m, (2*(i:ℝ)+1) = (m:ℝ)^2 := by
  induction m with
  | zero => simp
  | succ m ih => rw [sum_range_succ, ih]; push_cast; ring

theorem shellL2 (m : ℕ) :
    ∑ i ∈ range m, (2*(i:ℝ)+1)^2 = (m:ℝ)*(4*(m:ℝ)^2-1)/3 := by
  induction m with
  | zero => simp
  | succ m ih => rw [sum_range_succ, ih]; push_cast; ring

theorem centeredL2 (s : Finset ℕ) (q : ℕ → ℝ) (m : ℝ) (hm : 0 < m)
    (h : ∑ i ∈ s, q i = 1) (hc : (s.card : ℝ) = m) :
    ∑ i ∈ s, (q i - 1/m)^2 = (∑ i ∈ s, q i^2) - 1/m := by
  simp_rw [sub_sq, sum_add_distrib, sum_sub_distrib, ← sum_mul,
    ← mul_sum, h, sum_const, nsmul_eq_mul, hc]
  field_simp
  ring

theorem batchStep (m b x y : ℝ)
    (hm : 0 < m) (hb : b ≤ m) (hx : 0 ≤ x) (hy : y ≤ b*x/(4*m)) :
    y ≤ x/4 := by
  apply hy.trans
  field_simp
  linarith [mul_le_mul_of_nonneg_right hb hx]

theorem contractBatch (x : ℕ → ℝ) (h : ∀ k, x (k+1) ≤ x k/4) (m : ℕ) :
    x m ≤ (1/4:ℝ)^m * x 0 := by
  induction m with
  | zero => simp
  | succ m ih => rw [pow_succ]; linarith [h m]

theorem blockRemainder (m u x z : ℝ)
    (hm : 0 < m) (hx : x ≤ 2*m*u) (hz : z ≤ x/m) :
    z ≤ 2*u := by apply hz.trans; field_simp; linarith

theorem compensation (s : Finset ℕ) (q : ℕ → ℝ) (m b d : ℝ)
    (hm : 0 < m) (hc : (s.card : ℝ) = m) (hq : ∑ i ∈ s, q i = 1) :
    ∑ i ∈ s, (q i*b-d/m) = b-d := by
  simp_rw [sum_sub_distrib, ← sum_mul, hq, sum_const, nsmul_eq_mul, hc]
  field_simp

theorem flowBalance (m b q c : ℝ) :
    b/m+((q-1/m)*b-c/m) = q*b-c/m := by ring

theorem scoreSlopeSum (b m : ℝ) (hm : 0 < m) (hb : b ≤ m) :
    m*(b/m^2+1/m) ≤ 2 := by field_simp; linarith

theorem divergenceSquare (u v d t : ℝ)
    (h : 2*t*u*v = -u^2*(t^2+d)) :
    (v+t*u)^2 = v^2-d*u^2 := by linarith

theorem linearEdge (s : Finset ℕ) (x y : ℕ → ℝ)
    (h : ∀ i ∈ s, x i ≤ 32/3*y i) :
    (∑ i ∈ s, x i) ≤ 32/3 * ∑ i ∈ s, y i := by
  rw [Finset.mul_sum]
  exact sum_le_sum h

theorem geometricSum (d : ℝ) (m : ℕ) :
    (1-d)*(∑ j ∈ range m, d^j) = 1-d^m := by
  induction m with
  | zero => simp
  | succ m ih => rw [sum_range_succ, mul_add, ih, pow_succ]; ring

theorem pairDual (p x q y : ℝ) :
    (p*x+q*y)^2 ≤ (p^2+q^2)*(x^2+y^2) := by nlinarith [sq_nonneg (p*y-q*x)]

theorem regularizedRatio (x y z : ℝ) (hx : 0 < x) (hy : 0 < y) (hz : 0 ≤ z) :
    (x+y)/(x+y+z)-x/(x+z) = y*z/((x+y+z)*(x+z)) := by
  field_simp
  ring

theorem randomProjection (t x : ℝ) (ht : 0 ≤ t) (hx : x ≤ 1) :
    (1-t/(1+t))/(1-t/(1+t)*x) = 1/(1+t*(1-x)) := by
  have hp : 0 < 1+t := by linarith
  have hi : 0 < 1+t-t*x := by nlinarith
  have hq : 0 < 1-t/(1+t)*x := by
    rw [sub_pos, div_mul_eq_mul_div, div_lt_iff₀ hp]
    linarith
  have he : 0 < 1+t*(1-x) := by linarith
  rw [div_eq_div_iff hq.ne' he.ne']
  field_simp
  ring

theorem affineMoment (s w a c : ℝ) (hs : 0 ≤ s)
    (hw : 4*w = 1+a-c) (ha : 0 ≤ a) (hc : c ≤ s*w) :
    1/(4+s) ≤ w := by
  rw [div_le_iff₀ (by positivity)]
  linarith

theorem inverseBernstein (v e x t : ℝ)
    (he : 0 ≤ e) (hv : 0 ≤ v) (ht : 0 ≤ t) (hx : x ≤ t*e) (h : e^2 ≤ v*x) :
    e ≤ t*v := by
  rcases he.eq_or_lt with h0|h0
  · exact h0.symm.le.trans (mul_nonneg ht hv)
  · apply le_of_mul_le_mul_right _ h0
    nlinarith [mul_le_mul_of_nonneg_left hx hv]

theorem starVariance (a b c d e f : ℝ) :
    let u := (a+b+c+d+e+f)/6
    4*((a-u)^2+(b-u)^2+(c-u)^2+(d-u)^2+(e-u)^2+(f-u)^2) ≤
     (a-c)^2+(a-d)^2+(a-e)^2+(a-f)^2+
     (b-c)^2+(b-d)^2+(b-e)^2+(b-f)^2+
     (c-e)^2+(c-f)^2+(d-e)^2+(d-f)^2 := by
  dsimp
  nlinarith [sq_nonneg (a+b-c-d),sq_nonneg (a+b-e-f),sq_nonneg (c+d-e-f)]

theorem imaginaryProjection (a b c x y z s : ℝ)
    (h : s^2+x^2+y^2+z^2 = 1) :
    2*(a^2+b^2+c^2)-( (b*z-c*y)^2+(c*x-a*z)^2+(a*y-b*x)^2 )
       = (1+s^2)*(a^2+b^2+c^2)+(a*x+b*y+c*z)^2 := by
  linear_combination -(a^2+b^2+c^2)*h

theorem cornerDetection (a b c x y z s : ℝ)
    (h : s^2+x^2+y^2+z^2 = 1) :
    a^2+b^2+c^2 ≤ 2*(a^2+b^2+c^2)-
                          ((b*z-c*y)^2+(c*x-a*z)^2+(a*y-b*x)^2) := by
  rw [imaginaryProjection a b c x y z s h]
  nlinarith [mul_nonneg (sq_nonneg s)
    (show 0 ≤ a^2+b^2+c^2 by positivity),sq_nonneg (a*x+b*y+c*z)]

theorem radialTest (v w a b l : ℝ) (h : l = v-w-a+b)
    (ha : a = 0) (hb : b = 0) : l = v-w := by linarith

theorem transverseCost (t d r F s : ℝ) (ht : t ≤ 2*r+d)
    (hr : r ≤ (4+6*s)*(1+s)^2*F) (hd : d ≤ (1+s)^2*F)
    (hs : 0 ≤ s) (hf : 0 ≤ F) :
    t ≤ 13*(1+s)^3*F := by
  linarith [show 0 ≤ s^3*F by positivity, show 0 ≤ s^2*F by positivity,
     show 0 ≤ s*F by positivity]

theorem maxwell (x l n : ℝ) (hl : 0 < l) (hn : 0 ≤ n)
    (h : x^2 ≤ l) : x^2/(l*(1+n*l)) ≤ 1/(1+n*l) := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  linarith [mul_le_mul_of_nonneg_right h (show 0 ≤ 1+n*l by positivity)]

theorem ngPair (a b : ℝ) (ha : a ≤ 1/12) (hb : b ≤ 6) :
    1/12 ≤ 1/3-a-b/36 := by linarith

theorem tailFactor (a n r : ℝ) (ha : 0 < a)
    (hr : r ≤ n) : r/a ≤ n/a := by
  exact div_le_div_of_nonneg_right hr ha.le

theorem splitMasks (s : Finset ℕ) (d e : ℕ → ℝ) (v : ℝ)
    (hd : ∀ i ∈ s, d i ≤ 96*e i) (he : (∑ i ∈ s, e i) ≤ 32/3*v) :
    (∑ i ∈ s, d i) ≤ 1024*v := by
  have h := Finset.sum_le_sum hd
  rw [← Finset.mul_sum] at h
  linarith

theorem earlierPair (s : Finset ℕ) (w x y : ℕ → ℝ) (c : ℝ)
    (hx : ∀ i ∈ s, x i = c) (hy : ∑ i ∈ s, w i * y i = 0) :
    ∑ i ∈ s, w i * x i * y i = 0 := by
  calc
    _ = ∑ i ∈ s, c * (w i * y i) := by
      apply Finset.sum_congr rfl
      intro i hi
      rw [hx i hi]
      ring
    _ = 0 := by rw [← Finset.mul_sum, hy, mul_zero]

theorem scanUpper (x : ℝ) (hx : 0 ≤ x) (hy : x ≤ 1) (n : ℕ) :
    1-x^n ≤ n*(1-x) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ]
    push_cast
    have hp := pow_le_pow_left₀ hx hy n
    rw [one_pow] at hp
    nlinarith [mul_nonneg (sub_nonneg.mpr hp) (sub_nonneg.mpr hy)]

theorem twoScans (x y : ℝ) (hx : x ≤ 1) (hy : y ≤ 1) :
    1-x*y ≤ 1-x+(1-y) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy)]

theorem clippedSplit (x f g : ℝ) (hx : 0 ≤ x) :
    (f-g)^2 + x*g^2 = x/(1+x)*f^2+(1+x)*(g-f/(1+x))^2 := by
  have hp : 0 < 1+x := by positivity
  field_simp
  ring

theorem pairedSplit (x f g : ℝ) (hx : 0 ≤ x) :
    x/(1+x)*f^2 ≤ (f-g)^2+x*g^2 := by
  rw [clippedSplit x f g hx]
  exact le_add_of_nonneg_right (by positivity)

#print axioms squareSum
#print axioms mergeMeans
#print axioms twoBlocks
#print axioms stepCost
#print axioms dampedFit
#print axioms graphLower
#print axioms upperJump
#print axioms oneModeInverse
#print axioms massComparison
#print axioms weightedEnergy
#print axioms bochnerSum
#print axioms updateInvariant
#print axioms tiltBounds
#print axioms velocityBudget
#print axioms tiltComposition
#print axioms bracketIBP
#print axioms crossBound
#print axioms shellSum
#print axioms shellL2
#print axioms centeredL2
#print axioms batchStep
#print axioms contractBatch
#print axioms blockRemainder
#print axioms compensation
#print axioms flowBalance
#print axioms scoreSlopeSum
#print axioms divergenceSquare
#print axioms linearEdge
#print axioms geometricSum
#print axioms pairDual
#print axioms regularizedRatio
#print axioms randomProjection
#print axioms affineMoment
#print axioms inverseBernstein
#print axioms starVariance
#print axioms imaginaryProjection
#print axioms cornerDetection
#print axioms radialTest
#print axioms transverseCost
#print axioms maxwell
#print axioms ngPair
#print axioms tailFactor
#print axioms splitMasks
#print axioms earlierPair
#print axioms scanUpper
#print axioms twoScans
#print axioms clippedSplit
#print axioms pairedSplit

end Inner209
