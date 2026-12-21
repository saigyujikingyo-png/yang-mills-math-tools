import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite sums and scalar implications in RN. No continuum claims. -/
noncomputable section
namespace Rim202
open Finset
variable {ι : Type*}

-- RN6. The two conditional denominators are allowed to differ.
theorem armRatio (a b l r p : ℝ) (hl : 0 < l) (hr : 0 < r) (hp : 0 < p) :
    a/l*(b/r) = a*b/p * (p/(l*r)) := by
  field_simp

theorem armLow (s u v w d b : ℝ) (h : u+v=s+w) (hu : u ≤ d) (hv : v ≤ d)
    (hw : -b ≤ w) : s ≤ 2*d+b := by linarith

theorem sameArm (s : Finset ι) (p e : ι → ℝ) (hp : ∀ i ∈ s, 0 ≤ p i)
    (h : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i * e i)^2 ≤ ∑ i ∈ s, p i * e i^2 := by
  set m := ∑ i ∈ s, p i * e i
  have h' : 0 ≤ ∑ i ∈ s, p i * (e i - m)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  simp_rw [show ∀ i, p i * (e i - m)^2 =
    p i * e i^2 - p i * e i * (2*m) + p i * m^2 from fun i => by ring] at h'
  rw [sum_add_distrib, sum_sub_distrib, ← sum_mul, ← sum_mul, h] at h'
  change 0 ≤ (∑ i ∈ s, p i * e i^2) - m * (2*m) + 1 * m^2 at h'
  nlinarith

-- RN8--11. Endpoint density and conditional comparison.
theorem traceCycle (s : Finset ι) (d e : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ d i) (h' : ∀ i ∈ s, d i ≤ e i) :
    ∏ i ∈ s, d i ≤ ∏ i ∈ s, e i := Finset.prod_le_prod h h'

theorem secondDensity (f g k t z : ℝ) (ht : 0 < t) (hz : 0 < z) :
    (z*f*g/t)^2 * (k*t/z) = z*f^2*g^2*(k/t) := by field_simp

theorem fillDensity (s : Finset ι) (k : ι → ℝ) (f g z t : ℝ)
    (hs : ∑ i ∈ s, k i = t) (ht : 0 < t) (hz : 0 < z) :
    ∑ i ∈ s, (z*f*g/t)^2 * (k i*t/z) = z*f^2*g^2 := by
  simp_rw [secondDensity _ _ _ _ _ ht hz]
  rw [← mul_sum, ← sum_div, hs, div_self ht.ne', mul_one]

theorem projectionBound (b a r : ℝ) (hr : 0 ≤ r) (hb : a ≤ b) :
    r*a ≤ r*b := mul_le_mul_of_nonneg_left hb hr

theorem centerShift (s : Finset ι) (x y : ι → ℝ)
    (h : ∑ i ∈ s, y i = ∑ i ∈ s, x i) :
    ∑ i ∈ s, (x i + y i) = 2 * ∑ i ∈ s, x i := by
  rw [sum_add_distrib, h]
  ring

theorem fourWeights (a b c d : ℝ) :
    4*(a*b*c*d) ≤ a^4+b^4+c^4+d^4 := by
  nlinarith [sq_nonneg (a*b-c*d), sq_nonneg (a^2-b^2), sq_nonneg (c^2-d^2)]

theorem fourthSum (s : Finset ι) (p a b c d : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    4 * (∑ i ∈ s, p i*(a i*b i*c i*d i)) ≤
      ∑ i ∈ s, p i*(a i^4+b i^4+c i^4+d i^4) := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [mul_left_comm]
  exact mul_le_mul_of_nonneg_left (fourWeights _ _ _ _) (hp i hi)

-- RN14. Keep the true diagonal when expanding a neutral crossing.
theorem trueDiagonal (a b c d h k t : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hah : a ≤ h) (hbk : b ≤ k) (hw : h*k ≤ t*(c*d)) :
    (a*b)^2 ≤ t*(a*b*c*d) := by
  have hv := (mul_le_mul hah hbk hb (ha.trans hah)).trans hw
  calc
    _ = a*b*(a*b) := by ring
    _ ≤ a*b*(t*(c*d)) := mul_le_mul_of_nonneg_left hv (mul_nonneg ha hb)
    _ = _ := by ring

theorem fourCycle (x y u v a b c d : ℝ) :
    (x*a*y)*(u*b*v)*(x*c*v)*(u*d*y) =
      (x*y*u*v)^2*(a*b*c*d) := by ring

theorem traceCost (s : Finset ι) (q r : ι → ℝ) (b : ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (hr : ∀ i ∈ s, r i ≤ b) :
    ∑ i ∈ s, q i * r i ≤ (∑ i ∈ s, q i) * b := by
  rw [sum_mul]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hr i hi) (hq i hi)

theorem removeBad (x good bad e d k : ℝ) (h : x ≤ good+bad)
    (hg : good ≤ d*k) (hb : bad ≤ e) : x ≤ d*k+e := by linarith

-- RN17--18. A finite positive matching, followed by three reflections.
theorem sameBin (x y z : ℝ) (hz : 0 < z) :
    (x/z)*y = x*(y/z) := by field_simp

theorem reflectFour (a b c d : ℝ) (h : b^2 ≤ a*c) (k : c^2 ≤ a*d) :
    b^4 ≤ a^3*d := by
  have h' : (b^2)^2 ≤ (a*c)^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (by nlinarith : 0 ≤ a*c+b^2)]
  nlinarith [mul_le_mul_of_nonneg_left k (sq_nonneg a)]

theorem reflectEight (a b c d e : ℝ) (h : b^2 ≤ a*c)
    (k : c^2 ≤ a*d) (l : d^2 ≤ a*e) : b^8 ≤ a^7*e := by
  have h₁ := reflectFour a b c d h k
  have h₂ : 0 ≤ b^4 := by positivity
  have h₃ := mul_self_le_mul_self h₂ h₁
  nlinarith [mul_le_mul_of_nonneg_left l (by positivity : 0 ≤ a^6)]

theorem reciprocalFailure (a b c : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (h : b^2 < a*c) :
    (1/a)*(1/c) < (1/b)^2 := by
  field_simp
  nlinarith

-- RN19. The conditional second sample uses the first row only once.
theorem changeReplica (p q t a : ℝ) (hq : 0 < q) (ha : 0 < a) :
    (t*q) * ((p/q)/a) = t*p/a := by field_simp

theorem restrictReplica (f a e : ℝ) (he : 0 < e) (hf : f ≤ 1/e)
    (ha : e ≤ a) : f/a ≤ 1/e^2 := by
  have ha' : 0 < a := he.trans_le ha
  rw [div_le_div_iff₀ ha' (sq_pos_of_pos he)]
  have h := (le_div_iff₀ he).mp hf
  nlinarith [mul_le_mul_of_nonneg_right h he.le]

theorem smallMass (s : Finset ι) (p d : ι → ℝ) (e : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hd : ∀ i ∈ s, d i ≤ e) :
    ∑ i ∈ s, p i*d i ≤ (∑ i ∈ s, p i)*e := traceCost s p d e hp hd

theorem twoReplicaTV (x y : ℝ) (hy : y ≤ 2*x) :
    x + 2*y ≤ 5*x := by linarith

-- RN20--23. No identification of the tested ratio with the likelihood is needed.
theorem neutralSwap (a b c d : ℝ) :
    (a*b-c*d) = -(c*d-a*b) := by ring

theorem affinitySplit (x y a : ℝ) (hx : x ≤ a) (hy : y ≤ a) :
    x+y ≤ 2*a := by linarith

theorem lowInformation (a b u : ℝ) (hb : 0 ≤ b)
    (hu : 0 ≤ u) (h : a^2 ≤ (u*b)^2) : a ≤ u*b := by
  nlinarith [mul_nonneg hu hb]

theorem disjointPair (a b c d : ℝ) (h : a*b=0) :
    (a*c+b*d)^2 = a^2*c^2+b^2*d^2 := by
  nlinarith [congrArg (fun x : ℝ => 2*x*c*d) h]

theorem histogramCost (u v w s t : ℝ) (hw : 0 ≤ w)
    (hu : u ≤ s) (hv : v ≤ t) : 2*u-w+v ≤ 2*s+t := by linarith

theorem entropySplit (u v w x y p : ℝ) :
    (u-x)+(v-y)-(w-p) = (u+v-w)-(x+y-p) := by ring

-- RN25--28. Pointwise chain rules in log densities.
theorem gapChain (abc ab ac bc a b c one : ℝ) :
    (abc+c-ac-bc) = (abc+b-ab-bc) - (ac+one-a-c) + (ab+one-a-b) := by ring

theorem gapHigh (x y z b d : ℝ) (hx : d+2*b ≤ x)
    (hy : y ≤ b) (hz : -b ≤ z) : d ≤ x-y+z := by linarith

theorem singleGap (abc ab ac bc a b c one : ℝ) :
    (abc+c-ac-bc)+(abc+b-ab-bc) =
      (abc+one-a-bc)+(abc+a-ab-ac)-(bc+one-b-c) := by ring

theorem chooseGap (x y d : ℝ) (h : 2*d ≤ x+y) :
    d ≤ x ∨ d ≤ y := by
  by_contra! h'
  linarith

theorem oneBySymmetry (x y z : ℝ) (h : x = y) (hz : z ≤ x+y) :
    z/2 ≤ x := by linarith


-- RN29--35. Whole-arc exchange and probability retained on good boxes.
theorem junctionRatio (x y a b c d : ℝ) (hx : 0 < x) (hy : 0 < y)
    (hc : 0 < c) (hd : 0 < d) :
    (x*y*(a*b))/(x*y*(c*d)) = a*b/(c*d) := by
  field_simp

theorem rootTail (s : Finset ι) (q : ι → ℝ) (m b : ℝ)
    (hb : 0 ≤ b)
    (hp : ∀ i ∈ s, 0 ≤ q i) (hh : ∀ i ∈ s, m*q i ≤ b)
    (ht : ∑ i ∈ s, q i ≤ b) : m*(∑ i ∈ s, q i^2) ≤ b^2 := by
  rw [mul_sum]
  calc
    _ ≤ ∑ i ∈ s, b * q i := by
      apply sum_le_sum
      intro i hi
      convert mul_le_mul_of_nonneg_right (hh i hi) (hp i hi) using 1
      ring
    _ = b * ∑ i ∈ s, q i := (mul_sum ..).symm
    _ ≤ b^2 := by nlinarith

theorem boxCut (a b x y : ℝ) (ha : 1/8 ≤ a) (hb : a-b ≤ x+y)
    (hx : x ≤ 1/64) (hy : y ≤ 1/64) : 1/16 ≤ b := by linarith

theorem boxLoss (p n : ℝ) (hn : 7/8 ≤ n)
    (h : n-p ≤ n*4/32 + 1/8) : 1/2 ≤ p := by linarith

theorem boxPair (s : Finset ι) (a : ι → ℝ) (k : ℝ)
    (hk : 0 < k) (hc : (s.card : ℝ) = k)
    (hm : 1/2 ≤ ∑ i ∈ s, a i) :
    1/64 ≤ k * (∑ i ∈ s, a i^2) / 16 := by
  have h : 0 ≤ ∑ i ∈ s, (k*a i - 1/2)^2 :=
    sum_nonneg fun i _ => sq_nonneg _
  simp_rw [show ∀ i, (k*a i - 1/2)^2 =
    k^2 * a i^2 - k * a i + 1/4 from fun i => by ring] at h
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, sum_const,
    nsmul_eq_mul, hc] at h
  apply le_of_mul_le_mul_left _ hk
  nlinarith [mul_le_mul_of_nonneg_left hm hk.le]

theorem scoreRatio (p q r s t : ℝ)
    (hq : q ≤ s) (ht : 0 ≤ t) (h : s*t=p*r) :
    q*t ≤ p*r := by
  rw [← h]
  exact mul_le_mul_of_nonneg_right hq ht

theorem affinityUpper (x y z e b d : ℝ) (hx : x ≤ y+z)
    (hy : y ≤ e*b) (hz : z ≤ d*b) : x ≤ (e+d)*b := by nlinarith

theorem reversedEvent (x p a : ℝ) (ha : 0 < a)
    (h : p*a ≤ x) : p ≤ x/a := by
  exact (le_div_iff₀ ha).mpr h

-- RN36--39. Exterior cancellation and the cost of a finite lift.
theorem exterior (base givenE givenEV givenEVB givenB givenH : ℝ)
    (h : givenEVB = givenB) :
    givenB-givenH = (givenEV-givenE)+(givenE-base)+(givenEVB-givenEV)-(givenH-base) := by
  linarith

theorem gramIdentity (v b j k : ℝ) (hb : 0 < b) (hk : 0 < k) :
    (v*j)/(b*k) = (v/b)*(j/k) := by
  field_simp

theorem armWindow (x b y d : ℝ)
    (h : d+2*b ≤ x) (hy : y ≤ b) : d+b ≤ x-y := by linarith

theorem liftCost (x y z u v : ℝ) (hz : z ≤ 0) (h : x-y = z-u-v) :
    x-y ≤ -u-v := by linarith

#print axioms armRatio
#print axioms armLow
#print axioms sameArm
#print axioms traceCycle
#print axioms secondDensity
#print axioms fillDensity
#print axioms projectionBound
#print axioms centerShift
#print axioms fourWeights
#print axioms fourthSum
#print axioms trueDiagonal
#print axioms fourCycle
#print axioms traceCost
#print axioms removeBad
#print axioms sameBin
#print axioms reflectFour
#print axioms reflectEight
#print axioms reciprocalFailure
#print axioms changeReplica
#print axioms restrictReplica
#print axioms smallMass
#print axioms twoReplicaTV
#print axioms neutralSwap
#print axioms affinitySplit
#print axioms lowInformation
#print axioms disjointPair
#print axioms histogramCost
#print axioms entropySplit
#print axioms gapChain
#print axioms gapHigh
#print axioms singleGap
#print axioms chooseGap
#print axioms oneBySymmetry
#print axioms junctionRatio
#print axioms rootTail
#print axioms boxCut
#print axioms boxLoss
#print axioms boxPair
#print axioms scoreRatio
#print axioms affinityUpper
#print axioms reversedEvent
#print axioms exterior
#print axioms gramIdentity
#print axioms armWindow
#print axioms liftCost
end Rim202
