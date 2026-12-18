import Mathlib.Data.Real.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite identities and estimates. The Wilson kernels and limits are in README.md. -/
noncomputable section
namespace Cap190
open Finset

theorem enclosingSlab (w : ℝ) (h : w < 1/16) :
    w + 2*(1/32) < 1/8 ∧ 3*w < 1 ∧ w < 1/4 := by
  constructor
  · linarith
  · constructor <;> linarith

theorem twoPositions :
    (1:ℝ)/8 + 1/4 + 1/8 + 1/2 = 1 ∧
    (1:ℝ)/8 + 3/8 + 1/8 + 3/8 = 1 := by norm_num

theorem orientation (p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    |p-q| ≤ p+q := by rw [abs_le]; constructor <;> linarith

theorem signedMean (p q : ℝ) (h : 0 < p+q) :
    (p+q)*((p-q)/(p+q)) = p-q := by field_simp

theorem ticketPair (p q u v : ℝ) (h : 0 < p+q) :
    p/(p+q)*u + q/(p+q)*v = (p*u+q*v)/(p+q) := by
  field_simp

theorem ticketSign (p q : ℝ) (h : 0 < p+q) :
    p/(p+q) * 1 + q/(p+q) * (-1) = (p-q)/(p+q) := by
  field_simp
  ring

theorem randomTicket (inner outer : ℝ) :
    (2*inner-2*outer)/2 = inner-outer ∧ (0*inner+2*outer)/2 = outer := by
  constructor <;> ring

theorem twoTicketMoment (p q a b : ℝ) :
    p*a^2 + q*b^2 - (p*a+q*b)^2 =
    p*q*(a-b)^2 + (1-p-q)*(p*a^2+q*b^2) := by ring

theorem projectionLoss (a b c : ℝ) :
    (a-c)^2 = (a-b)^2+(b-c)^2+2*(a-b)*(b-c) := by ring

theorem finiteVariance {ι : Type*} (s : Finset ι) (p a : ι → ℝ) (m : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hm : ∑ i ∈ s, p i * a i = m) :
    ∑ i ∈ s, p i*(a i-m)^2 = (∑ i ∈ s, p i*(a i)^2)-m^2 := by
  calc
    _ = ∑ i ∈ s, (p i*(a i)^2-2*m*(p i*a i)+p i*m^2) := by
      exact sum_congr rfl fun _ _ => by ring
    _ = _ := by rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← sum_mul, hp, hm]; ring

theorem coneBound {ι : Type*} (s : Finset ι) (p a : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*a i)^2 ≤ (∑ i ∈ s, p i)*(∑ i ∈ s, p i*(a i)^2) := by
  let v : ι → ℝ := fun i => Real.sqrt (p i)
  have h (i : ι) (hi : i ∈ s) : (v i)^2 = p i := Real.sq_sqrt (hp i hi)
  have h1 : (∑ i ∈ s, v i*(v i*a i)) = ∑ i ∈ s, p i*a i := by
    exact sum_congr rfl fun i hi => by rw [← mul_assoc, ← sq, h i hi]
  have h2 : (∑ i ∈ s, (v i*a i)^2) = ∑ i ∈ s, p i*(a i)^2 := by
    exact sum_congr rfl fun i hi => by rw [mul_pow, h i hi]
  have h3 := sum_mul_sq_le_sq_mul_sq s v (fun i => v i*a i)
  rwa [h1, h2, sum_congr rfl h] at h3

theorem rowLower (d q u : ℝ) (hd : 0 ≤ d) (he : d ≤ u) (hq : u^2 ≤ q) :
    d^2 ≤ q := by nlinarith

theorem markedLower {ι : Type*} (s : Finset ι) (p a : ι → ℝ) (d : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, d^2 ≤ a i) :
    d^2 * (∑ i ∈ s, p i) ≤ ∑ i ∈ s, p i*a i := by
  rw [mul_comm, sum_mul]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (ha i hi) (hp i hi)

theorem commonTest {ι : Type*} (s : Finset ι) (w e : ι → ℝ) :
    (∑ i ∈ s, w i*e i)^2 ≤ (∑ i ∈ s, (w i)^2)*(∑ i ∈ s, (e i)^2) :=
  sum_mul_sq_le_sq_mul_sq s w e

theorem signTensor {ι : Type*} (s : Finset ι) (u f : ι → ℝ) :
    (∑ i ∈ s, u i*f i)^2 =
      ∑ i ∈ s, ∑ j ∈ s, u i*u j*(f i*f j) := by
  rw [sq, sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  exact sum_congr rfl fun _ _ => by ring

theorem selectorSquare (a r q : ℝ) (ha : 0 ≤ a) (hr : r ≤ 1) :
    a*r*q^2 ≤ a*q^2 := by
  nlinarith [mul_le_mul_of_nonneg_right hr (show 0 ≤ a*q^2 by positivity)]

theorem oddDifference (x y : ℝ) : x-(-y)=x+y := by ring

theorem thresholdCost (x y d e : ℝ) (hx : x ≤ y+2*e)
    (hl : d ≤ x) (hu : y ≤ d/2) : d ≤ 4*e := by linarith

theorem cutPos (x y z : ℝ) (hz : 0 ≤ z) :
    max (z*x-z*y) 0 = z*max (x-y) 0 := by
  rw [← mul_sub, mul_max_of_nonneg _ _ hz, mul_zero]

theorem positivePartGate (a b d : ℝ) :
    d^2 - a^2 ≤ max (d^2-b^2) 0 + |(b-a)*(b+a)| := by
  nlinarith [le_max_left (d^2-b^2) (0:ℝ), le_abs_self ((b-a)*(b+a))]

theorem maxStep (m l pre t flag : ℝ) (hl : 0 ≤ l) (hp : 0 ≤ pre)
    (h : (m = 0 ∧ flag = 0) ∨ (m ≤ l-t+pre ∧ flag = 1)) :
    m + t*flag ≤ l+pre := by
  rcases h with ⟨hm,hf⟩ | ⟨hm,hf⟩ <;> rw [hf] <;> linarith

theorem penaltyStep (d t l past : ℝ) :
    l+past-(d+1)*t = l-t+(past-d*t) := by ring

theorem sumMaxStep (n : ℕ) (m l p : ℕ → ℝ) (t : ℝ)
    (hzero : m 0 = 0) (hend : 0 ≤ m n)
    (h : ∀ j < n, m (j+1) + t*p j ≤ l j + m j) :
    t*(∑ j ∈ range n, p j) ≤ ∑ j ∈ range n, l j := by
  have hx : ∀ r ≤ n, m r + t*(∑ j ∈ range r, p j) ≤ ∑ j ∈ range r, l j := by
    intro r
    induction r with
    | zero => intro _; simp [hzero]
    | succ r ih =>
      intro hr
      have h0 := ih (Nat.le_of_succ_le hr)
      have h1 := h r hr
      rw [sum_range_succ, sum_range_succ, mul_add]
      linarith
  linarith [hx n le_rfl]

theorem telescope (n : ℕ) (q : ℕ → ℝ) :
    ∑ j ∈ range n, (q j-q (j+1)) = q 0 - q n := by
  induction n with
  | zero => simp
  | succ n ih => rw [sum_range_succ, ih]; ring

theorem halfGrid (p n k z : ℝ)
    (h : z*p*n ≤ k) (he : k ≤ 2*n) (hn : 0 < n) :
    z*p ≤ 2 := by
  by_contra! hc
  linarith [mul_lt_mul_of_pos_right hc hn]

theorem twoDirections (x y z : ℝ) (hx : z*x ≤ 2) (hy : z*y ≤ 2) :
    z*(x+y) ≤ 4 := by linarith

theorem sumBad (p q s t : ℝ) (hp : t*p ≤ 4) (hq : t*q ≤ 4)
    (hs : 64 = t*s^2) : 8*(p+q) ≤ s^2 := by
  have ht : 0 < t := by
    by_contra! h
    nlinarith [mul_nonpos_of_nonpos_of_nonneg h (sq_nonneg s)]
  exact le_of_mul_le_mul_left (by linarith) ht

theorem varianceBad (v m d : ℝ) (hv : v ≤ d^2/8) :
    v+m^2 ≤ d^2/8+m^2 := by linarith

theorem commonRoot (d good tail cost : ℝ)
    (h : d^2 ≤ good+3*d^2/8+tail+cost) (ht : 8*tail ≤ d^2) :
    d^2/2-cost ≤ good := by linarith

theorem relativeLoss (d k s v l : ℝ) (hs : 0 ≤ s) (hv : d^2 ≤ 8*v)
    (hl : k*d^2*l ≤ 64*s) :
    k*d^4*l ≤ 512*s*v := by
  have h1 := mul_le_mul_of_nonneg_left hl (sq_nonneg d)
  have h2 := mul_le_mul_of_nonneg_left hv (show 0 ≤ 64*s by positivity)
  linarith

theorem additiveLoss (a b c : ℝ) :
    a^2 - 2*a*(b+c) ≤ (a-b-c)^2 := by nlinarith [sq_nonneg (b+c)]

theorem clipSquare (a u : ℝ) :
    max (a^2-2*a*u) 0 ≤ (a-u)^2 := by
  rw [max_le_iff]
  exact ⟨by nlinarith [sq_nonneg u], sq_nonneg _⟩

theorem clipDual (h a : ℝ) (h0 : 0 ≤ h) (h1 : h ≤ 1) :
    h*a ≤ max a 0 := by
  rcases le_total a 0 with ha | ha
  · exact (mul_nonpos_of_nonneg_of_nonpos h0 ha).trans (le_max_right _ _)
  · exact (mul_le_of_le_one_left ha h1).trans (le_max_left _ _)

theorem clipBound (a u B : ℝ) (ha : |a| ≤ 1) (hu : |u| ≤ 2*B) (hB : 0 ≤ B) :
    max (a^2 - 2*a*u) 0 ≤ 1 + 4*B := by
  have h1 := mul_le_mul ha hu (abs_nonneg u) (by norm_num)
  rw [← abs_mul, one_mul] at h1
  have h2 : a^2 ≤ 1 := by nlinarith [sq_abs a, abs_nonneg a]
  rw [max_le_iff]
  constructor
  · linarith [(abs_le.mp h1).1]
  · linarith

theorem trim (m d c e b z : ℝ) (hz : z*d^2 = 16*(1+4*b))
    (he : z*e ≤ 4*m) (h : m*d^2 ≤ c + (1+4*b)*e) :
    3*m*d^2/4 ≤ c := by
  have hh := mul_le_mul_of_nonneg_right he (sq_nonneg d)
  have hq := congrArg (fun x : ℝ => x*e) hz
  linarith

theorem absorb (x d a : ℝ) (h : 0 < d) :
    a*x ≤ d^2*x^2/4 + (a/d)^2 := by
  have ht : a/d*d = a := div_mul_cancel₀ a (ne_of_gt h)
  nlinarith [sq_nonneg (d*x/2-a/d), congrArg (fun v : ℝ => v*x) ht]

theorem rowToOrdinary {ι : Type*} (s : Finset ι) (a r : ι → ℝ) (c : ℝ)
    (h0 : ∀ i ∈ s, 0 ≤ r i) (h1 : ∀ i ∈ s, r i ≤ c) :
    (∑ i ∈ s, a i*r i)^2 ≤ (∑ i ∈ s, (a i)^2)*(c * ∑ i ∈ s, r i) := by
  have hh := sum_le_sum (s := s) (fun i hi => show (r i)^2 ≤ c*r i from by
    nlinarith [mul_le_mul_of_nonneg_right (h1 i hi) (h0 i hi)])
  rw [← mul_sum] at hh
  exact (commonTest s a r).trans (mul_le_mul_of_nonneg_left hh
    (sum_nonneg fun _ _ => sq_nonneg _))

theorem parityLoss (u v r : ℝ) (h : u = v*r) :
    v^2-u^2 = v^2*(1-r^2) := by rw [h]; ring

theorem geometricLinear (n : ℕ) (r : ℝ) (h0 : 0 ≤ r) (h1 : r ≤ 1) :
    1-r^n ≤ n*(1-r) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    nlinarith [mul_nonneg (sub_nonneg.mpr h1)
      (sub_nonneg.mpr (pow_le_one₀ h0 h1 : r^n ≤ 1))]

theorem logConvexPair (x y p q : ℝ) :
    (p*x+q*y)*(p*x^3+q*y^3)-(p*x^2+q*y^2)^2 =
    p*q*x*y*(x-y)^2 := by ring

theorem fluxRatio : ((4:ℝ)/3)^3 = 64/27 := by norm_num

theorem flatRatio (x y : ℝ) :
    (x+y)^2-4*x*y = (x-y)^2 := by ring

theorem ultraviolet (x : ℝ) (h : x^2 = 1/2) : 8*x^2 = 4 := by linarith

theorem pairedDensity (p q : ℝ) :
    (p-q)*p+(q-p)*q = (p-q)^2 := by ring

theorem clippedDensity (p q x M : ℝ) (hq : 0 ≤ q) :
    (p-q)*x ≤ (p-q)*min x M + p*max (x-M) 0 := by
  rcases le_total x M with h | h
  · rw [min_eq_left h, max_eq_right (sub_nonpos.mpr h), mul_zero, add_zero]
  · rw [min_eq_right h, max_eq_left (sub_nonneg.mpr h)]
    nlinarith [mul_nonneg hq (sub_nonneg.mpr h)]

theorem monotoneTail (x y M : ℝ) :
    0 ≤ (x-y)*(max (x-M) 0-max (y-M) 0) := by
  rcases le_total x y with h | h
  · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr h)
      (sub_nonpos.mpr (max_le_max (sub_le_sub_right h M) le_rfl))
  · exact mul_nonneg (sub_nonneg.mpr h)
      (sub_nonneg.mpr (max_le_max (sub_le_sub_right h M) le_rfl))

theorem productSum {ι : Type*} (s : Finset ι) (f g : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, f i * g j) = (∑ i ∈ s, f i) * ∑ j ∈ s, g j := by
  simp only [← mul_sum, ← sum_mul]

theorem finiteCovariance {ι : Type*} (s : Finset ι) (p x y : ι → ℝ)
    (hp : ∑ i ∈ s, p i = 1)
    (hn : ∀ i ∈ s, 0 ≤ p i)
    (hm : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ (x i-x j)*(y i-y j)) :
    (∑ i ∈ s, p i*x i)*(∑ i ∈ s, p i*y i) ≤ ∑ i ∈ s, p i*x i*y i := by
  have h : (0:ℝ) ≤ ∑ i ∈ s, ∑ j ∈ s,
      ((p i*x i*y i)*p j + p i*(p j*x j*y j) -
      (p i*x i)*(p j*y j) - (p i*y i)*(p j*x j)) := by
    apply sum_nonneg
    intro i hi
    apply sum_nonneg
    intro j hj
    have u := mul_nonneg (mul_nonneg (hn i hi) (hn j hj)) (hm i hi j hj)
    linarith only [u]
  simp only [sum_sub_distrib, sum_add_distrib] at h
  rw [productSum s (fun i => p i*x i*y i) p,
      productSum s p (fun i => p i*x i*y i),
      productSum s (fun i => p i*x i) (fun i => p i*y i),
      productSum s (fun i => p i*y i) (fun i => p i*x i), hp] at h
  linarith

#print axioms enclosingSlab
#print axioms twoPositions
#print axioms orientation
#print axioms signedMean
#print axioms ticketPair
#print axioms ticketSign
#print axioms randomTicket
#print axioms twoTicketMoment
#print axioms projectionLoss
#print axioms finiteVariance
#print axioms coneBound
#print axioms rowLower
#print axioms markedLower
#print axioms commonTest
#print axioms signTensor
#print axioms selectorSquare
#print axioms oddDifference
#print axioms thresholdCost
#print axioms cutPos
#print axioms positivePartGate
#print axioms maxStep
#print axioms penaltyStep
#print axioms sumMaxStep
#print axioms telescope
#print axioms halfGrid
#print axioms twoDirections
#print axioms sumBad
#print axioms varianceBad
#print axioms commonRoot
#print axioms relativeLoss
#print axioms additiveLoss
#print axioms clipSquare
#print axioms clipDual
#print axioms clipBound
#print axioms trim
#print axioms absorb
#print axioms rowToOrdinary
#print axioms parityLoss
#print axioms geometricLinear
#print axioms logConvexPair
#print axioms fluxRatio
#print axioms flatRatio
#print axioms ultraviolet
#print axioms pairedDensity
#print axioms clippedDensity
#print axioms monotoneTail
#print axioms productSum
#print axioms finiteCovariance

end Cap190
