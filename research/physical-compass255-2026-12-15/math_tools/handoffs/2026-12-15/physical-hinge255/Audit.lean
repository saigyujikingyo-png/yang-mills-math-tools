import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite estimates only. The kernel factorization and limits are in README.md. -/
noncomputable section
namespace Hinge255

variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}

/- Local prediction, comparison on a proper interval and reflection. -/
theorem predictor (hs : p = x+y) (hx : x ≤ u+d+e) (hy : y ≤ v+f) :
    p ≤ u+v+d+e+f := by linarith

theorem pairCount (n : ℕ) : n ≤ 1+n*(n-1)/2 := by
  cases n with
  | zero => simp
  | succ m =>
    rw [Nat.succ_sub_one, Nat.succ_mul]
    have h : m ≤ m*m := Nat.le_mul_self _
    have h' : m ≤ (m*m+m)/2 := Nat.le_div_iff_mul_le (by decide : 0 < 2) |>.mpr
      (by rw [Nat.mul_two]; exact Nat.add_le_add_right h _)
    rw [Nat.add_comm m]
    exact Nat.add_le_add_left h' _

theorem sameSlot (he : e ≤ p+q+x) (hx : x ≤ a) :
    e-p-q ≤ a := by linarith

theorem commonSlots (hn : 0 < n) (h1 : n*(e-p-q) ≤ t)
    (h2 : t ≤ 1+n*(n-1)*x) :
    e ≤ p+q+1/n+(n-1)*x := by
  rw [show p+q+1/n+(n-1)*x = p+q+(n-1)*x+1/n by ring]
  rw [← sub_le_iff_le_add', le_div_iff₀ hn]
  linarith

theorem changeMeasure (hv : 0 ≤ v)
    (hw : 1 ≤ h*w) : v ≤ h*(w*v) := by
  linarith [mul_le_mul_of_nonneg_right hw hv]

theorem backMeasure (hv : 0 ≤ v) (hw : w ≤ h) : w*v ≤ h*v :=
  mul_le_mul_of_nonneg_right hw hv

theorem weightedSquare {ι : Type*} [Fintype ι] (p x : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hs : ∑ i, p i = 1) :
    (∑ i, p i*x i)^2 ≤ ∑ i, p i*(x i)^2 := by
  let a := ∑ i, p i*x i
  have h : 0 ≤ ∑ i, (p i*(x i)^2 - (2*a)*(p i*x i) + a^2*p i) := by
    apply Finset.sum_nonneg
    intro i _
    nlinarith [mul_nonneg (hp i) (sq_nonneg (x i-a))]
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib,
    ← Finset.mul_sum, ← Finset.mul_sum, hs] at h
  change a^2 ≤ _
  change 0 ≤ _ - 2*a*a + a^2*1 at h
  linarith

theorem centered (h : 0 ≤ z - p*x - p*y + p^2) (hx : x = p) (hy : y = p) :
    p^2 ≤ z := by rw [hx, hy] at h; linarith

theorem twiceReflected (hp : p^2 ≤ q) (hq : q^2 ≤ r) :
    p^4 ≤ r := by nlinarith [sq_nonneg (p^2-q)]

theorem threeReflections (hp : p^2 ≤ q) (hq : q^2 ≤ r)
    (hr : r^2 ≤ s) (hs : s ≤ t) : p^8 ≤ t := by
  have a := twiceReflected hp hq
  rw [show p^8 = (p^4)^2 by ring]
  exact (pow_le_pow_left₀ (by positivity) a 2).trans (hr.trans hs)

/- A rectangular set of singular indices, and the normalized moment check. -/
theorem pairTail (hx : 0 ≤ x) (hy : 0 ≤ y) (hd : d ≤ 1)
    (ha : (1-d)*x ≤ a) (hb : (1-d)*y ≤ b) :
    x*y - a*b ≤ (2*d-d^2)*(x*y) := by
  have ht := sub_nonneg.mpr hd
  have h := mul_le_mul ha hb (mul_nonneg ht hy) ((mul_nonneg ht hx).trans ha)
  nlinarith

theorem spectralLoss (hp : 0 ≤ p) (he : 0 ≤ e) (h : p ≤ x+Real.sqrt (p*e)) :
    p ≤ e+2*x := by
  have h1 := Real.sq_sqrt (mul_nonneg hp he)
  have h2 := sq_nonneg (Real.sqrt p - Real.sqrt e)
  rw [Real.sqrt_mul hp] at h h1
  nlinarith [Real.sq_sqrt hp, Real.sq_sqrt he,
    mul_nonneg (Real.sqrt_nonneg p) (Real.sqrt_nonneg e)]

theorem twoTails (ha : u ≤ h*x+s) (hb : v ≤ h*y+t)
    (hc : p^2 ≤ u+v) (hh : 0 ≤ h) (hx : x ≤ d) (hy : y ≤ d) :
    p^2 ≤ 2*h*d+s+t := by
  linarith [mul_le_mul_of_nonneg_left hx hh, mul_le_mul_of_nonneg_left hy hh]

theorem momentStep (hu : x ≤ 1) (p : ℕ) :
    1 - (1-x)^p ≤ p*x := by
  induction p with
  | zero => simp
  | succ p ih =>
      rw [pow_succ, Nat.cast_succ]
      have hm := mul_le_mul_of_nonneg_right ih (sub_nonneg.mpr hu)
      nlinarith [mul_nonneg (Nat.cast_nonneg (α := ℝ) p) (sq_nonneg x)]

theorem smallMoment (h : x - t ≤ m) (ht : t ≤ d) (hm : m ≤ d) :
    x ≤ 2*d := by linarith

theorem truncatedTail (ht : 0 ≤ a-b) (hd : x-y = a-b + c) (hc : 0 ≤ c) :
    0 ≤ a-b ∧ a-b ≤ x-y := by constructor <;> linarith

/- Real and absolute signed weights. -/
theorem conditionalProjection (h : i = j-x-y+u+v) (hx : -a ≤ x)
    (hy : -a ≤ y) (hu : u ≤ a) (hv : v ≤ a) (hi : m+4*a < i) :
    m < j := by linarith

theorem rowCover (hc : 0 ≤ c) (h : a ≤ c*b) (hk : b ≤ k) :
    a ≤ c*k := le_trans h (mul_le_mul_of_nonneg_left hk hc)

theorem envelopeMass {ι : Type*} [Fintype ι] (f : ι → ℝ)
    (h : ∀ i, f i ≤ 1) :
    ∑ i, f i ≤ (Fintype.card ι : ℝ) := by
  simpa using Finset.sum_le_sum (s := Finset.univ) (fun i _ => h i)

theorem minProduct (ha : 0 ≤ a) (h : a ≤ x) (k : a ≤ y) : a^2 ≤ x*y := by
  rw [sq]
  exact mul_le_mul h k ha (ha.trans h)

theorem productIntegral {ι κ : Type*} [Fintype ι] [Fintype κ]
    (u : ι → ℝ) (v : κ → ℝ) :
    ∑ i, ∑ j, u i*v j = (∑ i, u i)*(∑ j, v j) := by
  simp only [Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]

theorem fiberCauchy {ι : Type*} [Fintype ι] (p q : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 ≤ q i) :
    (∑ i, Real.sqrt (p i) * Real.sqrt (q i))^2 ≤ (∑ i, p i)*(∑ i, q i) := by
  have h := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ
    (fun i => Real.sqrt (p i)) (fun i => Real.sqrt (q i))
  simp only [Real.sq_sqrt, hp, hq] at h
  exact h

theorem fourCuts (ha : e ≤ a) (hb : e ≤ b) (hc : e ≤ c) (hd : e ≤ d)
    (he : 0 ≤ e) : e^4 ≤ a*b*(c*d) := by
  have h1 := minProduct he ha hb
  have h2 := minProduct he hc hd
  rw [show e^4 = e^2*e^2 by ring]
  exact mul_le_mul h1 h2 (sq_nonneg e) ((sq_nonneg e).trans h1)

theorem paidEvent (h : x ≤ y+z) (k : y ≤ v) (l : z ≤ w) : x ≤ v+w := by linarith

/- Positive gaps, whole-slice gates and their costs. -/
theorem timeSpacing (hv : v < 1) (hh : h < 1-v) :
    h < (3/2 - v/2) - (1/2 + v/2) ∧ 0 < 1-v := by constructor <;> linarith

theorem gateError (ha : |x-y| ≤ g/8) (hb : |y-z| ≤ g/8)
    (hc : |z-w| ≤ g/8) : |x-w| ≤ 3*g/8 := by
  rw [abs_le] at ha hb hc ⊢
  constructor <;> linarith

theorem gateCover (hg : 0 < g) (h : |x-y| ≤ 3*g/8) :
    (2*g ≤ x → g ≤ y) ∧ (g ≤ y → g/2 ≤ x) := by
  rw [abs_le] at h
  constructor <;> intro h' <;> linarith

theorem lowGateMass (hl : x ≤ 2*g) (ha : 0 ≤ h) (hp : 0 ≤ p) :
    h*x*p ≤ (2*h*g)*p := by
  apply mul_le_mul_of_nonneg_right _ hp
  linarith [mul_le_mul_of_nonneg_left hl ha]

theorem gatePayment (hh : 0 < h) (hg : 0 < g) (ht : h*(g/2)*x ≤ m) :
    x ≤ 2*m/(h*g) := by
  apply (le_div_iff₀ (mul_pos hh hg)).mpr
  linarith

theorem gateCancellation (ha : 0 < a) (hz : 0 < z) (hg : 0 < g) :
    a^2/z * (2*m/((a/z)*g))^2 = 4*z*m^2/g^2 := by
  field_simp
  ring

theorem mirrorMoment (x y : ℝ) : x*y ≤ (x^2+y^2)/2 := by
  nlinarith [sq_nonneg (x-y)]

theorem costPair (hx : 0 ≤ x) (ha : 0 ≤ a) (hb : x ≤ a) :
    x^2 ≤ a^2 := by nlinarith

theorem fourthCost (hx : 0 ≤ x) (ha : 0 ≤ a) (hb : x ≤ a) :
    x^4 ≤ a^4 := by
  nlinarith [costPair hx ha hb, sq_nonneg (x^2-a^2)]

theorem pointwiseError (h : |a| ≤ e) : 1-e ≤ |1-a| := by
  linarith [le_abs_self a, le_abs_self (1-a)]

theorem leastSquares (hx : 0 < x) :
    1-2*(y/x)*y + (y/x)^2*x = 1-y^2/x := by
  field_simp
  ring

theorem traceCount {ι : Type*} [Fintype ι] (u : ι → ℝ) (h : ∀ i, a ≤ u i)
    (hh : ∑ i, u i ≤ t) : (Fintype.card ι : ℝ)*a ≤ t := by
  simpa using (Finset.sum_le_sum (s := Finset.univ) (f := fun _ => a)
    (g := u) (fun i _ => h i)).trans hh

theorem toyOverlap (h : x^2 ≤ a) (k : y^2 ≤ b) :
    x+y ≤ Real.sqrt a + Real.sqrt b := by
  apply add_le_add
  · exact (le_abs_self x).trans ((Real.sqrt_sq_eq_abs x) ▸ Real.sqrt_le_sqrt h)
  · exact (le_abs_self y).trans ((Real.sqrt_sq_eq_abs y) ▸ Real.sqrt_le_sqrt k)

/- Conditional endpoint ratio and marginal-preserving rescaling. -/
theorem crossRatio (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hx : 0 < x) (hy : 0 < y) (hu : 0 < u) (hv : 0 < v) :
    ((x*u*a)*(y*v*b))/((x*v*c)*(y*u*d)) = (a*b)/(c*d) := by
  field_simp

theorem normalizeColumn {ι : Type*} [Fintype ι] (p r : ι → ℝ)
    (h : 0 < ∑ i, p i*r i) :
    ∑ i, (p i*r i) / (∑ j, p j*r j) = 1 := by
  rw [← Finset.sum_div, div_self h.ne']

theorem averageContrast {ι : Type*} [Fintype ι] (p q f : ι → ℝ)
    (h : ∑ i, p i*f i = ∑ i, q i*f i) :
    ∑ i, (p i-q i)*f i = 0 := by
  simp only [sub_mul, Finset.sum_sub_distrib, h, sub_self]

theorem marginalCancel {ι κ : Type*} [Fintype ι] [Fintype κ]
    (p q k : ι → κ → ℝ) (f : ι → ℝ) (g : κ → ℝ)
    (hr : ∀ i, ∑ j, p i j = ∑ j, q i j)
    (hc : ∀ j, ∑ i, p i j = ∑ i, q i j) :
    ∑ i, ∑ j, (p i j - q i j)*(x*k i j - f i - g j) =
      x * ∑ i, ∑ j, (p i j - q i j)*k i j := by
  have hr0 : ∑ i, ∑ j, (p i j - q i j)*f i = 0 := by
    simp only [← Finset.sum_mul, Finset.sum_sub_distrib, hr, sub_self, zero_mul,
      Finset.sum_const_zero]
  have hc0 : ∑ i, ∑ j, (p i j - q i j)*g j = 0 := by
    rw [Finset.sum_comm]
    simp only [← Finset.sum_mul, Finset.sum_sub_distrib, hc, sub_self, zero_mul,
      Finset.sum_const_zero]
  simp only [mul_sub, Finset.sum_sub_distrib, hr0, hc0, sub_zero]
  simp only [Finset.mul_sum, mul_left_comm x]

theorem tvEvent (h : x-y ≤ v) (k : y ≤ t*x) :
    (1-t)*x ≤ v := by linarith

theorem projectiveLower (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hd : 0 < d) (h : c/d ≤ a/b) :
    b*(c/d)/a ≤ 1 ∧ (b*(c/d)/a)*(a*d/(b*c)) = 1 := by
  constructor
  · rw [div_le_iff₀ ha, one_mul, mul_comm]
    exact (le_div_iff₀ hb).mp h
  · field_simp

theorem projectiveOscillation (h : a-b ≤ u) (k : v ≤ c-d) :
    a-b-c+d ≤ u-v := by linarith

theorem netBelow (hx : 0 ≤ x) (he : 0 ≤ e)
    (hh : |x-y| ≤ 3*e/8) :
    0 ≤ x-max 0 (y-3*e/8) ∧ x-max 0 (y-3*e/8) ≤ e := by
  rcases abs_le.mp hh with ⟨ha, hb⟩
  rcases le_total 0 (y-3*e/8) with h | h
  · rw [max_eq_right h]
    constructor <;> linarith
  · rw [max_eq_left h]
    constructor <;> linarith

theorem toySync (hn : 2 ≤ n) :
    n*(2*n-1)/(n^2+n-1) < 2 ∧ n/2 ≤ n^3/(n^2+n-1) := by
  have h : 0 < n^2+n-1 := by nlinarith
  constructor
  · rw [div_lt_iff₀ h]
    nlinarith
  · rw [le_div_iff₀ h]
    have hm : 0 ≤ n*(n^2-n+1) := mul_nonneg (by linarith) (by nlinarith)
    nlinarith

/- Twisted closure and an average over all translations on one sample. -/
theorem twistedOverlap (ha : a ≤ t) (hb : b ≤ t)
    (hp : 1-a-b ≤ p) (hk : d^2*p ≤ z) : d^2*(1-2*t) ≤ z := by
  have h : 1-2*t ≤ p := by linarith
  exact le_trans (mul_le_mul_of_nonneg_left h (sq_nonneg d)) hk

theorem twistedKernel {ι κ : Type*} [Fintype ι] [Fintype κ]
    (k : ι → κ → ℝ) (u : Equiv.Perm ι) :
    ∑ i, ∑ j, k (u i) j ^ 2 = ∑ i, ∑ j, k i j ^ 2 := by
  exact Equiv.sum_comp u (fun i => ∑ j, k i j ^ 2)

theorem agreedMarkers (hp : x ≤ p) (hq : y ≤ p)
    (hi : p-d ≤ z) : x+y-2*z ≤ 2*d := by linarith

theorem convexScan {ι : Type*} [Fintype ι] (p f : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hs : ∑ i, p i = 1) (hf : ∀ i, f i ≤ a) :
    ∑ i, p i*f i ≤ a := by
  calc
    _ ≤ ∑ i, p i*a := Finset.sum_le_sum (fun i _ =>
      mul_le_mul_of_nonneg_left (hf i) (hp i))
    _ = a := by rw [← Finset.sum_mul, hs, one_mul]

theorem markovScan (he : 0 < e) (ht : e*t ≤ x)
    (hp : w-t ≤ p) : w-x/e ≤ p := by
  have h : t ≤ x/e := by rw [le_div_iff₀ he]; linarith
  linarith

#print axioms twistedOverlap
#print axioms twistedKernel
#print axioms agreedMarkers
#print axioms convexScan
#print axioms markovScan
#print axioms crossRatio
#print axioms normalizeColumn
#print axioms averageContrast
#print axioms marginalCancel
#print axioms tvEvent
#print axioms projectiveLower
#print axioms projectiveOscillation
#print axioms netBelow
#print axioms toySync
#print axioms predictor
#print axioms pairCount
#print axioms sameSlot
#print axioms commonSlots
#print axioms changeMeasure
#print axioms backMeasure
#print axioms weightedSquare
#print axioms centered
#print axioms twiceReflected
#print axioms threeReflections
#print axioms pairTail
#print axioms spectralLoss
#print axioms twoTails
#print axioms momentStep
#print axioms smallMoment
#print axioms truncatedTail
#print axioms conditionalProjection
#print axioms rowCover
#print axioms envelopeMass
#print axioms minProduct
#print axioms productIntegral
#print axioms fiberCauchy
#print axioms fourCuts
#print axioms paidEvent
#print axioms timeSpacing
#print axioms gateError
#print axioms gateCover
#print axioms lowGateMass
#print axioms gatePayment
#print axioms gateCancellation
#print axioms mirrorMoment
#print axioms costPair
#print axioms fourthCost
#print axioms pointwiseError
#print axioms leastSquares
#print axioms traceCount
#print axioms toyOverlap

end Hinge255
