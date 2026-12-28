import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite identities and bounds. No construction of a Wilson measure. -/
noncomputable section
namespace SideLaw256

variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}

/- The same permutation reconnects both halves. -/
theorem replaceOne (ha : 0 < a) (hb : 0 < b) :
    ((x*y)*(u/b))/a = (x*y*u)/(a*b) := by
  field_simp

theorem reconnect {ι : Type*} [Fintype ι] (p : Equiv.Perm ι) (f : ι → ℝ) :
    ∏ i, f (p i) = ∏ i, f i := Equiv.prod_comp p f

theorem pairScore (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hx : 0 < x) (hy : 0 < y) (hu : 0 < u) (hv : 0 < v) :
    ((x*u*a)*(y*v*b))/((x*v*c)*(y*u*d)) = (a*b)/(c*d) := by
  field_simp

theorem conditionalCancel (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) (hp : 0 < p) :
    a*b*((c*d)/p)*((x*y)/(a*c))*((u*v)/(b*d)) = x*y*u*v/p := by
  field_simp

theorem goodWall (m : ℕ) (hp : 0 < p) (ht : 0 ≤ t) (h : t ≤ j*p) :
    t^(m+1)/p^m ≤ j^m*t := by
  have hj := (div_le_iff₀ hp).mpr h
  rw [show t^(m+1)/p^m = (t/p)^m*t by rw [div_pow, pow_succ]; ring]
  exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (by positivity) hj m) ht

theorem badWall (hj : 0 < j) (ha : j*p ≤ t) (ht : t ≤ 1) :
    p ≤ 1/j := by rw [le_div_iff₀ hj, mul_comm]; exact ha.trans ht

theorem mirror {ι : Type*} [Fintype ι] (p f : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hs : ∑ i, p i = 1) :
    (∑ i, p i*f i)^2 ≤ ∑ i, p i*(f i)^2 := by
  let u := ∑ i, p i*f i
  have h : 0 ≤ ∑ i, (p i*(f i)^2 - (2*u)*(p i*f i) + u^2*p i) := by
    apply Finset.sum_nonneg
    intro i _
    nlinarith [mul_nonneg (hp i) (sq_nonneg (f i-u))]
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib,
      ← Finset.mul_sum, ← Finset.mul_sum, hs] at h
  change u^2 ≤ _
  change 0 ≤ _ - 2*u*u + u^2*1 at h
  linarith

theorem softHit (he : 0 ≤ e) (hx : e ≤ x) (hy : e ≤ y) :
    e^2 ≤ x*y := by
  rw [sq]
  exact mul_le_mul hx hy he (he.trans hx)

/- Any maximum before relabeling gives a necessary condition for a fixed slot. -/
theorem uniqueShuffle {ι : Type*} (s : Set ι) (p q r : Equiv.Perm ι)
    (hp : ∀ i ∈ s, p.symm (r i) = i) (hq : ∀ i ∈ s, q.symm (r i) = i)
    (hp' : ∀ i ∉ s, p i = i) (hq' : ∀ i ∉ s, q i = i) :
    p = q := by
  ext i
  by_cases hi : i ∈ s
  · exact (p.symm_apply_eq.mp (hp i hi)).symm.trans (q.symm_apply_eq.mp (hq i hi))
  · exact (hp' i hi).trans (hq' i hi).symm

theorem productDomination {ι : Type*} [Fintype ι] (p q : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (h : ∀ i, p i ≤ e*q i) :
    ∏ i, p i ≤ e^(Fintype.card ι) * ∏ i, q i := by
  have h0 := Finset.prod_le_prod (s := Finset.univ)
      (fun i _ => hp i) (fun i _ => h i)
  simpa [Finset.prod_mul_distrib] using h0

theorem proportion (hn : 0 < n) (h : x ≤ k+n*q) :
    x/n ≤ k/n+q := by
  rw [div_le_iff₀ hn]
  field_simp
  nlinarith

theorem forcedLow (hp' : p ≤ 1)
    (hf' : f ≤ 1) : p ≤ (1-f)+p*f := by
  nlinarith

/- Positive-arc heat comparison. -/
theorem coneProduct (hz : 0 ≤ z) (ha : 0 ≤ a)
    (hzv : z ≤ j*v) (haz : a ≤ b) : z*a ≤ j*v*b :=
  mul_le_mul hzv haz ha (hz.trans hzv)

theorem fourthPower (hz : z^2 ≤ a)
    (h : a^2 ≤ s*j*l) : z^4 ≤ s*j*l := by
  rw [show z^4 = (z^2)^2 by ring]
  exact (pow_le_pow_left₀ (sq_nonneg _) hz 2).trans h

theorem minTail (hj : 0 < j) (hf : 0 ≤ f) (hv : j*v ≤ f) :
    f*v ≤ f^2/j := by
  rw [le_div_iff₀ hj]
  nlinarith [mul_le_mul_of_nonneg_left hv hf]

theorem conditionalRatio (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) :
    (a/b)/(c/d) = (a/c)/(b/d) := by field_simp

theorem logDifference (hx : x = a+b-c-d) (hy : y = e+f-g-h)
    (ha : |a-e| ≤ u) (hb : |b-f| ≤ u)
    (hc : |c-g| ≤ u) (hd : |d-h| ≤ u) : |x-y| ≤ 4*u := by
  rw [abs_le] at *
  constructor <;> linarith

theorem inverseCross (hx : 0 ≤ x) (h : p^2 ≤ q)
    (h' : q ≤ x^2) : p ≤ x := by
  nlinarith

theorem unequalWidths {ι : Type*} [Fintype ι] (a b d : ι → ℝ) :
    (∑ i, d i*a i*b i)^2 ≤ (∑ i, (d i)^2*(a i)^2) * ∑ i, (b i)^2 := by
  simpa [mul_pow] using
    Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun i => d i*a i) b

theorem twoCopies (hx : a = b) (hy : c = d) :
    (a+b-c-d)/2 = a-c := by linarith

theorem expectedGain (hh : 0 ≤ h) (hp : c ≤ p)
    (h1 : h*p ≤ x) (h2 : y ≤ z) : h*c-z ≤ x-y := by
  linarith [mul_le_mul_of_nonneg_left hp hh]

theorem normalizedOverlap (h : 2*t = p+q-2*x) (hp : p = 1)
    (hq : q = 1) (hx : x ≤ 1-r+e) : r-e ≤ t := by
  linarith

theorem spectralSquare (hx' : x ≤ 1)
    (he : 0 ≤ e) (ha : 0 ≤ a) (h : a ≤ x+e) :
    a^2 ≤ x^2+2*e+e^2 := by
  nlinarith [pow_le_pow_left₀ ha h 2]

theorem chainIncrement (hh : i = a+b-c-d) (h' : j = e+f-g-h)
    (u' : u = a-e-c+g) (v' : v = d-h-b+f) : i-j = u-v := by
  linarith

theorem finiteLabels (hx : x ≤ 0) (h : i-j = x-y-z) :
    i-j ≤ -y-z := by linarith

theorem disjointCoordinate (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : a+b ≤ d) : a*b ≤ d^2/4 := by
  nlinarith [sq_nonneg (a-b), pow_le_pow_left₀ (add_nonneg ha hb) h 2]

theorem cellBound (ha : e ≤ a) (h : a-b ≤ e/4+e/4) : e/2 ≤ b := by
  linarith

/- Two independent permutations and the periodic return. -/
theorem wireEigen (he : 0 ≤ e) (he' : e ≤ 1) :
    0 ≤ (1-e)^2/2 ∧ (1-e)^2/2 ≤ 1/2 := by constructor <;> nlinarith

theorem closureMass (x y : ℝ) : (1-x)+x*(1+y) = 1+x*y := by ring

theorem closureWeight (hx : 0 ≤ x) (hy : 0 ≤ y) (hy' : y ≤ 1) :
    x*(1+y)/(1+x*y) ≤ 2*x := by
  rw [div_le_iff₀ (by positivity : 0 < 1+x*y)]
  nlinarith [mul_nonneg (sq_nonneg x) hy]

theorem survive (m : ℕ) (he' : e ≤ 1) :
    1-(m : ℝ)*e ≤ (1-e)^m := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [pow_succ, Nat.cast_succ]
    nlinarith [mul_le_mul_of_nonneg_right ih (sub_nonneg.mpr he'),
      mul_nonneg (Nat.cast_nonneg (α := ℝ) m) (sq_nonneg e)]
#print axioms replaceOne
#print axioms reconnect
#print axioms pairScore
#print axioms conditionalCancel
#print axioms goodWall
#print axioms badWall
#print axioms mirror
#print axioms softHit
#print axioms uniqueShuffle
#print axioms productDomination
#print axioms proportion
#print axioms forcedLow
#print axioms coneProduct
#print axioms fourthPower
#print axioms minTail
#print axioms conditionalRatio
#print axioms logDifference
#print axioms inverseCross
#print axioms unequalWidths
#print axioms twoCopies
#print axioms expectedGain
#print axioms normalizedOverlap
#print axioms spectralSquare
#print axioms chainIncrement
#print axioms finiteLabels
#print axioms disjointCoordinate
#print axioms cellBound
#print axioms wireEigen
#print axioms closureMass
#print axioms closureWeight
#print axioms survive

end SideLaw256
