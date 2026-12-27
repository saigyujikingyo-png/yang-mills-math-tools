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
namespace Prefix229

/- No model of the Wilson integrals in this file. -/

/- Finite entropy accounting. Counts and column labels are natural numbers. -/
theorem anchorWeight {p q s t : ℝ} (hp : 0 ≤ p)
    (hq : 0 < q) (h : q ≤ s) (ht : p ≤ q*t) :
    p/s ≤ t := by
  have hs : 0 < s := hq.trans_le h
  have hn : 0 ≤ t := by nlinarith
  exact (div_le_iff₀ hs).2 (ht.trans (mul_le_mul_of_nonneg_right h hn |>.trans_eq (mul_comm s t)))

theorem atomRecovery {s n : ℝ} (hs : 0 < s) (hn : 0 < n) :
    (s/n)*(n/s)=1 := by field_simp

theorem likelihoodAtTrueSlot {n x y : ℝ}
    (hx : n*x ≤ y) {d : ℝ} (hd : 0 ≤ d) :
    n*x*d ≤ y*d := mul_le_mul_of_nonneg_right hx hd

theorem massBound {ι : Type*} (s : Finset ι) (w q f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hq : ∀ i ∈ s, w i ≤ q i)
    (hf : ∀ i ∈ s, 0 ≤ f i) (hd : ∑ i ∈ s, q i * f i ≤ 1) :
    0 ≤ ∑ i ∈ s, w i*f i ∧ ∑ i ∈ s, w i*f i ≤ 1 := by
  constructor
  · exact Finset.sum_nonneg (fun i h => mul_nonneg (hw i h) (hf i h))
  · exact (Finset.sum_le_sum (fun i h =>
      mul_le_mul_of_nonneg_right (hq i h) (hf i h))).trans hd

theorem sourcePowers {a b c : ℝ} (q : ℕ) (ha : 0 ≤ a)
    (hb : 0 ≤ b) (h : a*b ≤ c) : a^q*b^q ≤ c^q := by
  rw [← mul_pow]
  exact pow_le_pow_left₀ (mul_nonneg ha hb) h q

theorem twoErrors {x y a b : ℝ} (h : x ≤ a) (k : y ≤ b) :
    x+y ≤ a+b := add_le_add h k

theorem allChoices {a b t : ℝ} (ha : 0 ≤ a) (hb : a ≤ b)
    (ht : 0 ≤ t) : 0 ≤ t*a ∧ t*a ≤ t*b :=
  ⟨mul_nonneg ht ha, mul_le_mul_of_nonneg_left hb ht⟩

theorem shiftBlocks {m q r l j : ℝ} :
    j+(m-q)*l-(m-r)*l=j+(r-q)*l := by ring

theorem phiUpper {m q l z x : ℝ} (h : z ≤ (m-q)*l)
    (k : x ≤ z+l) : x ≤ (m-q+1)*l := by linarith

theorem census {m n t : ℕ} (h : 1 ≤ t) (k : t ≤ m) :
    (t-1)+(m-t)=m-1 ∧ (m-t)*n+(t-1)*n=(m-1)*n := by
  have hh : (t-1)+(m-t)=m-1 := by omega
  exact ⟨hh, by rw [add_comm, ← add_mul, hh]⟩

theorem permutationDisclosure {n a b : ℝ} (h : a ≤ b)
    (hn : 0 < n) : a/n ≤ b/n := by
  exact div_le_div_of_nonneg_right h hn.le

theorem records {p H c n : ℝ} (h : H ≤ n*c-p) :
    p ≤ n*c-H := by linarith

theorem fit {p pR pCo q lo up rem : ℝ}
    (h : pCo-lo ≤ q) (k : q ≤ p+up)
    (l : pR-pCo ≤ rem) : pR-p ≤ up+lo+rem := by linarith

theorem splitExcess {p h t V : ℝ} (ht : 0 < t)
    (hx : t*h ≤ p) (hv : p ≤ V) : h ≤ V/t := by
  rw [le_div_iff₀ ht]
  nlinarith

theorem chainCorrection {x y q m r : ℝ} :
    (m-r)*q - ((m-1)*q-x - ((r-1)*q-y)) = x-y := by ring

theorem phaseLoss {m a r c : ℕ}
    (k : a+r ≤ m+c) (d : c ≤ r) (f : c ≤ a) :
    0 ≤ (m:ℤ)-a-r+c ∧ (m:ℤ)-a-r+c ≤ min ((m:ℤ)-r) ((m:ℤ)-a) := by
  omega

theorem anchorTriangle {a b c t : ℝ} (h : min a b ≤ c)
    (ha : t < a) (hb : t < b) : t < c := (lt_min ha hb).trans_le h

theorem prefixSqueeze {f j e : ℝ} (h : |f-j| ≤ e) :
    f ≤ j+e ∧ j ≤ f+e := by
  have k := abs_le.mp h
  constructor <;> linarith

theorem chainFour {a b c d t u v w : ℝ} :
    ((a-t-u) - (b-t-v)) - ((c-w-u) - (d-w-v)) = a-b-c+d := by ring

theorem crossingSubtract {x a b c t l h : ℝ}
    (hx : l-t < x) (ha : a ≤ h+3*t) (hb : b ≤ h+3*t) (hc : -t ≤ c) :
    l-2*h-8*t < x-a-b+c := by linarith

theorem kernelRestriction {f g : ℝ} (hf : 0 < f)
    (hz : g ≤ f) (r : ℝ) (hr : 0 < r) : g*r/(f*r) ≤ 1 := by
  apply (div_le_iff₀ (mul_pos hf hr)).2
  rw [one_mul]
  exact mul_le_mul_of_nonneg_right hz hr.le

theorem allCuts {w t a b d : ℝ} (h : |a-w| ≤ d) (k : |b-t| ≤ d) :
    |(a-b)-(w-t)| ≤ 2*d := by
  rw [abs_le] at h k ⊢
  constructor <;> linarith

theorem thresholdCut {f p v g : ℝ} (h : p ≤ f)
    (k : f ≤ v) (hg : g ≤ p) : g ≤ v := hg.trans (h.trans k)

theorem splitInterval {a b c t e : ℝ}
    (ha : a ≤ b) (hc : b+t ≤ c+e) : a+t ≤ c+e := by linarith

theorem recut {u w v p z : ℝ} (hv : |u-w| ≤ z) (hp : |v-p| ≤ z) :
    |(u-v)-(w-p)| ≤ 2*z := allCuts hv hp

theorem rescued {c d z t : ℝ}
    (hz : min c d ≥ z+t) (k : c ≤ z) : t ≤ 0 := by
  have hh := le_trans hz (min_le_left c d)
  linarith

theorem flowPay {c f g a t : ℝ} (hc : c ≤ f) (hh : f ≤ g+a)
    (h : g ≤ t) : c-a ≤ t := by linarith

theorem cycleQuestion {q d h : ℕ} (h1 : h ≤ q) (h2 : d ≤ h) :
    q-h+(h-d)=q-d := by omega

theorem anyRoot {x y k n : ℝ} (hx : 0 ≤ x) (hk : 0 ≤ k)
    (hy : k*x ≤ n*y) (hn : 0 < n) :
    0 ≤ k*x/n ∧ k*x/n ≤ y := by
  constructor
  · exact div_nonneg (mul_nonneg hk hx) hn.le
  · rw [div_le_iff₀ hn]
    linarith

theorem coordinateComplete {a b c : ℕ} (ha : b ≤ a) (hb : c ≤ b) :
    a-c=(a-b)+(b-c) := by omega

theorem cutCharge {ι : Type*} (s : Finset ι) (w : ι → ℝ)
    (g f : ι → ℝ) (h : ∀ i ∈ s, 0 ≤ w i)
    (k : ∀ i ∈ s, f i ≤ g i) : ∑ i ∈ s, w i*f i ≤ ∑ i ∈ s, w i*g i := by
  apply Finset.sum_le_sum
  exact fun i hi => mul_le_mul_of_nonneg_left (k i hi) (h i hi)

theorem quotientError {a b c d e : ℝ}
    (h : |a-b| ≤ e) (k : |c-d| ≤ e) : |(a-c)-(b-d)| ≤ 2*e := allCuts h k


/- The finite-mixture domination in PX13. A row can enter several score tests. -/
theorem scoreAccounting {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (num denom : ι → ℝ) (w : κ → ι → ℝ)
    (hn : ∀ i ∈ s, 0 ≤ num i) (hd : ∀ i ∈ s, 0 < denom i)
    (hc : ∀ i ∈ s, (∑ j ∈ t, w j i) ≤ denom i)
    (hm : ∑ i ∈ s, num i = 1) :
    ∑ j ∈ t, ∑ i ∈ s, w j i * (num i / denom i) ≤ 1 := by
  rw [Finset.sum_comm, ← hm]
  refine Finset.sum_le_sum ?_
  intro i hi
  rw [← Finset.sum_mul]
  calc
    _ ≤ denom i * (num i / denom i) :=
      mul_le_mul_of_nonneg_right (hc i hi) (div_nonneg (hn i hi) (hd i hi).le)
    _ = num i := by field_simp [ne_of_gt (hd i hi)]

theorem normalizedMarkov {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (t : ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i)
    (hu : ∑ i ∈ s, q i ≤ 1) :
    (∑ i ∈ s, if t * p i ≤ q i then p i else 0) * t ≤ 1 := by
  rw [Finset.sum_mul]
  refine le_trans (Finset.sum_le_sum ?_) hu
  intro i hi
  split_ifs with h
  · rwa [mul_comm]
  · simp [hq i hi]

/- Common posterior given the table. Exchange the two conditionally iid assignments. -/
theorem posteriorExchange {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (f : ι → ι → ℝ) :
    ∑ i ∈ s, ∑ j ∈ s, p i * p j * f i j =
      ∑ i ∈ s, ∑ j ∈ s, p i * p j * f j i := by
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl ?_
  intro j _
  refine Finset.sum_congr rfl ?_
  intro i _
  ring

theorem posteriorFalsePositive {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (miss falseHit : ι → ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hu : ∀ i ∈ s, ∀ j ∈ s, miss i j ≤ falseHit i j + falseHit j i)
    {e : ℝ} (he : (∑ i ∈ s, ∑ j ∈ s, p i * p j * falseHit i j) ≤ e) :
    (∑ i ∈ s, ∑ j ∈ s, p i * p j * miss i j) ≤ 2*e := by
  calc
    _ ≤ ∑ i ∈ s, ∑ j ∈ s, p i * p j * (falseHit i j + falseHit j i) := by
      apply Finset.sum_le_sum
      intro i hi
      apply Finset.sum_le_sum
      intro j hj
      exact mul_le_mul_of_nonneg_left (hu i hi j hj) (mul_nonneg (hp i hi) (hp j hj))
    _ ≤ 2*e := by
      simp only [mul_add, Finset.sum_add_distrib]
      have H := posteriorExchange s p falseHit
      linarith

/- PX26: difference of initial logs, with arbitrary boundary terms. -/
theorem intervalSum (f : ℕ → ℕ → ℝ) (m n : ℕ) :
    (∑ i ∈ Finset.range m, ∑ j ∈ Finset.range n,
      ((f (i+1) (j+1) - f (i+1) j) - (f i (j+1) - f i j))) =
     f m n - f m 0 - (f 0 n - f 0 0) := by
  have H (i : ℕ) : (∑ j ∈ Finset.range n,
      ((f (i+1) (j+1) - f (i+1) j) - (f i (j+1) - f i j))) =
      (f (i+1) n - f (i+1) 0) - (f i n - f i 0) := by
    rw [Finset.sum_sub_distrib, Finset.sum_range_sub, Finset.sum_range_sub]
  simp_rw [H]
  exact Finset.sum_range_sub (fun i => f i n - f i 0) m

/- PX29 lower estimate from any feasible subflow. -/
theorem subflowCut {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (x : ι → κ → ℝ) (left : ι → ℝ) (right : κ → ℝ)
    (q : κ → Bool)
    (h1 : ∀ i ∈ s, (∑ j ∈ t, if q j then 0 else x i j) ≤ left i)
    (h2 : ∀ j ∈ t, (∑ i ∈ s, if q j then x i j else 0) ≤ right j) :
    (∑ i ∈ s, ∑ j ∈ t, x i j) ≤ (∑ i ∈ s, left i) + ∑ j ∈ t, right j := by
  refine le_trans ?_ (add_le_add (Finset.sum_le_sum h1) (Finset.sum_le_sum h2))
  conv_rhs => rhs; rw [Finset.sum_comm]
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro i _
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro j _
  cases h : q j <;> simp

#print axioms anchorWeight
#print axioms atomRecovery
#print axioms likelihoodAtTrueSlot
#print axioms massBound
#print axioms sourcePowers
#print axioms twoErrors
#print axioms allChoices
#print axioms shiftBlocks
#print axioms phiUpper
#print axioms census
#print axioms permutationDisclosure
#print axioms records
#print axioms fit
#print axioms splitExcess
#print axioms chainCorrection
#print axioms phaseLoss
#print axioms anchorTriangle
#print axioms prefixSqueeze
#print axioms chainFour
#print axioms crossingSubtract
#print axioms kernelRestriction
#print axioms allCuts
#print axioms thresholdCut
#print axioms splitInterval
#print axioms recut
#print axioms rescued
#print axioms flowPay
#print axioms cycleQuestion
#print axioms anyRoot
#print axioms coordinateComplete
#print axioms cutCharge
#print axioms quotientError
#print axioms scoreAccounting
#print axioms normalizedMarkov
#print axioms posteriorExchange
#print axioms posteriorFalsePositive
#print axioms intervalSum
#print axioms subflowCut

end Prefix229
