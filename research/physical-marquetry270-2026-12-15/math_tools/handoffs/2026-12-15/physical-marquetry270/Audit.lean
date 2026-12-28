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
namespace Marquetry270

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



/- Kernel comparison, quadratic forms and the signed price. -/
theorem hsStep (ha : 0 ≤ a) (hb : a ≤ b) :
    (b-a)^2 ≤ b^2-a^2 := by nlinarith
theorem hsSum {ι : Type} (F : Finset ι) (p q : ι → ℝ)
    (ha : ∀ i ∈ F, 0 ≤ p i) (hb : ∀ i ∈ F, p i ≤ q i) :
    (∑ i ∈ F, (q i - p i)^2) ≤ (∑ i ∈ F, (q i)^2) - ∑ i ∈ F, (p i)^2 := by
  rw [← Finset.sum_sub_distrib]
  exact Finset.sum_le_sum fun i hi ↦ hsStep (ha i hi) (hb i hi)

theorem signedForm (ha : |x-y| ≤ u-v) (hb : u ≤ a) (hc : y ≤ v) :
    a-x ≤ 2*(a-y) := by linarith [(abs_le.mp ha).1]

theorem swapCost (x : ℝ) : (x-(-x))^2 = 2*(x^2+(-x)^2) := by ring

theorem heatCone (h : y ≤ b^2) (hd : 0 ≤ d) :
    a^2 - x ≤ a^2+b^2 - (x+y-2*d) := by linarith

theorem wedge (hx : y ≤ x) : x-min x y = max (x-y) 0 := by
  rw [min_eq_right hx, max_eq_left (sub_nonneg.mpr hx)]
theorem shiftRoom (hy : s < b) (hz : b ≤ t) (hr : t-s < h)
    (he : 3*h < b-a) : a+h < s ∧ t < b+h := by constructor <;> linarith

theorem localTrace (hb : x ≤ b) (hx : b-a ≤ d) :
    x-a ≤ d := by linarith

theorem hsRecover (hx : 0 ≤ x) (hy : x ≤ 1) (hu : 0 < u)
    (hw : u ≤ w) : x^2 ≤ x*w/u := by
  rw [le_div_iff₀ hu]
  nlinarith [mul_le_mul_of_nonneg_right (show x^2 ≤ x by nlinarith) hu.le]

theorem hsRatioSmall (hx : 0 ≤ x) (hy : x ≤ 1) : x^2 ≤ 1 := by nlinarith

theorem middleStep (hb : 0 < b) (hs : 4*h < b)
    (hl : s ≤ b/2) (hr : b/2 ≤ s+h) : b/4 < s ∧ b/4 < b-s := by
  constructor <;> linarith

theorem splitTwoTerms 
    (ha : a ≤ f) (hb : b ≤ g) (hc : 0 ≤ c) (hd : 0 ≤ d) :
    a*c+b*d ≤ f*c+g*d := by
  exact add_le_add (mul_le_mul_of_nonneg_right ha hc) (mul_le_mul_of_nonneg_right hb hd)

theorem powerRate (hc : n*h ≤ b)
    (hd : b < (n+1)*h) : b-h < n*h ∧ n*h ≤ b := by constructor <;> linarith

/- Mirror seams and telescoping. -/
theorem seamExpand (a b x y : ℝ) : a*x-b*y = a*(x-y)+(a-b)*y := by ring
theorem seamMonotone (hx : x ≤ y) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    0 ≤ a*(y-x)*b := by exact mul_nonneg (mul_nonneg ha (sub_nonneg.mpr hx)) hb

theorem seamTrace (hf : 0 ≤ f) (hd : 0 ≤ d) (ha : a ≤ c)
    (hb : b ≤ e) (h1 : 0 ≤ b) (h2 : 0 ≤ c) :
    f*(a*d*b) ≤ f*(c*d*e) := by
  exact mul_le_mul_of_nonneg_left
    (mul_le_mul (mul_le_mul_of_nonneg_right ha hd) hb h1 (mul_nonneg h2 hd)) hf

theorem telescoping (A : ℕ → ℝ) (m : ℕ) :
    ∑ j ∈ Finset.range m, (A (j+1)-A j) = A m - A 0 := by
  induction m with
  | zero => simp
  | succ m ih => rw [Finset.sum_range_succ, ih]; ring

theorem telescopingBudget (A B : ℕ → ℝ) (m : ℕ)
    (hb : ∀ j < m, A (j+1)-A j ≤ B j) :
    A m-A 0 ≤ ∑ j ∈ Finset.range m, B j := by
  rw [← telescoping A m]
  exact Finset.sum_le_sum fun i hi ↦ hb i (Finset.mem_range.mp hi)

theorem seamSeriesWeight (hn : 0 ≤ n)
    (hp : 2*n*s = b) (he : a ≤ c*s*t) :
    n*a ≤ b*c*t/2 := by
  rw [← hp]
  nlinarith [mul_le_mul_of_nonneg_left he hn]

theorem seamBox (ha : x ≤ y) (hb : y ≤ z) (hd : z = x) : y = x := by linarith

/- Cesàro averaging and the cutoff. -/
theorem weakStrong (ha : x ≤ d) (hb : d-e ≤ y) :
    x+d-2*y ≤ 2*e := by linarith

theorem gapCount (hd : a < (n+1)*2*b)
    (he : 4*b ≤ a) : a/4 ≤ b*n := by linarith
theorem massKeep (hx : 0 ≤ x) (ha : c ≤ a) : x*c ≤ x*a := mul_le_mul_of_nonneg_left ha hx

theorem averageLower {ι : Type} (F : Finset ι) (p : ι → ℝ)
    (ha : ∀ i ∈ F, c ≤ p i) :
    F.card * c ≤ ∑ i ∈ F, p i := by
  simpa using (Finset.sum_le_sum ha : (∑ _i ∈ F, c) ≤ ∑ i ∈ F, p i)

theorem cesaroLoss (hn : 0 < n) (hv : v ≤ 1) (hk : 0 ≤ k)
    (hx : n*d ≤ v-k) : d ≤ 1/n := by rw [le_div_iff₀ hn]; nlinarith

theorem shiftedAverage (hn : 0 < n) (hk : c ≤ k)
    (hx : n*(u-v) = 1-k) : u-(1-c)/n ≤ v := by
  have : u-v ≤ (1-c)/n := by rw [le_div_iff₀ hn]; nlinarith
  linarith

theorem heatBound (hs : 0 ≤ s) (hp : 0 ≤ p) (hc : (1+s)*p ≤ 1) :
    s*p ≤ 1-p^2 := by nlinarith [mul_nonneg hs hp]

theorem formControl (hb : 0 < b) (hn : 0 < n) (hx : b*(e-a) ≤ 1/n) :
    e ≤ a + 1/(b*n) := by
  have : (e-a)*(b*n) ≤ 1 := by
    rw [le_div_iff₀ hn] at hx
    nlinarith
  have hd := (le_div_iff₀ (mul_pos hb hn)).mpr this
  linarith

theorem floorConstant (hb : 0 < b) (hc : b/4 ≤ a) :
    1/a ≤ 4/b := by
  have ha : 0 < a := by linarith
  rw [div_le_div_iff₀ ha hb]
  linarith

theorem smallSquare (hc : 0 < c) (h1 : c ≤ p) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hy : p-a ≤ q*p+b) : 1-(a+b)/c ≤ q := by
  by_cases hq : 1 ≤ q
  · linarith [div_nonneg (add_nonneg ha hb) hc.le]
  have hv : 1-q ≤ (a+b)/c := by
    rw [le_div_iff₀ hc]
    nlinarith [mul_nonneg (sub_nonneg.mpr (not_le.mp hq).le) (sub_nonneg.mpr h1)]
  linarith

/- Finite moment bounds used in the frame and mirror tests. -/
theorem cesaroHarmonic (hq : q ≤ d*n^2)
    (hn : 0 < n) : q/n ≤ n*d := by rw [div_le_iff₀ hn]; nlinarith
theorem twoEnds (ht : t ≤ v) (hu : r ≤ 1) :
    (1-r)*t+r*v ≤ v := by nlinarith

theorem finiteFailure (a b c : ℝ) (h : 0 ≤ a) (k : a ≤ 1)
    (l : b ≤ 1) (i : c ≤ 1) : 1-a*b*c ≤ 1-a+(1-b)+(1-c) := by
  have hh : 1-a*b ≤ 1-a+(1-b) := by nlinarith
  have ab : a*b ≤ 1 := by nlinarith
  nlinarith

theorem testUnion (hx : 0 ≤ x) (hy : y ≤ 1) (hz : z ≤ 1)
    (hb : x ≤ 1) :
    x ≤ x*y*z + (1-y)+(1-z) := by
  have h1 := mul_nonneg (sub_nonneg.mpr hb) (sub_nonneg.mpr hz)
  have h2 := mul_nonneg (sub_nonneg.mpr (show x*z ≤ 1 by nlinarith)) (sub_nonneg.mpr hy)
  nlinarith

theorem mirrorCauchy (ha : a ≥ 0) (hb : b ≥ 0) (hc : r^2 ≤ a*b) :
    2*|r| ≤ a+b := by
  nlinarith [sq_nonneg (a-b), sq_abs r, abs_nonneg r]

theorem mirrorBlock (ha : 0 ≤ p) (hb : 0 ≤ q)
    (hc : r^2 ≤ p*q) (hu : p ≤ x) (hv : q ≤ y) :
    2*|r| ≤ x+y := by linarith [mirrorCauchy ha hb hc]

theorem orthogonalCross (h : 0 ≤ x) (hu : x ≤ a) (hv : y^2 ≤ x*x) : |y| ≤ a := by
  nlinarith [sq_abs y, abs_nonneg y]

theorem mirrorRatio (he : 0 < e) (hm : g*(1+e) = e) (hp : p*(1+e) = 1) :
    (g+p)^2 = 1 := by
  have h : g+p = 1 := by
    have : (g+p-1)*(1+e) = 0 := by linarith
    linarith [(mul_eq_zero.mp this).resolve_right (by linarith)]
  rw [h]; norm_num

theorem uniformCounter : ¬ (1:ℝ)/8 ≤ 1/64 := by norm_num

theorem geometricTest (hp : 0 < p) (hr : q ≤ p)
    (hd : d ≤ q) (ha : 0 ≤ a) : a*d/p ≤ a := by
  rw [div_le_iff₀ hp]
  exact mul_le_mul_of_nonneg_left (hd.trans hr) ha

#print axioms hsStep
#print axioms hsSum
#print axioms signedForm
#print axioms swapCost
#print axioms heatCone
#print axioms wedge
#print axioms shiftRoom
#print axioms localTrace
#print axioms hsRecover
#print axioms hsRatioSmall
#print axioms middleStep
#print axioms splitTwoTerms
#print axioms powerRate
#print axioms seamExpand
#print axioms seamMonotone
#print axioms seamTrace
#print axioms telescoping
#print axioms telescopingBudget
#print axioms seamSeriesWeight
#print axioms seamBox
#print axioms weakStrong
#print axioms gapCount
#print axioms massKeep
#print axioms averageLower
#print axioms cesaroLoss
#print axioms shiftedAverage
#print axioms heatBound
#print axioms formControl
#print axioms floorConstant
#print axioms smallSquare
#print axioms cesaroHarmonic
#print axioms twoEnds
#print axioms finiteFailure
#print axioms testUnion
#print axioms mirrorCauchy
#print axioms mirrorBlock
#print axioms orthogonalCross
#print axioms mirrorRatio
#print axioms uniformCounter
#print axioms geometricTest

end Marquetry270
