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
namespace Jointlaw231

/- No model of the Wilson integrals in this file. -/

open Finset
variable {ι κ : Type*}

theorem erasedColumn (n b x y p : ℝ) (hn : 0 < n) (hx : 0 < x) (hy : 0 < y) :
    (n^2*p*b)/((n*x)*(n*y)) = (p*b)/(x*y) := by
  field_simp

theorem logChain (r x y h h₁ h₂ : ℝ) :
    (r-x-y)-(h-h₁-h₂)=(r-h)-(x-h₁)-(y-h₂) := by ring

theorem lostCost (p h x y : ℝ) (hh : 0 < h) (hx : 0 < x) (hy : 0 < y) :
    (p*h/(x*y)) / (h/(x*y)) = p := by field_simp

theorem rootAxes (m l s : ℝ) :
    (m-1)*(l-s)-s=(m-1)*l-m*s := by ring

theorem prefixAdd (a b c d : ℝ) :
    (a-b+d)+(b-c+d)=a-c+2*d := by ring

theorem extraSlot (n a : ℝ) (hn : 0 < n) :
    (a+(n-1))/n = 1+(a-1)/n := by field_simp; ring

theorem inverseJensen (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (x+y)/2 * (x⁻¹+y⁻¹)/2 ≥ 1 := by
  field_simp
  nlinarith [sq_nonneg (x-y)]

theorem inverseLog (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    p * Real.exp (-Real.log (p / q)) = q := by
  rw [Real.exp_neg, Real.exp_log (by positivity)]
  field_simp

theorem partialRoots (a b c : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    (Real.sqrt (2*a) + Real.sqrt (2*b) + Real.sqrt (2*c))^2 ≤
    6*(a+b+c) := by
  have h (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
      Real.sqrt (2*x)*Real.sqrt (2*y) ≤ x+y := by
    nlinarith [sq_nonneg (Real.sqrt (2*x)-Real.sqrt (2*y)),
      Real.sq_sqrt (show 0 ≤ 2*x by positivity), Real.sq_sqrt (show 0 ≤ 2*y by positivity)]
  nlinarith [Real.sq_sqrt (show 0 ≤ 2*a by positivity),
    Real.sq_sqrt (show 0 ≤ 2*b by positivity),Real.sq_sqrt (show 0 ≤ 2*c by positivity),
    h a b ha hb, h a c ha hc, h b c hb hc]

theorem capChange (x n : ℝ) (hx : 0 < x) (hn : 0 < n) :
    x * Real.exp (-max (Real.log (x/n)) 0) = min n x := by
  by_cases h : x ≤ n
  · have ha : Real.log (x/n) ≤ 0 := Real.log_nonpos (by positivity)
      ((div_le_one hn).mpr h)
    rw [max_eq_right ha, min_eq_right h, neg_zero, Real.exp_zero, mul_one]
  · have ha : 0 ≤ Real.log (x/n) := Real.log_nonneg ((one_le_div hn).mpr (le_of_not_ge h))
    rw [max_eq_left ha, min_eq_left (le_of_not_ge h), Real.exp_neg, Real.exp_log (by positivity)]
    field_simp

theorem cappedProduct (x y t : ℝ) (hx : 0 ≤ x) (ht : x ≤ t) :
    min 1 x * min 1 y ≤ t :=
  calc
    _ ≤ min 1 x * 1 := mul_le_mul_of_nonneg_left (min_le_left _ _) (le_min zero_le_one hx)
    _ ≤ t := by rw [mul_one]; exact (min_le_right _ _).trans ht

theorem diagonalCount (n : ℝ) :
    n*(n-1)*(n-2)*(n-3) + 6*n*(n-1)*(n-2) + 7*n*(n-1)+n = n^4 := by ring

theorem fourSlack (s A n : ℝ) :
    (1:ℝ)+ (15-1)*(1-s+A/n) = 1+6*(1-s+A/n)+7*(1-s+A/n)+(1-s+A/n) := by ring

theorem perRootCap (s a b h : ℝ) (hs : 0 ≤ s) (hs' : s ≤ 1)
    (ha : a ≤ h) (hb : b ≤ 1) (hh : 0 ≤ h) :
    s*a+(1-s)*b ≤ h+(1-s) := by
  nlinarith

theorem addSlot (a b c d x y z w : ℝ) :
    (a+b+c+d)-(x+y+z+w) = (a-x)+(b-y)+(c-z)+(d-w) := by ring

theorem oneAxis [Fintype ι] [Fintype κ] (q : ι → κ → ℝ) (v : ι → ℝ)
    (h : ∀ i, ∑ j, q i j = 1) :
    ∑ i, ∑ j, q i j * v i = ∑ i, v i := by
  apply Finset.sum_congr rfl
  intro i _
  rw [← Finset.sum_mul, h i, one_mul]

theorem eraseThenSum [Fintype ι] [Fintype κ] (q : ι → κ → ℝ) :
    ∑ j, ∑ i, q i j = ∑ i, ∑ j, q i j := by rw [Finset.sum_comm]

theorem expectedSlotKL (p s g u r : ℝ) (hp : p = r-g)
    (hg : -s ≤ g) (hr : r ≤ u) : p ≤ u+s := by linarith

theorem fractionalCost (x y c : ℝ) (hx : x ≤ max x 0) (hy : y ≤ max y 0)
    (hc : 0 ≤ c) : c*(x+y) ≤ c*(max x 0+max y 0) :=
  mul_le_mul_of_nonneg_left (add_le_add hx hy) hc

theorem fourAxes : (2:ℝ)*(1^2+2^2+3^2)=28 := by norm_num

theorem iterBudget (t w k : ℝ) (hk : 0 < k) (ht : 28*k*w^2+1 ≤ t) :
    28*w^2/(t+16*14) ≤ 1/k := by
  have : 0 < t+16*14 := by nlinarith [mul_nonneg hk.le (sq_nonneg w)]
  rw [div_le_div_iff₀ this hk]
  nlinarith

theorem subTV (x y z : ℝ) : |x+y-z| ≤ |x-z|+|y| := by
  rw [show x+y-z=x-z+y by ring]
  exact abs_add_le _ _


/- Area and width arithmetic. Cut positions have a factor two of slack. -/
theorem geometricGrow (s x : ℝ) (hs : s ≤ 2*x) : s+2*x ≤ 2*(2*x) := by linarith

theorem haloLevels (c d t : ℝ) (hd : 0 < d)
    (hc : c ≤ t/d) : (1+c)*d^2 ≤ d^2+t*d := by
  have h := (le_div_iff₀ hd).mp hc
  nlinarith [mul_le_mul_of_nonneg_right h hd.le]

theorem areaLevels (c x k : ℝ) (hx : 0 ≤ x)
    (h : c*x ≤ k) : c*x^2 ≤ k*x := by nlinarith [mul_le_mul_of_nonneg_right h hx]

theorem stripWidth (x y k : ℝ) (h : x*y ≤ 3*k) (hk : 0 ≤ k) :
    x*k*y ≤ 3*k^2 := by nlinarith [mul_le_mul_of_nonneg_right h hk]

theorem quarterBudget (u v a b s : ℝ)
    (hu : u ≤ s) (hv : v ≤ s) (ha : a ≤ s) (hb : b ≤ s) :
    u+v+a+b ≤ 4*s := by linarith

theorem leafBudget (u v k : ℝ) (h : u ≤ 4*k^2) (h' : v ≤ 2*k^2) :
    u+v ≤ 6*k^2 := by linarith

theorem cornerUnion (x y k : ℝ) (hx : x ≤ k) (hy : y ≤ k) : x+y ≤ 2*k := by linarith

theorem tailSum (S x y : ℝ) (h : S ≤ 3*x/2) (h' : 3*x ≤ y) :
    S+y ≤ 3*y/2 := by linarith

theorem squareSum (S x y : ℝ) (h : S ≤ 9*x^2/8)
    (hx : 0 ≤ x) (h' : 3*x ≤ y) : S+y^2 ≤ 9*y^2/8 := by
  nlinarith [sq_nonneg (y-3*x), mul_nonneg hx (sub_nonneg.mpr h')]

theorem logTail (q v w : ℝ) (h : q ≤ v+w) :
    28*q ≤ 28*(v+w) := by linarith

theorem areaMix (u v f g a b : ℝ) (hu : u ≤ a+f)
    (hv : v ≤ b+g) : u+v ≤ a+b+(f+g) := by linarith

theorem boundarySteps (A B D W T H : ℝ) (h : A ≤ B + D)
    (hb : B ≤ W + T) (hw : W ≤ H) : A ≤ H+D+T := by linarith

theorem mergedTotal (a b c d x y z : ℝ)
    (h₁ : a ≤ b+x) (h₂ : b ≤ c+y) (h₃ : c ≤ d+z) :
    a ≤ d+x+y+z := by linarith

theorem splitHalo (x z m w : ℝ) (h : x ≤ z*m) (h' : z ≤ w) (hm : 0 ≤ m) :
    x ≤ w*m := le_trans h (mul_le_mul_of_nonneg_right h' hm)

theorem scaledHalo (x k h : ℝ) (hx : 0 < x) :
    (1+h*k/x)*x^2 = x^2 + h*k*x := by
  field_simp

theorem cornerObstruction (u p z : ℝ)
    (h : u ≤ 1) (h' : 0 < z) (hz : z ≤ u) (hp : z ≤ p)
    (hp' : p ≤ 1) : z ≤ z/(p*u) ∧ z/(p*u) ≤ 1/z := by
  have hu := h'.trans_le hz
  have hp0 := h'.trans_le hp
  constructor
  · apply (le_div_iff₀ (by positivity : 0 < p*u)).mpr
    exact mul_le_of_le_one_right h'.le (mul_le_one₀ hp' hu.le h)
  · rw [div_le_div_iff₀ (by positivity) h']
    simpa only [one_mul] using mul_le_mul hp hz h'.le hp0.le

theorem parityWitness (p : ℝ) : 2*(1-p)/2 + 2*p/2 = 1 := by ring

theorem lostParity (p : ℝ) (hp : p < 1/2) : 2*(1-p)>1 := by linarith

theorem penalty (n q h : ℝ) (hn : 0 < n) (hh : q/n ≤ h/n) :
    q ≤ h := (div_le_div_iff_of_pos_right hn).mp hh

theorem marginalSlot (p q x y : ℝ)
    (hp : p ≤ q) (hx : 0 < x) (hy : 0 < y) : x*p/y ≤ x*q/y :=
  div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hp hx.le) hy.le

#print axioms erasedColumn
#print axioms logChain
#print axioms lostCost
#print axioms rootAxes
#print axioms prefixAdd
#print axioms extraSlot
#print axioms inverseJensen
#print axioms inverseLog
#print axioms partialRoots
#print axioms capChange
#print axioms cappedProduct
#print axioms diagonalCount
#print axioms fourSlack
#print axioms perRootCap
#print axioms addSlot
#print axioms oneAxis
#print axioms eraseThenSum
#print axioms expectedSlotKL
#print axioms fractionalCost
#print axioms fourAxes
#print axioms iterBudget
#print axioms subTV
#print axioms geometricGrow
#print axioms haloLevels
#print axioms areaLevels
#print axioms stripWidth
#print axioms quarterBudget
#print axioms leafBudget
#print axioms cornerUnion
#print axioms tailSum
#print axioms squareSum
#print axioms logTail
#print axioms areaMix
#print axioms boundarySteps
#print axioms mergedTotal
#print axioms splitHalo
#print axioms scaledHalo
#print axioms cornerObstruction
#print axioms parityWitness
#print axioms lostParity
#print axioms penalty
#print axioms marginalSlot

end Jointlaw231
