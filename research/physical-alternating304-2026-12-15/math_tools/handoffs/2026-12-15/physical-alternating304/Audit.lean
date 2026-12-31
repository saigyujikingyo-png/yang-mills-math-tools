import Mathlib.Analysis.SpecialFunctions.ExpDeriv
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

noncomputable section
namespace Alternating304
open Real

theorem rowMass {s : ℝ} (h : 1/2 - 2*s = 1/3) : s = 1/12 := by linarith
theorem transverseMass {s : ℝ} (h : 1/3 - 2*s = 0) : s = 1/6 := by linarith

theorem bandBound {h b : ℝ} (hb : 1/12 ≤ b) :
    h/3 + 1/6 ≤ h/3 + 2*b := by linarith

theorem offBlock {a b c : ℝ} (hc : 0 ≤ c) (ha : c ≤ a) (hb : c ≤ b) :
    c^2 ≤ a*b := by
  rw [sq]
  exact mul_le_mul ha hb hc (le_trans hc ha)

theorem diagBound {x y a b c : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (ha : 1/12 ≤ a) (hb : 1/12 ≤ b) (ho : c^2 ≤ a*b) :
    (x/3+1/6)*(y/3+1/6)-1/144 ≤ (x/3+2*a)*(y/3+2*b)-c^2 := by
  have hu := mul_nonneg hx (sub_nonneg.mpr hb)
  have hv := mul_nonneg hy (sub_nonneg.mpr ha)
  have hw := mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb)
  nlinarith

theorem touch {x y : ℝ} (hx : 0 ≤ x)
    (hx' : x ≤ 1/2) (hy' : y ≤ 1/2) : x*y ≤ 1/4 := by
  linarith [mul_nonneg hx (sub_nonneg.mpr hy')]

theorem sameAxisDet {a b c d u v : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hd : 0 ≤ d) (h1 : a ≤ u) (h2 : b ≤ u) (h3 : c ≤ v) (h4 : d ≤ v) :
    |a*d-b*c| ≤ u*v := by
  rw [abs_le]
  constructor
  · linarith [mul_nonneg ha hd, mul_le_mul h2 h3 hc (hb.trans h2)]
  · linarith [mul_nonneg hb hc, mul_le_mul h1 h4 hd (ha.trans h1)]

theorem reflectedDet (a b : ℝ) : a*b-b*a = 0 := by ring
theorem gramCauchy {x u v : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v)
    (h : x^2 ≤ u*v) : 2*|x| ≤ u+v := by
  nlinarith [sq_abs x, abs_nonneg x, sq_nonneg (u-v)]

theorem oneWide {x d h : ℝ} (ha : 2 ≤ x) (hd : |d| ≤ h^2) :
    2*|d| ≤ x*h^2 := by nlinarith [mul_nonneg (sub_nonneg.mpr ha) (sq_nonneg h)]

theorem rowCost {s : ℝ} (hs : 0 ≤ s) (h : s ≤ 1/6) :
    2*s^2 ≤ 1/18 := by nlinarith

theorem wideAlgebra (h k : ℝ) :
    (h/3+1/6)*(k/3+1/6)-1/144-h*k/18-1/4 =
    (8*h*k+8*(h+k)-33)/144 := by ring

theorem wideMargin {h k : ℝ} (ha : 2 ≤ h*k) (hs : 3 ≤ h+k) :
    7/144*(h*k-1) ≤ (h/3+1/6)*(k/3+1/6)-1/144-h*k/18-1/4 := by
  rw [wideAlgebra]; linarith

theorem defectSigns {a b : ℝ} (ha : a^2=1) (hb : b^2=1) :
    2 ≤ a^2+b^2 := by linarith

theorem defectSame {a : ℝ} (ha : a^2=1) : 2 ≤ (a+a)^2 := by nlinarith

theorem coefTwo {v : ℝ} : 2*v*(1-v)^2 = 2*(v-2*v^2+v^3) := by ring

theorem positiveTail {a b : ℝ} (ha : a < 1) (hb : b ≤ 1) (h : 0 ≤ a) :
    0 < 1-a*b := by nlinarith

theorem compress {p q a b : ℝ} (hp : 0 ≤ p) (hq : 0 ≤ q) (h : b ≤ a) :
   -2*p*q*a ≤ -2*p*q*b := by
  linarith [mul_nonneg (mul_nonneg hp hq) (sub_nonneg.mpr h)]

theorem addLast {x y a : ℝ} (hx : x ≤ 1/4) (hy : 0 ≤ y) :
    a+x-2*y ≤ a+1/4 := by linarith

theorem feeSum {e z z' w t u : ℝ} (h : z' ≤ z+w/4)
    (he : z+t+w/4+7/144*u ≤ e) :
    t+7/144*u ≤ e-z' := by linarith


theorem lowerD {a s : ℝ} (ha : 0 ≤ a) (hb : a ≤ 1/12) (hs : s ≤ (1/12:ℝ)^2) :
    11/48 ≤ 1/4-a^2-2*s := by nlinarith

theorem squareTail {a b e : ℝ} (h : |a-b| ≤ e) : |a^2-b^2| ≤ e*(2*|a|+e) := by
  have h' : |a+b| ≤ 2*|a|+e := by
    have t := abs_sub_abs_le_abs_sub b a
    rw [abs_sub_comm] at t
    linarith [abs_add_le a b]
  rw [sq_sub_sq,abs_mul]
  rw [mul_comm]; exact mul_le_mul h h' (abs_nonneg _) ((abs_nonneg _).trans h)

theorem chevZero (x r g : ℝ) (h : (1-x)*g = 1-r) :
    r + (1-x)*g = 1 := by linarith

theorem marginD {v : ℝ} (h : v ∈ Set.Ioo (0:ℝ) 1) :
    0 < 2*v*(1-v)^2 := by
  obtain ⟨h1,h2⟩ := h
  have := sub_pos.mpr h2
  positivity

theorem fourthWick {p q : ℝ} (x y : ℝ)
    (h : x = 6*(p-q)) (hy : y=4*x/6) :
    y=4*(p-q) := by linarith

#print axioms rowMass
#print axioms transverseMass
#print axioms bandBound
#print axioms offBlock
#print axioms diagBound
#print axioms touch
#print axioms sameAxisDet
#print axioms reflectedDet
#print axioms gramCauchy
#print axioms oneWide
#print axioms rowCost
#print axioms wideAlgebra
#print axioms wideMargin
#print axioms defectSigns
#print axioms defectSame
#print axioms coefTwo
#print axioms positiveTail
#print axioms compress
#print axioms addLast
#print axioms feeSum
#print axioms lowerD
#print axioms squareTail
#print axioms chevZero
#print axioms marginD
#print axioms fourthWick

end Alternating304
