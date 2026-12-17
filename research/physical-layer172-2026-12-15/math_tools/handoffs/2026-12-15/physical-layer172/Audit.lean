import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real

/- Finite lemmas used in the layer calculation. -/
noncomputable section
namespace Layer172
open Real Finset

theorem splitIndex (x y : ℝ) :
    4 * (1/2 - x) - 2 + 4/3 * ((1/2 - y) - (1/2 - 2*x)) =
      -(4/3) * (x + y) := by ring

theorem splitLoss (x y : ℝ) (hx : 0 < x) (hy : 0 ≤ y) :
    4 * (1/2 - x) - 2 + 4/3 * ((1/2 - y) - (1/2 - 2*x)) < 0 := by
  linarith

theorem bottomCost (y : ℝ) (hy : 0 ≤ y) :
    4 * (1/3 : ℝ) + 8/3 * ((1/2-y)/2) - 2 ≤ 0 := by linarith

theorem cubicCost (b : ℝ) (hb : b ≤ 1/4) :
    8/3*b - 2/3 ≤ 0 := by linarith

theorem hardCost (b : ℝ) (hb : b ≤ 1/4) :
    4/3 * (1+2*b) ≤ 2 := by linarith

theorem topWall (b a : ℝ) (h : 2*b = a) : b-a = -b := by linarith

theorem detSum (a b : ℝ) (ha : 1/3 ≤ a) (hb : b ≤ 1/4) :
    -3*a + 2*a ≤ -b := by linarith

theorem shellVolume (p : ℝ) (hp : p = 4/3) :
    3*p = 4 := by linarith

theorem rotationPair (x y c s : ℝ) (unit : c*c+s*s=1) :
    (c*x-s*y)^2 + (s*x+c*y)^2 = x^2 + y^2 := by
  linear_combination (x^2+y^2) * unit

theorem quad (a b c d : ℝ) :
    (a+b+c+d)^2 ≤ 4 * (a^2 + b^2 + c^2 + d^2) := by
  nlinarith [sq_nonneg (a-b),sq_nonneg (a-c),sq_nonneg (a-d),
    sq_nonneg (b-c),sq_nonneg (b-d),sq_nonneg (c-d)]

theorem fourSums (a b c d : ℝ) :
    a^4+b^4+c^4+d^4 ≤ (a^2+b^2+c^2+d^2)^2 := by
  nlinarith [sq_nonneg (a*b),sq_nonneg (a*c),sq_nonneg (a*d),
    sq_nonneg (b*c),sq_nonneg (b*d),sq_nonneg (c*d)]

theorem mixedRow (a b c d x y z v : ℝ)
    (h : a^2+b^2+c^2+d^2 = x^2+y^2+z^2+v^2) :
    a^4+b^4+c^4+d^4 ≤ 4*(x^4+y^4+z^4+v^4) := by
  calc
    _ ≤ _ := fourSums a b c d
    _ = (x^2+y^2+z^2+v^2)^2 := by rw [h]
    _ ≤ _ := by
      convert quad (x^2) (y^2) (z^2) (v^2) using 1
      ring

theorem keepSubtree (q r h : ℝ) (hh : h = 1) (hr : r = 1-q) :
    q + r*h = 1 := by rw [hh, hr]; ring

theorem changedSubtree (q c h : ℝ) (hq : 0 ≤ q) (h1 : q ≤ 1)
    (hc : 0 ≤ c) (h2 : 1 ≤ h) :
    q*c+(1-q)*h ≤ c+h := by nlinarith

theorem labelsTotal {ι : Type*} (s : Finset ι) (a b : ι → ℝ)
    (h : ∀ i ∈ s, a i + b i = 1) :
    ∏ i ∈ s, (a i + b i) = 1 := Finset.prod_eq_one h

theorem costSupport (x M v : ℝ) (hx : 0 < x) (h : v*x ≤ M) :
    v ≤ M/x := (le_div_iff₀ hx).2 h

theorem cheap (m V E : ℝ) (em : 0 < m)
    (h : E ≤ V/m) : m*E ≤ V := by
  rw [mul_comm]; exact (le_div_iff₀ em).mp h

theorem cauchyStep (x y : ℝ) :
    2*x*y ≤ x^2 + y^2 := by nlinarith [sq_nonneg (x-y)]

theorem young (x y a : ℝ) (ha : 0 < a) :
    2*x*y ≤ a*x^2+y^2/a := by
  rw [← sub_le_iff_le_add', le_div_iff₀ ha]
  nlinarith [sq_nonneg (a*x-y)]

theorem pairing (x y : ℝ) (hx : x ≤ y) (c : ℝ) (hc : 0 ≤ c) :
    c*x ≤ c*y := mul_le_mul_of_nonneg_left hx hc

theorem late (C t s a : ℝ) (hc : 0 < C) (ha : s ≤ a)
    (hl : 2*C*a=t) : C*s ≤ t/2 := by
  nlinarith [mul_le_mul_of_nonneg_left ha hc.le]

theorem loss (p q M : ℝ) (h : 2*(1-q-p) ≤ M) :
    1-q-M/2 ≤ p := by linarith

theorem cutoff (t e : ℝ) (ht : 0 ≤ t)
    (h : t ≤ e) : t^2 ≤ e*t := by nlinarith

theorem powerTransfer (l k r : ℝ) (h : 0 < l) (h1 : log l ≤ k)
    (h2 : k ≤ r) : l ≤ exp r := (log_le_iff_le_exp h).mp (h1.trans h2)

end Layer172
#print axioms Layer172.splitIndex
#print axioms Layer172.splitLoss
#print axioms Layer172.bottomCost
#print axioms Layer172.cubicCost
#print axioms Layer172.hardCost
#print axioms Layer172.topWall
#print axioms Layer172.detSum
#print axioms Layer172.shellVolume
#print axioms Layer172.rotationPair
#print axioms Layer172.quad
#print axioms Layer172.fourSums
#print axioms Layer172.mixedRow
#print axioms Layer172.keepSubtree
#print axioms Layer172.changedSubtree
#print axioms Layer172.labelsTotal
#print axioms Layer172.costSupport
#print axioms Layer172.cheap
#print axioms Layer172.cauchyStep
#print axioms Layer172.young
#print axioms Layer172.pairing
#print axioms Layer172.late
#print axioms Layer172.loss
#print axioms Layer172.cutoff
#print axioms Layer172.powerTransfer
