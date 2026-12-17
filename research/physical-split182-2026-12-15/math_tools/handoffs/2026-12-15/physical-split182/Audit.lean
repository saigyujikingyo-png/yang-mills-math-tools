import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The transfer-kernel and conditioning arguments are in the text. -/
noncomputable section
namespace Split182

theorem frameExpansion (k m diag off : ℝ) :
    m + (k+off) - 2*diag = (m-k)+off+2*(k-diag) := by ring

theorem frameLeak (m k c diag off : ℝ) (h : m + (k+off) - 2*diag ≤ c)
    (h' : k-m ≤ c) : off+2*(k-diag) ≤ 2*c := by linarith

theorem frameGram (u v ε c : ℝ) (a : u ≤ c) (b : v ≤ c) (he : 0 ≤ ε) :
    u*ε + v*ε ≤ 2*c*ε := by nlinarith

theorem lowRemainder (a b c t : ℝ) (h : a ≤ t) (g : b ≤ t)
    (q : c ≤ a+b) : c ≤ 2*t := by linarith

theorem tailChoice (z : ℝ) (h : z < 1) : z+(1-z)/4 < 1 := by linarith

theorem lowHigh (lo hi k v a d m z : ℝ) (h : lo ≤ k*a+d)
    (g : hi ≤ z*k*v) (j : m ≤ lo+hi) : m ≤ k*(a+z*v)+d := by linarith

theorem iterBound (x y a r e : ℝ) (hr : 0 ≤ r) (hx : x ≤ a+e)
    (hy : y ≤ r*x + (1-r)*e) : y ≤ r*a+e := by nlinarith

theorem contractionGeometric (r e : ℝ) (hr : 0 ≤ r) (x : ℕ → ℝ)
    (h0 : x 0 ≤ 1+e) (h : ∀ n, x (n+1) ≤ r*x n+(1-r)*e) (n : ℕ) :
    x n ≤ r^n+e := by
  induction n with
  | zero => simpa using h0
  | succ n ih =>
    rw [pow_succ, mul_comm (r^n)]
    exact iterBound _ _ _ _ _ hr ih (h n)

theorem squaredEnd (x e t : ℝ) (hx : 0 ≤ x) (hu : x ≤ e+t) :
    x^2 ≤ 2*(e^2+t^2) := by
  nlinarith [sq_nonneg (e-t)]

theorem capPoint (v f w : ℝ) (hw : v ≤ w) :
    (v-min v f)^2 ≤ (w-f)^2 := by
  rcases le_total v f with h|h
  · rw [min_eq_left h, sub_self, zero_pow (by decide : (2:ℕ) ≠ 0)]
    exact sq_nonneg _
  · rw [min_eq_right h]
    nlinarith [mul_nonneg (sub_nonneg.mpr hw) (show 0 ≤ w+v-2*f by linarith)]

theorem exchangeTwo (x y : ℝ) :
    x^2 ≤ 2*y^2+2*(x-y)^2 := by nlinarith [sq_nonneg (x-2*y)]

theorem armGood (p w : ℝ) (hp : 0 ≤ p) (h : p/2 ≤ w) :
    p^2 ≤ 2*p*w := by nlinarith

theorem armLost (p h w : ℝ) (hp : 0 ≤ p) (h1 : h ≤ w) (h2 : w ≤ p/2) :
    p^2 ≤ 4*(h-p)^2 := by nlinarith

theorem arcPair (p q r s : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) (hr : p ≤ 2*r)
    (hs : q ≤ 2*s) : p*q ≤ 4*r*s := by
  nlinarith [mul_le_mul hr hs hq (show 0 ≤ 2*r by linarith)]

theorem listSize (h w : ℝ) (hw : 2 ≤ h*w) : 1-h*w ≤ -1 := by linarith

theorem refusalExponent (d k : ℝ) (h : k < d) :
    k-1-(d-1)<0 := by linarith

theorem simultaneous (p q r s : ℝ) (h : q ≤ p) (g : r ≤ p) (t : s ≤ q+r) :
    s ≤ 2*p := by linarith

theorem exponentOne (x y z t : ℝ) (h : z ≤ 2+x+y-t) :
    -1+3*t/8 ≤ (x-t/8+(y-t/8)-z)/2 := by linarith

theorem exponentTwo (x y z t : ℝ) (h : z ≤ 4-x-y-t) :
    -1+t/2 ≤ (1-x+(1-y)-z)/2 := by linarith

theorem singleEntry (x y t : ℝ) (h : x+y > t) :
    x > t/2 ∨ y > t/2 := by
  rcases le_or_gt x (t/2) with u|v
  · right; linarith
  · exact Or.inl v

theorem firstLine (x y p q a b : ℝ) (h : q ≥ p^2) (hx : x ≥ 1-p^2-a)
    (hy : y ≥ q-b) : x+y ≥ 1-a-b := by linarith

theorem secondLine (x y p q a b : ℝ) (h : q-p ≤ 1/3) (hx : x ≥ p-a)
    (hy : y ≥ 1-q-b) : x+y ≥ 2/3-a-b := by linarith

theorem gapFirst (a b : ℝ) (ha : a < 3) (hb : b < 4) (hab : 2*a+b < 8) :
    ∃ d : ℝ, 0 < d ∧ d < 1 ∧ a < 2+d ∧ b < 4-2*d := by
  have h : max 0 (a-2) < min 1 ((4-b)/2) := by
    rw [max_lt_iff]
    constructor <;> rw [lt_min_iff] <;> constructor <;> linarith
  refine ⟨(max 0 (a-2) + min 1 ((4-b)/2))/2, ?_⟩
  have h₁ := le_max_left (0:ℝ) (a-2)
  have h₂ := le_max_right (0:ℝ) (a-2)
  have h₃ := min_le_left (1:ℝ) ((4-b)/2)
  have h₄ := min_le_right (1:ℝ) ((4-b)/2)
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem gapSecond (a b : ℝ) (ha : a < 3) (hb : b < 4) (hab : a+b < 6) :
    ∃ d : ℝ, 0 < d ∧ d < 1 ∧ a < 2+d ∧ b < 4-d := by
  have h : max 0 (a-2) < min 1 (4-b) := by
    rw [max_lt_iff]
    constructor <;> rw [lt_min_iff] <;> constructor <;> linarith
  refine ⟨(max 0 (a-2) + min 1 (4-b))/2, ?_⟩
  have h₁ := le_max_left (0:ℝ) (a-2)
  have h₂ := le_max_right (0:ℝ) (a-2)
  have h₃ := min_le_left (1:ℝ) (4-b)
  have h₄ := min_le_right (1:ℝ) (4-b)
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem commonPower (a : ℝ) (ha : a < 8/3) :
    a < 3 ∧ a < 4 ∧ 2*a+a < 8 := by constructor; linarith; constructor <;> linarith

theorem secondPower (a : ℝ) (ha : a < 3) :
    a < 4 ∧ a+a < 6 := by constructor <;> linarith

theorem oneSmall (d x : ℝ) (h : x ≤ d) : 2-x ≥ 2-d := by linarith
theorem oneBig (d x : ℝ) (h : 1-d ≤ x) : 1+x ≥ 2-d := by linarith
theorem middle (x : ℝ) : 1+x+(2-x)=3 := by ring
theorem mixed (x y : ℝ) (h : 0 ≤ y) : 1+x+1 ≤ 2+x+y := by linarith
theorem spread (q d : ℝ) (hq : 0 < q) (h : q < 1) (hd : d < 1) :
    0 < 2*(1-d)*q*(1-q) := by
  exact mul_pos (mul_pos (mul_pos (by norm_num) (by linarith)) hq) (by linarith)

theorem rigidity (q : ℝ) (h : 2*q*(1-q) ≤ 0) (hl : 0 ≤ q) (hu : q ≤ 1) :
    q=0 ∨ q=1 := by
  rcases eq_or_lt_of_le hl with u|v
  · exact Or.inl u.symm
  rcases eq_or_lt_of_le hu with a|b
  · exact Or.inr a
  nlinarith [mul_pos v (sub_pos.mpr b)]


theorem variableStep (ν d x y a : ℝ) (hν : 0 ≤ ν) (hx : x ≤ a)
    (h : y ≤ ν*x+d) : y ≤ d+ν*a := by nlinarith

theorem sigmaChoice : 1 < (6:ℝ)/5 ∧ 3*(6:ℝ)/5/4 < 1 := by norm_num

theorem convolution (n : ℕ) (a b z : ℕ → ℝ)
    (q : ℝ) (hq : 0 ≤ q)
    (h : ∀ k, a k ≤ q*a (k+1)+b k)
    (hz : z 0 = 0) (hs : ∀ k, z (k+1) = z k + q^k*b k) :
    a 0 ≤ q^n*a n+z n := by
  induction n with
  | zero => simp [hz]
  | succ k ih =>
    have ha := mul_le_mul_of_nonneg_left (h k) (pow_nonneg hq k)
    rw [hs, pow_succ]
    linarith

theorem twoThirds : 2+(2:ℝ)/3 = 4-2*(2/3) := by norm_num
theorem criticalThird : 4-(1:ℝ)=2+1 := by norm_num
theorem belowInterval (a t u : ℝ) (h : a ≤ t-u) (hu : 0 ≤ u) :
    a ≤ t := by linarith

theorem doubleTV (a x y b m k : ℝ) (hx : x ≤ y+2*(1+k)*a)
    (hb : y ≤ b+2*(1+k)*m) : x ≤ b+2*(1+k)*(a+m) := by linarith

theorem countDPI (z y q k ε : ℝ) (hk : 0 ≤ k) (h : z ≤ y+ε)
    (hu : q-ε ≤ y) : z-k*y ≤ y-k*q+(1+k)*ε := by
  nlinarith [mul_le_mul_of_nonneg_left hu hk]

theorem jointProducts (x y r s : ℝ) :
    x*y-r*s=(x-r)*y+r*(y-s) := by ring

theorem simultaneousResidual (a b f g u v : ℝ) (h : a+b ≥ 1-f)
    (hx : a ≤ u+g) (hy : b ≤ v+g) : u+v ≥ 1-f-2*g := by linarith

theorem clippingCosts (k t x : ℝ) (hk : k ≤ t) (hx : 0 ≤ x) :
    (1+k)*x ≤ (1+t)*x := by nlinarith

theorem exponentialTail (u v d c : ℝ) (h : u ≤ c*d) (g : v ≤ (1-c)*d) :
    u+v ≤ d := by linarith

#print axioms frameExpansion
#print axioms frameLeak
#print axioms frameGram
#print axioms lowRemainder
#print axioms tailChoice
#print axioms lowHigh
#print axioms iterBound
#print axioms contractionGeometric
#print axioms squaredEnd
#print axioms capPoint
#print axioms exchangeTwo
#print axioms armGood
#print axioms armLost
#print axioms arcPair
#print axioms listSize
#print axioms refusalExponent
#print axioms simultaneous
#print axioms exponentOne
#print axioms exponentTwo
#print axioms singleEntry
#print axioms firstLine
#print axioms secondLine
#print axioms gapFirst
#print axioms gapSecond
#print axioms commonPower
#print axioms secondPower
#print axioms oneSmall
#print axioms oneBig
#print axioms middle
#print axioms mixed
#print axioms spread
#print axioms rigidity
#print axioms variableStep
#print axioms sigmaChoice
#print axioms convolution
#print axioms twoThirds
#print axioms criticalThird
#print axioms belowInterval
#print axioms doubleTV
#print axioms countDPI
#print axioms jointProducts
#print axioms simultaneousResidual
#print axioms clippingCosts
#print axioms exponentialTail

end Split182
