import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Finite scalar audits for CR1–52. No physical hypotheses are axioms. -/
noncomputable section
namespace Cross181

-- CR4–11
theorem twoMeans (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by nlinarith [sq_nonneg (a-b)]
theorem shared (a b : ℝ) (ha : a ≤ 1) (hb : b ≤ 1) : a+b ≤ 1+a*b := by
  nlinarith [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb)]
theorem scaled (a b t v : ℝ) (ht : 0 ≤ t)
    (ha : a ≤ t) (hb : b ≤ v) (h : 0 ≤ b) : a*b ≤ t*v :=
  mul_le_mul ha hb h ht
theorem truncSub (a d : ℝ) : a - min a (max 0 d) ≤ max 0 (a-d) := by
  rcases le_total a (max 0 d) with h|h
  · rw [min_eq_left h, sub_self]
    exact le_max_left _ _
  · rw [min_eq_right h]
    exact le_trans (sub_le_sub_left (le_max_right _ _) a) (le_max_right _ _)

-- CR16–18
theorem split (p : ℝ) (hp : 0 ≤ p) (hq : p ≤ 1) :
    p ≤ p^2+2*p*(1-p) := by nlinarith
theorem orderUpper (u p : ℝ) : 2*u*p-p^2 = u^2-(p-u)^2 := by ring
theorem orderSlack (p u : ℝ) : 2*u*p-p^2 ≤ u^2 := by nlinarith [sq_nonneg (p-u)]
theorem rowMaximum (i n p : ℝ) :
    (n-1)*(2*(i-1)*p-(n-1)*p^2) ≤ (i-1)^2 := by
  nlinarith [sq_nonneg ((i-1)-(n-1)*p)]
theorem thirdTail (a b u v x y : ℝ) (ha : 1-u-x ≤ a)
    (hb : v-y ≤ b) (hc : u-v ≤ 1/3) : 2/3-x-y ≤ a+b := by linarith

-- CR20–25
theorem truncateBad (e r : ℝ) (he : 0 ≤ e) (hr : e ≤ r) :
    e^2 ≤ r*e := by nlinarith
theorem doubleLow (p t : ℝ) (h : p^2 ≤ t) :
    (1-p)^2 ≤ 1-2*p+t := by linarith
theorem levelOne (p t : ℝ) : (2*p-p^2)+(1-t) =
    1+p*(1-p)+(p-t) := by ring
theorem levelTwo (p t : ℝ) : p^2+(1-2*p+t) =
    1/2+2*(p-1/2)^2+(t-p^2) := by ring
theorem fourEvents (p t : ℝ) : (2*p-p^2)+(1-t)+p^2+(1-2*p+t) = 2 := by ring

-- CR26–34
theorem fourCycle (a b c d : ℝ) : (a*b+c*d)^2 ≤ (a^2+c^2)*(b^2+d^2) := by
  nlinarith [sq_nonneg (a*d-c*b)]
theorem dualSlack (a b t : ℝ) (ht : 0 < t) (h : a=b*t^2) :
    a/t = b*t := by rw [div_eq_iff ht.ne']; rw [h]; ring
theorem squareRoots (p u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hp : p^2 ≤ u^2) (hq : (1-p)^2 ≤ v^2) : 1 ≤ u+v := by
  have h : p ≤ u := by nlinarith
  have k : 1-p ≤ v := by nlinarith
  linarith
theorem mid (p t : ℝ) (ht : t ≤ p) (h : 0 ≤ p) (k : p ≤ 1) :
    1 ≤ 2*p-p^2+(1-t) := by nlinarith
theorem cycleOneError (p t z : ℝ) (ht : t ≤ p)
    (hp : 0 ≤ p) (hq : p ≤ 1) :
    1-2*z ≤ (2*p-p^2-z)+(1-t-z) := by nlinarith

-- CR35–43
theorem hsWeighted (e m : ℝ) : (1-e)+m*e = 1+(m-1)*e := by ring
theorem extraCost (u v l a b e v1 v2 : ℝ) (h : u+v=l)
    (h1 : 2*u-a ≤ v1) (h2 : 2*v+2*l*e-b ≤ v2) :
    2*l*(1+e)-a-b ≤ v1+v2 := by linarith
theorem weightedCost (u v l a b w t v1 v2 : ℝ) (h : u+v=l)
    (h1 : 2*u-a ≤ v1) (h2 : 2*v+2*w-b ≤ v2) (hw : v ≤ t+w) :
    4*l-2*a-b-2*t ≤ 2*v1+v2 := by linarith
theorem extraSample (q r e f d v : ℝ)
    (h : q ≤ e+v) (k : r ≤ f+v) (hd : d < 2*q+2*r-4*v) :
    2*v < q+r+e+f-d := by linarith
theorem budgetLine (l z v : ℝ) : 2*(2*l-z-2*v)+(2*z-4*v) = 4*l-8*v := by ring

-- CR44-52
theorem binCost (a b c : ℝ) (hab : a ≤ b) (hc : 0 ≤ c) : a*c ≤ b*c :=
  mul_le_mul_of_nonneg_right hab hc
theorem firstHit (k n : ℕ) (hk : k < n) : k ≤ n-1 := by omega
theorem splitAt (a d : ℝ) : (1-a)^2+2*a*d+(1-d)^2 = 1+(1-a-d)^2 := by ring
theorem totalCross (a d b c j k : ℝ) (h1 : (1-a)^2+2*a*d-b ≤ j)
    (h2 : (1-d)^2-c ≤ k) : 1-b-c ≤ j+k := by
  linarith [splitAt a d, sq_nonneg (1-a-d)]
theorem lowPower (x y z b c : ℝ) (hu : x^2 ≤ b+y) (hv : (1-x)^2 ≤ c+z) :
    1/2+2*(x-1/2)^2-y-z ≤ b+c := by linarith
theorem subtractTwice (a b c e : ℝ) (h : a-b ≤ c) (k : b ≤ 2*e) :
    a-2*e ≤ c := by linarith

#print axioms binCost
#print axioms firstHit
#print axioms splitAt
#print axioms totalCross
#print axioms lowPower
#print axioms subtractTwice
#print axioms twoMeans
#print axioms shared
#print axioms scaled
#print axioms truncSub
#print axioms split
#print axioms orderUpper
#print axioms orderSlack
#print axioms rowMaximum
#print axioms thirdTail
#print axioms truncateBad
#print axioms doubleLow
#print axioms levelOne
#print axioms levelTwo
#print axioms fourEvents
#print axioms fourCycle
#print axioms dualSlack
#print axioms squareRoots
#print axioms mid
#print axioms cycleOneError
#print axioms hsWeighted
#print axioms extraCost
#print axioms weightedCost
#print axioms extraSample
#print axioms budgetLine

end Cross181
