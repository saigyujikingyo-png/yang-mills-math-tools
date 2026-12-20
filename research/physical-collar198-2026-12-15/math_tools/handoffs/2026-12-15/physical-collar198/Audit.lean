import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Window198

/- Wilson link tests. -/






theorem jointPosterior (xy x y r : ℝ)
    (hx : 0 < x) (hy : 0 < y) (hr : 0 < r) :
    (xy/x)/(y/r) = (xy/y)/(x/r) := by field_simp

theorem bayesThree (a b c d : ℝ) :
    (a-b)+(b-c)+(c-d) = a-d := by ring

theorem addCondition (l k c t u : ℝ) (hl : l ≥ t)
    (hk : k ≥ -u) (hc : c ≥ -u) :
    l + k + c ≥ t-2*u := by linarith

theorem fourSmall (a b c d t u : ℝ) (hu : t > 10*u)
    (ha : a < t/5) (hb : b < t/5) (hc : c < t/5) (hd : d < t/5) :
    a+b+c+d < t-2*u := by linarith

theorem squareJensen (x y p : ℝ) (h : 0 ≤ p) (g : p ≤ 1) :
    (p*x+(1-p)*y)^2 ≤ p*x^2+(1-p)*y^2 := by
  nlinarith only [mul_nonneg (mul_nonneg h (sub_nonneg.mpr g)) (sq_nonneg (x-y))]

theorem fourthJensen (x y p : ℝ) (h : 0 ≤ p) (g : p ≤ 1) :
    (p*x+(1-p)*y)^4 ≤ p*x^4+(1-p)*y^4 := by
  have a := squareJensen x y p h g
  have b := squareJensen (x^2) (y^2) p h g
  have c := mul_self_le_mul_self (sq_nonneg (p*x+(1-p)*y)) a
  nlinarith only [c,b]

theorem twoArms (x y z t s : ℝ) (a : y-x ≥ -s) (b : z-y ≥ -s)
    (h : x ≥ t-4*s) : z ≥ t-6*s := by linarith

theorem occurrences (K e θ : ℝ) (h : K*e^2*(1-θ) ≤ θ) (a : θ ≤ 1/2)
    (k : 0 ≤ K) : K*e^2 ≤ 2*θ := by
  nlinarith only [h, mul_le_mul_of_nonneg_left a (mul_nonneg k (sq_nonneg e))]

theorem incidencePower (a : ℝ) : 1/2+(a/16) = (8+a)/16 := by ring

theorem splitCross (x y t a b : ℝ) (hx : x ≥ a*t) (hy : y ≥ b*t) :
    x+y ≥ (a+b)*t := by linarith

theorem sameMass (p m b e : ℝ) (h : p-m ≤ e) (a : m ≤ b) :
    p ≤ b+e := by linarith

theorem shrink (p m n : ℝ) (h : 1 < n) (l : m ≤ n) :
    p-m/n ≤ (n-m)-(1-p) := by
  have hn : 0 < n := by linarith
  rw [sub_le_iff_le_add]
  field_simp
  nlinarith only [mul_nonneg (sub_nonneg.mpr h.le) (sub_nonneg.mpr l)]

theorem unitOverlap (x a b : ℝ) (h : 0 ≤ x) (h1 : x ≤ 1) (g : x ≤ a*b) :
    x^2 ≤ a*b := by nlinarith

theorem rowProbability (x err n : ℝ) (h : x ≤ err+n) :
    1-x ≥ 1-err-n := by linarith

theorem signedDifference (T ov eps t d : ℝ)
    (h : ov ≤ eps+t) (g : 1+T-2*ov ≤ d) :
    1+T-2*eps-2*t ≤ d := by linarith

theorem TVrank (n h a e x : ℝ) (low : 1-a ≤ x+e)
    (h0 : 0 ≤ 1-a-e) (h1 : x^2 ≤ n*h) :
    (1-a-e)^2 ≤ n*h := by
  have hx : 1-a-e ≤ x := by linarith
  nlinarith only [mul_self_le_mul_self h0 hx,h1]

theorem lengthCut (a k t e d : ℝ) (ha : 0 ≤ a)
    (h : k*t-e ≤ d) : a/2*(k*t-e) ≤ a/2*d :=
  mul_le_mul_of_nonneg_left h (by positivity)

theorem jointWeight (a b g z : ℝ) (h : b ≤ z*a) (eq : a-b ≤ g) :
    (1-z)*a ≤ g := by linarith

theorem mixedTail (t x y z v : ℝ)
    (a : x ≥ -v) (b : y ≥ -v) (c : z ≥ -v) :
    t+x+y+z ≥ t-3*v := by linarith

theorem correctMixture (j p q r s b : ℝ)
    (hp : p>0) (hq : q>0) (hr : r>0) (hs : s>0) (hb : b>0)
    (hj : j ≥ 0) (lr : b*r ≤ p) (ls : b*s ≤ q) :
    j/(p*q) ≤ (j/(r*s))/(b^2) := by
  have g := mul_le_mul lr ls (mul_pos hb hs).le hp.le
  field_simp
  nlinarith only [mul_le_mul_of_nonneg_left g hj]

theorem compareLogs (s i j e u v x y z : ℝ) (hs : s = i+j+e-u)
    (hi : i ≥ x-4*v) (hj : j ≥ -v) (he : e ≥ -v) (hu : u ≤ 3*v)
    (h : s = y+z) : y+z ≥ x-9*v := by linarith

theorem mustRead (x y t u : ℝ) (h : x+y ≥ t-9*u) (hu : 0 < u) :
    t/2-5*u ≤ x ∨ t/2-5*u ≤ y := by
  by_cases a : t/2-5*u ≤ x
  · exact Or.inl a
  · exact Or.inr (by linarith)

theorem fourMarginals (x y u d : ℝ) (h : y ≥ d/2-5*u)
    (h' : x-y ≥ -(4*(3*u/4))) : x ≥ d/2-8*u := by linarith

theorem halfTail (x t u y : ℝ) (h : x ≥ t/2-8*u) (g : y ≥ -u) :
    x+y ≥ t/2-9*u := by linarith

theorem sameLabel (x l r d : ℝ) (hl : l ≤ r/4) (hd : d < r/2)
    (hx : x ≤ r/4+l+d) : x < r := by linarith


theorem halfDegenerate (a b m x y : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hm : 0 < m) (hx : a*x=m) (hy : b*y=m)
    (h : 0 ≤ (a-b)*(x-y)) : a=b := by
  have one : (a*b)*((a-b)*(x-y)) = -m*(a-b)^2 := by
    linear_combination (b*(a-b))*hx - (a*(a-b))*hy
  by_contra ne
  have ht := mul_pos hm (sq_pos_of_ne_zero (sub_ne_zero.mpr ne))
  nlinarith only [ht, one, mul_nonneg (mul_pos ha hb).le h]

theorem badJoint (ell z u v : ℝ) (hu : u < ell/2-z)
    (hv : v < ell/2-z) (hz : 0 ≤ z) : u+v < ell-z := by linarith

theorem gramCauchy (s q : ℝ) (h : ∀ x : ℝ,0 ≤ q-2*x*s+x^2) :
    s^2 ≤ q := by nlinarith only [h s]

theorem unitKernel (s : ℝ) (h : 0 ≤ 2-2*s) : s ≤ 1 := by linarith

theorem densityChange (a b c d : ℝ) (p : 0 < b) (q : 0 < d) :
    a*c/(b*d)=a/b*(c/d) := by field_simp

theorem oneArmDen (x y z ell : ℝ)
    (hx : x ≥ ell/2-z) (hy : y ≥ -z) : x+y ≥ ell/2-2*z := by linarith

theorem costsTogether (x y z ell u : ℝ) (hx : x ≥ ell-4*u)
    (hy : y ≥ x/2-2*u) (hz : z ≥ y-4*u) : z ≥ ell/2-8*u := by linarith

theorem submass (x y a b : ℝ) (hx : x ≤ 1+a) (hy : y ≥ 1-b) :
    x-y ≤ a+b := by linarith

#print axioms jointPosterior
#print axioms bayesThree
#print axioms addCondition
#print axioms fourSmall
#print axioms squareJensen
#print axioms fourthJensen
#print axioms twoArms
#print axioms occurrences
#print axioms incidencePower
#print axioms splitCross
#print axioms sameMass
#print axioms shrink
#print axioms unitOverlap
#print axioms rowProbability
#print axioms signedDifference
#print axioms TVrank
#print axioms lengthCut
#print axioms jointWeight
#print axioms mixedTail
#print axioms correctMixture
#print axioms compareLogs
#print axioms mustRead
#print axioms fourMarginals
#print axioms halfTail
#print axioms sameLabel
#print axioms halfDegenerate
#print axioms badJoint
#print axioms gramCauchy
#print axioms unitKernel
#print axioms densityChange
#print axioms oneArmDen
#print axioms costsTogether
#print axioms submass

end Window198
