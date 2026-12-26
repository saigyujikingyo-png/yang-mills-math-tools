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
namespace Seams211

open Finset

theorem midChain (m l u v a b : ℝ) (e : m-l = u+v) (eu : -a ≤ u)
    (ev : -b ≤ v) : l ≤ m+a+b := by linarith

theorem twoEnds (l r k h t : ℝ) (e : l-r=k-h) (eh : -t ≤ h) :
    l ≤ r+k+t := by linarith

theorem addArm (x y z i v : ℝ) (e : x=y+z-i) (ei : -v ≤ i) :
    x ≤ y+z+v := by linarith

theorem twoTips (j g h l d z t w v : ℝ)
    (e : j=g+h-l) (eg : g ≤ d+2*v) (eh : h=z+t-w)
    (el : -v ≤ l) (ew : -v ≤ w) : j ≤ z+t+d+4*v := by linarith

theorem combineTips (l r x y a b c d k v : ℝ)
    (e : l ≤ r+x+y+2*v) (ex : x ≤ a+b+k+4*v)
    (ey : y ≤ c+d+k+4*v) : l ≤ r+a+b+c+d+2*k+10*v := by linarith

theorem tipFailures (p q r v : ℝ) (ep : p ≤ 2*v) (eq : q ≤ 2*v)
    (er : r ≤ 4*v) : p+q+r ≤ 8*v := by linarith

theorem compareLog (a b c d e f g h : ℝ) :
    (a-e-f)+(b-g-h)-(c-e-h)-(d-g-f)=a+b-c-d := by ring

theorem dropRows (a b c d e f g h : ℝ) :
    (a+e)+(b+f)-(c+g)-(d+h)=(a+b-c-d)+(e+f-g-h) := by ring

theorem twoArcs (l a b c d v : ℝ) (e : a+b=l-c-d)
    (ec : c ≤ v) (ed : d ≤ v) : l ≤ a+b+2*v := by linarith

theorem intervalMarkov (p a m v : ℝ) (ha : 0 < a)
    (hm : p*a ≤ m) (hv : m ≤ a*v) : p ≤ v := by
  exact le_of_mul_le_mul_right (by linarith) ha

theorem arcUnion (l r x y k b d v : ℝ)
    (hl : l ≤ r+4*b+2*k+10*v) (hr : r ≤ x+y+2*v)
    (hx : x ≤ d+v) (hy : y ≤ d+v) :
    l ≤ 2*d+4*b+2*k+14*v := by linarith

theorem bothFailures (q p z u v : ℝ) (hq : q^2 ≤ p)
    (hp : p ≤ u+4*z+8*v+2*v+2*v) : q^2 ≤ u+4*z+12*v := by linarith

theorem sliceJensen {ι : Type} (s : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (one : ∑ i ∈ s, w i = 1)
    (q : ℝ) (eq : ∑ i ∈ s, w i*f i = q) :
    q^2 ≤ ∑ i ∈ s, w i*(f i)^2 := by
  have a : 0 ≤ ∑ i ∈ s, w i*(f i-q)^2 := by
    exact sum_nonneg fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)
  have e : (∑ i ∈ s, w i*(f i-q)^2) = (∑ i ∈ s, w i*(f i)^2) -
      2*q*(∑ i ∈ s, w i*f i) + q^2*(∑ i ∈ s, w i) := by
    simp only [mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    apply sum_congr rfl
    intro i _
    ring
  rw [e, one, eq] at a
  nlinarith

theorem visibleTail (s z p : ℝ) (e : (1-s)^2-4*z ≤ 1-p) :
    p ≤ 2*s-s^2+4*z := by nlinarith

theorem sameCut (s z p t : ℝ) (h : p ≤ 2*s-s^2+4*z)
    (es : s ≤ t) (ez : z ≤ t) (et : t ≤ 1) :
    p ≤ 6*t-t^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr es) (show 0 ≤ 2-t-s by linarith)]

theorem maxRoot (t p : ℝ) (e : p ≤ 6*t-t^2) :
    3 - Real.sqrt (9-p) ≤ t := by
  have q : 0 ≤ 9-p := by nlinarith [sq_nonneg (3-t)]
  nlinarith [Real.sq_sqrt q, Real.sqrt_nonneg (9-p)]

theorem largePipe (x : ℝ) (e : x = 3-Real.sqrt (9-1)) :
    x = 3-2*Real.sqrt 2 := by
  have h : Real.sqrt (9-1)=2*Real.sqrt 2 := by
    nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 9-1 by norm_num),
      Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num),
      Real.sqrt_nonneg (9-1), Real.sqrt_nonneg 2]
  rw [e,h]

theorem tightTip (q p : ℝ) (e : q^2 ≤ 1-p) :
    1-Real.sqrt (1-p) ≤ 1-q := by
  have h : 0 ≤ 1-p := by nlinarith
  nlinarith [Real.sq_sqrt h, Real.sqrt_nonneg (1-p)]

theorem tightArc (z p : ℝ) (e : p ≤ 4*z) : p/4 ≤ z := by linarith

theorem tipRootSharp (p : ℝ) (hp : p ≤ 1) :
    let y := 3-Real.sqrt (9-p)
    6*y-y^2=p := by
  dsimp
  nlinarith [Real.sq_sqrt (show 0 ≤ 9-p by linarith)]

theorem seamConjugation (a b c d u v w x : ℝ) :
    (a*u*w)*(b*v*x)*(c*d)=(c*u*x)*(d*v*w)*(a*b) := by ring

theorem conditionalOdd (a b c d : ℝ) :
    (a^2+b*c)+(d^2+c*b)-(a+d)^2=2*(b*c-a*d) := by ring

theorem oddExample : (8^2+8^2+2*17^2:ℝ)/(8+8)^2=353/128 := by norm_num

theorem rankOneTrace (a b c d : ℝ) (h : a*d=b*c) :
    (a^2+b*c)+(d^2+c*b)=(a+d)^2 := by nlinarith

theorem seamEven (x y z w : ℝ) (hx : x*y=1) (hz : z*w=1) :
    (x*z)*(w*y)=1 := by
  calc
    _ = (x*y)*(z*w) := by ring
    _ = 1 := by rw [hx,hz]; norm_num

theorem twistedTrace {ι : Type} (s : Finset ι) (w f : ι → ℝ)
    (p : ∀ i ∈ s, 0 ≤ w i) (q : ∀ i ∈ s, f i ≤ 1) :
    ∑ i ∈ s, w i*f i ≤ ∑ i ∈ s, w i := by
  exact sum_le_sum fun i hi => mul_le_of_le_one_right (p i hi) (q i hi)

theorem fixedCount (a r b t : ℝ) (ea : 0 ≤ a) (er : a ≤ r)
    (eb : 0 ≤ b) (h : -b ≤ t) (k : t ≤ b) :
    -(2*r*b) ≤ r*(a+t)-a*(r+b) ∧ r*(a+t)-a*(r+b) ≤ 2*r*b := by
  constructor <;> nlinarith [mul_nonneg (show 0 ≤ r by linarith)
    (show 0 ≤ b+t by linarith), mul_nonneg (show 0 ≤ r by linarith)
    (show 0 ≤ b-t by linarith), mul_nonneg (sub_nonneg.mpr er) eb]

theorem pointwiseSqrt (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    Real.sqrt (a*b) ≤ (a+b)/2 := by
  nlinarith [sq_nonneg (a-b), Real.sq_sqrt (mul_nonneg ha hb)]

theorem cutMin (x : ℝ) (hx : 0 ≤ x) :
    min 1 x ≤ Real.sqrt x := by
  rcases le_total x 1 with h | h
  · rw [min_eq_right h]
    nlinarith [Real.sq_sqrt hx, Real.sqrt_nonneg x]
  · rw [min_eq_left h]
    nlinarith [Real.sq_sqrt hx, Real.sqrt_nonneg x]

theorem arcCost (x t : ℝ) (ht : t ≤ 1) (hx : t ≤ x) : t ≤ min 1 x :=
  le_min ht hx

theorem twoMoments (h m q e : ℝ) (p : h ≤ Real.sqrt (m*q)+e)
    (hm : m ≤ 1) (hq : 0 ≤ q) : h ≤ Real.sqrt q + e := by
  exact p.trans (add_le_add_left (Real.sqrt_le_sqrt (mul_le_of_le_one_left hq hm)) e)

theorem boundA (a q z p : ℝ) (ha : 0 ≤ a) (eq : a ≤ q)
    (e : q^2-4*z ≤ 1-p) : a^2-4*z ≤ 1-p := by nlinarith

theorem boundH (h q z p : ℝ) (eq : h^2 ≤ q)
    (e : q^2-4*z ≤ 1-p) : h^4-4*z ≤ 1-p := by
  nlinarith [mul_nonneg (sub_nonneg.mpr eq) (show 0 ≤ q+h^2 by nlinarith)]

theorem shortChain (x y a b c : ℝ) (e : x=y+a-b-c) (v : ℝ)
    (ha : a ≤ v) (hb : -v ≤ b) (hc : -v ≤ c) : x ≤ y+3*v := by linarith

theorem changeTip (z y a b u : ℝ) (e : z-y=a-b)
    (ha : a ≤ u) (hb : -u ≤ b) : z ≤ y+2*u := by linarith

theorem scoreCost (i j c h : ℝ) (e : i=j-c) (a : j ≤ h) (b : 0 ≤ c) :
    i ≤ h := by linarith

theorem heatCost {ι : Type} (s : Finset ι) (b : ℝ) (u f : ι → ℝ)
    (h : ∀ i ∈ s, f i ≤ 18*b*u i) :
    ∑ i ∈ s, f i ≤ 18*b*(∑ i ∈ s, u i) := by
  rw [mul_sum]
  exact sum_le_sum h

theorem distinguish (p q : ℝ) (hp : p > 0) (hq : q > 0) (e : p ≠ q) :
    0 < (p-q)^2/(p*q) := div_pos (sq_pos_of_ne_zero (sub_ne_zero.mpr e)) (by positivity)

#print axioms midChain
#print axioms twoEnds
#print axioms addArm
#print axioms twoTips
#print axioms combineTips
#print axioms tipFailures
#print axioms compareLog
#print axioms dropRows
#print axioms twoArcs
#print axioms intervalMarkov
#print axioms arcUnion
#print axioms bothFailures
#print axioms sliceJensen
#print axioms visibleTail
#print axioms sameCut
#print axioms maxRoot
#print axioms largePipe
#print axioms tightTip
#print axioms tightArc
#print axioms tipRootSharp
#print axioms seamConjugation
#print axioms conditionalOdd
#print axioms oddExample
#print axioms rankOneTrace
#print axioms seamEven
#print axioms twistedTrace
#print axioms fixedCount
#print axioms pointwiseSqrt
#print axioms cutMin
#print axioms arcCost
#print axioms twoMoments
#print axioms boundA
#print axioms boundH
#print axioms shortChain
#print axioms changeTip
#print axioms scoreCost
#print axioms heatCost
#print axioms distinguish

end Seams211
