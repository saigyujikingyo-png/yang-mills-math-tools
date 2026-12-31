import Mathlib.Order.Interval.Finset.Nat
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
namespace Rates330
open Real

theorem heatTranspose (b s t : ℝ) :
    exp (-b*s*t)=exp (-b*t*s) := by congr 1; ring

theorem excessIdentity (H q t J H' q' : ℝ)
    (a : H+q=H'+q') (b : t=H'-J) : q=t-(H-J)+q' := by linarith

theorem expLong (mu s h : ℝ) :
    exp (h*s)*exp (-mu*s)=exp (-(mu-h)*s) := by
  rw [← exp_add]; congr 1; ring

theorem squareUpper (x y : ℝ) (a : 0 ≤ x) (b : x ≤ y) :
    x^2 ≤ y^2 := by nlinarith

theorem linearExtract (a v t : ℝ) :
    4*(a*t+v*t^2)-(a*(2*t)+v*(2*t)^2)=2*a*t := by ring

theorem squareExtract (a v t : ℝ) :
    (a*(2*t)+v*(2*t)^2)-2*(a*t+v*t^2)=2*v*t^2 := by ring

theorem centerCut (mu M r : ℝ) :
    (M-r)-(2*mu-2*r)=r-(2*mu-M) := by ring

theorem centerInterval (mu M : ℝ) (a : M/2 ≤ mu) (b : mu ≤ M) :
    0 ≤ 2*mu-M ∧ 2*mu-M ≤ mu := by constructor <;> linarith

theorem positivitySquare (a v c s : ℝ) (hs : 0 ≤ s)
    (h : -c*s*v ≤ a) : 0 ≤ s*a+c*s^2*v := by
  nlinarith [mul_le_mul_of_nonneg_left h hs]

theorem softTransport (x y z : ℝ) (h : x ≤ y) (k : y ≤ z) :
    0 ≤ y-x ∧ y-x ≤ z-x := by constructor <;> linarith

theorem markovCut (x m q : ℝ) (hm : 0 < m) (h : x*m ≤ q) :
    x ≤ q/m := (le_div_iff₀ hm).2 h

theorem testSplit (G H Q : ℝ) :
    G-H*Q=(1-H)*G+H*(G-Q) := by ring

theorem alignError (A U v : ℝ) (hu : 2*A+2 < U) (hv : v ≤ U/2) :
    A+1 < U-v := by linarith

theorem supportCut (mu j k : ℝ) (a : 0 ≤ mu) (b : k+1 ≤ j) :
    (k+1)*mu ≤ j*mu := by exact mul_le_mul_of_nonneg_right b a

theorem rateCap (k mu a : ℝ) :
    min a ((k+1)*mu)=k*mu+min (a-k*mu) mu := by
  rw [min_def, min_def]
  split <;> split <;> linarith

theorem threePair (x : ℝ) :
    1+x^3=(1+x)*(1-x+x^2) := by ring

theorem threeLower (x : ℝ) : (3:ℝ)/4 ≤ 1-x+x^2 := by
  nlinarith [sq_nonneg (x-1/2)]

theorem fivePair (x : ℝ) :
    1+x^5=(1+x)*(1-x+x^2-x^3+x^4) := by ring

theorem signMoment (x y : ℝ) (h : 0 < x) (k : x < y) :
    0 < y^2-x^2 := by nlinarith

theorem threeMoment (x y z : ℝ) :
    y^2*z^4-z^2*y^4-x^2*z^4+z^2*x^4+x^2*y^4-y^2*x^4 =
      (y^2-x^2)*(z^2-x^2)*(z^2-y^2) := by ring

theorem shiftLow (a x y : ℝ)
    (a₀ : 0 ≤ a) (hx : x ≤ a/4) (hy : a ≤ y) :
    y-x ≤ 2*(y-(x+a/4)) := by linarith

theorem rootPay (k j : ℕ) (h : 2*k ≤ j+1) (hk : 1 ≤ k) :
    2*(k-1)+1 ≤ j := by omega

theorem sumPay (a b k j : ℕ) (h : 2*a ≤ k+1) (l : 2*b ≤ j) :
    2*(a+b) ≤ k+j+1 := by omega

theorem crossPay (j g r m : ℕ) (h : 2*r ≤ j+1) (a : 1 ≤ g)
    (b : g ≤ r) (l : m ≤ (r-g)+(g-1)) : 2*m ≤ j-1 := by omega

theorem slopeOrder (a b h g k j : ℝ) (lt : k < j)
    (p : a+h*k ≤ b+g*k) (q : b+g*j ≤ a+h*j) :
    g ≤ h := by
  by_contra! r
  nlinarith [mul_pos (sub_pos.mpr r) (sub_pos.mpr lt)]

theorem dropHigher (x y h k : ℝ) (p : x ≤ y)
    (q : 0 ≤ h) (r : 0 ≤ k) : x ≤ y+h*k := by nlinarith

theorem lengthZero (b h k : ℝ) (hb : 0 ≤ b) (hh : 0 ≤ h)
    (hk : 0 < k) (hz : b+h*k=0) : b=0 ∧ h=0 := by
  have e : h=0 := by
    by_contra ne
    have hp : 0 < h := lt_of_le_of_ne hh (Ne.symm ne)
    nlinarith [mul_pos hp hk]
  subst h
  simp_all

theorem oddExtra (a : ℕ) : 2*((2*a+1+1)/2)=2*a+1+1 := by omega

theorem oddSecond (mu M : ℝ) (a : mu < M) (b : M < 2*mu)
    (k : ℝ) (hk : 1 < k) :
    k*mu < (k-1)*mu+M ∧
    (k-1)*mu+M < min (k*M) ((k+1)*mu) := by
  refine ⟨by linarith, lt_min ?_ ?_⟩
  · nlinarith [mul_pos (sub_pos.mpr a) (sub_pos.mpr hk)]
  · linarith

theorem tiltCost (a c r : ℝ) (h : c ≤ a) (b : 0 ≤ r) :
    r*c ≤ r*a := mul_le_mul_of_nonneg_left h b

#print axioms heatTranspose
#print axioms excessIdentity
#print axioms expLong
#print axioms squareUpper
#print axioms linearExtract
#print axioms squareExtract
#print axioms centerCut
#print axioms centerInterval
#print axioms positivitySquare
#print axioms softTransport
#print axioms markovCut
#print axioms testSplit
#print axioms alignError
#print axioms supportCut
#print axioms rateCap
#print axioms threePair
#print axioms threeLower
#print axioms fivePair
#print axioms signMoment
#print axioms threeMoment
#print axioms shiftLow
#print axioms rootPay
#print axioms sumPay
#print axioms crossPay
#print axioms slopeOrder
#print axioms dropHigher
#print axioms lengthZero
#print axioms oddExtra
#print axioms oddSecond
#print axioms tiltCost

end Rates330
