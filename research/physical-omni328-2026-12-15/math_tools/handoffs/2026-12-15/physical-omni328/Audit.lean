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
namespace Omni328
open Real

/- Scalar identities. No assertion here about the physical extraction. -/
theorem splitStep (q j h A : ℝ) (hq : 0 < q)
    (hh : 0 < q+(j+1)*h) :
    A/q - A/(q+(j+1)*h) = A*(j+1)*h/(q*(q+(j+1)*h)) := by
  field_simp
  ring

theorem stepLower (u h R : ℝ) (hR : 0 ≤ R) (hu : 2*R ≤ u) (hh : h ≤ u+R) :
    h ≤ 2*u := by linarith

theorem maxReach (q h j Q : ℝ) (hq : 4*q ≤ 3*Q) (hh : 16*j*h ≤ Q)
    (hm : 0 ≤ Q) : q+j*h ≤ Q := by linarith

theorem nearestInteger (z : ℝ) (h : z ≤ 1/4) (k : ℤ) :
    z ≤ |z-(k:ℝ)| := by
  by_cases hk : k ≤ 0
  · have hk' : (k:ℝ) ≤ 0 := by exact_mod_cast hk
    exact le_trans (by linarith : z ≤ z-(k:ℝ)) (le_abs_self _)
  · have h1 : 1 ≤ k := by omega
    have h2 : (1:ℝ) ≤ k := by exact_mod_cast h1
    exact le_trans (by linarith : z ≤ -(z-(k:ℝ))) (neg_le_abs _)

theorem progression (x b : ℝ) (hb : 0 < b)
    (h : b ≤ 4*x) : 1/4 ≤ x/b := by
  rw [le_div_iff₀ hb]; linarith

theorem powerMoment (p c : ℝ) (hc : 0 ≤ c) (hp : p ≤ c) :
    1/8*p ≤ 1/4*c := by linarith

theorem nearCount (c u T e : ℝ) (hc : c ≤ T) (ht : T ≤ 8*u+e) :
    c-e ≤ 8*u := by linarith

theorem localThreshold (v w : ℝ) (h : |v-w| ≤ 1/32) :
    (v ≤ 1/2 → w < 3/4) ∧ (1 < v → 3/4 < w) ∧
    (1/2 < v → 1/4 < w) := by
  have h' := abs_le.mp h
  constructor
  · intro hv; linarith
  constructor <;> intro hv <;> linarith

theorem kernelDegree (m l d n : ℝ) (hl : 0 ≤ l)
    (hm : 8*m ≤ n) (hd : 4*l*d ≤ n) :
    2*(m-1)+l*(d-1) ≤ n/2 := by linarith

theorem widthSquare (R a n : ℝ) (hn : n > 0) (hR : R^2=a/n) :
    (n*R)^2 = n*a := by rw [mul_pow,hR];field_simp

theorem rateProduct (s δ H : ℝ) (h : s^2*δ=H) :
    (s*H)*(s*δ) = H^2 := by linear_combination H*h

theorem reciprocal (s δ H Y : ℝ) (h : s^2*δ=H)
    (hs : 0 < s) :
    (Y/s*H)^2=Y^2*(H*δ) := by
  field_simp
  linear_combination -(Y^2*H)*h

theorem removeVoid (q : ℝ) (hq : 2 ≤ q) : q/2 ≤ q-1 := by linarith

theorem dyadicThreshold (k d z : ℝ) (hk : k ≤ d+z) :
    k-d ≤ z := by linarith

theorem sharpSquare (q m δ : ℝ) :
    q^2 ≤ δ*(2*m+δ) ↔ m^2+q^2 ≤ (m+δ)^2 := by constructor <;> intro h <;> nlinarith

theorem rationalRatio (m q : ℝ) (h : 0 < sqrt (m^2+q^2)+m) :
    sqrt (m^2+q^2)-m=q^2/(sqrt (m^2+q^2)+m) := by
  rw [eq_div_iff h.ne']; nlinarith [sq_sqrt (show 0 ≤ m^2+q^2 by positivity)]

theorem firstMoment (x A B : ℝ) : x*(A+B)-x*A=x*B := by ring

theorem boundCenter (u v a b : ℝ) (h : u+v ≤ a) (h' : u+b ≤ a) :
    2*u+v+b ≤ 2*a := by linarith

theorem residueSum (A B q C D : ℝ) (hq : 0 < q)
    (h : |A-B/q| ≤ D) (h2 : B ≤ C) :
    A ≤ C/q+D := by
  have hv := (abs_le.mp h).2
  linarith [div_le_div_of_nonneg_right h2 hq.le]

theorem zeroStep (n b j : ℝ) : n*b - ((n-1)*b+j) = b-j := by ring

theorem entropyScale (m u : ℝ) (hm : 0 < m) (hu : 0 < u) :
    -(m*u)*log (m*u) = m*(-u*log u) + u*(-m*log m) := by
  rw [log_mul hm.ne' hu.ne']; ring

theorem negativeFix (a b x y : ℝ) (hab : a ≤ x+b) (hb : b ≤ y) :
    a ≤ x+y := by linarith

theorem tailFix (e s n : ℝ) (hs : 0 ≤ s)
    (h : e+s ≤ n) : e ≤ n := by linarith

theorem linearCoeff (r : ℝ) :
    (r^2+1)*(6*r+r^2) - 2*r*(1+3*r^2+r^3/3) - 2*r*(1+r^2)
      = r*(r^3-6*r^2+3*r+6)/3 := by ring

theorem kernelRemainder (r : ℝ) (hr : 0 < r) :
    (4/(2*r)+2*r/r^2) = 4/r := by field_simp; ring

theorem transformReciprocal (m e a b : ℝ) (he : e > 0) :
    m/e*(a*e-b*e) = m*(a-b) := by field_simp

theorem twoMeans (A B m c : ℝ) (ha : 0 ≤ A) (hb : 0 ≤ B)
    (hc : m ≤ c) : (A+B)*m ≤ (A+B)*c :=
  mul_le_mul_of_nonneg_left hc (add_nonneg ha hb)

theorem tangentLoss (r t : ℝ) : (r-t)^2+2*t*(r-t)+t^2=r^2 := by ring

#print axioms splitStep
#print axioms stepLower
#print axioms maxReach
#print axioms nearestInteger
#print axioms progression
#print axioms powerMoment
#print axioms nearCount
#print axioms localThreshold
#print axioms kernelDegree
#print axioms widthSquare
#print axioms rateProduct
#print axioms reciprocal
#print axioms removeVoid
#print axioms dyadicThreshold
#print axioms sharpSquare
#print axioms rationalRatio
#print axioms firstMoment
#print axioms boundCenter
#print axioms residueSum
#print axioms zeroStep
#print axioms entropyScale
#print axioms negativeFix
#print axioms tailFix
#print axioms linearCoeff
#print axioms kernelRemainder
#print axioms transformReciprocal
#print axioms twoMeans
#print axioms tangentLoss

end Omni328
