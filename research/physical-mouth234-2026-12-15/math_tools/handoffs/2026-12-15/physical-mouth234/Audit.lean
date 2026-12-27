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
namespace Mouth234

/- No model of the Wilson integrals in this file. -/

open Finset
variable {ι κ : Type*}




theorem splitWitness (J L R U q : ℝ) (h : J ≤ U+L+R) (a : L ≤ q) (b : R ≤ q) :
    J-2*q ≤ U := by linarith

theorem shortBudget (J L R G B c : ℝ) (t : 2*B < c)
    (a : J ≤ G+L+R) (b : c ≤ J) (v : L ≤ B) (w : R ≤ B) :
    1 ≤ G/(c-2*B) := by
  rw [le_div_iff₀ (by linarith : 0 < c-2*B)]
  linarith

theorem mirrorVariance (x y p : ℝ) :
    p*x^2+(1-p)*y^2-(p*x+(1-p)*y)^2 = p*(1-p)*(x-y)^2 := by ring

theorem directBridge (Q G T M R e : ℝ) (h : G^2 ≤ M)
    (k : T^2 ≤ R) (b : 0 ≤ M)
    (u : Q ≤ e + G*T) : Q ≤ e + Real.sqrt (M*R) := by
  have H : (G*T)^2 ≤ M*R := by
    rw [mul_pow]
    exact mul_le_mul h k (sq_nonneg _) b
  have Z := Real.sqrt_le_sqrt H
  rw [Real.sqrt_sq_eq_abs] at Z
  exact u.trans (add_le_add le_rfl ((le_abs_self _).trans Z))

theorem returnBridge (h l r α X Y : ℝ)
    (a : 0 < h) (b : 0 ≤ l) (c : 0 ≤ r)
    (z : X ≤ h*l^2) (w : Y ≤ h*r^2)
    (f : α^2 ≤ X*Y) (g : 0 ≤ Y) :
    α ≤ h*l*r := by
  have k : α^2 ≤ (h*l*r)^2 := by
    calc
      _ ≤ X*Y := f
      _ ≤ (h*l^2)*(h*r^2) :=
        mul_le_mul z w g (by positivity)
      _ = _ := by ring
  nlinarith [mul_nonneg (mul_nonneg a.le b) c]

theorem splitCut (a b c e f : ℝ) (v : a ≤ b+c) (p : b ≤ e) (q : c ≤ f) :
    a ≤ e+f := by linarith

theorem commonNoiseAdjoint (JJ JD DD : ℝ) :
    -(DD + 2*JD + JJ) + (JD + JJ + JD) = -DD := by ring

theorem scalarFokkerPlanck (adj inc f y : ℝ)
    (h : adj = -inc) (k : y = 2*f) : adj + 2*f-y = -inc := by linarith

theorem currentBalance (S : Finset ι) (f g : ι → ℝ)
    (h : ∀ i ∈ S, g i = 2*f i) :
    (∑ i ∈ S, g i) = 2*(∑ i ∈ S, f i) := by
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl h

theorem mouthSquare (α h g : ℝ) (v : α ≠ 1) :
    2*α*h*g - α*(1-α)*g^2 - α/(1-α)*h^2 =
      -(α/(1-α))*(h-(1-α)*g)^2 := by
  have n : 1-α ≠ 0 := sub_ne_zero.mpr (Ne.symm v)
  field_simp
  ring

theorem oneSided (α h g : ℝ) (a : 0 < α) (b : α < 1) :
    2*α*h*g - α*(1-α)*g^2 ≤ α/(1-α)*h^2 := by
  have z := mouthSquare α h g (ne_of_lt b)
  have k : 0 < α/(1-α) := div_pos a (by linarith)
  linarith [mul_nonneg k.le (sq_nonneg (h-(1-α)*g))]

theorem costExponents (L W lam : ℝ) (p : 0 < lam) :
    (lam*L-lam*(1+lam)*W)/(1+lam) = lam/(1+lam)*L-lam*W := by
  have a : 1+lam ≠ 0 := by positivity
  field_simp

theorem momentBudget (n a b ε lam : ℝ)
    (q : 0 ≤ lam) (w : n*a ≤ ε) (z : n*b ≤ ε) :
    n*(lam*a+lam^2*b)/(1+lam) ≤ lam*ε := by
  rw [div_le_iff₀ (by positivity : 0 < 1+lam)]
  linarith [mul_le_mul_of_nonneg_left w q, mul_le_mul_of_nonneg_left z (sq_nonneg lam)]

theorem tangent (h w lam : ℝ) (p : 0 < 1+lam) :
    lam/(1+lam)*h^2-lam*w^2 =
      (h-w)^2 - (h-(1+lam)*w)^2/(1+lam) := by
  field_simp
  ring

theorem bestTail (a b : ℝ) (p : 0 < b) (q : b < a) :
    (a/b-1)/(1+(a/b-1))*a^2-(a/b-1)*b^2 = (a-b)^2 := by
  have v : 0 < a := p.trans q
  have k : 1+(a/b-1) = a/b := by ring
  rw [k]
  field_simp

theorem tailSlope (δ lam : ℝ) (p : 0 < lam) (q : lam*(1-δ)<δ) :
    lam*(1-δ)<lam/(1+lam) := by
  rw [lt_div_iff₀ (by positivity : 0 < 1+lam)]
  nlinarith [mul_lt_mul_of_pos_left q p]

theorem markTail (x y d e : ℝ) (hx : x ≤ y+d) (hy : y ≤ e) :
    x ≤ e+d := by linarith

theorem posteriorDrift (a b : ℝ) :
    -a^2 + b^2 + 2*a*(a-b) = (a-b)^2 := by ring

theorem leftSame (x y z : ℝ) : (x-y)+(y-z)=x-z := by ring

theorem normalizerCancellation (f u m : ℝ) (w : 0 < u) :
    (u*f-u*m)/u = f-m := by
  field_simp

theorem dualPerspective (h v a : ℝ) (ha : 0 < a) :
    v^2/a - (2*h*v-a*h^2) = (v-a*h)^2/a := by
  field_simp
  ring

theorem dualMax (h v a : ℝ) (ha : 0 < a) :
    2*h*v-a*h^2 ≤ v^2/a := by
  rw [← sub_nonneg, dualPerspective h v a ha]
  exact div_nonneg (sq_nonneg _) ha.le

theorem hmixture (s t h k : ℝ) :
    2*h*(s+t)-k*h^2=(2*h*s-k*h^2)+2*h*t := by ring

theorem perspectiveJensen (x y u v p : ℝ)
    (hu : 0 < u) (hv : 0 < v) (h : 0 ≤ p) (hh : p ≤ 1) :
    (p*x+(1-p)*y)^2/(p*u+(1-p)*v) ≤ p*(x^2/u)+(1-p)*(y^2/v) := by
  have hn : 0 ≤ 1-p := sub_nonneg.mpr hh
  have hr : 0 < p*u+(1-p)*v := by
    by_cases z : p=0
    · simpa [z] using hv
    · exact add_pos_of_pos_of_nonneg (mul_pos (lt_of_le_of_ne h (Ne.symm z)) hu)
        (mul_nonneg hn hv.le)
  rw [div_le_iff₀ hr]
  field_simp
  nlinarith [mul_nonneg (mul_nonneg h hn) (sq_nonneg (x*v-y*u))]

theorem correctedMean (a p f C d : ℝ) (h : C = p*(f-d)) :
    p*(f-a)-C=p*(d-a) := by rw [h]; ring

theorem squareDrift (q t p ζ : ℝ) (h : t=ζ*q*p) :
    t-ζ*q*p = 0 := by linarith

theorem pointwiseSchur (u v x : ℝ) (a : 0 < u) (w : v*u ≥ x^2) :
    x^2/u ≤ v := (div_le_iff₀ a).mpr w

theorem barrierLoss (a b L : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1)
    (v : -b ≤ L) (q : 0 ≤ b) :
    -b ≤ a*L := by nlinarith [mul_le_mul_of_nonneg_left v ha]

theorem tailCorrection (a b p v : ℝ) (h : a ≤ b+p) (z : b ≤ v) :
    a-p ≤ v := by linarith

theorem taylorDeficit (a b d : ℝ) (q : 0 ≤ a) (r : a ≤ b+d) :
    a^2 ≤ b^2+d*(2*b+d) := by nlinarith

theorem positivePart (w z : ℝ) (a : 0 ≤ w) (b : z ≤ w) :
    max z 0 ≤ w := max_le b a

theorem capCompensation (x q y : ℝ) (a : x ≤ q+y) (b : q ≤ 1) :
    x-y ≤ 1 := by linarith

theorem rareMean (l r s : ℝ) (p : 0 < l) :
    l*(r-s/l) = l*r-s := by
  field_simp

theorem resetDeficit (p q z w : ℝ) (h : z=p*q) :
    p - (1-w)*z = p*(1-q)+w*z := by rw [h]; ring

theorem capExponent (x : ℝ) : (x^2)^3=x^6 := by ring

theorem currentExample :
    (4/10:ℝ)^2/(14/10)+(4/10:ℝ)^2/(6/10)=8/21 ∧
    (1/6:ℝ)<8/21 := by norm_num

theorem conditionalThreshold (u v c t : ℝ)
    (b : u ≤ t*v) (h : 0 ≤ t) (k : v ≤ c) :
    u ≤ t*c := b.trans (mul_le_mul_of_nonneg_left k h)

#print axioms splitWitness
#print axioms shortBudget
#print axioms mirrorVariance
#print axioms directBridge
#print axioms returnBridge
#print axioms splitCut
#print axioms commonNoiseAdjoint
#print axioms scalarFokkerPlanck
#print axioms currentBalance
#print axioms mouthSquare
#print axioms oneSided
#print axioms costExponents
#print axioms momentBudget
#print axioms tangent
#print axioms bestTail
#print axioms tailSlope
#print axioms markTail
#print axioms posteriorDrift
#print axioms leftSame
#print axioms normalizerCancellation
#print axioms dualPerspective
#print axioms dualMax
#print axioms hmixture
#print axioms perspectiveJensen
#print axioms correctedMean
#print axioms squareDrift
#print axioms pointwiseSchur
#print axioms barrierLoss
#print axioms tailCorrection
#print axioms taylorDeficit
#print axioms positivePart
#print axioms capCompensation
#print axioms rareMean
#print axioms resetDeficit
#print axioms capExponent
#print axioms currentExample
#print axioms conditionalThreshold

end Mouth234
