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
namespace Tube288
open Finset
variable {ι : Type} {a b c d e f g h l m n p q r s t u v w x y z : ℝ}

/- The row calculation, zero-boundary covariance and conjugation. -/
theorem twoPointEnergy (h : x ≥ (1 + 1) / 12) : x / 2 ≥ 1/12 := by linarith

theorem conjugationDefect (hx : x ≤ 1) (hy : y = 2-2*x) :
    0 ≤ y ∧ y/2 = 1-x := by constructor <;> linarith

theorem orderedSplit (h : a ≤ 1) (hh : b ≤ 1) (hd : d = 1 - a*b) :
    d ≤ (1-a)+(1-b) := by nlinarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hh)]

theorem triangleSquared (h : x ≤ y + z) (ha : 0 ≤ x) :
    x^2 ≤ 2*y^2+2*z^2 := by nlinarith [sq_nonneg (y-z)]

theorem conditionalSquare (h : x ≥ 0) (h' : x ≤ 2) :
    x^2 ≤ 2*x := by nlinarith

theorem centreLoss (ha : 0 < a) (he : a*b ≤ x)
    (hx : x ≤ y + z) : b ≤ (y+z)/a := by
  apply (le_div_iff₀ ha).mpr
  linarith

theorem meanFactor (he : |x-p*y| ≤ p*z) :
    x^2 ≤ p^2 * (y+z)^2 + p^2 * (y-z)^2 := by
  obtain ⟨hl, hu⟩ := abs_le.mp he
  have hn : (x-p*y)^2 ≤ (p*z)^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hl)]
  nlinarith [sq_nonneg (x-2*p*y)]

theorem positiveDrop (ha : 0 ≤ a) :
    (1-a)^2 ≤ (1-a)*(1-a^2) := by
  nlinarith [mul_nonneg ha (sq_nonneg (1-a))]

theorem lossSum (h : x ≤ 1) (h' : 0 ≤ x) :
    (1-x)^2 ≤ 1-x^2 := by nlinarith

theorem massTransport (h : |x-a*b| ≤ y) (h' : a*b ≤ z) :
    x ≤ z+y := by linarith [(abs_le.mp h).2]

/- Weighted triangular discrimination, including error with no sign. -/
theorem triDom (hp : 0 ≤ p) (hq : 0 < q) :
    (p-q)^2 / (p+q) ≤ p+q := by
  apply (div_le_iff₀ (by linarith : 0 < p+q)).mpr
  nlinarith

theorem triTail (hq : 0 < q) (h : 2*q ≤ p) :
    p ≤ 6*((p-q)^2 / (p+q)) := by
  rw [← mul_div_assoc]
  apply (le_div_iff₀ (by linarith : 0 < p+q)).mpr
  nlinarith [mul_nonneg (show 0 ≤ p-2*q by linarith)
    (show 0 ≤ 5*p-3*q by linarith)]

theorem squareDistance (hp : 0 ≤ p) (hq : 0 < q) :
    (p-q)^2 / (p+q) ≤ p^2/q-2*p+q := by
  have hr : p^2/q-2*p+q = (p-q)^2/q := by field_simp; ring
  rw [hr]
  exact div_le_div_of_nonneg_left (sq_nonneg _) hq (by linarith)

theorem triDiff (hp : 0 ≤ p) (hr : 0 ≤ r) (hq : 0 < q) :
    (p-q)^2/(p+q) - (r-q)^2/(r+q) =
       (p-r)*(1-4*q^2/((p+q)*(r+q))) := by
  have ha : 0 < p+q := by linarith
  have hb : 0 < r+q := by linarith
  field_simp
  ring

theorem triSlope (hp : 0 ≤ p) (hr : 0 ≤ r) (hq : 0 < q) :
    |1-4*q^2/((p+q)*(r+q))| ≤ 3 := by
  have hn : 0 < (p+q)*(r+q) := by positivity
  have he : 4*q^2/((p+q)*(r+q)) ≤ 4 := by
    apply (div_le_iff₀ hn).mpr
    nlinarith
  have hl : 0 ≤ 4*q^2/((p+q)*(r+q)) := by positivity
  apply abs_le.mpr
  constructor <;> linarith

theorem mixCost (h : x ≤ y + 4*a*b + 12*c*d)
    (hh : z ≤ c*d + 3*x) :
    z ≤ 37*c*d + 3*y + 12*a*b := by linarith

theorem jointTri (hs : 0 < s) (ht : 0 < t) :
    (x+y)^2/(s+t) ≤ x^2/s + y^2/t := by
  have hpos : 0 < s+t := by positivity
  field_simp
  nlinarith [sq_nonneg (t*x-s*y)]

theorem timeSwitch (h : -a ≤ x) (ht : x ≤ b+a) (hb : 0 ≤ b) :
    |x| ≤ b+a := abs_le.mpr ⟨by linarith, ht⟩


/- N5 and B1--4. The variable q is the dilation bound of the cubic term. -/
theorem frameTwo (ha : a+b=1) :
    (a*x+b*y)^2 + a*b*(x-y)^2 = a*x^2+b*y^2 := by
  linear_combination (a*x^2+b*y^2)*ha

theorem frameMany (S : Finset ι) (p v : ι → ℝ) (hs : ∑ i ∈ S, p i = 1) :
    (∑ i ∈ S, p i * v i)^2 +
    (∑ i ∈ S, ∑ j ∈ S, p i * p j * (v i-v j)^2) / 2 =
    ∑ i ∈ S, p i * v i ^ 2 := by
  have hh : ∀ i, ∑ j ∈ S, p i * p j * (v i - v j)^2 =
      (p i * v i ^ 2) * 1 + p i * (∑ j ∈ S, p j * v j ^2) -
      (2 * (p i*v i)) * (∑ j ∈ S, p j * v j) := by
    intro i
    conv_rhs => lhs; lhs; rhs; rw [← hs]
    simp only [Finset.mul_sum, ← Finset.sum_sub_distrib,
        ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intros
    ring
  simp_rw [hh]
  rw [Finset.sum_sub_distrib, Finset.sum_add_distrib]
  simp only [mul_one, ← Finset.sum_mul, hs, one_mul, ← Finset.mul_sum]
  ring

theorem weightFloor (h : 1 ≤ 16*x^2) (hx : 0 ≤ x) :
    1 / 4 ≤ x := by nlinarith

theorem spine (h : 1 - x^2 ≤ (8*a+r)^2/2)
    (hs : a ≤ 1/32) (hr : r ≤ 1/8) (hl : 0 ≤ 8*a+r) (hx : 0 ≤ x) :
    1/2 < x := by
  have hu : 8*a+r ≤ 3/8 := by linarith
  nlinarith

theorem rootReciprocal (h : 1-x^2 ≤ y) (hl : 1/2 ≤ x) (hu : x ≤ 1) :
    1/x ≤ 1+2*y := by
  apply (div_le_iff₀ (by linarith : 0 < x)).mpr
  have : 1-x ≤ y := by nlinarith
  nlinarith

theorem psiUpper (ha : 0 ≤ a) (hb : a ≤ 2) (hc : 0 ≤ c) :
    a+c*a^3 ≤ (1+4*c)*a := by
  have h : a^3 ≤ 4*a := by nlinarith [mul_nonneg ha (show 0 ≤ 4-a^2 by nlinarith)]
  nlinarith

theorem psiSharp (ha : 0 ≤ a) (hc : 0 ≤ c) (hd : 0 < d)
    (h : a+c*a^3 ≤ q*a) (h2 : 2*q^3 ≤ d^2) :
    (a+c*a^3)/d + 2*c*((a+c*a^3)/d)^3 ≤ (a+2*c*a^3)/d := by
  have ht := pow_le_pow_left₀ (by positivity) h 3
  rw [mul_pow] at ht
  have hh : 2*(a+c*a^3)^3 ≤ d^2*a^3 := by
    nlinarith only [ht, mul_le_mul_of_nonneg_right h2 (show 0 ≤ a^3 by positivity)]
  have hw := mul_le_mul_of_nonneg_left hh hc
  field_simp
  nlinarith only [hw]

theorem psiLip (ha : 0 ≤ a) (hb : a ≤ 2) (h : 0 ≤ b) (hu : b ≤ 2)
    (hc : 0 ≤ c) :
    |(a+2*c*a^3)-(b+2*c*b^3)| ≤ (1+24*c)*|a-b| := by
  have hf : (a+2*c*a^3)-(b+2*c*b^3) = (1+2*c*(a^2+a*b+b^2))*(a-b) := by ring
  rw [hf, abs_mul, abs_of_nonneg (by positivity : 0 ≤ 1+2*c*(a^2+a*b+b^2))]
  apply mul_le_mul_of_nonneg_right _ (abs_nonneg _)
  nlinarith only [mul_le_mul_of_nonneg_left (show a^2+a*b+b^2 ≤ 12 by nlinarith) hc]

theorem normalizationPrice :
    2*(1-r)*(u*v) ≤ u^2+v^2 - 2*r*u*v := by
  nlinarith [sq_nonneg (u-v)]

theorem projectiveLoss (h : a ≤ 4*(d^2+4*d^2*(1/2))) : a ≤ 12*d^2 := by linarith

theorem chartBound (h : a ≤ 1) (h' : 0 ≤ a) : 0 ≤ 1-a^2 := by nlinarith

theorem inverseSquare (h : 0 < s) :
    3*(1/s)^2 + 9/s^2 = 12/s^2 := by field_simp; ring

theorem relativeScale (h : 0 < s) :
    (s^2*a^2+(s^2)^2*a+b^2)/s^2 = a^2 + s^2*a + b^2/s^2 := by
  field_simp

theorem lostPeriod (M : ℕ) (F : Fin M → ℝ)
    (h : 2 ≤ ∑ i, F i) :
    (4:ℝ) ≤ (M:ℝ) * ∑ i, (F i)^2 := by
  have hs := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset (Fin M))
                 (fun _ => (1:ℝ)) F
  simp at hs
  nlinarith


/- Query, tilted cycle and short-tube window scalars. -/
theorem coreCost (T : Finset ι) (f d : ι → ℝ) (hf : ∀ i ∈ T, 0 ≤ f i)
    (hd : ∀ i ∈ T, d i ≤ a) :
    ∑ i ∈ T, f i * d i ≤ a * ∑ i ∈ T, f i := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum (fun i hi => by rw [mul_comm a]; exact mul_le_mul_of_nonneg_left (hd i hi) (hf i hi))

theorem errorCharge (hd : (1-p)*x ≤ y+d) (hp : p ≤ q) (hx : 0 ≤ x) :
    (1-q)*x-d ≤ y := by nlinarith

theorem successCharge (hd : p*(x-c) ≤ y+d) (hc : 0 ≤ x-c) (hp : q ≤ p) :
    q*(x-c)-d ≤ y := by nlinarith

theorem connectivityCharge (a c r r' : ℕ) (h : c + r' ≤ a + r) (h' : r ≤ r') :
    c + a ≤ 2 * a := by omega

theorem cherryBound (hp : 1/2 ≤ p) (ht : |p-1| ≤ q) :
    (p-1)^2 ≤ 2*p*q^2 := by
  have hu : |p-1|^2 ≤ q^2 := by gcongr
  rw [sq_abs] at hu
  nlinarith only [hu, mul_nonneg (sub_nonneg.mpr hp) (sq_nonneg q)]

theorem squareRemainder (a b : ℝ) : (a^6-b^8)^2 = a^12-2*a^6*b^8+b^16 := by ring

theorem cyclePrice :
    2*4*(3*g/2) = 12*g ∧ 2*(3*g/2) = 3*g := by constructor <;> ring

theorem angularCoefficient (b c : ℝ) :
    b^2+c^2-2*b*c = (b-c)^2 := by ring

theorem exPrice (h : 0 ≤ p) (hp : p ≤ 1/2) (hc : p ≤ q) :
    p^2/(1-p) ≤ 2*q^2 := by
  have hp' : 0 < 1-p := by linarith
  rw [div_le_iff₀ hp']
  have hs : p^2 ≤ q^2 := by gcongr
  nlinarith only [hs, mul_nonneg (sub_nonneg.mpr hp) (sq_nonneg q)]

theorem firstAxis (hx : 2 ≤ x)
    (hl : -d ≤ l) (hu : u ≤ d) (ha : (x-1)*l-(x-2)*u ≤ a) :
    -(2*x-3)*d ≤ a := by
  nlinarith [mul_nonneg (show 0 ≤ x-1 by linarith) (show 0 ≤ l+d by linarith),
             mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hu)]

theorem secondAxis (hx : 2 ≤ x) (hy : 2 ≤ y) (hd : 0 ≤ d)
    (hl : -(2*x-3)*d ≤ l) (hu : u ≤ (x+1)*d) (ha : (y-1)*l-(y-2)*u ≤ a) :
    -3*x*y*d ≤ a := by
  have h1 := mul_nonneg (show 0 ≤ y-1 by linarith) (sub_nonneg.mpr hl)
  have h2 := mul_nonneg (sub_nonneg.mpr hy) (sub_nonneg.mpr hu)
  have h3 := mul_nonneg (show 0 ≤ 4*x+2*y-1 by linarith) hd
  linarith

theorem flipAbsolute (x : ℝ) : |x-1| = 1-x+2*max (x-1) 0 := by
  rcases le_total (x-1) 0 with h|h
  · rw [abs_of_nonpos h, max_eq_right h]; ring
  · rw [abs_of_nonneg h, max_eq_left h]; ring

theorem weakNormalizer : (4*a)^2*(1/4) = 4*a^2 := by ring

theorem logLikelihoodCost (hX : |x-y| ≤ a) (hV : |v-y| ≤ b)
    (hc : |c-(x-v/2)| ≤ r) : |c-y/2| ≤ a+b/2+r := by
  rw [abs_le] at *
  constructor <;> linarith

theorem tiltedEnergy :
    2*(b*c)^2 ≤ b^4+c^4 := by nlinarith [sq_nonneg (b^2-c^2)]

theorem shortPlateau (h : 1 < a) (hx : 0 ≤ x) : x ≤ a*x := by nlinarith

theorem normalTest (hR : 0 ≤ r) (hc : z ≤ r/4) (ha : r/2 ≤ a) :
    r^2/16 ≤ (z-a)^2 := by
  have : r/4 ≤ a-z := by linarith
  nlinarith [mul_nonneg (show 0 ≤ a-z-r/4 by linarith) (show 0 ≤ a-z+r/4 by linarith)]

#print axioms twoPointEnergy
#print axioms conjugationDefect
#print axioms orderedSplit
#print axioms triangleSquared
#print axioms conditionalSquare
#print axioms centreLoss
#print axioms meanFactor
#print axioms positiveDrop
#print axioms lossSum
#print axioms massTransport
#print axioms triDom
#print axioms triTail
#print axioms squareDistance
#print axioms triDiff
#print axioms triSlope
#print axioms mixCost
#print axioms jointTri
#print axioms timeSwitch
#print axioms frameTwo
#print axioms frameMany
#print axioms weightFloor
#print axioms spine
#print axioms rootReciprocal
#print axioms psiUpper
#print axioms psiSharp
#print axioms psiLip
#print axioms normalizationPrice
#print axioms projectiveLoss
#print axioms chartBound
#print axioms inverseSquare
#print axioms relativeScale
#print axioms lostPeriod
#print axioms coreCost
#print axioms errorCharge
#print axioms successCharge
#print axioms connectivityCharge
#print axioms cherryBound
#print axioms squareRemainder
#print axioms cyclePrice
#print axioms angularCoefficient
#print axioms exPrice
#print axioms firstAxis
#print axioms secondAxis
#print axioms flipAbsolute
#print axioms weakNormalizer
#print axioms logLikelihoodCost
#print axioms tiltedEnergy
#print axioms shortPlateau
#print axioms normalTest

end Tube288
