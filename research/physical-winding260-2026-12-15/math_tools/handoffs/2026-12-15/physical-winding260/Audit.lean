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
namespace Winding260

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



theorem meetingSigns (hl : l = a+b-c) (hj : j = f+g-c-d)
    (he : e = a+b+d-f-g) : e = l-j := by linarith

theorem meetingRatio (hp : 0 < p) (hq : 0 < q) (hr : 0 < r)
    (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) (hu : 0 < u) :
    (x/p)*(y/q)/(r*(u/z))=(z/(p*r))/(u*q/(x*y)) := by
  field_simp

theorem quarterBound (hg : g < 2-12/n) :
    3 * (4 / n) < 2 - g := by
  rw [show (3:ℝ)*(4/n)=12/n by ring]
  linarith

theorem independentChange (he : e = a*b*c) : e*d = (a*d)*(b*c) := by rw [he]; ring

theorem rowChange (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    (a / b) * (c / d) * (b / c) = a / d := by field_simp

theorem doubleExpansion (h1 : p = a+b+c) (h2 : x = d+e+f) (h3 : y = g+h+i) :
    p-x+y = (a-d+g)+(b-e+h)+c-f+i := by linarith

theorem wallCut (hu : u = a+b+c-d+e)
    (hb : -s ≤ b) (hc : -s ≤ c) (hd : d ≤ n*s) (he : -(n*s) ≤ e) :
    a-u ≤ (2*n+2)*s := by linarith

theorem doubleHaar (hq : q ≤ a+b) (hr : r ≤ c+d)
    (hf : f ≤ q+n*r) (hn : 0 ≤ n) : f ≤ a+b+n*(c+d) := by nlinarith

theorem commonClip (he : e ≤ 1/(1+a)) (ha : 0 ≤ a) (hf : 0 ≤ e)
    (hc : 0 ≤ c) (hd : b+c ≤ a) : b*e+c*e^2 ≤ 1 := by
  have h1 := (le_div_iff₀ (show 0 < (1+a) by linarith)).mp he
  have hu : e ≤ 1 := by nlinarith
  have hv : e^2 ≤ e := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left hv hc, mul_le_mul_of_nonneg_right hd hf]

theorem oneSideBound (ha : 0 ≤ a) (hh : a ≤ h) (hb : 0 ≤ b) (hk : b ≤ k)
    (hc : 0 ≤ c) : a * c * b ≤ h * k * c := by
  rw [mul_right_comm]
  exact mul_le_mul_of_nonneg_right (mul_le_mul hh hk hb (by linarith)) hc

theorem twoSides (he : -d ≤ e) (hf : e ≤ s)
    (hg : -d ≤ g) (hv : g ≤ s) : |e-g| ≤ d+s := by
  rw [abs_le]; constructor <;> linarith

theorem signSafe (h : |a| ≤ r) (hx : 0 ≤ x) : a*x ≤ r*x :=
  mul_le_mul_of_nonneg_right (le_trans (le_abs_self _) h) hx

theorem cutWeight (ha : 0 < a) (hb : 0 < b) :
    (Real.sqrt a * Real.sqrt b)^2 = a*b := by
  rw [mul_pow, Real.sq_sqrt ha.le, Real.sq_sqrt hb.le]

theorem privateRatio (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    (a*b) * (c/(a*b)) = c := by field_simp

theorem fourArc (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    (e/(a*b))*(f/(b*c))*(g/(c*d))*(h/(d*a))*(a*b*c*d)
       = (e/a)*(f/b)*(g/c)*(h/d) := by field_simp

theorem signedEntry (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (Real.sqrt a * t * Real.sqrt b)^2 = a*b*t^2 := by
  rw [mul_pow, mul_pow, Real.sq_sqrt ha, Real.sq_sqrt hb]; ring

theorem closedScore (hp : p = a-b+c) (hf : f = b+d) (hg : g = c+e) :
    p = a - f + g + (d-e) := by linarith

theorem localExcess {ι : Type*} (s : Finset ι) (x y : ι → ℝ)
    (h : ∀ i ∈ s, |x i-y i| ≤ a) :
    |(∑ i ∈ s, x i) - ∑ i ∈ s, y i| ≤ s.card * a := by
  rw [← Finset.sum_sub_distrib]
  calc
    _ ≤ ∑ i ∈ s, |x i-y i| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ _i ∈ s, a := Finset.sum_le_sum h
    _ = _ := by simp

theorem windingWitness {ι : Type*} (s : Finset ι) (x : ι → ℝ)
    (h : a ≤ ∑ i ∈ s, x i) (ha : s.card * b < a) : ∃ i ∈ s, b < x i := by
  by_contra! h1
  have h2 : (∑ i ∈ s, x i) ≤ ∑ _i ∈ s, b := Finset.sum_le_sum h1
  simp at h2
  linarith

theorem weightExcess (ha : 0 ≤ a) (hb : a ≤ 1) : a^2 ≤ a := by nlinarith

theorem highPart (ha : 0 < a) (hb : a ≤ b) : b ≤ (1/a)*b^2 := by
  field_simp
  nlinarith

theorem sampledPrice (hp : 0 < p) (hq : 0 < q)
    (hg : 0 < g) : g*((x/p)*(y/q)/(g/(p*q))) = x*y := by field_simp

theorem lowPart (ha : 0 ≤ a) (hb : a ≤ b) (hc : c ≤ a^2) :
    c ≤ b^2 := by nlinarith

theorem discreteUpper {ι : Type*} (s : Finset ι) (x p : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, a ≤ x i) :
    a * (∑ i ∈ s, p i) ≤ ∑ i ∈ s, p i * x i := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum (fun i hi => by
    rw [mul_comm]; exact mul_le_mul_of_nonneg_left (h _ hi) (hp _ hi))

theorem unitTrace (hf : f = 1) (hs : s = 2) :
    (1 + 2*a*(f-1) + a^2*(s-2*f+1))/(1+a^2)=1 := by
  rw [hf,hs]
  have h : 0 < (1:ℝ)+a^2 := by positivity
  field_simp
  ring

theorem randomProduct :
    ((1+a*(x-1))^2/(1+a^2))-1 = (2*a*(x-1)+a^2*((x-1)^2-1))/(1+a^2) := by
  have h : 0 < (1:ℝ)+a^2 := by positivity
  field_simp
  ring

theorem positiveScore (ha : 0 ≤ a) (hb : a < 1) (hx : 0 ≤ x) :
    0 < 1+a*(x-1) := by nlinarith

theorem productLeak (hd : 4 ≤ d) (ht : t = Real.sqrt d) :
    t / 2 ≤ (d-1)/t := by
  have ht2 : t^2 = d := by rw [ht,Real.sq_sqrt (by linarith)]
  have ht0 : 0 < t := by rw [ht]; exact Real.sqrt_pos.2 (by linarith)
  apply (le_div_iff₀ ht0).mpr
  nlinarith

theorem permutationPolar (ha : 0 ≤ a) (hb : 0 < b) :
    Real.sqrt (a*b) * (1/b) * Real.sqrt (a*b) = a := by
  rw [mul_right_comm, ← sq, Real.sq_sqrt (by positivity)]
  field_simp

theorem twoPowers (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : b ≤ 1) :
    1+a*b^2 ≤ 1+a := by nlinarith [mul_le_mul_of_nonneg_left (show b^2 ≤ (1:ℝ) by nlinarith) ha]

#print axioms meetingSigns
#print axioms meetingRatio
#print axioms quarterBound
#print axioms independentChange
#print axioms rowChange
#print axioms doubleExpansion
#print axioms wallCut
#print axioms doubleHaar
#print axioms commonClip
#print axioms oneSideBound
#print axioms twoSides
#print axioms signSafe
#print axioms cutWeight
#print axioms privateRatio
#print axioms fourArc
#print axioms signedEntry
#print axioms closedScore
#print axioms localExcess
#print axioms windingWitness
#print axioms weightExcess
#print axioms highPart
#print axioms sampledPrice
#print axioms lowPart
#print axioms discreteUpper
#print axioms unitTrace
#print axioms randomProduct
#print axioms positiveScore
#print axioms productLeak
#print axioms permutationPolar
#print axioms twoPowers

end Winding260
