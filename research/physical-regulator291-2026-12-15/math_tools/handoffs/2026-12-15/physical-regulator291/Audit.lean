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
namespace Regulator291
open Finset

variable {ι : Type} {a b c d e f g h j k l m n p q r s t u v w x y z : ℝ}

/- IQ2–11. These are algebra and finite sums only. -/
theorem conditionalRatio
    (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) (hd : d ≠ 0)
    (he : e ≠ 0) (hf : f ≠ 0) (hg : g ≠ 0) (hh : h ≠ 0) :
    ((a * e) * (b * f) / ((c * g) * (d * h))) / (a*b/(c*d)) =
      (e/g)/(h/f) := by field_simp

theorem transcriptCancel (hp : p ≠ 0) (hq : q ≠ 0) (hc : c ≠ 0) (hd : d ≠ 0) :
    (a/p)*(b/q)/((c/p)*(d/q))=a*b/(c*d) := by field_simp

theorem alternating (ha : a ≤ c) (hb : b ≤ c) (hz : 0 ≤ a) (hw : 0 ≤ b) :
    |a-b| ≤ c := by rw [abs_le]; constructor <;> linarith

theorem orderedCosts (ha : a ≤ d) (hb : b ≤ c) (hs : 0 ≤ a) (ht : 0 ≤ b)
    (hc : c ≤ t) (hd : d ≤ t) :
    |d+b-a-c| ≤ t := by rw [abs_le]; constructor <;> linarith

theorem fourTerms
    (ha : |a| ≤ t) (hb : |b| ≤ t) (hc : |c| ≤ t) (hd : |d| ≤ t) :
    |a+b-c-d| ≤ 4*t := by
  rw [abs_le] at *
  constructor <;> linarith

theorem gNonneg (x : ℝ) : 0 ≤ x+Real.exp (-x)-1 := by
  linarith [Real.add_one_le_exp (-x)]

theorem gAbove (h : 2 ≤ x) : x/2 ≤ x+Real.exp (-x)-1 := by
  linarith [Real.exp_pos (-x)]

theorem halfCarry (h : a ≥ t) (k : b < t/2) : t/2 < a-b := by linarith

theorem centeredOsc (hp : 0 ≤ x) (hd : x ≤ 1/2) (hy : 1-x ≤ y) (hz : z ≤ 1+x)
    (hw : 0<z) : Real.log z - Real.log y ≤ 4*x := by
  have h : 0 < y := by linarith
  rw [← Real.log_div hw.ne' h.ne']
  apply le_trans (Real.log_le_sub_one_of_pos (div_pos hw h))
  rw [sub_le_iff_le_add, div_le_iff₀ h]
  nlinarith [mul_nonneg hp (sub_nonneg.mpr hy)]

theorem exponentOpt (hb : b ≠ 0) :
    -(z/(4*b))*z+2*(z/(4*b))^2*b= -(z^2)/(8*b) := by field_simp; ring

theorem meanCollapse (h : e ≤ b) (h' : 0 ≤ a) : e - a ≤ b := by linarith

theorem tvNegative (hx : 0 < x) : -x*Real.log x ≤ 1-x := by
  have h := Real.log_le_sub_one_of_pos (inv_pos.mpr hx)
  rw [Real.log_inv] at h
  have t := mul_le_mul_of_nonneg_left h hx.le
  rw [mul_sub, mul_inv_cancel₀ hx.ne'] at t
  linarith

theorem fourAbs (y : ℝ) : |y| = y + 2 * max 0 (-y) := by
  rcases le_total 0 y with h|h
  · rw [abs_of_nonneg h,max_eq_left (by linarith)]; ring
  · rw [abs_of_nonpos h,max_eq_right (by linarith)]; ring

/- IQ12–23 posterior accounting. -/
theorem flagIdentity : -a+b+c-d+e = -a+(b-f)+(c-g)-d+(e+f+g) := by ring
theorem flagMerge (hu : 0 ≤ u) (hv : 0 ≤ v) (hw : 0 ≤ w)
    (h : a ≤ u + v + w + z) : max 0 a ≤ u + v + w + max 0 z := by
  have hz : z ≤ max 0 z := le_max_right _ _
  exact max_le (by linarith [le_max_left (0:ℝ) z]) (by linarith)

theorem truncatedPrior (hk : q ≤ p)
    (hl : a ≤ l) (he : q*a ≤ p-q) :
    p*a ≤ l*|p-q|+(p-q) := by
  rw [abs_of_nonneg (sub_nonneg.mpr hk)]
  nlinarith [mul_nonneg (sub_nonneg.mpr hk) (sub_nonneg.mpr hl)]

theorem tcSubtraction : x-y-(a-b)=(x-a)-(y-b) := by ring

theorem infoTotal (h : s = a+b-c) (hc : 0 ≤ c) : s ≤ a+b := by linarith

theorem flagSplit (h0 : d ≤ v*w+u*h) (h1 : w ≤ b) (h2 : h ≤ a)
    (hv : 0 ≤ v) (hu : 0 ≤ u) : d ≤ v*b+u*a := by nlinarith

theorem d22 (h : x ≤ d*w + e) (he : e ≤ x/2) (hd : 0 < d) :
    x/(2*d) ≤ w := by rw [div_le_iff₀ (by positivity)]; linarith

theorem pairCharge (h : x ≤ a*p+e) (he : e ≤ x/2) (ha : 0<a) :
    x/(2*a) ≤ p := by rw [div_le_iff₀ (by positivity)]; linarith

theorem parityBit (x y : Bool) : xor (xor x y) y = x := by cases x <;> cases y <;> rfl

/- Exact optimization over an arbitrary finite distribution. -/
theorem slope (ha : 0 ≤ a) (hb : a ≤ b)
    (x t : ℝ) : x*a ≤ t*a+max 0 (x-t)*b := by
  have h := mul_le_mul_of_nonneg_left hb (le_max_left (0:ℝ) (x-t))
  have g := mul_le_mul_of_nonneg_right (le_max_right (0:ℝ) (x-t)) ha
  linarith

theorem slopeSum (s : Finset ι) (a b x : ι → ℝ) (t c : ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, a i ≤ b i)
    (ht : 0 ≤ t) (hc : ∑ i ∈ s, a i ≤ c) :
    ∑ i ∈ s, x i*a i ≤ t*c + ∑ i ∈ s, max 0 (x i-t)*b i := by
  have u := sum_le_sum (s := s)
    (fun i hi => slope (ha i hi) (hb i hi) (x i) t)
  rw [sum_add_distrib, ← mul_sum] at u
  exact u.trans (add_le_add_left (mul_le_mul_of_nonneg_left hc ht) _)

theorem slopeHit (h : t ≤ x) : x*b = t*b + max 0 (x-t)*b := by
  rw [max_eq_right (sub_nonneg.mpr h)]; ring

theorem slopeMiss (h : x ≤ t) : x*0 = t*0 + max 0 (x-t)*b := by
  rw [max_eq_left (sub_nonpos.mpr h)]
  ring

theorem slopeExact (s : Finset ι) (a b x : ι → ℝ) (t : ℝ)
    (ha : ∀ i ∈ s, (a i = b i ∧ t ≤ x i) ∨ (a i = 0 ∧ x i ≤ t)) :
    ∑ i ∈ s, x i*a i = t*(∑ i ∈ s, a i) + ∑ i ∈ s, max 0 (x i-t)*b i := by
  rw [mul_sum, ← sum_add_distrib]
  apply sum_congr rfl
  intro i hi
  rcases ha i hi with h|h
  · rw [h.1]
    exact slopeHit h.2
  · rw [h.1]
    exact slopeMiss h.2


/- Occupation length and inverse-budget formulae. -/
def hit1 (h y : ℝ) := max 0 (y-h)
def hit2 (h y : ℝ) := 2*hit1 h y - hit1 (2*h) y
theorem hit1Mono (h : ℝ) (hxy : x ≤ y) : hit1 h x ≤ hit1 h y :=
  max_le_max le_rfl (by linarith)
theorem hit2Left (hh : 0 ≤ h) (hx : x ≤ h) : hit2 h x = 0 := by
  unfold hit2 hit1
  rw [max_eq_left (by linarith : x-h ≤ 0),max_eq_left (by linarith : x-2*h ≤ 0)]
  ring
theorem hit2Right (hh : 0 ≤ h) (hx : 2*h ≤ x) : hit2 h x = x := by
  unfold hit2 hit1
  rw [max_eq_right (by linarith : 0 ≤ x-h),max_eq_right (by linarith : 0 ≤ x-2*h)]
  ring
theorem hit2Middle (h1 : h ≤ x) (h2 : x ≤ 2*h) : hit2 h x = 2*(x-h) := by
  unfold hit2 hit1
  rw [max_eq_right (by linarith : 0 ≤ x-h),max_eq_left (by linarith : x-2*h ≤ 0)]
  ring
theorem hit2Max (hh : 0 ≤ h) (x : ℝ) :
    hit2 h x = max 0 (min (2*(x-h)) x) := by
  rcases le_total x h with hx|hx
  · rw [hit2Left hh hx,max_eq_left (min_le_of_left_le (by linarith))]
  rcases le_total x (2*h) with hx'|hx'
  · rw [hit2Middle hx hx',min_eq_left (by linarith),max_eq_right (by linarith)]
  · rw [hit2Right hh hx',min_eq_right (by linarith),max_eq_right (by linarith)]
theorem hit2Mono (hh : 0 ≤ h) (hxy : x ≤ y) : hit2 h x ≤ hit2 h y := by
  rw [hit2Max hh,hit2Max hh]
  exact max_le_max le_rfl (min_le_min (by linarith) hxy)

theorem hit2Bound (hh : 0 ≤ h) (hx : 0 ≤ x) : hit2 h x ≤ x := by
  rw [hit2Max hh]
  exact max_le hx (min_le_right _ _)

theorem geometricTail (hu : u ≠ 1) (h : c = u*c + p) :
    c=p/(1-u) := by rw [eq_div_iff (sub_ne_zero.mpr hu.symm)]; nlinarith
theorem geometricMoment (hu : u ≠ 1) (h : c = u*c + p + t) :
    c=(p+t)/(1-u) := by rw [eq_div_iff (sub_ne_zero.mpr hu.symm)]; nlinarith

theorem twoOne (x : ℝ) : 2*x-x^2=1-(1-x)^2 := by ring
theorem halfFraction : 2*(1/(2:ℝ))-(1/2)^2=3/4 := by norm_num

theorem lengthCode (ha : 0 ≤ a) (hs : a ≤ b)
    (hw : 0 ≤ w) : (b-a)*w ≤ b*w ∧ 0 ≤ (b-a)*w :=
  ⟨by nlinarith, mul_nonneg (by linarith) hw⟩

theorem inverseTail (hv : v ≠ 0) (hc : c ≠ 0) :
    v*(c/v)*(1-Real.log (c/v))=c*(1+Real.log (v/c)) := by
  rw [Real.log_div hc hv,Real.log_div hv hc]
  field_simp
  ring

theorem halfSaturate (hv : 0 ≤ v) (hc : v/2 ≤ c) :
    2*min c (v/2)-min c (v/4)=3*v/4 := by
  rw [min_eq_right hc, min_eq_right (by linarith : v/4 ≤ c)]
  ring

/- Failure cuts: no positivity of an error operator assumed. -/
theorem failedSchur (hb : 0 < b) (hc : 0 < c) :
    (x^2/(b*c))*c=x^2/b := by field_simp
theorem schurPair (hb : 0 < b) (hc : 0 < c) :
    2*u*v*(x^2/(b*c)) ≤ (u^2/b^2+v^2/c^2)*x^2 := by
  field_simp
  nlinarith [sq_nonneg (x*c*u-x*b*v)]
theorem reciprocalZero (x : ℝ) : x*0=0 := by ring
theorem splitRoot (hb : 0 ≤ b) (hc : 0 ≤ c) (hs : s^2 ≤ b*c) :
    2*s ≤ b+c := by nlinarith [sq_nonneg (b-c)]
theorem hsBound (hz : 1 ≤ z) (h : x ≤ Real.sqrt z*g) :
    x/z ≤ g/Real.sqrt z := by
  have hp : 0 < z := by linarith
  have hs : 0 < Real.sqrt z := by positivity
  rw [div_le_div_iff₀ hp hs]
  nlinarith [mul_le_mul_of_nonneg_right h hs.le,
             congrArg (fun r : ℝ => r*g) (Real.sq_sqrt hp.le)]
theorem selectEvent (h1 : t ≤ 2*(3*x-y-3*z/2)) (hy : 0 ≤ y) :
    t ≤ 6*max 0 x+3*(-z) := by linarith [le_max_right (0:ℝ) x]
theorem fourPosterior (h1 : |p| ≤ x) (h2 : |q| ≤ x)
    (h3 : |r| ≤ x) (h4 : |s| ≤ x) :
    |p+q-r-s| ≤ 4*x := fourTerms h1 h2 h3 h4
theorem tagCollapse (h1 : a ≤ b+c) (h2 : c ≤ e)
    (h3 : b ≤ d) : a ≤ d+e := by linarith
theorem tvDeficit (h : a ≤ b+c+d) (hq : c ≤ d) : a ≤ b+2*d := by linarith
theorem selectedCost (h1 : m ≤ s+e) (h2 : s ≤ t) (h3 : e ≤ r) :
    m ≤ t+r := by linarith
theorem shortAndLong :
    (x+y)/(n*l)=x/(n*l)+y/(n*l) := by ring

#print axioms conditionalRatio
#print axioms transcriptCancel
#print axioms alternating
#print axioms orderedCosts
#print axioms fourTerms
#print axioms gNonneg
#print axioms gAbove
#print axioms halfCarry
#print axioms centeredOsc
#print axioms exponentOpt
#print axioms meanCollapse
#print axioms tvNegative
#print axioms fourAbs
#print axioms flagIdentity
#print axioms flagMerge
#print axioms truncatedPrior
#print axioms tcSubtraction
#print axioms infoTotal
#print axioms flagSplit
#print axioms d22
#print axioms pairCharge
#print axioms parityBit
#print axioms slope
#print axioms slopeSum
#print axioms slopeHit
#print axioms slopeMiss
#print axioms slopeExact
#print axioms hit1Mono
#print axioms hit2Left
#print axioms hit2Right
#print axioms hit2Middle
#print axioms hit2Max
#print axioms hit2Mono
#print axioms hit2Bound
#print axioms geometricTail
#print axioms geometricMoment
#print axioms twoOne
#print axioms halfFraction
#print axioms lengthCode
#print axioms inverseTail
#print axioms halfSaturate
#print axioms failedSchur
#print axioms schurPair
#print axioms reciprocalZero
#print axioms splitRoot
#print axioms hsBound
#print axioms selectEvent
#print axioms fourPosterior
#print axioms tagCollapse
#print axioms tvDeficit
#print axioms selectedCost
#print axioms shortAndLong

end Regulator291
