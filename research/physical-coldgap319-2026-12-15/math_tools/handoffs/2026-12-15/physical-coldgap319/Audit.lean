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
namespace ColdGap319
open Real

/-- The Markov cutoff at heat time 1/s, with s = sqrt θ. -/
theorem cutoffOpt (s D : ℝ) (hs : 0 < s) :
    (1 / s - 1) * (s^2 * D) + s * D - D = -(1-s)^2 * D := by
  field_simp
  ring

theorem cutoffSlack (s t D : ℝ) (ht : 0 < t) (hD : 0 ≤ D) :
    -(1-s)^2 * D ≤ (t-1)*(s^2 * D) + D/t - D := by
  have h : 0 ≤ (t*s - 1)^2 * D / t := by positivity
  have he : (t-1)*(s^2 * D) + D/t - D + (1-s)^2 * D =
      (t*s - 1)^2 * D / t := by field_simp; ring
  linarith

theorem pressureTail (x D B : ℝ) (hx : 0 < x) (hb : x * B ≤ D) :
    B ≤ D/x := by rw [le_div_iff₀ hx, mul_comm]; exact hb

theorem coldScale (D t Y : ℝ) : (t*Y)*D = t*(Y*D) := mul_assoc _ _ _

theorem coldHeat (x t q Y ν : ℝ) :
    x * (q * (t * Y) - t * ν) - q * x * t * Y = -(x * t * ν) := by ring

theorem twoHeatTimes (q x d t : ℝ) :
    t * (q*x-d) - t*q*x = -t*d := by ring

theorem halfGap (a q : ℝ) : a-(q+(a-q)/4)=3*(a-q)/4 := by ring

theorem largeRatioPenalty (a q z : ℝ) (hq : q ≤ a) (hz : 0 ≤ z) (hz' : z ≤ 1/4) :
    3*(a-q)/4 ≤ a-(q+z^2*(a-q)) := by
  have h : z^2 ≤ 1/16 := by nlinarith
  nlinarith [mul_nonneg (show 0 ≤ 1/16-z^2 by linarith) (sub_nonneg.mpr hq)]

theorem gapCollapse (x A q D ε : ℝ) (hD : 0 ≤ D) (h : A - q*x ≤ ε*D) :
    A ≤ q*x + |ε| * D := by
  linarith [mul_le_mul_of_nonneg_right (le_abs_self ε) hD]

theorem secant (m A x : ℝ) (hm : 0 < m) (h : 1+(1-x)/3 ≤ m*A) :
    (1+(1-x)/3)/m ≤ A := by
  rw [div_le_iff₀ hm, mul_comm]
  exact h

theorem secantGap (x A a : ℝ) (h : (1+(1-x)/3)*a ≤ A) :
    4*a*(1-x)/3 ≤ A-a*x := by linarith

theorem unitPressure (u v p : ℝ) : u^4*(v^4*p)=(u*v)^4*p := by ring

theorem centering (m c f : ℝ) : (f - m) - (c - m) = f-c := by ring

theorem disjointTail (a b h c : ℝ)
    (h1 : h-c ≤ b) (h2 : a ≤ h+c) : a-b ≤ 2*c := by linarith

theorem residueInversion (P T M J : ℝ) (hm : 0 < M) (h : |M*P-T| ≤ M*J) :
    |P-T/M| ≤ J := by
  have he : P-T/M = (M*P-T)/M := by field_simp
  rw [he, abs_div, abs_of_pos hm, div_le_iff₀ hm, mul_comm J]; exact h

theorem coldResidue (r N P B S : ℝ) (hr : 0 < r)
    (h : r*P = N+(r-1)*B + S) :
    P = B+(N-B+S)/r := by field_simp; linarith

theorem rootThreshold (D B e : ℝ) (h : B ≤ D+e) :
    B-e ≤ D := by linarith

theorem gaussianRate (t b s : ℝ) (hb : 0 < b) (h : s = t / (2*b)) :
    b*s^2-s*t= -(t^2)/(4*b) := by subst s; field_simp; ring

theorem gaussianTrunc (t b s : ℝ) (hs : 0 ≤ s) (h : 2*b*s ≤ t) :
    b*s^2-s*t ≤ -(s*t)/2 := by nlinarith [mul_le_mul_of_nonneg_left h hs]

theorem meanShift (t a m w : ℝ) :
    t*(a-w)-t*(a-m)=t*(m-w) := by ring

theorem momentsUniform (x C m : ℝ) (hm : 1 ≤ m) (hx : 0 ≤ x) (h : m*x ≤ C) :
    x ≤ C := by nlinarith

theorem nodeError (U Y q δ : ℝ) (hq : 0 < q) (h : |U-Y| ≤ δ*q) :
    |U/q-Y/q| ≤ δ := by rw [←sub_div,abs_div,abs_of_pos hq,div_le_iff₀ hq]; exact h

theorem bandLoss (t a D : ℝ) (h : t ≤ a) (hD : 0 ≤ D) :
    Real.exp (-a * D) ≤ Real.exp (-t * D) := by
  exact Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_right (neg_le_neg h) hD)

theorem doublingHeat (a x : ℝ) :
    a *(2*x)/2=a*x := by ring

theorem fourierAtom (b f r : ℝ) (h : |f-b| ≤ r-b) :
    2*b-r ≤ f := by linarith [(abs_le.mp h).1]

theorem massLower (s f A : ℝ) (h : |s-f| ≤ A) : f-A ≤ s := by
  linarith [(abs_le.mp h).1]

#print axioms cutoffOpt
#print axioms cutoffSlack
#print axioms pressureTail
#print axioms coldScale
#print axioms coldHeat
#print axioms twoHeatTimes
#print axioms halfGap
#print axioms largeRatioPenalty
#print axioms gapCollapse
#print axioms secant
#print axioms secantGap
#print axioms unitPressure
#print axioms centering
#print axioms disjointTail
#print axioms residueInversion
#print axioms coldResidue
#print axioms rootThreshold
#print axioms gaussianRate
#print axioms gaussianTrunc
#print axioms meanShift
#print axioms momentsUniform
#print axioms nodeError
#print axioms bandLoss
#print axioms doublingHeat
#print axioms fourierAtom
#print axioms massLower

end ColdGap319
