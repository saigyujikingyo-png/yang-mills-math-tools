import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic

/- PKT. Finite compression, probabilities, and scalar inequalities only.
   No axioms about the field, transfer operators, or limiting measures. -/
noncomputable section
namespace Pocket245
open Finset

variable {M : Type*} [Monoid M]

theorem insertBetween (p d x y : M)
    (hd : p*d*p = p) (hx : x*p = x) (hy : p*y = y) :
    x*d*y = x*y := by
  calc
    x*d*y = (x*p)*d*(p*y) := by rw [hx, hy]
    _ = x*(p*d*p)*y := by simp only [mul_assoc]
    _ = x*y := by rw [hd, hx]

theorem compressBoth (p d s : M)
    (hd : p*d*p = p) (hl : p*s = s) (hr : s*p = s)
    (hp : p*p = p) : p*(d*s*d)*p = s := by
  have a := insertBetween p d p s hd hp hl
  have b := insertBetween p d s p hd hr hp
  calc
    p*(d*s*d)*p = (p*d*s)*d*p := by simp only [mul_assoc]
    _ = s := by rw [a, hl, b, hr]

theorem sandwichStep (p u s x y : M)
    (hu : p*u*p = s) (hx : x*p = x) (hy : p*y = y) :
    x*u*y = x*s*y := by
  calc
    x*u*y = (x*p)*u*(p*y) := by rw [hx, hy]
    _ = x*(p*u*p)*y := by simp only [mul_assoc]
    _ = x*s*y := by rw [hu]

theorem pinAverage {n : ℝ} (t : ℝ) (hn : n ≠ 0) :
    (t+(1-t)*n+(n-1)*t)/n = 1 := by
  field_simp
  ring

theorem pinSquare {n : ℝ} (t : ℝ) (hn : n ≠ 0) :
    ((t+(1-t)*n)^2+(n-1)*t^2)/n = 1+(n-1)*(1-t)^2 := by
  field_simp
  ring

theorem momentPSD (s t : ℝ) (a b : ℝ)
    (hs : 0 ≤ s) (ht : 0 ≤ t) : 0 ≤ s*a^2+t*b^2 := by
  positivity

theorem traceWeights (s t : ℝ) (hs : 0 < s) (ht : 0 < t) :
    0 < s^2 + t^2 := by positivity

theorem halfMatch {n : ℝ} (hn : 1 < n) :
    0 ≤ (n-2)/(n-1) ↔ 2 ≤ n := by
  have hh : 0 < n-1 := by linarith
  rw [le_div_iff₀ hh]
  constructor <;> intro h <;> linarith

theorem secondRoot {n : ℝ} (hn : 1 < n) :
    (n-2)/(n-1) < 1 := by
  rw [div_lt_iff₀ (by linarith : 0 < n-1)]
  linarith

theorem soften (k l t : ℝ) :
    ((1-t)*k+t)*((1-t)*l+t) =
      (1-t)^2*k*l+t*(1-t)*(k+l)+t^2 := by ring

theorem smoothBound {t : ℝ} (hu : t ≤ 1/16) :
    2*(1+2*t) ≤ 3*(1-t)^2 := by nlinarith [sq_nonneg t]

theorem twoClasses (n r : ℝ) :
    1/n + (1-1/n)*r - 1 = (1-1/n)*(r-1) := by ring

theorem supportRatio {w a b h : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hjoint : w = h*a*b) : w/(a*b) = h := by
  rw [div_eq_iff (by positivity : a*b ≠ 0), hjoint, mul_assoc]

theorem liftedJoint (h p q : ℝ) :
    h*(p*q) = (h*p)*q := by ring

theorem lowMass (α lo hi δ : ℝ)
    (hl : α-δ ≤ lo) (hu : lo ≤ α+δ) (he : 0 ≤ hi) (hh : hi ≤ δ) :
    α-δ ≤ lo+hi ∧ lo+hi ≤ α+2*δ := by constructor <;> linarith

theorem pickSide {l r a b : ℝ}
    (h : l < a) (k : a < b) (p : b < r) (c : ℝ) :
    (l < a ∧ a < c) ∨ (c < b ∧ b < r) := by
  by_cases hc : a < c
  · exact Or.inl ⟨h,hc⟩
  · exact Or.inr ⟨by linarith,p⟩

theorem doubleReveal {d s a b v : ℝ}
    (h : d = a + b + s) (ha : -v ≤ a) (hb : -v ≤ b) :
    s ≤ d + 2*v := by linarith

theorem lossOnSmall {x y c : ℝ} (h : x ≤ c*y) :
    (1-c)*y ≤ y-x := by linarith

theorem signedLogs {a b c d v : ℝ}
    (ha : -v ≤ a) (hb : -v ≤ b) (hc : c ≤ v) (hd : d ≤ v) :
    -4*v ≤ a+b-c-d := by linarith

theorem rareProduct {p q e : ℝ} (hp : 0 ≤ p)
    (he : p*q ≤ e) (hs : p ≤ q) : p^2 ≤ e := by nlinarith

theorem sumBad {ι : Type*} (u : Finset ι) (f g : ι → ℝ)
    (h : ∀ i ∈ u, f i ≤ g i) :
    ∑ i ∈ u, f i ≤ ∑ i ∈ u, g i := sum_le_sum h

theorem wallCharge (q f s l r z : ℝ) :
    (s-f) + (f-q) + (z-s) = (z-r) + (l-q) + (r-l) := by ring

theorem shortTail {s f g d l r j v : ℝ}
    (h : s + f + g = d + l + r) (hf : -v ≤ f) (hg : -v ≤ g)
    (hr : r ≤ j + 2*v) : s ≤ d + l + j + 4*v := by linarith

theorem returnGap {α β r a : ℝ}
    (ha : a ≤ β) (hb : β < r) (hr : r < 2-α) :
    a < r ∧ 2*r+α < r+2 ∧ r-2 < -α := by
  refine ⟨?_, ?_, ?_⟩ <;> linarith

#print axioms wallCharge
#print axioms shortTail
#print axioms returnGap
#print axioms insertBetween
#print axioms compressBoth
#print axioms sandwichStep
#print axioms pinAverage
#print axioms pinSquare
#print axioms momentPSD
#print axioms traceWeights
#print axioms halfMatch
#print axioms secondRoot
#print axioms soften
#print axioms smoothBound
#print axioms twoClasses
#print axioms supportRatio
#print axioms liftedJoint
#print axioms lowMass
#print axioms pickSide
#print axioms doubleReveal
#print axioms lossOnSmall
#print axioms signedLogs
#print axioms rareProduct
#print axioms sumBad
end Pocket245
