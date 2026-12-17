import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Finite scalar audits for LV1–29. No physical hypotheses are axioms. -/
noncomputable section
namespace Level179

theorem meanBound (r h v : ℝ) (hr : 0<r) (hv : v ≤ 1) (h1 : r*h ≤ v) :
    h ≤ 1/r := by
  apply (le_div_iff₀ hr).2
  linarith

theorem vectorClip (b h e : ℝ) (hb : 0 < b) (hh : h ≤ b) (he : e ≤ h) :
    e/b ≤ 1 := by
  apply (div_le_iff₀ hb).2
  linarith

theorem capCoord (x : ℝ) (h : 0 ≤ x) (h1 : x ≤ 1) : x^2 ≤ x := by
  nlinarith

theorem mixPay (u v t B : ℝ) (h : u ≤ v+t) (h1 : v ≤ B) :
    u ≤ B+t := by linarith

theorem crowd (B c : ℝ) : (B^4*c)^2=B^8*c^2 := by ring

theorem r2 (q n : ℝ) : n^2-q^2-(2*q+1)*(n-q) = (n-q)*(n-q-1) := by ring
theorem r3 (q n : ℝ) :
    n^3-q^3-(3*q^2+3*q+1)*(n-q)=(n-q)*(n-q-1)*(n+2*q+1) := by ring

theorem twoCap (p : ℝ) (hp : 1/4 ≤ p) :
    1/3 + (1-1/3)*(1-p) ≤ 5/6 := by linarith

theorem threeCap (p : ℝ) (hp : 1/4 ≤ p) :
    1/7 + (1-1/7)*(1-p) ≤ 11/14 := by linarith

theorem split (p q x y : ℝ) : p*x^2+q*y^2-2*p*q*x*y =
    p*q*(x-y)^2+(p-p*q)*x^2+(q-p*q)*y^2 := by ring

theorem powers (a b : ℝ) : (1-a)*b^2 + (1-a)*(b-b^2) = (1-a)*b := by ring

theorem project (a b : ℝ) :
    (a-b)^2 + (a-a^2) + (b-b^2)=(1-a)*b+a*(1-b) := by ring

theorem leakage (e z r : ℝ) (h1 : e ≤ z^2)
    (h2 : z^2 ≤ r) : e ≤ r := by linarith

theorem defect (d p a b : ℝ) (h : d-p=a-b) (ha : 0 ≤ a) : p ≤ d+b := by linarith

theorem scale (x y : ℝ) (h : 0 ≤ x) (h1 : x ≤ 1) (h2 : y ≤ x*x) :
    x-y ≥ 0 := by nlinarith

theorem windowBudget (a b e : ℝ) (h : 0<a) (h1 : a*b ≤ e) :
    b ≤ e/a := by
  apply (le_div_iff₀ h).2
  linarith

theorem massAtZero (x : ℝ) : 1-x^2-(1-x)=x*(1-x) := by ring

theorem gain (x k : ℝ) (h : k*x ≥ 1) (hx : x ≤ 1) :
    1-x ≤ k*(x-x^2) := by
  linarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hx)]

theorem twoSteps (a b c p : ℝ) (h1 : a ≤ b+p) (h2 : b ≤ c+p) :
    a ≤ c+2*p := by linarith

theorem entropySplit (x s : ℝ) :
    1-x^2-(1-x)^2*s=2*x*(1-x)+(1-x)^2*(1-s) := by ring

theorem entropyRest (x t : ℝ) (h : 0≤x) (h1 : x≤1) (ht : 0≤t) :
    (1-x)^2*t ≤ (1-x)*t := by
  exact mul_le_mul_of_nonneg_right (by nlinarith) ht

theorem listBound (l g t : ℝ) :
    (1-t)*(g*l)+t*l=(g+t*(1-g))*l := by ring

theorem tvPairs (a b c : ℝ) (ha : a ≤ b+c) (hb : 0≤b) (hc : 0≤c) (h : 0≤a) :
    a^2 ≤ 2*b^2+2*c^2 := by
  nlinarith [sq_nonneg (b-c)]

theorem exc (s x u : ℝ) (h : x ≤ 2*s+u) (h1 : s ≤ u) : x ≤ 3*u := by linarith

end Level179
#print axioms Level179.meanBound
#print axioms Level179.vectorClip
#print axioms Level179.capCoord
#print axioms Level179.mixPay
#print axioms Level179.crowd
#print axioms Level179.r2
#print axioms Level179.r3
#print axioms Level179.twoCap
#print axioms Level179.threeCap
#print axioms Level179.split
#print axioms Level179.powers
#print axioms Level179.project
#print axioms Level179.leakage
#print axioms Level179.defect
#print axioms Level179.scale
#print axioms Level179.windowBudget
#print axioms Level179.massAtZero
#print axioms Level179.gain
#print axioms Level179.twoSteps
#print axioms Level179.entropySplit
#print axioms Level179.entropyRest
#print axioms Level179.listBound
#print axioms Level179.tvPairs
#print axioms Level179.exc
