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
namespace Collar299

open Real


/- Consistency lemmas for the explicitly displayed scalars. The assumptions
   of the probabilistic estimates are not promoted to Lean axioms. -/

theorem sixIntersections (x y r c : ℝ)
    (h : x ≤ 6*y+c) (g : r ≤ x) : (r-c)/6 ≤ y := by linarith

theorem angularCount (x y c : ℝ) :
    12*x+(6+6+4+4+2)*(6*y+c) = 12*x+132*y+22*c := by ring

theorem angularControl (x r q y c : ℝ) (A : x ≤ 12*q+22*r+c)
    (R : r ≤ 6*y+c) : x ≤ 12*q+132*y+23*c := by linarith

theorem simultaneousFraction {p ε η : ℝ} (hη : η < 1)
    (A : ε ≤ 6*(η*(1-p)+p)) : (ε/6-η)/(1-η) ≤ p := by
  apply (div_le_iff₀ (by linarith : 0 < 1-η)).mpr
  linarith

theorem minimumRankBill {s r b m e : ℝ} (hb : 0 < b)
    (H : s ≤ 12*r/b + 12*m + e) : (s-e)/12 - r/b ≤ m := by
  field_simp at H ⊢
  linarith

theorem swappedOdds {pab pcd pad pcb : ℝ} (h₁ : 0 < pad) (h₂ : 0 < pcb) :
    pab*pcd/(pad*pcb) = (pab/pad)*(pcd/pcb) := by field_simp

theorem signedResidual (z : ℝ) : (1-z)^2 + 2*z = 1 + z^2 := by ring

theorem triangleFactor {l w r f g h a : ℝ}
    (hf : 0 < f) (hg : 0 < g) (hh : 0 < h) (ha : 0 < a) :
    (l*g/(a*f)) * (w*h/g) * (r*f/h) = l*w*r/a := by field_simp

theorem cancelEdge {p q r θ b c : ℝ} (hp : p ≠ 0) (hq : q ≠ 0) (hr : r ≠ 0)
    (hb : b ≠ 0) (hc : c ≠ 0) (x y z : ℝ) :
    (p/b)*(r/c)*θ*(x/p)*(y/q)*(z/r) = θ*x*y*z/(c*(b*q)) := by field_simp

theorem missingCharge {x y z g l r t : ℝ}
    (A : x=y+z+g-l-r-t) (B : 0 ≤ l) (C : 0 ≤ r) (D : 0 ≤ t) :
    x ≤ y+z+g := by linarith

theorem matchedTransfer (x y z g l r t : ℝ)
    (A : x=y+z+g-l-r-t) (hg : g ≤ 0)
    (B : 0 ≤ l) (C : 0 ≤ r) (D : 0 ≤ t) : x ≤ y+z := by linarith

theorem logTailBill {x y z g l r t u v : ℝ}
    (A : x≤y+z+g+l+r+t) (B : y ≤ u+3) (C : z ≤ v+3)
    (D : l+r+t ≤ 3) : x ≤ u+v+g+9 := by linarith

theorem symmetricFactor (x y a : ℝ) :
    (x+y+2*a)/2-(x+y)/2 = a := by ring

theorem weightedPrice (x y j k l : ℝ) (h : x = y+(j+k)/2+l)
    (hj : 0 ≤ j) (hk : 0 ≤ k) (hl : 0 ≤ l) : y ≤ x := by linarith

theorem supportLoss (s x t : ℝ) : s-(s-x/2-t/2) = (x+t)/2 := by ring

theorem jointKernel (x y : ℝ) : 2*x*y ≤ x^2+y^2 := by nlinarith [sq_nonneg (x-y)]

theorem relativeShift {s x t y : ℝ} (ht : 0 < t) (hy : 0 < y) :
    (s*(y/t))*(x*(t/y)) = s*x := by field_simp

theorem edgeProjection {a b c d r : ℝ} (h : a=b+c-d-r)
    (hd : 0 ≤ d) (hr : 0 ≤ r) : a ≤ b+c := by linarith

theorem exchangeBound {a b c d r s : ℝ}
    (h : a ≤ b+c+d+r+s) (hb : b ≤ 2*3)
    (hd : d ≤ 2) (hr : r ≤ 3) (hs : s ≤ 1) : a ≤ c+12 := by linarith

theorem labelTypes (n s : ℝ) :
    n^2-3*n*s+3*s^2-s+3*(n*s-2*s^2+s)+3*(s^2-s)+s=n^2 := by ring

theorem triangleOdds {n s : ℝ} (hn : 0<n) (hs : 0<s) :
    s^3/(n*s)=s^2/n := by field_simp

theorem supportEntropy {n s : ℝ} (hn : 0<n) (hs : 0<s) :
    (n/s)*(n/s)*(s^2/n)=n := by field_simp

theorem coefficientTest (n : ℝ) (hn : 0 ≤ n) :
    2*n*2^2 ≤ 9*(n+4) := by linarith

theorem reflectedMinor {u v : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) :
    √(u*v) ≤ (u+v)/2 := by
  apply (Real.sqrt_le_iff).mpr
  constructor
  · positivity
  · nlinarith [sq_nonneg (u-v)]

theorem closureGap {x y z : ℝ} (hx : y ≤ x) (hy : x ≤ z)
    (h : z ≤ 1) : y-1 ≤ 0 := by linarith

theorem positiveTilt {x t p : ℝ} (hx : 0<x) :
    ((1+t*p/x)-1)*x=t*p := by field_simp; ring

theorem heatBudget {x y l d : ℝ} (h : x ≤ y+l) (g : y ≤ d) :
    x ≤ d+l := by linarith

theorem entropyCredit {x t s : ℝ} (A : 0 ≤ t)
    (g : s ≤ x) : t*s+(1-t)*x ≤ x := by nlinarith

theorem pathExpense (c a b d : ℝ) :
    2*c+a-(c+b-d) = d+(c-b+a) := by ring

theorem pathGaps {x c a b i d k : ℝ} (E : x=c+a-i-d)
    (F : k=c-d-a+b) : 2*c+b-x=i+2*d+k := by linarith

theorem terminalCompression {x c a b i d k : ℝ} (E : x=c+a-i-d)
    (F : k=c-d-a+b) (hi : 0 ≤ i) (hd : 0 ≤ d) (hk : 0 ≤ k) : x ≤ 2*c+b := by linarith

theorem pathDensity {u f r k : ℝ} (hu : 0 < u) (hr : 0 < r) (hk : 0 < k) :
    (f^2/(r*u))*(u/(r*k))=f^2/(r^2*k) := by field_simp

theorem densityColumn {x M : ℝ} (hx : 0 ≤ x) (hM : x ≤ M) :
    x^2 ≤ M*x := by nlinarith

theorem branchDensity {r k : ℝ} (h : 0<k) :
    (r/k-1)^2*k = r^2/k-2*r+k := by field_simp; ring

theorem trialLimit {a b c t : ℝ} (h : a ≤ b+2*t*c) :
    a-b ≤ 2*t*c := by linarith

theorem sineCoefficient (j : ℝ) :
    ((2*j+1)^2-1)/3=4*j*(j+1)/3 := by ring

theorem thetaGain {z c : ℝ} (hc : 0 ≤ c) :
    c*(1-z^2) ≤ 2*c*(1-z) := by
  nlinarith [mul_nonneg hc (sq_nonneg (1-z))]

theorem highBranch {h x : ℝ} (hx : 4 ≤ h^2*x)
    (hp : 0 ≤ x) : 1+(h^2-1)*x/3 ≤ h^2*x := by linarith

theorem firstZero {h x : ℝ} (hh : 0<h) (hx : 4/h^2 ≤ x) :
    4 ≤ h^2*x := by rw [mul_comm]; exact (div_le_iff₀ (sq_pos_of_pos hh)).mp hx

theorem expResolvent {c : ℝ} (h : 0 ≤ c) :
    exp (-c) ≤ 1/(1+c) := by
  rw [Real.exp_neg, ← one_div]
  apply one_div_le_one_div_of_le
  · positivity
  · linarith [Real.add_one_le_exp c]

theorem resolventOrder {c z : ℝ} (hc : 0 ≤ c) (hz : z ≤ 1)
    (lh : 0 ≤ z) : 1/(1+2*c*(1-z)) ≤ 1/(1+c*(1-z^2)) := by
  have hh := thetaGain (z:=z) hc
  apply one_div_le_one_div_of_le
  · have : 0 ≤ 1-z^2 := by nlinarith
    positivity
  · linarith

theorem geomMoment {θ x : ℝ} (ht : 0 ≤ θ) (hx : x ≤ 1) :
    (1/(1+θ))/(1-θ*x/(1+θ))=1/(1+θ*(1-x)) := by
  have h1 : 0 < 1+θ := by linarith
  have h2 : 0 < 1+θ*(1-x) := by nlinarith
  have h3 : 0 < 1-θ*x/(1+θ) := by
    apply sub_pos.mpr; rw [div_lt_iff₀ h1]; linarith
  apply (div_eq_div_iff h3.ne' h2.ne').mpr
  field_simp
  ring

theorem geomScale (k j : ℝ) :
    k*(2*j*(j+1)/3)=(2/3)*k*j^2+(2/3)*k*j := by ring

theorem rareTime (n k h d : ℝ) (hn : 0 ≤ n) (hk : 0 ≤ k)
    (hu : h ≤ d) : n*k*h ≤ n*k*d := by gcongr

theorem stopLoss {x f b : ℝ} (A : x ≤ f + 1 + b) : x-1 ≤ f+b := by linarith

theorem rentIdentity {b x a c : ℝ}  :
    ((x-b)*c+b + x*(a-c) + b*(c-1))/(a-1) = a*x/(a-1) := by ring

theorem eraseLower {r b c : ℝ} (hr : b ≤ 1+c*r) (h : 0<c) :
    (b-1)/c ≤ r := by
  rw [div_le_iff₀ h]; linarith

theorem energyOrder {u v ε α : ℝ} (hu : ε/6 ≤ α+(1-α)*u)
    (hv : u ≤ v) (ha : α < 1) :
    (ε/6-α)/(1-α) ≤ v := by
  rw [div_le_iff₀ (by linarith : 0 < 1-α)]; nlinarith

#print axioms sixIntersections
#print axioms angularCount
#print axioms angularControl
#print axioms simultaneousFraction
#print axioms minimumRankBill
#print axioms swappedOdds
#print axioms signedResidual
#print axioms triangleFactor
#print axioms cancelEdge
#print axioms missingCharge
#print axioms matchedTransfer
#print axioms logTailBill
#print axioms symmetricFactor
#print axioms weightedPrice
#print axioms supportLoss
#print axioms jointKernel
#print axioms relativeShift
#print axioms edgeProjection
#print axioms exchangeBound
#print axioms labelTypes
#print axioms triangleOdds
#print axioms supportEntropy
#print axioms coefficientTest
#print axioms reflectedMinor
#print axioms closureGap
#print axioms positiveTilt
#print axioms heatBudget
#print axioms entropyCredit
#print axioms pathExpense
#print axioms pathGaps
#print axioms terminalCompression
#print axioms pathDensity
#print axioms densityColumn
#print axioms branchDensity
#print axioms trialLimit
#print axioms sineCoefficient
#print axioms thetaGain
#print axioms highBranch
#print axioms firstZero
#print axioms expResolvent
#print axioms resolventOrder
#print axioms geomMoment
#print axioms geomScale
#print axioms rareTime
#print axioms stopLoss
#print axioms rentIdentity
#print axioms eraseLower
#print axioms energyOrder

end Collar299
