import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Finite identities used by the Dirac diagnostics. These lemmas do not
establish Wilson measure identities, sampling accuracy or continuum statements. -/
namespace Dirac168
open Finset

/-- Right side of the product-of-words formula for the exact control. -/
theorem traceControl (a b x y z X Y Z : ℝ) :
    (a*b - x*X - y*Y - z*Z) - (a*b + x*X + y*Y + z*Z) =
    -2*(x*X + y*Y + z*Z) := by ring

structure V where
  x : ℝ
  y : ℝ
  z : ℝ

def add (u v : V) : V := ⟨u.x+v.x, u.y+v.y, u.z+v.z⟩
def dot (u v : V) : ℝ := u.x*v.x + u.y*v.y + u.z*v.z
def cross (u v : V) : V :=
  ⟨u.y*v.z-u.z*v.y, u.z*v.x-u.x*v.z, u.x*v.y-u.y*v.x⟩

/-- One ordered pair in the polarized J. In the Hessian the two off-diagonal
blocks carry opposite signs, and the action is 1 minus the half trace. -/
theorem bracketSign (F r s u v : V) :
    (2*dot F (cross (add r u) (add s v))
      - 2*dot F (cross r s) - 2*dot F (cross u v))/2 =
    -dot u (cross F s) + dot v (cross F r) := by
  unfold dot cross add
  dsimp only
  ring

/-- Scalar end of the telescoping estimate for a product of projections. -/
theorem productLoss {a S b : ℝ} (hS : 0 ≤ S) (h : a^2 ≤ S*b) (hb : b ≤ 2*a) :
    a ≤ 2*S := by
  by_contra! hgt
  have ha : 0 < a := by linarith
  have hs := mul_le_mul_of_nonneg_left hb hS
  have ht := mul_pos ha (sub_pos.mpr hgt)
  linarith

/-- D4 after clearing the positive normalization. -/
theorem curvatureCeiling {ι : Type*} [Fintype ι]
    (w v : ι → ℝ) (m : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hv : ∀ i, v i ≤ m) :
    (∑ i, w i * (v i - 1)) ≤ (∑ i, w i) * (m-1) := by
  rw [sum_mul]
  exact sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (sub_le_sub_right (hv i) 1) (hw i)

/-- Single step of D7 from the second derivative of the reconstructed shape. -/
theorem formalDrift (A : ℝ) :
    2*(1/6-(1/6-5*A/12)/4-10*A/(24*4^2)) = 1/4 + 5*A/32 := by ring

/-- Cauchy lower bound for the number of successes at the FN32b geometry. -/
theorem purityMoment {T p h W : ℝ} (ht : 0 < T)
    (hc : (T*p)^2 ≤ W*(T*p+T*(T-1)*h)) :
    T*p^2 ≤ W*(p+(T-1)*h) := by
  apply le_of_mul_le_mul_left _ ht
  linarith only [hc]

/-- Dyadic same-section purity recursion before taking limits. -/
theorem purityStep (a b c d : ℝ) :
    4*((a+c)/2-b) + 2*((b+d)/2-c) = (d-2*b)-(b-2*a) := by ring

end Dirac168
