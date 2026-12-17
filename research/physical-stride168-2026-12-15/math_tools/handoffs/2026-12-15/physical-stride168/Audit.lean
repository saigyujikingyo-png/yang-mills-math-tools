import Std

/- Exact finite parts of ST5, ST10, ST14 and ST15. No physics assumptions. -/
namespace Stride168
open Std Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast

variable {R : Type} [CommRing R]

/-- ST7, one color coordinate in the common plaquette frame. -/
theorem midpoint (a b c d s : R) :
    (a^2+b^2+c^2+d^2) + 2*(a*c+b*d+s*(a+c)*(b+d)) =
      (1-s)*((a+c)^2+(b+d)^2)+s*(a+b+c+d)^2 := by grind

/-- ST10, including the cost of the curl. -/
theorem cutTime (a b c d : R) :
    16*(a*c) + 4*(a+c)*(b+d) + 8*(a^2+c^2) + (a+b+c+d)^2 =
      (3*(a+c)+(b+d))^2 := by grind

/-- Value of one filtered left and right output after cancelling opposite prefactors. -/
theorem cayley (x y : R) : (x+y)*(x-y) = x^2-y^2 := by grind

def mixed (d x : R) : List R → R
  | [] => 0
  | y::ys => (x+y)*(x-y)+d*mixed d y ys

def extra (d : R) : List R → R
  | [] => 0
  | y::ys => y^2+d*extra d ys

def endCost (d x : R) : List R → R
  | [] => x^2
  | y::ys => d*endCost d y ys

/-- ST14 with final cost on the left and final positive correction still on the right. -/
theorem originalWindow (d x : R) (ys : List R) :
    mixed d x ys + endCost d x ys = x^2+(d-1)*extra d ys := by
  induction ys generalizing x with
  | nil => simp [mixed, endCost, extra]; grind
  | cons y ys ih =>
    have hh := ih y
    rw [mixed,endCost,extra]
    grind

/-- ST18 at one spectral value after multiplying by the squared denominator. -/
theorem mass (l x : R) :
    (1+l*x)^2-(1-l*x)^2 = 4*l*x := by grind

variable [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]
theorem correctionPos (d : R) (ys : List R) (hd : 0 ≤ d) :
    0 ≤ extra d ys := by
  induction ys with
  | nil => simp [extra]
  | cons y ys ih =>
    have h := OrderedRing.mul_nonneg hd ih
    have k := OrderedRing.sq_nonneg (a := y)
    rw [extra]
    grind

theorem retained (d x : R) (ys : List R) (hd : 1 ≤ d) :
    x^2 ≤ mixed d x ys + endCost d x ys := by
  rw [originalWindow]
  have h := OrderedRing.mul_nonneg (show 0 ≤ d-1 by grind)
                (correctionPos d ys (by grind))
  grind

#print axioms midpoint
#print axioms cutTime
#print axioms cayley
#print axioms originalWindow
#print axioms mass
#print axioms correctionPos
#print axioms retained
end Stride168
