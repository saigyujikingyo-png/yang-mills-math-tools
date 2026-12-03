import Std
namespace SeamPair
open Std Lean.Grind
set_option maxHeartbeats 1200000

theorem square (x : Rat) : 0 ≤ x^2 := by
  cases (Rat.le_total : 0 ≤ x ∨ x ≤ 0) with
  | inl h => exact Rat.pow_nonneg h
  | inr h =>
    have hp : 0 ≤ (-x)^2 := Rat.pow_nonneg (by grind)
    grind

theorem rotationSlope (u : Rat) :
  3/4-(3*u/2-2*u^3/3)^2=(4*u^2-3)^2*(3-u^2)/36 := by grind
theorem seamLip (u : Rat) (hu : u^2 ≤ 1) :
    (3*u/2-2*u^3/3)^2 ≤ 3/4 := by
  have he : 0 ≤ (4*u^2-3)^2*(3-u^2) :=
    Rat.mul_nonneg (square _) (by grind)
  have h := rotationSlope u
  grind
theorem firstAndThird (v : Rat) :
    v+(3*v-4*v^3)/6=3*v/2-2*v^3/3 := by grind
theorem lossRatio (v : Rat) : (3/4)*(2/3)*v^2=v^2/2 := by grind
theorem seamAngle (a b c d : Rat) :
    (a*c+b*d)^2+(b*c-a*d)^2=(a^2+b^2)*(c^2+d^2) := by grind
theorem seamDiff (a b c d : Rat) :
    (a-c)^2+(b-d)^2=(a^2+b^2)+(c^2+d^2)-2*(a*c+b*d) := by grind
theorem ordinary (a b r : Rat) : r*a-r*b=r*(a-b) := by grind
theorem compress (d c : Rat) :
    (4*d-4*c)*(4*d+4*c)=16*(d^2-c^2) := by grind
theorem inactive (c r t : Rat) :
    (1-r-c+t)/2=(1-c)/2-(r-t)/2 := by grind
theorem triangle (c r : Rat) : (1-c)/2-r-r=(1-c)/2-2*r := by grind
theorem panel (a b l r : Rat) :
    (a+l)*(b+r)-a*b = l*b+a*r+l*r := by grind
theorem inclusion (a b : Rat) :
    (1-a)*(1-b) = 1-(a+b)+a*b := by grind
theorem haarTail (a b : Rat) :
    1+a*(2*b+b^2)=1+a*b+a*b+a*b*b := by grind
theorem addExponents (r t N u : Rat) (h : r+t=N/4) :
    (r*u-1)+(t*u-1)+2=N*u/4 := by grind
theorem symbolNorm (x y z : Rat) :
    ((x^2-2*y^2+z^2)/4)^2+(y*(x-z)/2)^2 =
      ((x^2+2*y^2+z^2)^2-4*y^2*(x+z)^2)/16 := by grind
theorem symbolDisc (x y z : Rat) :
    ((x^2-2*y^2+z^2)/4)^2+(y*(x-z)/2)^2 =
      ((x^2-z^2)^2+4*(x*z-y^2)^2)/16 := by grind
theorem eig (a b x y : Rat) :
    (a*x+b*y)^2+(b*x-a*y)^2=(a^2+b^2)*(x^2+y^2) := by grind
theorem newton (t : Rat) :
  1-(t*(3-t^2)/2)^2=(1-t^2)^2*(4-t^2)/4 := by grind
theorem preserve (t : Rat) (h : t^2 ≤ 1) : (t*(3-t^2)/2)^2 ≤ 1 := by
  have hp : 0 ≤ (1-t^2)^2*(4-t^2) := Rat.mul_nonneg (square _) (by grind)
  have he := newton t
  grind
def step (t : Rat) := t*(3-t^2)/2
def repeatStep (t : Rat) : Nat → Rat
  | 0 => t
  | n+1 => step (repeatStep t n)
theorem repeated (n : Nat) (t : Rat) (h : t^2 ≤ 1) : (repeatStep t n)^2 ≤ 1 := by
  induction n with
  | zero => exact h
  | succ n ih => exact preserve _ ih
theorem prefactor : (1273:Nat)*355 < 4*1000*113 := by decide
theorem sumRow (x y z a b c : Rat) :
  (x*a-y*b)-(y*b-z*c)=x*a-2*y*b+z*c := by grind
theorem crossRow (x y z a b c : Rat) :
  (x*b+y*a)-(y*c+z*b)=b*(x-z)+y*(a-c) := by grind
theorem independent (x y a b : Rat) :
  ((x+y)/2)*((a+b)/2)=(x*a+x*b+y*a+y*b)/4 := by grind
theorem advantage (a b d : Rat) :
  (a-d/2)-(b-9*d/20)=a-b-d/20 := by grind
end SeamPair
