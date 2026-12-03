import Std
namespace CornerFloor
open Std Lean.Grind

theorem rankThree (s c : Rat) :
  3*s^2-2*s*(s-c)=s^2+2*s*c := by grind

theorem threeArm (t : Rat) :
  (1+4*t)^3-1=4*t*(3+12*t+16*t^2) := by grind

theorem traceNoise (t : Rat) :
  (3*t+9*t^2)+3*(1+5*t+9*t^2)=3+18*t+36*t^2 := by grind

theorem shared (x y : Rat) :
  4*x*y+2*(1-x)*y+2*(1-y)*x=2*(x+y) := by grind

theorem total :
  (18:Rat)+26*(8+9/2)+169*(3+9+9)=3892 := by grind

theorem push (x y : Rat) :
  2*(x+y)^2-x^2+2*y^2=(x+2*y)^2 := by grind

theorem corner (a b x y z : Rat) :
  (a+x)*(b+y)*(b+z)-(a+x)*b^2=(a+x)*(b*(y+z)+y*z) := by grind

theorem disk (r b : Rat) (h : b*(r+1)=1) :
  r^2*b^2+1-b^2=2*b*(r^2*b+1-b) := by
  have e : (r*b)^2=(1-b)^2 := by
    have k : r*b=1-b := by grind
    rw [k]
  grind

theorem area (t h : Rat) :
  t^2+(2*h*t+h^2)=(t+h)^2 := by grind

end CornerFloor
