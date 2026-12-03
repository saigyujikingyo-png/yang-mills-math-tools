import Std
namespace MirrorState
open Std Lean.Grind

theorem wall (a b : Rat) :
    (a+b)^2-a^2-b^2=2*a*b := by grind

theorem periodic (w c : Rat) (h : c=w) : 2*w-2*c=0 := by grind

theorem slope (a x y s : Rat) :
    (a+x)*(s+y)-(a+y)*(s+x)=(a-s)*(y-x) := by grind

theorem absStep (x y t : Rat) (h : x ≤ y+t*x+t^2) :
    (1-t)*x ≤ y+t^2 := by grind

theorem coneError (u v p q : Rat)
    (h : p≥u-u^2/16) (g : q≥v-v^2/16) :
    p+q ≥ u+v-(u^2+v^2)/16 := by grind

theorem shiftError (x y l : Rat) :
    (1-l*x)^2+(l*y)^2-(1-x)^2-y^2 =
    (1-l)*(2*x-(1+l)*(x^2+y^2)) := by grind

theorem abel (x y : Rat) :
    2*(1-x)-((1-x)^2+y^2)=1-x^2-y^2 := by grind

theorem folding : (16:Rat)*6*19^3 = 658464 := by decide +kernel
theorem margin : (658464:Rat)/16+19^3=48013 := by decide +kernel
theorem inverseBudget : (658464:Rat)+7*48013=994555 := by decide +kernel
theorem earlier : (3:Rat)*994555/(2*64^4)<89/1000 := by decide +kernel
theorem gain : (99:Rat)/100-(399/1000)^2>83/100 := by decide +kernel

theorem oldRadius (x : Rat) (hx : x^2 ≤ 89/1000) : x<299/1000 := by
  apply Classical.byContradiction
  intro h
  have h1 : (299:Rat)/1000 ≤ x := by grind
  have h2 : 0 ≤ (x-299/1000)*(x+299/1000) :=
    Rat.mul_nonneg (by grind) (by grind)
  grind

theorem correction (g h k : Rat) :
    (g-h+k)^2=(g-h)^2+2*(g-h)*k+k^2 := by grind

end MirrorState
