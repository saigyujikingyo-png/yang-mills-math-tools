import Std

namespace FaceLibrary
open Std Lean.Grind

theorem massSplit (a b t : Rat) : a*t+b*t=(a+b)*t := by grind

theorem markovStep (p a : Rat) (hp : 0 ≤ p) (ha : a ≤ p) :
    a*p ≤ p^2 := by
  have e : p^2=p*p := by grind
  rw [e]
  exact Rat.mul_le_mul_of_nonneg_right ha hp

theorem collision (x y : Rat) : 2*(x^2+y^2)-(x+y)^2=(x-y)^2 := by grind

theorem coolFour (a b r : Rat) :
    (r*a)^3*b = r^3*a^3*b := by grind

theorem coolHalf (x y : Rat) (h : x*(1+y) ≤ 1) :
    x*y ≤ 1-x := by grind

theorem costCap (x y a : Rat) (h : x ≤ a) (g : x ≤ y) :
    x ≤ min a y := by grind

theorem defect (x y : Rat) : x^2-2*x*y+y^2=(x-y)^2 := by grind

theorem affinityLift (a b c d : Rat) :
    (a^2+b^2)*(c^2+d^2)-(a*c+b*d)^2=(a*d-b*c)^2 := by grind

theorem signedPair (x y u v : Rat) :
    (x*u+y*v)^2=x^2*u^2+y^2*v^2+2*x*y*u*v := by grind

theorem blockGram (g a b : Rat) :
    1-g^2-a^2-b^2+2*g*a*b=(1-g^2)*(1-a^2)-(b-g*a)^2 := by grind

theorem countTwice (r : Rat) :
    2*r+1 ≤ 2*(2*r+1-r) := by grind

theorem twoCopies (u r : Rat) : (r+r)*(u/2)=r*u := by grind

theorem oracle (g x : Rat) :
    1-2*x*g+x^2=(1-g^2)+(g-x)^2 := by grind

theorem outward (a b e : Rat) (hb : b ≤ 1) (ha : 0 ≤ a) (he : a ≤ e) :
    a*b ≤ e := by
  have k := Rat.mul_le_mul_of_nonneg_left hb ha
  rw [Rat.mul_one] at k
  exact Rat.le_trans k he

end FaceLibrary
