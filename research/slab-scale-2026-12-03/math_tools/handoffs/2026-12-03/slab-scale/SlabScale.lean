import Std
namespace SlabScale
open Std Lean.Grind

theorem curl (p q z w a b : Rat) :
    (z+w)*(p*b+q*a) - (a+b)*(p*w+q*z) = (p-q)*(z*b-a*w) := by grind

theorem wick (a b c z : Rat) :
    -(b+z^2*c)*a-b*(a+z^2*b) = -2*a*b-z^2*(a*c+b^2) := by grind

theorem radial (a b z : Rat) :
    -(2*a+z^2*b) = -2*a+z^2*(-2*b)/2 := by grind

theorem pair_cost (a b : Rat) :
    (1+a/2)*(1+b/2)=1+(a+b)/2+a*b/4 := by grind

theorem small_band (r x : Rat) :
    r^4 + 2*r^2*x + x^2 = (r^2+x)^2 := by grind

theorem odd_factor (u v p q : Rat) :
    (u*p-v*q)^2+(u*p+v*q)^2=2*(u^2*p^2+v^2*q^2) := by grind

theorem times (t z r : Rat) :
    r^2=t^2+z^2 → (r-t)*(r+t)=z^2 := by grind

theorem defect (A B C K L J z e : Rat) :
    A-2*z*B+z^2*C + e*(K-2*z*L+z^2*J) =
    A+e*K-(2*z*(B+e*L)-z^2*(C+e*J)) := by grind

theorem relative (A B C K L J z e r : Rat)
    (h : 0 ≤ A-2*z*B+z^2*C+e*(K-2*z*L+z^2*J)) :
    2*z*(B+e*L)-z^2*(C+e*J)-e*K-r ≤ A-r := by
  rw [defect] at h
  grind

theorem choose (B C z : Rat) :
    B^2-C*(2*z*B-z^2*C) = (B-z*C)^2 := by grind

theorem orientations (a b c d z : Rat) :
    (a-z*c)*(b-z*d)=a*b-z*(a*d+b*c)+z^2*c*d := by grind

theorem wrap (x : Rat) :
    (1-x)^2+4*x=(1+x)^2 := by grind

theorem cutoff :
    3*(3*841+5*(1681:Nat)) < 13*(3*841) := by decide

end SlabScale
