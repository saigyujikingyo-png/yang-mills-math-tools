import Std
namespace AngularPairs
open Std Lean.Grind

theorem residual (p z x : Rat) :
    p^2 - (2*p*z*x-z^2*x^2)=(p-z*x)^2 := by grind

theorem blind (a b c : Rat) : (-b)*c+a*b=b*(a-c) := by grind

theorem oldNull (a b : Rat) : (-b)*a+a*b=0 := by grind

theorem removeOld (a b c k h : Rat) :
    (k*c-h*a)*(-b)+(k*b-h*b)*a=k*b*(a-c) := by grind

theorem inverseSum (u v c : Rat) :
  v^2+2*u*v+4*u^2-((v+c)^2+2*u^2+c^2)=2*(u-c)*(v+u+c) := by grind

theorem angle (p u v : Rat) :
    (p+u)^2+(p+v)^2-2*p^2=2*p*(u+v)+u^2+v^2 := by grind

theorem threeAngles (l c r x : Rat) :
    (l^2+r^2-2*l*r*x)-(l^2+r^2-2*c^2)=2*(c^2-l*r*x) := by grind

theorem interior (r j : Rat) :
    (j-1)*(r-j+1)+(j+1)*(r-j-1)-2*j*(r-j)= -2 := by grind

theorem boundary (r : Rat) : (r-1)*1+1*(r-1)=2*r-2 := by grind

theorem telescope (r h d m e t : Rat) :
    (r+m*t)*e-t*d=r*(e-t*h)+t*(r*h-d+m*e) := by grind

theorem discriminant (m a : Rat) :
  (1+m*a^2)^2-(1+m^2*a^2)*a^2=1+(2*m-1)*a^2 := by grind

theorem budget : (319:Nat)*72=8*(2870+1) := by decide
theorem inverse : (450:Nat)^2*(2870^2+2*2870+4)<451^2*2870^2 := by decide
theorem first : (451:Nat)^2*2870^4=13800050341995610000 := by decide
theorem small : (3410572456:Nat)*2199288>3626795^2 := by decide
theorem expanded : (3417727189:Nat)*3156088>4252317^2 := by decide

end AngularPairs
