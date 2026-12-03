import Std
namespace LoopScore
open Std Lean.Grind

theorem tangent (x y : Rat) :
    3*x^2 - (3*x-3*(y-x))*y = 3*(x-y)^2 := by grind

theorem completing (q a : Rat) :
    (60*q+4)*(q*(16*a^2+10*(1/2-2*a)^2+2*(2*a+(1/2-2*a))^2+4*a^2)
      +4*a^2-3*q)+100*q^2=((60*q+4)*a-10*q)^2 := by grind

theorem plaque_root (p b : Rat) :
    (3*b*p+2)^2-(9*b^2+4)=3*b*(4*p-3*b*(1-p^2)) := by grind

theorem Hessian (l : Rat) : (2*l)^2*2*2=16*l^2 := by grind

theorem opp (a b c d : Rat) :
    2*(a^2+b^2)- (a-b)^2=(a+b)^2 ∧
    (c-d)^2=c^2+d^2-2*c*d := by grind

theorem mixed (b l m d : Rat) :
    4*b*(2-d-4*l*m+2*l^2)+4*b*(2-d)=8*b*(2-d-2*l*m+l^2) := by grind

theorem centered (u p : Rat) :
    1-2*u*p+u^2=1-u^2-2*u*(p-u) := by grind

theorem radial (l m b : Rat) :
    8*b*(1-2*l*m+l^2)+16*l^2=8*b-16*l*m*b+8*(b+2)*l^2 := by grind

theorem measure (x : Rat) :
    (1-x^2)^2=x*(1-x)*(1-x^2)+(1-x)*(1-x^2) := by grind

theorem timepair (x y : Rat) :
    (x-y)*(x+y)=x^2-y^2 := by grind

theorem bad32 : 8*32*(1-(3:Rat)/64)^2=3721/16 ∧ (3721:Rat)/16>216 := by decide +kernel

theorem tail : 136+(92:Rat)/20+128/400-108*20/(9+8*20)<131 := by decide +kernel

theorem budget : (19:Rat)/486/(263/2+19/486)=19/63928 := by decide +kernel

theorem limits : (298335320794:Rat)/1000000000<299 ∧
    (297886153953:Rat)/1000000000<298 ∧
    (131450964741:Rat)/1000000000<263/2 := by decide +kernel

end LoopScore
