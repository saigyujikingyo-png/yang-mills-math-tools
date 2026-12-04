import Std

namespace SixStrip
open Std Lean.Grind

theorem farSplit (q h : Rat) : q-h/2=(q-h/16)-(7/16)*h := by grind
theorem nearSplit (q h : Rat) : q-h/2=(q-h/4)-h/4 := by grind

theorem crossed (a b d u v w : Rat) :
    (a-44*b+256*d)*(u-44*v+256*w)=
    a*u-44*(a*v+b*u)+256*(a*w+d*u)+1936*b*v-11264*(b*w+d*v)+65536*d*w := by grind

theorem oldDirection (u h k g : Rat) : (g*u-h*k)^2=g^2*u^2-2*g*u*h*k+h^2*k^2 := by grind
theorem gramRemainder (a b h k g u : Rat) :
    (g*a-h^2)*(g*b-k^2)-(g*u-h*k)^2=
    g*(g*(a*b-u^2)-a*k^2-b*h^2+2*u*h*k) := by grind
theorem independentSquare (a b c : Rat) :
    ((a+b+c)^2-(a^2+b^2+c^2))/6=(a*b+a*c+b*c)/3 := by grind

theorem primaryRisk : (15/1000+125/10000+5/1000+5/1000+
    4/1000+25/10000+25/10000 : Rat)=465/10000 := by grind
theorem secondaryRisk : (465/10000+5/1000+5/1000 : Rat)=565/10000 := by grind
theorem noOneStepRoundingLoss : (797/1000 : Rat)^6 > 256/1000 := by native_decide
theorem shortPurity : ((1+(256/1000)^2)/(1+256/1000)^2 : Rat)<675653956/1000000000 := by native_decide
end SixStrip
