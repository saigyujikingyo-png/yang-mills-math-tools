import Std
namespace SeedEnvelope
open Std Lean.Grind

theorem step (x c t : Rat) :
    (1+t)*(x-c*t)-x=t*(x-c*(1+t)) := by grind

theorem tail (x y c : Rat) :
    (x-c*(1+y))+c*y=x-c := by grind

theorem growth (l c n r : Rat) :
    c+(l-c*(1+n))*r=l+(r-1)*(l-c)-r*c*n := by grind

theorem score (x y : Rat) :
    96*(x-y)=2*(48*x)-96*y := by grind

theorem pureWeight (x y p : Rat) :
    2*x*p-y*p=p*(2*x-y) := by grind

theorem cap (p e : Rat) :
    1-(p-e)=(1-p)+e := by grind

theorem net (p u : Rat) :
    1000000*(1-p)-890000*(1-u)-3968=106032-1000000*p+890000*u := by grind

theorem charge (x y u v : Rat) :
    (x-y)*(v-u)=(x*v-y*v)-(x*u-y*u) := by grind

theorem ratio (x : Rat) :
    (1+x)^2-(1+x^2)=2*x := by grind

theorem release (x u q w : Rat) :
    x*(u-q)-3*(w+x*q)=x*u-4*x*q-3*w := by grind

theorem pool : (23:Nat)^4*2 < 4*20^4 := by decide
theorem point : (40:Nat)^2+1=1601 := by decide

end SeedEnvelope
