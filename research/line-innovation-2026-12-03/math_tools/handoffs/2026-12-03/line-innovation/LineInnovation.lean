import Std
namespace LineInnovation
open Std Lean.Grind
set_option maxHeartbeats 1600000

theorem cubic (x : Rat) :
    1-(1-3*x)*(12*x-1)^2=3*x*(12*x-3)^2 := by grind
theorem tailShift (t : Rat) :
    3*(t+3/4)*(12*(t+3/4)-3)^2-81=432*t^3+756*t^2+432*t := by grind
theorem signed (a b c d : Rat) :
    (a-3*b)-24*(b-3*c)+144*(c-3*d)=a-27*b+216*c-432*d := by grind
theorem tailFour : (1-2*(1847163509251:Rat)/(4*10^14))/81 < 122316566/10^10 := by decide +kernel
theorem tailSix : (1-2*(1897616081801:Rat)/(6*10^14))/81 < 122675879/10^10 := by decide +kernel
theorem extraThermal (a b h x : Rat) :
    b*(a+h)^2-a^2*(b+x)=2*a*b*h+b*h^2-a^2*x := by grind
theorem lower4 : (1+(43/100:Rat)^2)<(58/100)*(1+43/100)^2 := by decide +kernel
theorem lower6 : (1+(27/100:Rat)^2)<(67/100)*(1+27/100)^2 := by decide +kernel
theorem orbit4 : 1+6*(6944475950/10^10:Rat)^16 < 58/100*(1+6*(6944475950/10^10)^8)^2 := by decide +kernel
theorem orbit6 : 1+6*(5793692768/10^10:Rat)^12 < 67/100*(1+6*(5793692768/10^10)^6)^2 := by decide +kernel
theorem center (a b : Rat) : (1+a*b)-(a+b)=(1-a)*(1-b) := by grind
theorem fold (p z : Rat) :
    (1-p*z) - p*(1-z)=1-p := by grind
theorem reflected (x y u : Rat) :
    (x-u)*(y-u)=x*y-u*(x+y)+u^2 := by grind
theorem cost (p q s : Rat) :
    p^2+2*p*q*s+q^2*s^2=(p+q*s)^2 := by grind
theorem projOld (x y t : Rat) :
    t^2*x^2-2*t*x*y+y^2=(t*x-y)^2 := by grind
theorem unexplained (x y : Rat) :
    x^2-(2*x*y-y^2)=(x-y)^2 := by grind
theorem relative (s r e : Rat) :
    (1-s)*(r-e)-(r-(s+(1-s)*e))=s*(1-r) := by grind
theorem area (x y c s : Rat) :
    (x*c-y*s)^2+(x*s+y*c)^2=(x^2+y^2)*(c^2+s^2) := by grind
theorem lowerVertex :
    (323539253888:Nat)*17146846 =
    1024384914^2+4498313309341649852 := by decide
theorem rawVertex :
    (320337667765:Nat)*8646196 < 12090699119^2 := by decide
theorem radial (r : Rat) :
    9*(4+r+16/9+5*r^2/3)-3*(4+r)*(3+2*r)=(3*r-4)^2 := by grind
theorem trans4 (r : Rat) :
    4*(6*(8+r)+r^2)-3*(4+r)*(8+r)=(r-6)^2+60 := by grind
theorem envelope (s : Rat) :
    700*(2+s)^2-(9*(4+6*(2+s))+16)*(4+6*(2+s))-60*(2+s)^2 =
      316*s^2+736*s := by grind
theorem parallel : (9/700:Rat)/8=9/5600 := by decide +kernel
theorem orientations : (9/5600:Rat)/6=3/11200 := by decide +kernel
theorem diffNorm (x y : Rat) :
    ((x-y)/2)^2=(x^2-2*x*y+y^2)/4 := by grind
theorem past (x t : Rat) :
    (1+x)^2*t*(1-x)-(1-x^2)*t=x*(1-x^2)*t := by grind
theorem prefixCost (a b : Rat) :
    2*(a^2+b^2)-(a-b)^2=(a+b)^2 := by grind
theorem trialOne : (1/384:Rat)+(1-1/384)/1024=1407/393216 := by decide +kernel
theorem wallWeight : 1/(1/384:Rat)-1=383 := by decide +kernel
end LineInnovation
