import Std
namespace BoostTrial
open Std Lean.Grind
set_option maxHeartbeats 1800000

theorem sameArm (c₀ c₁ c₂ a : Rat) :
    -a*c₀+(1+a)*c₁-c₂=(c₁-c₂)-a*(c₀-c₁) := by grind

theorem oppositeArm (c₁ c₂ c₃ a : Rat) (h : a*(c₁-c₂)=c₂-c₃) :
    -a*c₁+(1+a)*c₂-c₃=0 := by grind

theorem sameSign (s₀ s₁ s₂ a : Rat) (h : a*s₁=s₂) :
    s₁*(s₁-a*s₀)= -(s₀*s₂-s₁^2) := by grind

theorem reflectionSquare (x a : Rat) :
    x*(1-x)*(x-a)^2-x*(1-x)^2*(x-a)^2=x^2*(1-x)*(x-a)^2 := by grind

theorem pair (a b c : Rat) : a*(b-a)+a*(c-b)=a*(c-a) := by grind

theorem crossZero (a b c d : Rat) :
    a*(b*d-c*c)+b*(b*c-a*d)+c*(a*c-b*b)=0 := by grind

theorem crossOne (a b c d : Rat) :
    b*(b*d-c*c)+c*(b*c-a*d)+d*(a*c-b*b)=0 := by grind

theorem crossTwo (a b c d e : Rat) :
    c*(b*d-c*c)+d*(b*c-a*d)+e*(a*c-b*b)=
    a*c*e+2*b*c*d-a*d^2-b^2*e-c^3 := by grind

theorem fixedLoss (x : Rat) : (1-x)-(1-x)^2=x*(1-x) := by grind

theorem zeroDir (x : Rat) : (4*x-1)*(2*x-1)=8*x^2-6*x+1 := by grind

theorem normalPlus (n b f g : Rat) :
    (b^2+n*(n+2)+n)*f-(3+n)*g=b^2*f-(n+3)*(g-n*f) := by grind

theorem normalMinus (n b f g : Rat) :
    (b^2+n*(n+2)-(n+2))*f+(n-1)*g=b^2*f+(n-1)*(g+(n+2)*f) := by grind

theorem leading (n b f g : Rat) :
    (n*f+b*g)+(n+2)*f=2*(n+1)*f+b*g := by grind

theorem heatGeometry (t h r : Rat) :
    t^2+4*t*r^2-(t+h)^2=t*(4*r^2-2*h)-h^2 := by grind

theorem corner (a b : Rat) : 1+a*b-(a+b)=(1-a)*(1-b) := by grind

theorem wave (x y a : Rat) :
    2*x*y-x^2-a*y^2=(1-a)*y^2-(x-y)^2 := by grind

theorem twoBranch (g a b : Rat) :
    (g+a)*(g+b)+(g-a)*(g-b)=2*(g^2+a*b) := by grind

theorem quarter :
    (40*(2:Rat)^2)*5=800 := by decide +kernel

theorem eps : ((3:Rat)/484-4*(1/44)^2)/44=1/10648 := by decide +kernel

theorem jet : (2048:Rat)/88=256/11 := by decide +kernel

theorem aperture : (8:Rat)^18<16*7^18 := by decide +kernel

theorem excluded : 4*((4:Rat)/11-7/64)^2>15/64 := by decide +kernel

theorem tails : (4:Rat)^2<(8/3)^2*3 := by decide +kernel

theorem folded : ((2:Rat)*(2/3)*(4/5)*(6/7)*(8/9))/(2*(35/128))=
    16384/11025 := by decide +kernel

theorem oldPrice : (1:Rat)/2-(355/226+16384/11025)/(4*(1073741824/134008875))=
    392750814303/970662608896 := by decide +kernel

theorem improved : (392750814303:Rat)/970662608896>40462/100000 := by decide +kernel

end BoostTrial
