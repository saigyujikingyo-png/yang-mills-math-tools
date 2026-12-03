import Std
namespace CurrentBand
open Std Lean.Grind
set_option maxHeartbeats 1500000

theorem martingale (g₁ g₂ u₁ u₂ : Rat) :
    (g₁-u₁)*(g₂-u₂) = g₁*g₂-g₁*u₂-u₁*g₂+u₁*u₂ := by grind

theorem schur (a b c x y : Rat) :
    b*(c*x^2+2*a*x*y+b*y^2) = (b*c-a^2)*x^2+(a*x+b*y)^2 := by grind

theorem oldCost (d b a : Rat) (h : 2*a≤d) (k : b≤a) :
    d≤2*(d-b) := by grind

theorem gain (a b c : Rat) : a^2-2*b*c+c^2 = (a^2-b^2)+(b-c)^2 := by grind
theorem twoEnd (x y : Rat) : (x+y)^2+(x-y)^2=2*(x^2+y^2) := by grind

theorem addPath (n a b c : Rat) :
    (n+1)*(a+c^2)-(b+c)^2-(n*a-b^2) = a-2*b*c+n*c^2 := by grind

theorem radial (b u l : Rat) :
    b*(1-2*l*u+l^2)+2*l^2 = b-2*l*b*u+(b+2)*l^2 := by grind

theorem completeRadial (b u l : Rat) :
    (b+2)*(b*(1-2*l*u+l^2)+2*l^2) =
      b*(b+2)-(b*u)^2+((b+2)*l-b*u)^2 := by grind

theorem threeLeg : (1:Rat)+5*(2*(5/16)^2+(6/16)^2)+2*(5/16)^2=23/8 := by decide +kernel
theorem bothSides : 2*(4*(9:Rat)/8+2*24/23+1)=349/23 := by decide +kernel
theorem weighted : (92:Rat)-349/23=1767/23 := by decide +kernel
theorem whole : (104:Rat)-349/23=2043/23 := by decide +kernel
theorem mixed : (24:Rat)/2+64/3+64/4=12+64/3+16 := by decide +kernel
theorem floor2 : (2:Rat)/(4+4/(6+4/(8+4/10)))=68/157 := by decide +kernel

theorem phase (x y z : Rat) :
    (x-y)^2-(x-z)^2=(z-y)*(2*x-y-z) := by grind
theorem halfWeight (x : Rat) : (1+x)-2*x=1-x := by grind
theorem delay (x z : Rat) : (1-x)*(1+x)*z= (1-x^2)*z := by grind
theorem telescope (x y z : Rat) : (x-y)+(y-z)=x-z := by grind
theorem ratioWeight (x y : Rat) : (1-x*y)-(1-x)=x*(1-y) := by grind
theorem crossShift (x y z w : Rat) :
    (x-y)-(z-w) = (x-z)-(y-w) := by grind

theorem bochner (u j t : Rat) :
    j^2-j*(u+j-t)/2=(j^2-u*j+j*t)/2 := by grind
theorem unitShift (x : Rat) : (x-1)^2+2*x-1=x^2 := by grind
theorem gaussianTrace : (12:Rat)+2*(14143/10000)<(386/100)^2 := by decide +kernel
theorem noiseConstant :
    (2:Rat)*(386/100)*(291/100)*(4/3)*(18613/10000)*(22/7)*(14143/10000)/(13862/10000)<180 := by decide +kernel
theorem originalConstant :
    (2:Rat)*(16/9)*(14143/10000)*30*(19/10)*(291/100)*(4/3)*(18613/10000)*(22/7)*(14143/10000)/(13862/10000)<6700 := by decide +kernel
theorem separation : 8*(1818:Rat)/1000/(1-63/100)<40 := by decide +kernel
theorem fourPower : (18613:Rat)^4>12*(10000:Rat)^4 := by decide +kernel
theorem squaredArc : (6:Rat)^2*(1-1/4-1/64)>5^2 := by decide +kernel
end CurrentBand
