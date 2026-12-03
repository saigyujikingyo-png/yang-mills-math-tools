import Std
namespace FaceNoise
open Std Lean.Grind

theorem spherical (r d a b h : Rat) (p : d=a+b) (e : h=a-b) :
    r^2 * (d^2+h^2)=2*r^2*(a^2+b^2) := by grind

theorem geomPotential (a b : Rat) :
    (a^2+b^2)/2-((a+b)/2)^2=(a-b)^2/4 := by grind

theorem klPotential (a b : Rat) : a^2-2*a*b+b^2=(a-b)^2 := by grind

theorem logMiddle (a b r : Rat) (h : 2*r=a+b) :
    (r-a)^2+(r-b)^2=(a-b)^2/2 := by grind

theorem updateLow (g d h t : Rat)
    (a : d ≤ t*g) (b : g=d+h) : (1-t)*g ≤ h := by grind

theorem cutoff (a b i h d t : Rat) (p : b ≤ t*a)
    (q : h ≤ d) (r : a=b+i+h) : (1-t)*a ≤ i+d := by grind

theorem allocated (a b c d : Rat) (p : b ≤ a)
    (q : c ≤ d) : b+c ≤ a+d := by grind

theorem highAngle (b r d : Rat) (h : 8*r*d=(12*b)^2) :
    r*d=18*b^2 := by grind

theorem highEntropy (b r d : Rat) (h : 2*r*d=(12*b)^2) :
    r*(d+d)=144*b^2 := by grind

theorem weakBound : (64:Rat)/(8*64^2*4^4)=1/131072 := by grind

theorem coefficient (x : Rat) :
    ((x/64)^2/4^4)*64/8=x^2/131072 := by grind

theorem productError (x y : Rat) : 1-x*y=(1-x)+x*(1-y) := by grind

theorem polar (d r u v : Rat) (e : u+v=d)
    (p : d=4*r) : u^2-v^2=4*r*(u-v) := by grind

theorem paired (x y h : Rat) (e : h^2=x*y) :
     (x+h)*(y+h)=h*(x+y+2*h) := by grind

theorem contrast (a b c : Rat) :
    (a-b)^2+(a-c)^2=2*(a-(b+c)/2)^2+(b-c)^2/2 := by grind

theorem normalizer (x s : Rat) (q : x=s^2/4) :
    1+2*x+x^2=(1+s^2/4)^2 := by grind

theorem heatRoot : 750^4 ≤ (384:Rat)*10^9 := by grind

theorem heatTail : (3:Rat)/52 < 1/16 := by grind

end FaceNoise
