import Std
namespace SeamMotion
open Std Lean.Grind

theorem firstPlane (a b : Rat) :
    4 * ((4*(1-a)-(1-b))/15) + (4*(1-b)-(1-a))/15 + a = 1 := by grind
theorem secondPlane (a b : Rat) :
    (4*(1-a)-(1-b))/15 + 4*((4*(1-b)-(1-a))/15) + b = 1 := by grind
theorem interior (x : Rat) : 4*((1-x)/4)+x=1 := by grind
theorem lastPlane : 4*(1/4:Rat)=1 := by grind
theorem exponent (l : Rat) : (l-1/4)/5*l^2/4=(4*l-1)*l^2/80 := by grind
theorem firstBox : ((4*12-1)*12^2/80:Rat)=423/5 := by grind
theorem secondBox : ((4*24-1)*24^2/80:Rat)=684 := by grind
theorem catalanGrowth (x n : Rat) :
    (4*(n+1)+6)*x-((n+1)+3)-((4*n+6)*x-(n+3)) = 4*x-1 := by grind
theorem flip (u v : Rat) : (u-v)^2+4*u*v=(u+v)^2 := by grind
theorem posterior (b : Rat) : 1-(1-2*b)^2=4*b*(1-b) := by grind
theorem forkFour (a b c d : Rat) :
   ((1-a*b)*(1-c*d)+(1-a*c)*(1-b*d)+(1-a*d)*(1-b*c))/3=
      1-2*((a*b+a*c+a*d+b*c+b*d+c*d)/6)+a*b*c*d := by grind
theorem unpack (a b : Rat) :
    1-(3/2)*(1-a)+(1-2*a+b)/2=(a+b)/2 := by grind
theorem envelope (t s : Rat) :
    2*s^3*t-3*s^2*t^2+t^4=t*(t-s)^2*(t+2*s) := by grind
theorem sharper (x y : Rat) :
    4*x^3-y*(3*x-y)^2=(x-y)^2*(4*x-y) := by grind
theorem tangent (a d h : Rat) :
    a*(1-d/2)+h-a= -d/2+(1-a)*d/2+h := by grind
theorem telescope (v x : Rat) :
    1-v^2+(v^2-(1-x)^2)=x*(2-x) := by grind
theorem quadratic (x d w : Rat) :
    (x-d/2)^2-x*(2-x)*w=(1+w)*x^2-(d+2*w)*x+d^2/4 := by grind
theorem resolvent (t s : Rat) :
    (s+t)^2-(s-t)^2=4*t*s := by grind
theorem contraction (r d : Rat) :
    (d*(1+r)-d*(1-r))^2*(1-r^2)=4*d^2*r^2*(1+r)*(1-r) := by grind
theorem displacement (x y r : Rat) :
    (x-y)^2+2*(x-y)*(y-r)+(y-r)^2=(x-r)^2 := by grind
theorem budget : 2*(3158/100000:Rat)*(1-3158/100000)=611654072/10000000000 := by grind
theorem fine : 2*(32217/1000000:Rat)*(1-32217/1000000)=62358129822/1000000000000 := by grind
end SeamMotion
