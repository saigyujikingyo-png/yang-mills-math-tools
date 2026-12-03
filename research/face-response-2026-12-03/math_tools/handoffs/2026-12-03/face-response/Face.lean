import Std
namespace FaceResponse
open Std Lean.Grind

theorem radial (b r p : Rat) :
 (2*b+3)*(2*b*r^2+3*(r-p)^2)-6*b*p^2=((2*b+3)*r-3*p)^2 := by grind

theorem chaos (p t : Rat) :
 6*(2+p)+4*t*(7-p)+t^2*(20+p)=12+28*t+20*t^2+(6-4*t+t^2)*p := by grind

theorem positive (t : Rat) : 6-4*t+t^2=(t-2)^2+2 := by grind

theorem slip (x y : Rat) : (x-y)^2-(x-y)*(x+y) = 2*y*(y-x) := by grind

theorem temporal (x : Rat) : x^2*(1-x^2)^2=x^2-2*x^4+x^6 := by grind

theorem dTwo (x : Rat) :
 8-54*x*(1-x)^2 = (3*x-1)^2*(8-6*x) := by grind

theorem mixed (d a u : Rat) (h : d=a+u) : d^2=a*(d+u)+u^2 := by grind

theorem signed (j c t : Rat) : j^2-c*(2*t*j-t^2*c)=(j-t*c)^2 := by grind

theorem sweep (n q r : Rat) : (n-q)+(q-r)=n-r := by grind

theorem norm (v x w u : Rat) :
 (v-2*u*x+u^2*w)*w=(v*w-x^2)+(x-u*w)^2 := by grind

theorem folded (x y : Rat) : (1-x*y)^2-(x-y)^2=(1-x^2)*(1-y^2) := by grind

theorem order (j r : Rat) :
 j*(j-1)-2*(2*r-1)*(j-r)=(j-2*r)*(j-2*r+1) := by grind

theorem pair (j r : Rat) :
 r*(r+1)-2*r*j+j*(j-1)=(j-r)*(j-r-1) := by grind

theorem correction (b : Rat) :
 107*(b+2)*b^2+196*b^2-184*b*(b+2)-256*(b+2)=(b-2)*(107*b^2+440*b+256) := by grind

theorem sign32 : (8:Rat)*32*(1-3/64)^2=3721/16 := by decide +kernel
theorem threshold : (1203:Rat)/25/4=1203/100 := by decide +kernel
theorem firstBox : (2028515:Rat)/100000000/(6008518/100000)<337607/1000000000 := by decide +kernel
theorem secondBox : (1820387:Rat)/100000000/(6008518/100000)<302969/1000000000 := by decide +kernel
theorem optimal : (9/25:Rat)^2/(81/625)=1 := by decide +kernel
theorem ordered : (2:Rat)*9/25-81/625=369/625 := by decide +kernel
end FaceResponse
