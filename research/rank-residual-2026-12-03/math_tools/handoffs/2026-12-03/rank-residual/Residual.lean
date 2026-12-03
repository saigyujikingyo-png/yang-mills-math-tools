import Std
namespace RankResidual
open Std Lean.Grind

theorem correctedSquare (a d : Rat) :
 (a-d)^2=d*(1-a)^2+(1-d)*a^2-d*(1-d) := by grind
theorem lowSide (a d : Rat) :
 d^2+(1-2*d)*a^2-(a-d)^2=2*d*a*(1-a) := by grind
theorem highSide (a d : Rat) :
 (1-d)^2+(2*d-1)*(1-a)^2-(a-d)^2=2*(1-d)*a*(1-a) := by grind
theorem chooseD (u q d : Rat) :
 d*q+(1-d)*u-d*(1-d)=u-(1+u-q)^2/4+(d-(1+u-q)/2)^2 := by grind
theorem intervalHalf (u : Rat) :
 u*(1-u)=1/4-(1/2-u)^2 := by grind
theorem branch (s t : Rat) : (s^2+t^2)/2-s*t=(s-t)^2/2 := by grind
theorem signFlip (a : Rat) : (1+a^2)-2*a=(1-a)^2 := by grind
theorem sameStart (p u v : Rat) :
 p*u^2+(1-p)*v^2-(p*u+(1-p)*v)^2=p*(1-p)*(u-v)^2 := by grind
theorem missingNormal (a b c : Rat) :
 a*b*c^2=(a*c)*(b*c) := by grind
theorem noFloor : (4:Nat)*3>9 := by decide
theorem rootShift (r m n : Nat) (h : 2*r≤m) (e : n≥r) :
 m+n-r≥m := by omega
theorem oneSpectator (x a b : Rat) (h:a+b=1) : x*a+x*b=x := by grind
theorem oddPair (a b c d : Rat) :
 (a-b)^2*(c-d)^2=(a*c-a*d-b*c+b*d)^2 := by grind
theorem reflected (a b c d t : Rat) :
 a-d-2*t*(b-c)+t^2*(a-d)=(1+t^2)*(a-d)-2*t*(b-c) := by grind
theorem witness (x y a : Rat) : x^2-(2*a*x*y-a^2*y^2)=(x-a*y)^2 := by grind
theorem six (a b c d : Rat) :
 7*c/8-d-((b-c)/24-a/2304-c/8)
 =c-d-2*(1/48)*(b-c)+(1/48)^2*(a-d)+d/2304 := by grind
theorem optimal (a b c d t : Rat) :
 (a-d)*(c-d-2*t*(b-c)+t^2*(a-d))=
 (a-d)*(c-d)-(b-c)^2+(t*(a-d)-(b-c))^2 := by grind
theorem hyperbolic1 (v : Rat) :
 (2*v^2-1)-v=(2*v+1)*(v-1) := by grind
theorem hyperbolic2 (v : Rat) :
 4*v^3-3*v-1=(2*v+1)^2*(v-1) := by grind
theorem trial (a b c : Rat) :
 c-(c-2*(1/32)*b+(1/32)^2*a)=b/16-a/1024 := by grind
theorem oldTrial (a b c : Rat) :
 c-2*(1/8)*b+(1/8)^2*a=c-b/4+a/64 := by grind
theorem floor (a b c t : Rat) :
 c*(c-2*t*b+t^2*a)-(c-t*b)^2=t^2*(a*c-b^2) := by grind
theorem volume : 15*15>6*6*6 := by decide
theorem payThreshold (a b : Rat) :
 a^2*b^2-216*b^4=b^2*(a-15*b)*(a+15*b)+9*b^4 := by grind
theorem symmetric (t a b : Rat) :
 t^2*(a^2+b^2)-2*t^2*a*b=t^2*(a-b)^2 := by grind
theorem filtered (x : Rat) :
 3*x*(1-x)^2+3*x^2*(1-x)+x^3=3*x-3*x^2+x^3 := by grind
theorem parityGuard (x : Rat) : x^2-(2*x-1)=(x-1)^2 := by grind
theorem hotCold : 32*64+64*96=8192 := by decide
end RankResidual
