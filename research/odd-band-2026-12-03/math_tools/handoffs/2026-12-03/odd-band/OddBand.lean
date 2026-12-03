import Std
namespace OddBand
open Std Lean.Grind

theorem transpose (p q r s : Rat) :
  2*(2*p-q)-2*(2*p-r)+(2*q-s)=2*r-s := by grind

theorem pairSquare (x y : Rat) :
  (x^2+y^2)^2 - (x^4+y^4)=2*(x*y)^2 := by grind

theorem purityLoss (s d : Rat) :
  2*d-(2*s^2-(1-s)^2)=(1-s)^2-2*(s^2-d) := by grind

theorem ratioChange (u : Rat) :
  (1+u)^2*2-(2-u^2)=4*u+3*u^2 := by grind

def f (x : Rat) := x^2/(2-x^2)
def g (x : Rat) := (4*x+3*x^2)/(2-x^2)
def step (x : Rat) := f (g (g (g x)))

theorem iterateGain : step (1/75)*75 < 1/2 ∧
    step (1/43)*43 < 99/100 := by decide +kernel

theorem fourthConstant : (4:Nat)*(9^4-2^4)=7*3740 := by decide +kernel

theorem changeThreshold : (75:Rat)/76=1-1/76 ∧
  (75:Rat)/76>43/44 := by decide +kernel

theorem compressed : (199:Rat)^2*76>200^2*75 := by decide +kernel

theorem gramCross (u v x y : Rat) :
  (u*x-v*y)^2+(u*y+v*x)^2=(u^2+v^2)*(x^2+y^2) := by grind

theorem mirrored (a b c : Rat) :
  (b-c*a)^2=b^2-2*c*a*b+c^2*a^2 := by grind

theorem asymmetric (t d : Rat) :
  (t-1-(1-2*d)*(1+t))^2=4*(1-2*d*(1+t)+d^2*(1+t)^2) := by grind

theorem subtractMean (x y a b : Rat) :
  (a^2+b^2)*(x^2+y^2)-(a*x+b*y)^2=(b*x-a*y)^2 := by grind

theorem twoSided (a b c d : Rat) :
  (a^2+b^2)*(c^2+d^2)-(a*c+b*d)^2=(a*d-b*c)^2 := by grind

theorem fourthBridge (x y u v : Rat) :
  (x^2*v^2+y^2*u^2)-2*x*y*u*v=(x*v-y*u)^2 := by grind

theorem mask (x q : Rat) :
  (q-x)*(1-x)^2=q-(1+2*q)*x+(2+q)*x^2-x^3 := by grind

theorem reciprocalWrap (q v : Rat) :
  (1-q^2)*(1-v)^2=(1-q)*(1+q)*(1-v)*(1-v) := by grind

theorem firstOrder (f g q : Rat) :
  (f-q*g)^2+(g-q*f)^2=(1+q^2)*(f^2+g^2)-4*q*f*g := by grind

theorem score (b a c : Rat) :
  b^2-c*(2*a*b-c*a^2)=(b-a*c)^2 := by grind

theorem radial (u : Rat) :
  (1-u)*(1-u+u^2/2)=1-2*u+3*u^2/2-u^3/2 := by grind

theorem taylorBounds :
  (380493828824:Rat)/10^12+45561/10^12 < 380494/10^6 ∧
  (599684861:Rat)/10^9 < 3/5 := by decide +kernel

theorem sevenStep :
  (113157350328144993584943512:Rat)/71797174609006471733362881 *
    (380493828824+45561)/10^12 < 599685/10^6 := by decide +kernel

def chi (x : Rat) := 1-32*x+160*x^2-256*x^3+128*x^4
theorem missingArc :
  let x : Rat := 3/5
  (chi x+x^9*chi (1/x))/((1+x)*(1+x^8))=647881/397186 ∧
  (647881:Rat)/397186 > 1 := by decide +kernel

theorem envelope : (27:Rat)^3<5*16^3 := by decide +kernel

theorem exactEdge (t : Rat) :
  (1-t)^2-5*t*(1-t)^2=1-7*t+11*t^2-5*t^3 := by grind

end OddBand
