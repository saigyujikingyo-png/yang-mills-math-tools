import Std
namespace WindowCut
open Std Lean.Grind
set_option maxHeartbeats 1500000

theorem twoRows (a b c d s t : Rat) :
    (s*a^2+t*c^2)*(s*b^2+t*d^2)-(s*a*b+t*c*d)^2 = s*t*(a*d-b*c)^2 := by grind

theorem pairUpper (x y r v w : Rat) (h : 2*r ≤ x*(v+w))
    (k : v+w-2*r ≤ y) : (1-x)*(v+w) ≤ y := by grind

theorem pairAbsolute (c r d v w : Rat) (h : r ≤ c)
    (k : v+w-2*r ≤ d) : v+w ≤ d+2*c := by grind

theorem splitWindows (a b : Rat) : 2*(a^2+b^2)-(a+b)^2=(a-b)^2 := by grind
theorem signedDifference (a b c d : Rat) :
    (a-b)*(c-d)=a*c+b*d-a*d-b*c := by grind

theorem timeMin (a b c d : Rat) : a*b-c*d=(a-c)*b+c*(b-d) := by grind

theorem noise (x y u v : Rat) :
    (x+y-u-v)^2+(x-y-u+v)^2=2*(x-u)^2+2*(y-v)^2 := by grind

theorem signedPair (a b c d : Rat) :
    2*(a*b+c*d)-(a+c)*(b+d) = (a-c)*(b-d) := by grind

theorem projectedCost (g h m : Rat) :
    (g-h)^2=(g-m)^2+(m-h)^2+2*(g-m)*(m-h) := by grind

theorem overlap (a b c d : Rat) :
    (a*b+c*d)^2+(a*d-b*c)^2=(a^2+c^2)*(b^2+d^2) := by grind

theorem charge (z x p : Rat) : 2*z*x-x^2-p*z^2=(1-p)*z^2-(z-x)^2 := by grind

theorem deficit (t b : Rat) :
    b*(1-b^2*t^2)-(1+b)*b*(1-b)*t^2 = b*(1-t^2) := by grind

theorem signProduct (a b s t : Rat) :
    (a*s+b*t)^2=a^2*s^2+2*a*b*s*t+b^2*t^2 := by grind

theorem intervalRank (x y t : Rat) :
    (x+y)*(x+y+t)- (x+y)^2 = (x+y)*t := by grind

theorem lag (u : Rat) : 1+u^2-2*u=(1-u)^2 := by grind

theorem pressure : (1:Rat)/2-3/2*(3/10)=1/20 := by decide +kernel
theorem cutoff : (2:Rat)*(1-2/7)=10/7 := by decide +kernel
theorem chargeScale : (2:Rat)-4*(7/16)=1/4 := by decide +kernel
theorem angularNorm :
    (2:Rat)*(2/3)*(4/5)*(6/7)*(8/9)*(10/11)*(12/13)*(14/15)*(16/17)
    =65536/109395 := by decide +kernel
theorem oddNorm : (1:Rat)/2*(3/4)*(5/6)*(7/8)=35/128 := by decide +kernel
theorem freq : (65536:Rat)/109395/(35/128)^2=1073741824/134008875 := by decide +kernel
theorem evenCosts : (2:Rat)/(1+41/50)=100/91 ∧ (2:Rat)/(1-41/50)=100/9 := by decide +kernel
theorem floor : (28646968320995927861403:Rat)/95420416000000000000000 > 3002/10000 :=
    by decide +kernel
theorem price : (1:Rat)-3002/10000=3499/5000 := by decide +kernel
theorem improved : (749:Rat)/1000-3499/5000=492/10000 := by decide +kernel
theorem massless : (267:Rat)^9*100000000000000 > (268:Rat)^9*96687480204159 :=
    by decide +kernel

end WindowCut
