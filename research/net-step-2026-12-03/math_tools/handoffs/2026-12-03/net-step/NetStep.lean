import Std
namespace NetStep
open Std Lean.Grind
set_option maxHeartbeats 1000000

theorem excess (t s : Rat) : (1-t)*s+t*s=s := by grind

theorem powerInduction (x y a b : Rat) :
    a+x*y-(b+1)*x*y=(a-b*y)+b*y*(1-x) := by grind

theorem coarseDifference (x y b : Rat) :
    (b*(1-x)+x)*(1-y)-b*(1-x)=x*(1-y)-b*y*(1-x) := by grind

theorem dualScale (m k a t : Rat) :
    2*t*m-t^2*(k+a)=t*(2*m-k)+t*(1-t)*k-t^2*a := by grind

theorem squareRootBound (u v : Rat) :
    1-(1-u)^2 - (1-v^2) = (v-(1-u))*(v+(1-u)) := by grind

theorem maximizing (e k a t : Rat) :
    (e+k)^2-4*(a+k)*(t*e+t*(1-t)*k-t^2*a)=(e+k-2*t*(a+k))^2 := by grind

theorem endpoint (e k a : Rat) :
    (e+k)^2-4*(a+k)*(e-a)=(e-k-2*a)^2 := by grind

theorem blindUnit (w t : Rat) :
    (1+w)*(2*t-t^2*(1+w))=1-(1-t*(1+w))^2 := by grind

theorem slowColumn (x y : Rat) :
    (1-x*y)-(1-y)=(1-x)*y := by grind

theorem endpointWeight (p q : Rat) :
    2*p-p^2-q^2 = 1-(1-p)^2-q^2 := by grind

end NetStep
