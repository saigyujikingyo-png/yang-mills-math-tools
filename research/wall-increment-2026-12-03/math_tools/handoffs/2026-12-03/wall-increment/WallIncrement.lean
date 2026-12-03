import Std
namespace WallIncrement
open Std Lean.Grind
set_option maxHeartbeats 1600000

theorem orth (x y a b : Rat) :
    (x*y-a*b)^2-(x^2-a^2)*(y^2-b^2)=(x*b-y*a)^2 := by grind
theorem common (m u t : Rat) :
    m^2-u*(2*t*m-t^2*u)=(m-u*t)^2 := by grind
theorem normalize (v f b a : Rat) :
    (f-a)*(v-b)-(f-b)*(v-a)=(b-a)*(v-f) := by grind
theorem piFee : (68943048:Rat)-48779433=20163615 := by decide +kernel
theorem piCost : (48779433:Rat)*100>70*68943048 := by decide +kernel
theorem linOld (a b f g y z : Rat) :
    (a+y*f)*(b+z*g)-a*b=a*z*g+b*y*f+y*z*f*g := by grind
theorem shift (s l a d h x e r b : Rat) :
    (s*x+e+(d-s*a)*r+(s*l-a-h)*b) =
    s*(x-a*r+l*b)+e-a*b+d*r-h*b := by grind
theorem eliminate (g c y a b : Rat) :
    a*(g+b*c)-c*(y+a*b)=a*g-c*y := by grind
theorem endpointCheck (h l c d e f t k : Rat) :
    (h+l*t)^2-2*k*(c+d*t)*(e+f*t) =
    (h^2-2*k*c*e)+2*(h*l-k*(c*f+e*d))*t+(l^2-2*k*d*f)*t^2 := by grind
theorem halfCost (a b : Rat) :
    (a-b)^2+(a+b)^2=2*(a^2+b^2) := by grind
theorem reflection (a b c : Rat) :
    (a-c)^2+(b-c)^2-2*(a-c)*(b-c)=(a-b)^2 := by grind
theorem halfInverse (x : Rat) :
    (1-x^2)=(1-x)*(1+x) := by grind
theorem errorScale (x h : Rat) :
    (1-x^2)*h^2-(1-x)*(1+x)^2*h^2= -x*(1-x^2)*h^2 := by grind
theorem third (x : Rat) :
    99+4*(2*x-1)^3-3*(2*x-1)=(1+x)*(32*x^2-80*x+98) := by grind
theorem fourth (x : Rat) :
    577-(8*(2*x-1)^4-8*(2*x-1)^2+1)=(1+x)*(-128*x^3+384*x^2-544*x+576) := by grind
theorem coeff : (130942374:Rat)*99^2>10^12 := by decide +kernel
theorem remCoeff : (15364546:Rat)*577^2>10^12 := by decide +kernel
theorem suppress (x u v : Rat) :
    (x-u)*(x-v)=x^2-(u+v)*x+u*v := by grind
theorem filter (x r l : Rat) :
    r*(x-l)^2-x*(r-l)^2=(r-x)*(l^2-r*x) := by grind
theorem sharpRatio (x y l : Rat) :
    y*(x-l)^2-x*(y-l)^2=(y-x)*(l^2-x*y) := by grind
theorem comparison (x y a : Rat) :
    (1-a*x+x*x)-(1-a*y+y*y)=(x-y)*(x+y-a) := by grind
theorem vector (x r y a b : Rat) :
    (r+y)*(a^2+2*x*a*b+(x*(r+y)-r*y)*b^2)-y*(a^2-r*(r+y)*b^2) =
       (r-x)*a^2+x*(a+(r+y)*b)^2 := by grind
theorem commonY4 : (9/10:Rat)^8>43/100 := by decide +kernel
theorem commonY6 : (9/10:Rat)^6>27/100 := by decide +kernel
theorem bounds : (67/250:Rat)*(9/10+67/250)<(9/16)^2 := by decide +kernel
theorem uniform : 1/4-(67/250:Rat)*(9/10)=22/2500 := by decide +kernel
theorem slope (u x y a : Rat) :
    (u-x)*(u-y)*(1-a*u+u^2)=(1-a*u+u^2)*(u^2-u*(x+y)+x*y) := by grind
theorem secular (x r : Rat) :
    (1-x)^2-(2-2*r)*x=1-(4-2*r)*x+x^2 := by grind
theorem shell (x p : Rat) :
    (1+x*p)^2+(x^2-1)*(1-p^2)=(x+p)^2 := by grind
theorem hinge (x s : Rat) :
    (x-s)^2-(x+s)^2= -4*x*s := by grind
theorem timeSecond (x : Rat) : 1-2*x+x^2=(1-x)^2 := by grind
theorem mixedMoment (a b c d : Rat) :
    (a*d-b*c)^2+(a*c+b*d)^2=(a^2+b^2)*(c^2+d^2) := by grind
end WallIncrement
