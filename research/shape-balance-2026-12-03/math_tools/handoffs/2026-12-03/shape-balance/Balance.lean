import Std
namespace Balance
open Std Lean.Grind

theorem sparse1 (a u : Rat) (h : (1-a)*u=2-a) :
    (1-a)*(u-1)=1 := by grind
theorem sparse2 (a u : Rat) (h : (1-a)*u=1/2-a) :
    (1-a)*(1-u)*4/3=2/3 := by grind
theorem widths (N r : Rat) : (N/2-2*r-N/4)+(N/2-2*r+N/4)+4*r=N := by grind
theorem biased (x y c : Rat) :
    c^2*(x^2+y^2)-2*c^2*x*y=(c*(x-y))^2 := by grind
theorem signedPair (x y c : Rat) (h : x=c*y) :
    (1-x)-c*(1-y)=1-c := by grind
theorem triangle (a b : Rat) : (a+b)^2-(a^2+b^2)=2*a*b := by grind
theorem forest (k : Nat) : 3*k+1>3*k := by omega

theorem cycles (a b c z : Rat) :
    4*(b-2*a)+(c-12*a)-5*(z-4*a)=4*b+c-5*z := by grind
theorem pin (s t u : Rat) : 4*(s-t)+(s-u)=5*s-4*t-u := by grind
theorem signedGaps (x y d e : Rat) :
    4*(x+d)+(y+e)-(4*x+y)=4*d+e := by grind
theorem labels (r : Rat) : 5*(3*r)-4*r-11*r=0 := by grind
theorem middle (p q r : Rat) :
    (r-p)+(r-q)=2*(r-(p+q)/2) := by grind
theorem identity (a b x : Rat) :
    a^2-2*a*b*x+b^2*x^2=(a-b*x)^2 := by grind
theorem variational (a b c : Rat) (h : a=b*c) :
    2*c*a-c^2*b=b*c^2 := by grind
theorem center (x y z : Rat) :
    (x-z)^2-2*(x-z)*(y-z)+(y-z)^2=(x-y)^2 := by grind
theorem lag (a b c x : Rat) :
    x^2*a+2*x*(1-x)*b+(1-x)^2*c=c+2*x*(b-c)+x^2*(a-2*b+c) := by grind
theorem projection (m n c : Rat) : (1+c)*m-c*m+n=m+n := by grind

theorem gridWeights (u v : Rat) :
    (v-u)*(3-2*u-v)/6+(v-u)*(3-u-2*v)/6=(v-u)*(2-u-v)/2 := by grind
theorem product (a b t : Rat) :
    ((1-t)*a+t*b)*((1-t)*b+t*a)-a*b=t*(1-t)*(a-b)^2 := by grind
theorem midpoint (t : Rat) : 1/4-t*(1-t)=(t-1/2)^2 := by grind
theorem endpoint (a b : Rat) :
    a*b-2*(a-b)^2=(2*a-b)*(2*b-a) := by grind
theorem ratio (a b : Rat) : a*(b-a)+a^2=a*b := by grind
theorem gridBound : (1:Rat)+1/4*(1/2)=9/8 := by grind
theorem angle (s k l : Rat) :
    ((1-s)*l+s*k)-l=s*(k-l) := by grind
theorem labelLimit (r : Rat) :
    4*(1-r)+3*(r-r)=4-4*r := by grind
theorem rows : 16*96*9=13824 := by decide
theorem cross : 16*(2*49+4*96)=7712 := by decide
theorem weights : (4:Rat)*(-34)/4096+4*124/4096=45/512 := by grind
theorem root (p : Rat) : 1-(2*p-1)^2=4*p*(1-p) := by grind
theorem small (p : Rat) : 1/2-2*p*(1-p)=2*(p-1/2)^2 := by grind
theorem divergence (a b : Rat) : (a+b)^2-4*a*b=(a-b)^2 := by grind
theorem productSign (x y : Rat) : 1-x*y=(1-x)+x*(1-y) := by grind
theorem lastStep (a b z : Rat) : a+z*b-(a+b/2)=(z-1/2)*b := by grind
theorem ratioStep (m : Rat) : (2*m+2)^2-(2*m+1)*(2*m+3)=1 := by grind
end Balance
