import Std

namespace WilsonFieldPayment
open Std Lean.Grind

theorem split (a b c : Rat) :
    a-c=(a-2*b+c)+2*(b-c) := by grind

theorem first_moment (y : Rat) :
    1-y^2 = 1-y+(2*y*(1-y))/2 := by grind

theorem half_cost (x a : Rat) :
    1-x^2-(1-2*a*x+a^2)=(2*a-x)*x-a^2 := by grind

theorem hermite_endpoint (m a b : Rat) :
    (a+b)*m-a*b=m^2+(b-m)*(m-a) := by grind

theorem two_atom (p a b : Rat) :
    p*a^2+(1-p)*b^2=(a+b)*(p*a+(1-p)*b)-a*b := by grind

theorem remainder_pay (y w c h r t : Rat) :
    (1-y^2)*c-(c*(1+w^2-2*w*y)-h-r*(y-w)+t) =
    h+r*(y-w)-c*(y-w)^2-t := by grind

theorem endpoint_interpolation (x a b : Rat) :
    x^2-((a+b)*x-a*b)=(x-a)*(x-b) := by grind

theorem double_gram (a b r c x : Rat) :
    b*x*(a-x)-r^2*(a-x)-(c-r)^2*x =
    -(b*x^2-(a*b+2*c*r-c^2)*x+a*r^2) := by grind

theorem discriminant (a b r c : Rat) :
    (a*b+2*c*r-c^2)^2-4*a*b*r^2=(a*b-c^2)*(a*b-(2*r-c)^2) := by grind

theorem symmetric_masks (x y : Rat) :
    (x^2+y^2)-2*x*y=(x-y)^2 := by grind

theorem compensation (q p c : Rat) (h : p*c=1-q) :
    1-p*c=q := by grind

theorem mask_product (p q r s : Rat) :
    (1-p*q)*(1-r*s)=1-p*q-r*s+p*r*q*s := by grind

theorem retention_deficit (t c : Rat) (h : c*(1+t)=1-t) :
    (1-c)*(1+t)=2*t := by grind

theorem endpoint_projection (p a b u : Rat) :
    (1-p)*u^2+p*(a-u*b)^2 =
       p*a^2-2*p*a*b*u+(1-p+p*b^2)*u^2 := by grind

theorem projection_complete (p a b u : Rat) :
    ((1-p)*u^2+p*(a-u*b)^2)*(1-p+p*b^2)-p*(1-p)*a^2 =
      ((1-p+p*b^2)*u-p*a*b)^2 := by grind

theorem source_orthogonality (m8 m12 den u : Rat) (h : u*den=m8-m12) :
    m8-m12-u*den=0 := by grind

theorem fast_source_cost (x u : Rat) :
    (x^4-u*(1-x^2))^2=x^8-2*u*(x^4-x^6)+u^2*(1-2*x^2+x^4) := by grind

theorem shift_endpoint (x y a : Rat) :
    (1-x*y)-(1-x*a)=x*(a-y) := by grind

theorem exact_upper_four :
   (2*7*(803728741/1000000000 : Rat)^14*(1-(803728741/1000000000)^2)<1/4) := by decide +kernel

theorem exact_upper_six :
   (2*4*(698840310/1000000000 : Rat)^8*(1-(698840310/1000000000)^2)<1/4) := by decide +kernel

end WilsonFieldPayment
