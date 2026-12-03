import Std
namespace OddSeam
open Std Lean.Grind

theorem spin_lower (x y n m : Rat) :
    (x*y-n*m)^2-(x^2-n^2)*(y^2-m^2)=(x*m-y*n)^2 := by grind

theorem score_derivative (a r t k : Rat) :
    2*a*(1+k^2+2*k*t-3*a*t-a^2)-2*r*(1-3*r*t-r^2)+2*k^2*t
    - (2*(a-r)*(1-r^2)+4*k*t*(a-k)) =
    -(2*a+6*t)*(a^2-k^2-r^2) := by grind

theorem mixed (a q : Rat) :
    (62*q+2)*(q*(16*a^2+10*(1/2-2*a)^2+2*(2*a+(1/2-2*a))^2+4*a^2)
      +2*(q+1)*a^2-3*q)+100*q^2=((62*q+2)*a-10*q)^2 := by grind

theorem odd_gradient (p l u d : Rat) :
    (4-2*d-8*l*p+4*l^2)+(2-2*u^2)=2*(3-d-4*l*p+2*l^2-u^2) := by grind

theorem charge_replacement (q y v : Rat) :
    q+16*y-16*(y-v)=q+16*v := by grind

theorem info_count (p q : Rat) :
    p+(4*p+16*q)/16=5*p/4+q := by grind

theorem second_score (p : Rat) :
    3*p^2-(1-p^2)=4*p^2-1 := by grind

theorem second_root (i u : Rat) :
    (4*u-1)^2-3*i*u*(1-u)=(16+3*i)*u^2-(8+3*i)*u+1 := by grind

theorem centered_monotone (k u t : Rat) :
    (k+u-2*t)^2-4*(k-t)*(u-t)=(k-u)^2 := by grind

theorem centered_variance (x y p : Rat) :
    (x-p)*(y-p)=x*y-p*(x+y)+p^2 := by grind

theorem seam (a b : Rat) :
    ((a-b)/2)^2-((a+b)/2)^2= -a*b := by grind

theorem projected_square (a b : Rat) :
    2*a*b-b^2 = a^2-(a-b)^2 := by grind

theorem average_cross (u v : Rat) :
    ((u+v)^2+(u-v)^2)/2=u^2+v^2 := by grind

theorem alternating (x : Rat) :
    (1+x)^2-4*x=(1-x)^2 := by grind

theorem distance (n : Rat) :
    n*(n^2-1)-(n-1)*((n-1)^2-1)=3*n*(n-1) := by grind

theorem time_price (d : Rat) :
    8*(3/2:Rat)^2=18 ∧ 4*d/3*(3/2)=2*d := by grind

theorem six_kernel (x b : Rat) :
    (1-b)*(1+x^5)-(b-1/2)*(x+x^4)+(x^2+x^3)/2 =
    (1+x)*((1-b)*(1+x^4)+x^2-(x+x^3)/2) := by grind

theorem six_tilt (x : Rat) :
    (1+x^2)^2-2*x^2=1+x^4 := by grind

theorem six_stationary (y : Rat) :
    (2*y-1/2)*(1-2*y^2)+4*y*(y^2-y/2)=2*y-1/2-y^2 := by grind

theorem six_rounding :
    (38:Rat)^2 < 2*27^2 ∧ 1+2*((26:Rat)/27+1/2)=106/27 := by decide +kernel

theorem filter (x : Rat) :
    1225-420*(1-2*x)+36 = 841+840*x := by grind

theorem improvement :
    (841:Rat)/(1225-420*3/17)<731/1000 ∧
    (1:Rat)/4/(1/3)=3/4 ∧ (6:Rat)/35<3 ∧ (3-(6:Rat)/35)^2>8 := by decide +kernel

theorem budgets :
    (19:Rat)/486/(247/2+19/486)=19/60040 ∧
    (1234897992818:Rat)/10000000000<247/2 ∧ (1233147454057:Rat)/10000000000<247/2 ∧
    (2871553569550:Rat)/10000000000<288 ∧ (2867113255072:Rat)/10000000000<287 ∧
    (302916919436:Rat)/10000000000<30292/1000 := by decide +kernel

theorem circle_failure :
    (116610445:Rat)/60633577>192/100 := by decide +kernel

end OddSeam
