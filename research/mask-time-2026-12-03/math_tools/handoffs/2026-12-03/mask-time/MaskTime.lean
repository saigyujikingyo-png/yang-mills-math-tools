import Std

/- Scalar and rational steps only. Measure, matrix and limit arguments are in PROOF.md. -/
namespace MaskTime
open Std Lean.Grind

theorem conditional_noise (x g z : Rat) :
    (x-g+z)^2=(x-g)^2+2*(x-g)*z+z^2 := by grind

theorem hit_identity (p h q : Rat) (a : p*h=q) :
    p^2*h=p*q := by rw [← a]; grind

theorem coin_hit :
    (1 : Rat)-((1-1/4)*(1-1/2)+(1-1/2)*(1-1/3))/2=31/48 := by decide +kernel

theorem false_independence :
    (1 : Rat)-(1-(1/4+1/2)/2)*(1-(1/2+1/3)/2)=61/96 := by decide +kernel

theorem coin_difference : (31/48 : Rat)-61/96=1/96 := by decide +kernel

theorem shared_bias (p q x y : Rat) :
    ((1+p)*(1+q)*x*y+(1-p)*(1-q)*x*y)/2=x*y+p*q*x*y := by grind

theorem arm_segment (x y h : Rat) :
    ((1-h)*(x-y)^2+(1+h)*(x+y)^2)/4=(x^2+y^2)/2+h*x*y := by grind

theorem arm_square (x y l a : Rat) (ha : a^2+l^2=1) :
    (1+a)*((1-a)*x^2+2*l*x*y+(1+a)*y^2)=(l*x+(1+a)*y)^2 := by
  have b : (1+a)*(1-a)=l^2 := by grind
  have c : ((1+a)*(1-a))*x^2=l^2*x^2 := by rw [b]
  grind

theorem first_radius (l a : Rat) (ha : a^2+l^2=1) :
    1-l^2/2-a=(1-a)^2/2 := by grind

theorem critical_slope (m x : Rat) :
    ((m+1)*x-m*x)^2=x^2 := by grind

theorem tridiagonal_det (x y z : Rat) :
    (x-y)*(x+y)-z^2=x^2-y^2-z^2 := by grind

theorem projection_gap (d t r : Rat) :
    d^2-2*d*t*r+t^2*r^2=(d-t*r)^2 := by grind

theorem mask_after_time (a b : Rat) :
    (1+a)^2-b^2-(1-b^2+a^2)=2*a := by grind

theorem incremental_cost (p o n a : Rat) :
    o*(p-a)^2+n=o*p^2-2*o*a*p+(n+o*a^2) := by grind

theorem conditional_projection (g s c : Rat) :
    (g-s)*(g+s)-c^2=g^2-s^2-c^2 := by grind

theorem single_saving (q t b : Rat) :
    q^2-2*b*q*t+b^2*t^2=(q-b*t)^2 := by grind

theorem decomposition (x y z : Rat) : (x-y)+(y-z)=x-z := by grind

theorem ellipsoid (x y t : Rat) : (x-t*y)^2=x^2-2*t*x*y+t^2*y^2 := by grind

theorem eigen_guard : (99938/100000 : Rat)^2<1-(7/200)^2 := by decide +kernel

theorem odd_guard : (994/1000 : Rat)^2<1-(1/10)^2 := by decide +kernel

theorem odd_sub : (51/1000 : Rat)*(1+994/1000)>1/10 := by decide +kernel

theorem ceiling : (1 : Rat)/(99938/100000)-1<620385/1000000000 := by decide +kernel

theorem remaining : (1-99938/100000 : Rat)^2/(2*(99938/100000))<19232/100000000000 := by decide +kernel

theorem hidden_neighbor : (8/17-900/4913 : Rat)^2-4*(450/4913)^2=(8/17)^4 := by decide +kernel

theorem bad_subtraction : (8/17-900/4913 : Rat)^2<4*(60/289)^2 := by decide +kernel

theorem side_only : (1 : Rat)/(4/5)-1=1/4 := by decide +kernel

theorem single_example : ((1 : Rat)/(3/8)-1)/16=5/48 := by decide +kernel

end MaskTime
