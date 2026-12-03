import Std
namespace CutArmAverage
open Std Lean.Grind

theorem arm_product (x y c d u : Rat) :
 (x+u*c)*(y+u*d)=x*y+u*(x*d+y*c)+u^2*(c*d) := by grind

theorem normalization (a b c d e u : Rat) :
 e-2*u*(c-d)+u^2*(a-2*b+c)=e+2*u*d-2*u*c+u^2*a-2*u^2*b+u^2*c := by grind

theorem cut_one (a b : Rat) : 4*(a-b)-a/4=15*a/4-4*b := by grind
theorem cut_four (a b : Rat) : (a-b)-2*a/9=7*a/9-b := by grind

theorem symweight (x y r s : Rat) :
 ((x+y)/2-(r+s)/2)=((x-r)+(y-s))/2 := by grind

theorem average_variance (a b t : Rat) :
 ((a+b)/2-t)^2+(a-b)^2/4=((a-t)^2+(b-t)^2)/2 := by grind

theorem same_frame (x y x' y' : Rat) :
 (x-y)*(x'-y')=x*x'+y*y'-x*y'-y*x' := by grind

theorem overrun : (3:Rat)/10-27/250=24/125 := by grind
theorem signal (x m i : Rat) :
 (x-m)^2*i^2+2*i*m*(x-m)+m^2=(i*(x-m)+m)^2 := by grind

theorem score_bound (v i : Rat) : (1-v)*i-3*v=i-(3+i)*v := by grind

theorem concavity (i j : Rat) :
 i*(3+i)*(3+j)+3*(j-i)*(3+j)-j*(3+i)^2=3*(i-j)^2 := by grind

theorem opposite (x y : Rat) :
 x^2+y^2-2*x*y=(x-y)^2 := by grind

theorem combine (a b l p c : Rat) :
 4*b*(1+a-4*l*p+2*l^2)+4*b*(1+a)+16*l^2+c=
 16*b+c-8*(2*b*l*p-(b+2)*l^2+b*(1-a)) := by grind

theorem lower_gain (b p l : Rat) :
 2*b*l*p-(b+2)*l^2-(b*p/4-(b+2)/64)=
 (l-1/8)*(2*b*p-(b+2)*(l+1/8)) := by grind

theorem tangent (x : Rat) :
 3*49-(42-3*x)*x=3*(x-7)^2 := by grind

theorem lower_tangent (p : Rat) :
 p/4-1/32+6/7-3*(13/3+4*p)/49=9/16+(p-3/8)/196 := by grind

theorem ratio_step (p b : Rat) :
 3*b*(3+2*p)-6*(3+b*p)=9*(b-2) := by grind

theorem lower_norm (b p l : Rat) :
 (16*l^2+8*b*(p-l)^2)*(b+2)=16*b*p^2+8*((b+2)*l-b*p)^2 := by grind

theorem radial_floor (b : Rat) :
 128*(b+2)+4*(2*b-3)^2-16*b*(b+2)=48*b+292 := by grind

theorem plain_floor (b : Rat) :
 48*b+128+2*(2*b-3)^2=24*b+146+8*b^2 := by grind

theorem tangent_min (b : Rat) : 16*b-2*(4+6*b)=4*(b-2) := by grind

theorem bound : (176:Rat)-8*(9/8)=167 := by grind
theorem eps : (19:Rat)/(486*167+19)=19/81181 := by grind
theorem count_all : 28*(1203:Rat)/25>4*334 := by grind
theorem count_radial : 21*(66:Rat)>4*334 := by grind
theorem count_plain : 15*(92:Rat)>4*334 := by grind

end CutArmAverage
