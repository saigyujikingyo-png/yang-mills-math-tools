import Std
namespace CutFaceCost
open Std Lean.Grind

theorem signed_part (x y : Rat) :
 (x+y)^2-4*x*y=(x-y)^2 := by grind

theorem total_mass (a c : Rat) (h : a = c-1) : c+a=2*c-1 := by grind

theorem thinning (p z t : Rat) :
 (1-t*z)*p+(1-p)=1-t*(p*z) := by grind

theorem renorm (a m z : Rat) : (a*z)*m=a*(m*z) := by grind

theorem endpoints (r t : Rat) (h : t*(1+r)=2) :
 1-t*r=t-1 := by grind

theorem hinge_hi (k h e : Rat) (a : e ≥ k-h) :
 k-e ≤ h := by grind

theorem hinge_step (b h x r : Rat) :
 ((r+1)-b*(h+x))-(r-b*h)=1-b*x := by grind

theorem projection_cost (x y n : Rat) :
 x^2*(y+n)-y^2*(x+n)=(x-y)*(x*y+n*(x+y)) := by grind

theorem sparse (w u c : Rat) : (w+u-c)^2-4*w*u=(w-u)^2-2*c*(w+u)+c^2 := by grind

theorem paired (a b c d : Rat) :
 4*(a^2+b^2+c^2+d^2)-(a+b+c+d)^2 =
 (a-b)^2+(a-c)^2+(a-d)^2+(b-c)^2+(b-d)^2+(c-d)^2 := by grind

theorem four_angles (a b c d : Rat) :
 4*(a^2+b^2+c^2+d^2)-(a-b+c-d)^2 =
 (a+b)^2+(a-c)^2+(a+d)^2+(b+c)^2+(b-d)^2+(c+d)^2 := by grind

theorem common_color (n s c : Rat) :
 (2*n-8)*(2*s+c)=2*n*(2*s+c)-8*(2*s+c) := by grind

theorem far_signal (v : Rat) (hv : v ≥ 64) :
 (2*v-8)/5-8 ≥ v/4 := by grind

theorem cap_cond : (24:Rat)/25*(1-3/128)^2 > (19/20)^2 := by decide +kernel

theorem one_spin (j l : Rat) :
 (j+1)*(j+l+2)-j*(j+1+l+2)=l+2 := by grind

theorem odd (i j : Rat) : i*(j+3)-j*(i+3)=3*(i-j) := by grind

theorem pair_projection (z x c : Rat) :
 z*x^2+2*x*c=(z*x+2*c)*x := by grind

theorem floor_ratio (i j : Rat) :
 j*(3+i)^2-i*(3+i)*(3+j)-3*(j-i)*(3+j) = -3*(i-j)^2 := by grind

theorem rotation (b p t : Rat) :
 2*b*t*p-(b+2)*t^2=b*p*t+t*(b*p-(b+2)*t) := by grind

theorem twist_count (x : Rat) : 1+14*x/9=1+(15*x-x)/9 := by grind

theorem axis_variance (c x : Rat) :
 1-x^2-5*c*x=(1+25*c^2/4)-(x+5*c/2)^2 := by grind

theorem tangent_diff (a b c : Rat) :
 a^2-b^2-c*(a-b)=(a-b)*(a+b-c) := by grind

theorem riccati_gap (r t x u v : Rat) :
 (x^2+r^2-u^2)-(x^2+t^2-v^2)=(r^2-t^2)-(u+v)*(u-v) := by grind

theorem lower_barrier (s x : Rat) :
 s^2-(s-1)^2-x=2*s-1-x := by grind

theorem slow_upper (s : Rat) (h : s ≥ 6) :
 s-2*(s-2) ≤ -2 := by grind

theorem fine_upper (s : Rat) :
 (s-5)-(s-2) = -3 := by grind

theorem fine_deriv (s : Rat) (h : s ≥ 10) : s ≤ 2*(s-5) := by grind

theorem ell (l : Rat) : (l+1)^2-1=l*(l+2) := by grind

theorem weight_split (a b x y : Rat) :
 (a+b)*(x+y)=a*x+a*y+b*x+b*y := by grind

theorem coupled_moment : ((1:Rat)+4)/2 > ((1+2)/2)^2 := by decide +kernel

theorem signed_counterexample : 2*((1:Rat)/2)-3/4=1/4 := by decide +kernel

theorem sector_counterexample : (1:Rat)/32/(1/16)=1/4/(1/2) := by decide +kernel

theorem same_pair (a b c : Rat) :
 (a-c)*(b-c)=a*b-c*(a+b)+c^2 := by grind

theorem conditional_fit (w d h : Rat) :
 (d-h*w)^2+2*h*w*d-h^2*w^2=d^2 := by grind

theorem denominator (x c : Rat) :
 2*c^2*(x-1)^2-2*x*(c*x-c)^2=2*c^2*(1-x)^3 := by grind

theorem positive_filter (x : Rat) :
 (1-x)^3=(1-x)^2-x*(1-x)^2 := by grind

theorem weighted_projection (x y a b : Rat) :
 (a+b)*(b*x^2+a*y^2)-a*b*(x+y)^2=(b*x-a*y)^2 := by grind

theorem mean_two (x y : Rat) :
 (x-y)^2/2 = (x^2+y^2)/2-x*y := by grind

theorem fair_control : (((-2:Rat)/5+1/2)/2)*((-2+1)/2) = -1/40 := by decide +kernel

theorem branch_gap : (-1:Rat)/40 < 1/14 ∧ (1:Rat)/14 < 7/80 := by decide +kernel

theorem star_det : (6:Rat)*6-(-1)*(-1)=35 := by grind

theorem merged_boundary : (6:Rat)+6+2*(-1)=10 := by grind

theorem common_degree : (3:Rat)*(11-2)/2=3*(10-1)/2 ∧ (3:Rat)*(10-1)/2=27/2 := by decide +kernel

theorem collapse (x j : Rat) : j^9*(j*(j*x))=j^11*x := by grind

theorem collapse_ratio (x y j : Rat) :
 (x*j)*y=(y*j)*x := by grind

theorem same_minor (x : Rat) : 10*(35*x)=35*(10*x) := by grind

theorem two_column (a b c d : Rat) :
 (a^2+b^2)*(c^2+d^2)-(a*c+b*d)^2=(a*d-b*c)^2 := by grind

theorem trig_step (a b : Rat) :
 (1-a)+(1-b)-(1-a*b)=(1-a)*(1-b) := by grind

theorem angular_accum (x y : Rat) :
 (x+y)^2/2=x^2/2+x*y+y^2/2 := by grind

theorem chebyshev2 (u : Rat) :
 64*(2*(u/8)^2-1)=2*u^2-64 := by grind

theorem shift_cost (x y : Rat) :
 (1+x)*(1+y)-1=x+y+x*y := by grind

theorem random_two (a b p : Rat) :
 p*a^2+(1-p)*b^2-(p*a+(1-p)*b)^2=p*(1-p)*(a-b)^2 := by grind

end CutFaceCost
