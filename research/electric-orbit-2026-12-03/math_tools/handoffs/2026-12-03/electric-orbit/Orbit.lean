import Std

/- Purely scalar consequences. The measure comparison is proved in PROOF.md. -/
namespace ElectricOrbit
open Std Lean.Grind

theorem householder_parallel (x : Rat) : 2*x-x=x := by grind

theorem reflected_dot (p q a : Rat) :
    4*p*q-2*p*q-2*q*p+a=a := by grind

theorem reflection_sq (p q : Rat) :
    2*(2*p-p)-(2*p-q)=q := by grind

theorem line_average (p q : Rat) :
    (q+(2*p-q))/2=p := by grind

theorem transverse_moment (a b u : Rat) :
    (a+b+2*u)*(a+b-2*u)=(a+b)^2-4*u^2 := by grind

theorem angular_loss (a u : Rat) :
    (2*a+2*u^2-4*u^2/3)/2-4*u^2/3=a-u^2 := by grind

theorem series_step (t : Rat) :
    (1-t)^2-1+2*t=t^2 := by grind

theorem projected_test (x y : Rat) :
    2*x*y-y^2=x^2-(x-y)^2 := by grind

theorem pair_variance (p x y : Rat) :
    (1-p)*x^2+p*y^2-((1-p)*x+p*y)^2=p*(1-p)*(x-y)^2 := by grind

theorem bounded_likelihood (w a b : Rat) :
    (w-a)*(b-w)=(a+b)*w-w^2-a*b := by grind

theorem ratio_chi (r t : Rat) :
    (r-1)^2-4*r*(r*t-1)*(1-t)=(2*r*t-(r+1))^2 := by grind

theorem geometric (u v b g r k : Rat)
    (h : b+2*g=k+b*r) (j : b=r*(b+2*g+k)) :
    r*(b*(u-v)^2+2*g*(u^2+v^2))=
    r*k*(u^2-v^2)+b*(v-r*u)^2 := by
  have aux : b+2*g-k=b*r := by grind
  have e : r*(b+2*g-k)*u^2=b*r^2*u^2 := by rw [aux]; grind
  have f : r*(b+2*g+k)*v^2=b*v^2 := by rw [← j]
  grind

theorem ext_energy (x y z : Rat) :
    x^2-2*x*y+y^2+z=(x-y)^2+z := by grind

theorem total_cost (l n g y : Rat) (h : g=l+n) (a : n≤y) :
    g-y≤l := by grind

theorem noise_expansion (h x y : Rat) :
    (h+x+y)^2=(h+2*x)*(h+2*y)+(x-y)^2 := by grind

theorem tangent_gap (x b : Rat) :
    b*(1+b)*(1+x)+(x-b)*(1+x)-x*(1+b)^2=(x-b)^2 := by grind

theorem contact_ratio (b y : Rat) (h : 2*b*(1-y)=y) :
    b*(2-y)=y*(1+b) := by grind

theorem quarter_first (y : Rat) :
    4*y-(2-y)=5*y-2 := by grind

theorem threshold_second (y : Rat) :
    2*(1-y)-y=2-3*y := by grind

theorem exponent_guard : (15/16 : Rat)^2 / 12 > 1/16 := by decide +kernel

theorem four_edge_floor :
    (1-((792260839883 : Rat)/1000000000000)^4)*(15/16)^8 > 3616247/10000000 := by decide +kernel

theorem six_edge_floor :
    (1-((792260839883 : Rat)/1000000000000)^6)*(15/16)^12 > 3469621/10000000 := by decide +kernel

theorem above_quarter : (250401190089 : Rat)/1000000000000>1/4 := by decide +kernel

theorem magnetic_cancel (a b : Rat) : -b*a+a*b=0 := by grind

theorem tangent_square (a b v w h k l p r s : Rat) :
    (-b)*(-k*v-b*p+h*w+a*r)+a*(-l*v-b*r+k*w+a*s)=
    b^2*p-2*a*b*r+a^2*s+(b*k-a*l)*v+(a*k-b*h)*w := by grind

theorem tangent_blind (a b h k l : Rat) :
    b^2*h-2*a*b*k+a^2*l+(b*k-a*l)*a+(a*k-b*h)*b=0 := by grind

theorem conditional_floor (c s x y : Rat) :
    c*(2*s)*(2*s^2*x+2*s^2*y)=4*c*s^3*(x+y) := by grind

theorem cost_split (x y : Rat) :
    2*(x^2+y^2)-(x+y)^2=(x-y)^2 := by grind

theorem first_force_lower :
    (12 : Rat)/((4+6*(2299188/1000000))^4*(3+12*(2299188/1000000))) >
    39119533/10000000000000 := by decide +kernel

theorem second_force_lower :
    (12 : Rat)/((4+6*(2510363/1000000))^4*(3+12*(2510363/1000000))) >
    27437448/10000000000000 := by decide +kernel

end ElectricOrbit
