import Std
namespace Seams
open Std Lean.Grind

theorem linear (a b : Rat) : a^2*b + b^2*a = a*b*(a+b) := by grind

theorem ratio (a b : Rat) : 2*(a^2+b^2)=(a+b)^2+(a-b)^2 := by grind

theorem harmonic (x y p : Rat) :
    (p*x+(1-p)*y)*((1-p)*x+p*y)-x*y=p*(1-p)*(x-y)^2 := by grind

theorem adjoint (x y a b : Rat) (h : a*x=b*y) :
    a*x*(a+b)=b*y*(a+b) := by rw [h]

theorem half (a b x : Rat) (h : x*a=b) (l : 2*b≤1) :
    x*(2*a)≤1 := by grind

theorem bracket (x c d : Rat) :
    (x*c-d)^2+(x*c+d)^2=2*x^2*c^2+2*d^2 := by grind

theorem whole (x y : Rat) : 4*x*y≤(x+y)^2 := by
  have h : 0≤(x-y)^2 := by
    by_cases h : 0≤x-y
    · have := Rat.mul_le_mul_of_nonneg_left h h
      grind
    · have h' : 0≤y-x := by grind
      have := Rat.mul_le_mul_of_nonneg_left h' h'
      grind
  grind

theorem polarization (x y : Rat) :
    2*(x^2+y^2)-(x-y)^2=(x+y)^2 := by grind

theorem variance (x y r : Rat) :
    x^2*(3+(r-1)*y)-y^2*(3+(r-1)*x) =
      (x-y)*(3*(x+y)+(r-1)*x*y) := by grind

theorem covar (r : Rat) :
    3*(4+r)+3*(r-1)=3*(3+2*r) := by grind

theorem links (h l v : Rat) :
    (h+3*(h-1))*v+(l+3*(l-1))*v=(4*(h+l)-6)*v := by grind

theorem arcweight (a b f g : Rat) :
    (a*f+b*g)^2-(a*f-b*g)^2=4*a*b*f*g := by grind

theorem probability (k x : Rat) (h : 2*k*x=1) (l : 0≤x) :
    1-(k-1)*x≥1/2 := by grind

theorem workRange (b v : Rat) :
    4*(3*v)*(2*b)=24*b*v := by grind

theorem slope (r s d : Rat) (h : -d≤r) (g : s≤d) :
    s-r≤2*d := by grind

theorem logVar (a b c : Rat) :
    a*(b-c)^2+b*(c-a)^2+c*(a-b)^2=
      (a+b+c)*(a*b+b*c+c*a)-9*a*b*c := by grind

theorem mix (e t : Rat) (h : e ≤ 1/2*(8/7*e+t)) :
    e≤7/6*t := by grind

theorem mixBudget : (7/6 : Rat)^2*(1/3)=49/108 ∧
    (49/108 : Rat)<1/2 ∧ (1/4 : Rat)+7/18<2/3 := by grind

end Seams
