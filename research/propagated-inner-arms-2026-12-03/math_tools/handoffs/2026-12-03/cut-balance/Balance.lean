import Std
namespace CutBalance
open Std Lean.Grind

theorem cut_angle (e p z : Rat) :
  e^2*(p-z)^2-4*p*(p-e)*z*(e-z)=((2*p-e)*z-p*e)^2 := by grind

theorem split_lag (x y : Rat) : 2*x*(x-y)=x^2-y^2+(x-y)^2 := by grind

theorem dirichlet (k p r x y : Rat) :
  (k-r*p)*(x-y)^2=(k*x^2+k*y^2-2*k*x*y)-r*(p*x^2+p*y^2-2*p*x*y) := by grind

theorem variance_split (x m c : Rat) :
  (x-c)^2=(x-m)^2+2*(x-m)*(m-c)+(m-c)^2 := by grind

theorem cauchy_projection (x y a b : Rat) :
  (x^2+y^2)*(a^2+b^2)-(a*x+b*y)^2=(x*b-y*a)^2 := by grind

theorem hermite_diff (a b x y : Rat) :
  (a-b)*(x-y)=a*x+b*y-a*y-b*x := by grind

theorem two_arms (x y z w u : Rat) :
  (x+u*z)*(y+u*w)=x*y+u*(x*w+y*z)+u^2*z*w := by grind

theorem paired_scatter (x y a b : Rat) :
  2*(x*a+y*b)-(x+y)*(a+b)=(x-y)*(a-b) := by grind

theorem two_thresholds (a b : Rat) :
  4*(a-b)-a/4=15*a/4-4*b ∧ a-b-2*a/9=7*a/9-b := by grind

theorem radial_total (b : Rat) :
  379*(b+2)*b^2-2*(136*(b+2)*b^2-98*b^2+92*b*(b+2)+128*(b+2))=
  (b-2)*(107*b^2+440*b+256) := by grind
end CutBalance
