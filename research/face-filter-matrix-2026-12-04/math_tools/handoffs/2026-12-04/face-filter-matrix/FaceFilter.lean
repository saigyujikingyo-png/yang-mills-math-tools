import Std

namespace FaceFilter
open Std Lean.Grind

theorem bilinear (a b c x y z : Rat) :
  (a-44*b+256*c)*(x-44*y+256*z) =
  a*x-44*(a*y+b*x)+256*(a*z+c*x)+1936*b*y-11264*(b*z+c*y)+65536*c*z := by grind

theorem fitDifference (a f u : Rat) :
  (a*f)^2-(a*f-u)^2=2*a*f*u-u^2 := by grind

theorem offDiagonalDifference (a f h u v : Rat) :
  (a*f)*(a*h)-(a*f-u)*(a*h-v)=a*f*v+a*h*u-u*v := by grind

theorem shrinkBound (a z t : Rat) :
  (a-t*z)^2-a^2=(t*z)*(t*z-2*a) := by grind

theorem fullCost (x y a b : Rat) :
  (a*x+b*y)^2=a*a*x*x+2*a*b*x*y+b*b*y*y := by grind

theorem pinnedBasis (x y h a b : Rat) :
  (x-a*h)*(y-b*h)=x*y-a*h*y-b*h*x+a*b*h*h := by grind

theorem layoutAverage (a b c d : Rat) :
  (a+b)*(c+d)=a*c+a*d+b*c+b*d := by grind

theorem costPositiveCross (a b c d : Rat) :
  (a+b)*(c+d)+(a-b)*(c-d)=2*(a*c+b*d) := by grind

theorem sharedNoise (a n : Rat) :
  ((a+n)^2+(a-n)^2)/2-a^2=n^2 := by grind

theorem denominator4 : (2752611/10000000000000 : Rat) < (638072/1000000000000 : Rat) := by native_decide
theorem sixScale : (162843/100000000000 : Rat)>6*(4/6)*(405035/1000000000000) := by native_decide
theorem sixNecessary : ((40721/100000 : Rat)^2)*(162843/100000000000) >
    (4/6)*(405035/1000000000000) := by native_decide
theorem scalarBudget : (3/100+15/1000+125/10000 : Rat)=575/10000 := by native_decide
theorem rankOne (a b : Rat) : a*(b/3)-b*(a/3)=0 := by grind
theorem projectedScalePrecheck (target measured error : Rat)
    (triangle : measured ≤ target + error) (accepted : error < target) :
    measured < 2*target := by grind

theorem afterOld (projected kept old : Rat) (triangle : projected ≤ kept+old) :
    projected-old ≤ kept := by grind
end FaceFilter
