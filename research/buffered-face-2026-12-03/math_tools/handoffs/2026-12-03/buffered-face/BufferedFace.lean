import Std

namespace BufferedFace
open Std Lean.Grind

theorem faceChange (b p r : Rat) :
  b^2*((1-p)^2-(1-r)^2) =
  -b*((b*(1-p^2)-3*p)-(b*(1-r^2)-3*r))-(2*b^2+3*b)*(p-r) := by grind

theorem triangular (j l : Rat) :
  j*(j+2)-l*(l+2)=(j-l)*(j+l+2) := by grind

theorem wick21 (x y v : Rat) :
  (x^2-v)*y+v*(y+2*x)=x^2*y+2*v*x := by grind

theorem wickSquare (x y v : Rat) :
  (x^2-v)*(y^2-v)+v*((x^2-v)+(y^2-v)+4*x*y)+3*v^2 =
  x^2*y^2+4*v*x*y+2*v^2 := by grind

theorem lagrangeNode (x j : Rat) :
  (x+1)^2-(j+1)^2=x*(x+2)-j*(j+2) := by grind

theorem firstProjection (n x a : Rat) :
  n*(n*a^2-2*a*x)+x^2=(n*a-x)^2 := by grind

theorem projectedEntry (n a x y : Rat) :
  n^2*a-(n*x*y+n*y*x)+x*y*n=n*(n*a-x*y) := by grind

theorem secondProjection (n x y a v u : Rat) :
  (n*v-x^2)*(n*u-y^2)-(n*a-x*y)^2 =
  n*(n*(v*u-a^2)-v*y^2-u*x^2+2*a*x*y) := by grind

theorem directGain (u a v c : Rat) :
  u-(u-2*c*a+c^2*v)=2*c*a-c^2*v := by grind

theorem orderBound (v c a : Rat) :
  a^2-v*(2*c*a-c^2*v)=(a-v*c)^2 := by grind

theorem jointCost (u v : Rat) :
  2*(u^2+v^2)-(u+v)^2=(u-v)^2 := by grind

theorem oldRatio (u v a b : Rat) :
  (a^2+b^2)*(u^2+v^2)-(a*u+b*v)^2=(a*v-b*u)^2 := by grind

theorem ridgeCost (e r d k : Rat) :
  (k+d^2)*(e^2+k*r^2)-k*(e+d*r)^2=(d*e-k*r)^2 := by grind

theorem smallNorm (u v : Rat) :
  2*(u^2+v^2)-(u-v)^2=(u+v)^2 := by grind

theorem twoPositions (e s : Rat) :
  2*(e^2+s^2)-4*((e-s)/2)^2=(e+s)^2 := by grind

theorem centeredRatio (x y a b : Rat) :
  (x*y-a*b)^2+4*x*y*a*b=(x*y+a*b)^2 := by grind

theorem centralCancellation :
  (1 : Int)*2*3+1*3*2*1+2*3*(1-3)=0 := by decide

theorem fourTap : (2 : Int)*4175+2*175=5900+2800 := by decide
theorem sixTap : (140 : Int)-2*111+2*71-60=0 := by decide

theorem gainFour : (102423492 : Nat)*10000>91*11248766600 := by decide
theorem gainSix : (378397769 : Nat)*1000>19*19009410500 := by decide

end BufferedFace
