import Std
namespace ReplicaShift
open Std Lean.Grind

/- Exact identities on rational coefficients. The measure arguments are separate. -/

theorem signedTwo (x y t : Rat) :
  (x+t*y)^2=x^2+2*t*x*y+t^2*y^2 := by grind

theorem twoOrientations (x y : Rat) :
  (x+y)^2+(x-y)^2=2*(x^2+y^2) := by grind

theorem threeSigns (x y z : Rat) :
  (x-y)*(y-z)=x*y-x*z-y^2+y*z := by grind

theorem polarization (x y : Rat) :
  (x+y)^2-(x-y)^2=4*x*y := by grind

theorem weightedCenter (p x y : Rat) :
  p*x^2+(1-p)*y^2-(p*x+(1-p)*y)^2=p*(1-p)*(x-y)^2 := by grind

theorem prediction (x y : Rat) :
  2*x*y-y^2=x^2-(x-y)^2 := by grind

theorem determinantCost (x y a b c : Rat) :
  a*(a*x^2+2*b*x*y+c*y^2)=(a*x+b*y)^2+(a*c-b^2)*y^2 := by grind

theorem overlap (x y : Rat) :
  2*(x^2+y^2)-(x+y)^2=(x-y)^2 := by grind

theorem tiltedRatio (x y u : Rat) :
  (x-u)*(y+u)+u^2=x*y+u*(x-y) := by grind

theorem adaptiveSame (x y z u : Rat) :
  (x*u-z*u/2-u^2/4)+(y*u-z*u/2-u^2/4)
     =(x+y-z)*u-u^2/2 := by grind

theorem adaptiveCross (x y z u : Rat) :
  (x*u-z*u/2-u^2/4)+(-y*u+z*u/2-u^2/4)=(x-y)*u-u^2/2 := by grind

theorem heatSquare (x d : Rat) :
  (x+d/2)^2-(x-d/2)^2=2*x*d := by grind

theorem midpointCubic (x d : Rat) :
  4*((x+d/2)^3-(x-d/2)^3)=12*x^2*d+d^3 := by grind

theorem midpointQuartic (x d : Rat) :
  (x+d/2)^4-(x-d/2)^4=4*x^3*d+x*d^3 := by grind

theorem curvatureDifference (x y c : Rat) :
  (x+y)^2-2*(x+y)*c+c^2=(x-c)^2+2*(x-c)*y+y^2 := by grind

theorem bufferedMoment (w : Rat) :
  w-2*w^2+w^3=w*(1-w)^2 := by grind

theorem bufferedCubic (w : Rat) :
  (1-w)^3*(1+3*w+6*w^2)=1-10*w^3+15*w^4-6*w^5 := by grind

theorem reflectedRatio (x : Rat) :
  (x/2)^2=x^2/4 := by grind

theorem traceInterpolation (d : Rat) :
  (1-2*d)/4+(3+d)/4=1-d/4 := by grind

theorem recursiveLength (u v n : Rat) :
  n*(v+(2*u-v))=2*n*u := by grind

theorem arcInformation (b c d s : Rat) :
  (b+s-c-d)=(b-s)-(c-s)-(d-s) := by grind

theorem shellCancellation (a b c : Rat) :
  (2*a-b)-(2*a-c)=c-b := by grind

theorem removePerron (r h v w x y : Rat) (e : r*v+x=h*w+y) :
  r*v+x-y=h*w := by grind

theorem twoGeometry (H S D L X Y : Rat) :
  (X-Y)+2*H-(2*D+L)=(X-(S+D+L))+(S+2*H-D-Y) := by grind

theorem fourTraces (a b c : Rat) :
  2*b=a-(a-2*b+c)+c := by grind

theorem oddSector (x : Rat) :
  (1+x)^2-2*(1-x^2)+(1-x)^2=4*x^2 := by grind

theorem cyclicPurity (x : Rat) :
  (1-x^2)^2=(1-x)^2*(1+x)^2 := by grind

theorem posteriorVariance (a b : Rat) :
  (a-b)^2=a^2-2*a*b+b^2 := by grind

theorem tiltAverage (x y : Rat) :
  x^2+y^2-(x+y)^2/2=(x-y)^2/2 := by grind

theorem squareLower : (11:Nat)*6250<7*10000 := by decide

end ReplicaShift
