import Std

namespace FaceShift
open Std Lean.Grind

theorem telescopePair (j : Rat) : (j+1)-((j-2)+1)=2 := by grind

theorem twoEdges (a b : Rat) :
    2*(3*a+(b-2*a)/4) = 2*a+(6*a+b)/2 := by grind

theorem threeEdges (a b : Rat) :
    3*(3*a+(b-3*a)/6) = 3*a+(9*a+b)/2 := by grind

theorem denseCost (a b : Rat) :
    3*a+12*(b-4*a)/24 = a+b/2 := by grind

theorem sumExcess (m x y : Rat) :
    m*(3*x+(m-1)*(y-4*x)/24) =
    3*m*x+(m*(m-1)/2)*(y-4*x)/12 := by grind

theorem coshFourth (x : Rat) :
    8*x^4-8*x^2+1=2*(2*x^2-1)^2-1 := by grind

theorem interpolateP (z a : Rat) :
    (1-z)/2+z/4+z/4-2*a=1/2-2*a := by grind

theorem pairCombination (x y z u v w a b : Rat) :
    (a*(x*u-y*v)+b*(x*v+y*u))-(a*(y*v-z*w)+b*(y*w+z*v)) =
    a*(x*u-2*y*v+z*w)+b*((x-z)*v+y*(u-w)) := by grind

theorem witnessBound (x y z : Rat) :
    (x^2+2*y^2+z^2)^2-((x^2-2*y^2+z^2)^2+4*y^2*(x-z)^2)
     =4*y^2*(x+z)^2 := by grind

theorem signedSquare (x y z : Rat) :
    (x^2-2*y^2+z^2)^2+4*y^2*(x-z)^2 =
      (x^2-z^2)^2+4*(x*z-y^2)^2 := by grind

theorem inverseStart (u : Rat) :
    (2*(1-u))/6=(1-u)/3 := by grind

theorem inverseODE (n a b c : Rat) :
    (n+1)*(n+1/2)*a-(n^2-c)*b =
    ((n+1)*(2*n+1)*a-2*(n^2-c)*b)/2 := by grind

theorem errorCap : (25:Rat)/256+24/400<1/6 := by grind

theorem powerGap : (64:Rat)^2>2881 := by grind

theorem degreeBudget (n : Rat) :
    4*(32*n+48)*(n+1)-(6*n+8)^2=92*n^2+224*n+128 := by grind

theorem newCoefficient :
    (4:Rat)/(36*5*(57/2))=2/2565 := by grind

theorem gain : (24:Rat)*2881/80=8643/10 := by grind

theorem geometricTail (x : Rat) :
    (1-x)*(1+x+x^2+x^3)=1-x^4 := by grind

theorem seam2 (x y : Rat) :
    (x-y)^2=x^2+y^2-2*x*y := by grind

theorem seam4 (x : Rat) :
    (2-2*x)^2=6-8*x+2*(2*x^2-1) := by grind

theorem chordTail (j : Rat) :
    (2*j+1)*(2*j-1)=4*j^2-1 := by grind

theorem supportBudget (a b w : Rat)
    (k : a≤b) (t : b≤w) : 4*a≤3*b+w := by grind

end FaceShift
