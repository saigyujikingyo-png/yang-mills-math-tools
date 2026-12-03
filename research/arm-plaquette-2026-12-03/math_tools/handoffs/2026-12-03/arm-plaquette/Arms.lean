import Std
namespace ArmCut
open Std Lean.Grind
theorem reflected (e g m n : Rat) : g-e+(n-m)/2= -(e-g+(m-n)/2) := by grind
theorem shifted (x y z a b : Rat) :
 z+a*(x-z)+b*(y-z)=a*x+b*y+(1-a-b)*z := by grind
theorem product (a b c d u : Rat) :
 (a+u*b)*(c+u*d)=a*c+u*(a*d+b*c)+u^2*(b*d) := by grind
theorem offset (a b c d t : Rat) :
 (a+t*b)*(c+t*d)-a*c=t*(a*d+b*c)+t^2*b*d := by grind
theorem doubleMean (a b c x y z : Rat) :
 (a+b+c)/3*((x+y+z)/3)=(a*x+a*y+a*z+b*x+b*y+b*z+c*x+c*y+c*z)/9 := by grind
theorem nullShift (r q a b : Rat) :
 (r-q)*(a-b)=(r*a-q*a)-(r*b-q*b) := by grind
theorem bernMid (x y z t : Rat) :
 (1-t)^2*x+2*t*(1-t)*(x+y/2)+t^2*(x+y+z)=x+t*y+t^2*z := by grind
theorem energy (a b c : Rat) :
 3*(a^2+b^2+c^2)-(a+b+c)^2=(a-b)^2+(a-c)^2+(c-b)^2 := by grind
theorem productVariance (m n v w : Rat) :
 (v+m^2)*(w+n^2)-(m*n)^2=v*w+v*n^2+w*m^2 := by grind
theorem cap (l : Rat) :
 15*l^2-4*(1+l)=(3*l-2)*(5*l+2) := by grind
theorem logRatio (r : Rat) :
 (1-r^2)^2+4*r^2=(1+r^2)^2 := by grind
theorem barrier (d p b : Rat) :
 (p+d-b*d)+2*d=p+(3-b)*d := by grind
theorem thinning (x : Rat) : (5/3:Rat)*(4*x/5)=4*x/3 := by grind
theorem heavy (x y : Rat) :
 x+5/3*(x+15/2*y+1)=8/3*x+25/2*y+5/3 := by grind
theorem cost :
 (8:Rat)*(379/10)+(75/2)*(347/500)+5<335 := by decide +kernel
theorem gain : (225:Rat)/16=15/4*(15/4) := by decide +kernel

theorem chordUpper (s : Rat) :
  (2*s+12*s^2)*(1-s)^2-(1-(1-s)^2)=s^2*(1+5*(1-2*s)+3*(1-2*s)^2) := by grind
theorem chordCost (s : Rat) : 4*s-(s+6*s^2)=3*s*(1-2*s) := by grind
theorem chordResidual (s d a u v : Rat) :
  d*(1-s*a+u)-((d-s)+s*(1-d*a+v))=d*u-s*v := by grind
theorem weightedMixture (x y t b c : Rat) :
  t*b*x+(1-t)*c*y-(t*x+(1-t)*y)*(t*b+(1-t)*c)=t*(1-t)*(b-c)*(x-y) := by grind
theorem sparseError (n u z v a : Rat) :
  n-a*z=(n-u)+(u-a*v)+a*(v-z) := by grind
theorem countFaces (q : Rat) :
  3*(q-2)*(q-1)^2+6*(q-1)^2=3*q*(q-1)^2 := by grind
theorem jointTail (x z t r : Rat) :
  (1-t)*x+(48*t*z+r)/12-(1+t)*z-(48*t*z+r)/24=(1-t)*(x-z)+r/24 := by grind
theorem boundaryPower :
  -(1:Rat)/40+3/1000+1/100= -3/250 := by decide +kernel
theorem growthPowers :
  (6:Rat)/10=3/5 ∧ (4:Rat)/10+3/5=1 ∧ (3:Rat)/108=1/36 := by decide +kernel
end ArmCut
