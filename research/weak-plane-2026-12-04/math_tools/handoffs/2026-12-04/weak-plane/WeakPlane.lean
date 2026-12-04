import Std
namespace WeakPlane
open Std Lean.Grind

theorem cyclicFactor (s z : Rat) : (1+s*s*z)-(s*s+z)=(1-s*s)*(1-z) := by grind
theorem sixColours (b : Rat) : 648*b^2-6*(4+6*b)*(3+12*b)=(b-2)*(216*b+36) := by grind
theorem fourAdjoints (x y z : Rat) :
 (x+x-x-x=0) ∧ (y-y+y-y=0) ∧ (z-z-z+z=0) := by grind
theorem twoShifts (a b : Rat) : ((a+b)/2)^2=(a^2+b^2)/2-(a-b)^2/4 := by grind
theorem energyBalance (w q : Rat) : w^2-(w-q)^2=2*w*q-q^2 := by grind
theorem threeEquicorrelated (r : Rat) :
 (1+2*r)/3-((1+2*r)/3)^2=2*(1-r)/3*((1+2*r)/3) := by grind
theorem detAfterSubtract (a b c d s t : Rat) :
 a*(d-s*b-t*(c-s*a))-(b-t*a)*(c-s*a)=a*d-b*c := by grind
theorem secondHaar (x : Rat) : 4*x*x=(4*x^2-1)+1 := by grind
theorem alternatingPair (a b c d : Rat) :
 ((a+b)^2-a^2-b^2)-((c+d)^2-c^2-d^2)=2*(a*b-c*d) := by grind
end WeakPlane
