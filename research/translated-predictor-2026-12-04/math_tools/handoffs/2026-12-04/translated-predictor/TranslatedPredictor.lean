import Std
namespace TranslatedPredictor
open Std Lean.Grind

theorem halfSumDifference (a b : Rat) :
    ((a+b)/2)^2+((a-b)/2)^2=(a^2+b^2)/2 := by grind
theorem directRemainder (x y s t : Rat) :
    ((x-y)/2)^2/2-((x-s)^2+(y-t)^2)/2=
    ((s-t)/2)^2-((x+y-s-t)/2)^2-((x-y)/2-(s-t))^2/2 := by grind
theorem twoError (x y : Rat) :
    2*(x^2+y^2)-(x-y)^2=(x+y)^2 := by grind
theorem dualTerms (a b u v s t : Rat) :
    (a-b)/2*(u-v+(s-t)/2)+(a+b)/2*((s+t)/2)=
    (a-b)*(u-v)/2+(a*s+b*t)/2 := by grind
theorem fixedCorrection (x y z t : Rat) :
    (x-t*y)+(z-t*y)=x+z-2*t*y := by grind
theorem normalizedVariance (n v l : Rat) :
    v*(n-v)-n*l=n*v-v^2-n*l := by grind
theorem threeLayers (r : Rat) : 1-(1+2*r)/3=2*(1-r)/3 := by grind
theorem twoLayers (r : Rat) : 1-(1+r)/2=(1-r)/2 := by grind
theorem commonPart (r : Rat) : (1-r)*(1+r)=1-r^2 := by grind
theorem twoTimeCost (a b c u v : Rat) :
    u*(a*u+b*v)+v*(b*u+c*v)=a*u^2+2*b*u*v+c*v^2 := by grind
theorem fourBranches (a b c d : Rat) :
    (a+b+c+d)^2-(a^2+b^2+c^2+d^2)=2*(a*b+a*c+a*d+b*c+b*d+c*d) := by grind
theorem costScale (x c : Rat) : (16*(x-c))^2/256=(x-c)^2 := by grind
theorem sampleCount : 2*24*16=768 ∧ 768*12=9216 ∧ 2*26*2=104 := by decide
end TranslatedPredictor
