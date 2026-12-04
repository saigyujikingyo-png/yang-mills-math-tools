import Std
namespace ZeroModeStrip
open Std Lean.Grind

theorem weakCoordinates (x : Rat) :
    (x-44*x^2+256*x^3)/256=x/256-11*x^2/64+x^3 := by grind
theorem sourceSquare (x : Rat) :
    (x/256-11*x^2/64+x^3)^2 =
      (x^2-88*x^3+2448*x^4-22528*x^5+65536*x^6)/65536 := by grind
theorem simultaneousCorrection (q w tw : Rat) (hw : w-tw=q) : q+tw-w=0 := by grind
theorem zeroAverage (x y z : Rat) :
    ((y+z)/2-x)+((z+x)/2-y)+((x+y)/2-z)=0 := by grind
theorem leastSquaresExpansion (a b c d : Rat) :
    (a-b)^2+(c-d)^2 = a^2+c^2-2*(a*b+c*d)+b^2+d^2 := by grind
theorem twoByTwoCofactor (a b c s t : Rat) :
    a*(b*s^2-2*c*s*t+a*t^2)=(a*t-c*s)^2+(a*b-c^2)*s^2 := by grind
theorem weakRoot (x : Rat) (hx : x=1/64) :
    4*(x/256-11*x^2/64+x^3)+(3*x)/256-11*(3*x)^2/64+(3*x)^3=0 := by grind
theorem independentRanks : (2*6*3/64 : Rat)<1 := by grind
theorem unionOne : (1/100+1/100+15/1000 : Rat)=35/1000 := by grind
theorem unionTwo : (2*(35/1000) : Rat)=7/100 := by grind
theorem sixWeakError : (1-328/100000000000 : Rat)<(9999999983601/10000000000000 : Rat)^2 := by grind
theorem fourOlderTable : (1-53071/100000000 : Rat)<(999735/1000000 : Rat)^2 := by grind
end ZeroModeStrip
