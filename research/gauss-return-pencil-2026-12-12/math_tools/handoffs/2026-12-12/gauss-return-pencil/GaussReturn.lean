import Std
namespace GaussReturn
open Std Lean.Grind

theorem cheb13Factor : 6*(5741 : Int) - 985 = 33461 := by decide
theorem exactDenominator : 2*(33461 : Nat)^2 = 2239277042 := by decide
theorem normalizedBudget : (1000000 / 2239277042 : Rat) < 446573/1000000000 := by native_decide
theorem kineticTilt : (8/9 : Rat)^7 < 1/2 := by native_decide
theorem cubicMargin :
  (1 : Rat)/(1+289/1000+(289/1000)^2/2+(289/1000)^3/6)
    + 1000000/2239277042 < 3/4 := by native_decide
theorem flatSheet : (2 : Rat)^4/(2^8*2^4) = 1/256 := by native_decide
theorem haarFourth : (24/8 : Rat)+6*276/16+24*6/256=1713/16 := by native_decide
theorem momentLower :
  (1 : Rat)+3/8^2+(1713/16)/8^4/24 > 104796409/100000000 := by native_decide
theorem lightCube :
  (19614783/1000000000 : Rat)/(104796409/100000000) < 1871704/100000000 := by native_decide
theorem centerChargeFloor : (93018/100000000 : Rat) < 930186083507373/1000000000000000000 := by native_decide
theorem firstReturn : (935857/10000000000000 : Rat) < 93585745700/1000000000000000000 := by native_decide
theorem firstSite : (999997959266/1000000000000 : Rat) < 1-289/1000000000 := by native_decide
theorem secondSite : (999999425525/1000000000000 : Rat) < 1-289/1000000000 := by native_decide
theorem twoCopies (x y : Rat) : (x-y)*(4*x-4*y)=4*(x-y)^2 := by grind
theorem overlap34 : (16/25 : Rat)^34 < 289/1000000000 := by native_decide
theorem neutralBelowFlux : (1827836/100000000000 : Rat) < 93031/100000000 := by native_decide
theorem separatedFluxRatio : (1652829251515614/1000000000000000000 : Rat) < 165283/100000000 := by native_decide
end GaussReturn
