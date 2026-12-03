import Std
namespace RankArms
open Std Lean.Grind

theorem pairCoin (p : Rat) : 2*(2*p*(1-p))=1-(2*p-1)^2 := by grind

theorem conditional (x y a : Rat) :
    (x-a)*(y-a)=x*y-a*(x+y)+a^2 := by grind

theorem meanSquare (a b : Rat) :
    2*(a^2+b^2)-(a+b)^2=(a-b)^2 := by grind

theorem variance (u v h : Rat) (a : u≤h) : u-v≤h-v := by grind

theorem lowerCross (a b : Rat) (l : 0≤a) (h : a≤b) :
    a^2≤b^2 := by
  have h1 : 0≤b := by grind
  have := Rat.mul_le_mul_of_nonneg_left h l
  have := Rat.mul_le_mul_of_nonneg_left h h1
  grind

theorem rowCost (x y : Rat) :
    2*x*y-x^2=y^2-(y-x)^2 := by grind

theorem signLoss (x : Rat) :
    1-x^2=(1-x)*(1+x) := by grind

theorem centralStep (n : Rat) :
    4*(n+1)^2*(3*n+1)-(2*n+1)^2*(3*n+4)=n := by grind

theorem countStep (n : Rat) (hn : 0≤n) :
    3*(2*n)^2≤4*n*(3*n+1) := by grind

theorem shrinkGap (x t : Rat) : x^2-4*t*(x-t)=(x-2*t)^2 := by grind

theorem capBudget (x y k t : Rat) (a : 3*y≤k) (h : 4*t*x≤y) :
    12*t*x≤k := by grind

theorem response (x y z : Rat) (h : x≤y+z) : 3*x≤3*y+3*z := by grind

theorem weightWidth (r : Rat) :
    (r+1)*(r^2-r+1)-2=r^3-1 := by grind

theorem derivative (x y s : Rat) :
    x^2*(y^2+s)-y^2*(x^2+s)=(x-y)*(x+y)*s := by grind

theorem resolvent (x y s : Rat) :
    x*(y^2+s)-y*(x^2+s)=(x-y)*(s-x*y) := by grind

theorem pairedTail (s d x : Rat) :
    d*x*(s+x)+x^2*(s+d)=d*x*s+2*d*x^2+s*x^2 := by grind

theorem cellBound (l h r : Rat) :
    (l+h)*r-l*h-r^2=(r-l)*(h-r) := by grind

theorem sourcePair (a b x y : Rat) :
    (a*x+b*y)^2=a^2*x^2+2*a*b*x*y+b^2*y^2 := by grind

theorem spectator : (4:Rat)*18/100=72/100 ∧
    (4:Rat)*2/100<18/100 ∧ (4:Rat)*1/10<9/10 := by grind

theorem rounding : (1:Rat)/3<4/9 ∧ (4:Rat)/9=(2/3)*(2/3) := by grind

theorem endpoint : ((4:Rat)^3-1)/(3*(4+1)^3)=21/125 ∧
    ((2:Rat)^2=4) := by grind

end RankArms
