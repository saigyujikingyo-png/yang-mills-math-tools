import Std

namespace ConditionalShear
open Std Lean.Grind

theorem squareStencil (a b : Rat) : 2*(3/2-2*a+b/2)=3-4*a+b := by grind
theorem angularMargin (a b : Rat) :
    9*(b-a^2)-4*b*(1-2*a+b)=5*b-9*a^2+8*a*b-4*b^2 := by grind
theorem largeShell : 5*((1-15/256)/2 : Rat)-9*(15/128)^2
    -8*(15/128)*((1+15/256)/2)-4*((1+15/256)/2)^2=40179/65536 := by grind
theorem nearShell : 1-(1/3:Rat)^2/(1/5)=4/9 := by grind
theorem middleShell : 1-(1/5:Rat)^2/(3/35)=8/15 := by grind
theorem lastShell : 1-(1/7:Rat)^2/(1/21)=4/7 := by grind
theorem lateFactor (x : Rat) : 3-4*x+x^4=(1-x)^2*(x^2+2*x+3) := by grind
theorem retimedControl (x : Rat) : 3*(1+x)^2-(1+x^4)*(x^2+2*x+3)
    =x*(1-x)*(4+6*x+6*x^2+3*x^3+x^4) := by grind
theorem localRange (x : Rat) : x^2-6*x/5+9/25=(x-3/5)^2 := by grind
theorem normCap : (11/5:Rat)+9/25=64/25 := by grind
theorem nearby : (15/4096:Rat)-1/256= -1/4096 ∧ (-177/1024:Rat)+11/64= -1/1024 := by grind
theorem wavePrice : (1/256:Rat)+11/64+1=301/256 := by grind
end ConditionalShear
