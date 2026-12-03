import Std
namespace TimePlan
open Std Lean.Grind
set_option maxHeartbeats 1600000

theorem centre (x y r : Rat) :
    (x-r)*(y-r) = x*y-r*(x+y)+r^2 := by grind

theorem centredCost (a b c r : Rat) (h : a*r = b) :
    a*(c-2*r*b+r^2*a) = a*c-b^2 := by grind

theorem twoByTwo (a b c d : Rat) :
    (a*d-b*c)^2 = a^2*d^2+b^2*c^2-2*a*b*c*d := by grind

theorem rawCorrection (gy uy uw : Rat) :
    gy-uw = uy-uw+(gy-uy) := by grind

theorem projectedCorrection (gy uy uw k : Rat) :
    gy-uw-k = uy-uw+(gy-uy-k) := by grind

theorem lagSigns (a b c d r : Rat) :
    (b-d)-r*(a-c) = -(r*(a-c)-(b-d)) := by grind

theorem pairedSigns (x y a b : Rat) :
    x*a-y*a+y*b-x*b = (x-y)*(a-b) := by grind

theorem bracket (x y a b : Rat) :
    a*x^2*(1-y^2)-b*y^2*(1-x^2)-a*(x^2-y^2) = (a-b)*y^2*(1-x^2) := by grind

theorem pairedProduct (x y : Rat) :
    (x-y)*(x^2-y^2)=(x-y)^2*(x+y) := by grind

theorem twoRoots (x y : Rat) : x-x*y^2-y+y*x^2=(x-y)*(1+x*y) := by grind

theorem alternant (x y : Rat) :
    x*(1-x^2)*(1-y^4)-y*(1-y^2)*(1-x^4) =
      (x-y)*(1-x*y)*(1-x^2)*(1-y^2) := by grind

theorem cutEliminate (a d r b e : Rat) (h : a ≤ r + b)
    (hd : d*b ≤ r+e) (hp : 0 ≤ d) :
    d*a ≤ (1+d)*r+e := by
  have h1 := Rat.mul_le_mul_of_nonneg_left h hp
  grind

theorem netQuarter (a e : Rat) (h : 4*e ≤ a) :
    a-e-2*e ≥ a/4 := by grind

theorem normPair (x y : Rat) : (x-y)^2 ≤ 2*(x^2+y^2) := by
  by_cases h : 0 ≤ x+y
  · have h1 := Rat.mul_nonneg h h
    grind
  · have h2 : 0 ≤ -(x+y) := by grind
    have h1 := Rat.mul_nonneg h2 h2
    grind

theorem angle (a b c d : Rat) :
    (a*c+b*d)^2+(a*d-b*c)^2=(a^2+b^2)*(c^2+d^2) := by grind

theorem signedScan (x y : Rat) : (2*x-y)^2=4*x^2-4*x*y+y^2 := by grind

theorem lagSquare (a b x : Rat) :
    (a*x+b*x^2)^2=a^2*x^2+2*a*b*x^3+b^2*x^4 := by grind

theorem prefixResidual (c f d u a z : Rat) (h : a*z=f) :
    c-u*f-(d-a*u)*z=c-d*z := by grind

theorem prefixPositive (l z t : Rat) (hl : 0 ≤ l) (hz : 0 ≤ z) (ht : z ≤ t) :
    0 ≤ l*z ∧ l*z ≤ l*t := by
  exact ⟨Rat.mul_nonneg hl hz, Rat.mul_le_mul_of_nonneg_left ht hl⟩

theorem exitLoss (m M c : Rat) :
    M*c-(M-m)*c=m*c := by grind

theorem betaControl (n : Rat) :
    (2*n+1)*(2*n+7)*(n+8)-(2*n+9)*(2*n+7)*n =
      8*(n+1)*(2*n+7) := by grind

theorem gaussianDrift (n : Rat) :
    6*(2*n+9)-2*(5-2*n)=16*n+44 := by grind

theorem pole : ((1:Rat)-1/2)^2=(1/2)*(1/2) := by decide +kernel
theorem halfRead : (4:Rat)/5*(1/2)=2/5 := by decide +kernel
end TimePlan
