import Std
namespace FaceMatch
open Std Lean.Grind

theorem sharpTwo (s : Rat) : 1-s^2=(1-s)*(1+s) := by grind

theorem etaTwo (s e : Rat) (h : e ≤ 1-s^2) (hs : s ≤ 1) :
    e ≤ 2*(1-s) := by
  have hz : 0 ≤ 1-s := by grind
  have hh := Rat.mul_le_mul_of_nonneg_left hz hz
  grind

theorem fineGain (s e f : Rat) (h1 : 1-e ≤ s) (h2 : s ≤ f) :
    1-f ≤ e := by grind

theorem shortThreshold (e h p : Rat) (hi : e ≤ 1-h)
    (hp : 1-p ≤ h) : e ≤ p := by grind

theorem childSplit (a b c : Rat) (h : c ≤ a*b) :
    a^2 + 2*c + b^2 ≤ (a+b)^2 := by grind

theorem unequalPosterior :
    ((1:Rat)/3)^2/((1/3)^2+(2/3)^2)=1/5 ∧ (1:Rat)/3 ≠ 1/5 := by grind

theorem midpointPrefix (a b h : Rat) :
    (a^2+b^2)*h/2-a*b*h=(a-b)^2*h/2 := by grind

theorem weightedPrefix (a b c : Rat) :
    1-(1-a)*(1-b)*(1-c)=a+(1-a)*b+(1-a)*(1-b)*c := by grind

theorem blockResidual (x y : Rat) (z : 0 ≤ y) (w : y ≤ x) :
    2*x*(x-y) ≤ 2*(x^2-y^2) := by
  have h := Rat.mul_le_mul_of_nonneg_left w z
  grind

theorem blockThree (a b c : Rat) (h : 0 ≤ c) :
    (a+2*b+c)-a ≤ 2*(b+c) := by grind

theorem testQuartic (z u v : Rat) :
    4*(z^2-u*z-v)=(2*z-u)^2-u^2-4*v := by grind

theorem cutoff (a p q : Rat) (hp : 2*a < p) (hq : q ≤ a) :
    p ≤ 2*(p-q) := by grind

theorem coolingNormal (x y s : Rat) : (s-s*x)+s*(x-y)=s*(1-y) := by grind

theorem gramTwice (x y : Rat) : x^2-y^2=(x-y)*(x+y) := by grind

theorem strongPoint :
    (3017:Rat)/100000*511-15/1000*512=773687/100000 ∧
    (1920:Rat)*(1+1/1000)<2000 := by grind

theorem thresholdPower (x : Rat) :
    x^2+2*x*(1-x)+(1-x)^2=1 := by grind

end FaceMatch
