import Std
namespace CycleEntropy
open Std Lean.Grind

theorem signedShape (a b c d : Rat) :
    (4*a-b)/3-2*(2*a-c)/3-(3*b-d)/6=(4*c+d-5*b)/6 := by grind

theorem splitShape (b c d g : Rat) :
    (4*c+d-5*b)/6-2*(c-g)/3=(4*g+d-5*b)/6 := by grind

theorem splitUpper (a b c z s : Rat) (h : (1-s)*z ≤ a/2+(1/2-s)*b) :
    (1-s)*(4*z+c-5*b) ≤ 2*(a-b+(1-s)*(c-b)/2) := by grind

theorem emptyLong (w u : Rat) (h : (1-w)*u=2-w) :
    (1-w)*(u-1)/2=1/2 := by grind

theorem emptyShort (w u : Rat) (h : (1-w)*u=1/2-w) :
    (1-w)*(1-u)/(1-1/4)=2/3 := by grind

theorem pairedOffset (x y w : Rat) :
    (w*x^2+w*y^2)/2-w*x*y=w*(x-y)^2/2 := by grind

theorem budgetUpper (a b c s t u e : Rat)
    (ha : a ≤ s+e/8) (hb : t ≤ b) (hc : u ≤ c) :
    a/3-2*b/3-c/6 ≤ s/3-2*t/3-u/6+e/24 := by grind

theorem budgetLower (a b c s t u e f : Rat)
    (ha : s ≤ a) (hb : b ≤ t+e/8) (hc : c ≤ u+f/8) :
    s/3-2*t/3-u/6-e/12-f/48 ≤ a/3-2*b/3-c/6 := by grind

theorem middle (a b s t e : Rat) (ha : a ≤ s+e/8) (hb : b ≤ t+e/8) :
    a+b ≤ s+t+e/4 := by grind

theorem truncation (x y u v b : Rat)
    (hx : u ≤ x) (hy : v ≤ y) (hu : x ≤ u+b) (hv : y ≤ v+b) :
    -b ≤ x-y-(u-v) ∧ x-y-(u-v) ≤ b := by grind

theorem chordCounts (v : Rat) :
    8*(2*v+1)=16*v+8 ∧ 4*(2*(v/4)+1)=2*v+4 := by grind

theorem binaryMoment (t : Rat) :
    4*((1+t)/2)*((1-t)/2)=1-t^2 := by grind

theorem dualCauchy (a b c d u : Rat) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : u ≤ 4*b*c) (hd : u ≤ 4*a*d) (hs : a+b=1) :
    u ≤ 4*a*b*(c+d) := by
  have h1 := Rat.mul_le_mul_of_nonneg_left hc ha
  have h2 := Rat.mul_le_mul_of_nonneg_left hd hb
  have hu : a*u+b*u=u := by grind
  grind

theorem sharpOdd (b : Rat) :
    (1-b^2)^2+(2*b)^2=(1+b^2)^2 := by grind

theorem vacuumBound (x y b : Rat) (h : x ≤ 960*b) (hy : 0 ≤ y) :
    2*x-y ≤ 1920*b := by grind

end CycleEntropy
