import Std
namespace LineTransfer
open Std Lean.Grind

theorem green (x y a b q : Rat) :
  x*(q*b+y)-b*(q*x+a)=x*y-a*b := by grind
theorem jump (a b c n d r : Rat)
    (h : n=r*((a+c)/2-d*b)) : 2*n=r*(a+c-2*d*b) := by grind
theorem cross (h k a b d n : Rat) :
  h*(2*d*b-a+2*n)-(2*d*h-k)*b=k*b-h*a+2*h*n := by grind
theorem mass (r : Rat) : (1-r)^2=r*r-2*r+1 := by grind
theorem transfer (r c : Rat) :
  (1-r)^2+r*(2-2*c)=1+r*r-2*r*c := by grind
theorem filterOne (x y : Rat) :
  (x+y)^2-4*x*y=(x-y)^2 := by grind
theorem filterTwo (s a b : Rat) :
  (s+a*a)*(s+b*b)-(a+b)^2*s=(s-a*b)^2 := by grind
theorem filterThree (s a b c : Rat) :
 (s+a*a)*(s+b*b)*(s+c*c)-((a+b+c)*s-a*b*c)^2=
    s*(s-a*b-a*c-b*c)^2 := by grind
theorem residue (a b s : Rat) :
  a^2*(s+b^2)-b^2*(s+a^2)=(a^2-b^2)*s := by grind
theorem contact (u v m : Rat) :
  6+u=(m+u+v)+(6-m-v) := by grind
theorem remPositive (m v : Rat) (hm : m ≤ 1) (hv : v ≤ 4) :
  1 ≤ 6-m-v := by grind
theorem sinTwo (x : Rat) :
  (2-2*x)-(1-x^2)=(1-x)^2 := by grind
theorem coeffDiff (x y : Rat) :
  2*(x^2+y^2)-(x-y)^2=(x+y)^2 := by grind
theorem principalMinor (a b c u : Rat) :
   (a-u)*(c-u)-b^2=a*c-b^2-u*(a+c)+u^2 := by grind
theorem denominator (x y : Rat) :
   (x+y)^2+(x-y)^2=2*(x^2+y^2) := by grind
theorem frequencyGrid : (3:Nat)*4*2=24 := by decide
theorem estimate : (4:Nat)*4*24=3*128 := by decide
theorem chainCount : (2:Nat)*64*56=7168 := by decide
theorem fullModes : (3:Nat)+4=7 ∧ (2:Nat)*4+(2:Nat)*6=20 := by decide
theorem beta1 : (145894576:Nat)^2<21285227569477419 ∧
  (21285227569477419:Nat)≤145894577^2 := by decide
theorem beta2 : (461772673:Nat)^2<213234001859953188 ∧
  (213234001859953188:Nat)≤461772674^2 := by decide
end LineTransfer
