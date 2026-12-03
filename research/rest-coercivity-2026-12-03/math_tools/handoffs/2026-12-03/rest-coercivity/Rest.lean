import Std
namespace Rest32
open Std Lean.Grind
theorem complement (m M x : Rat) :
  M*x+m*(1-x) = m+(M-m)*x := by grind
theorem lowerden (k t : Rat) :
  t+k*(1-t)=k-(k-1)*t := by grind
theorem compare (k a b : Rat) :
  k*b*(1+(k-1)*a)-k*a*(1+(k-1)*b)=k*(b-a) := by grind
theorem trunc (t v : Rat) : t*v-t^2*v=t*(1-t)*v := by grind
theorem smooth (x : Rat) : 2*(1-x)^2-(1-x)*(1-x^2)=(1-x)^3 := by grind
theorem time (x t : Rat) : (1-x^2)*t+t*x^2=t := by grind
theorem single : (200:Nat)*994555*81/2=8055895500 := by decide
theorem doublePrice : (400:Nat)*994555*81=32223582000 := by decide
end Rest32

