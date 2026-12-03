import Std
namespace MirrorCone
open Std Lean.Grind
set_option maxHeartbeats 1200000

theorem square (x : Rat) : 0 ≤ x^2 := by
  cases (Rat.le_total : 0 ≤ x ∨ x ≤ 0) with
  | inl h => exact Rat.pow_nonneg h
  | inr h =>
    have hp : 0 ≤ (-x)^2 := Rat.pow_nonneg (by grind)
    grind

theorem slope (x y : Rat) : (x+y)^2-(x-y)^2 = 4*x*y := by grind
theorem rotateFour (a b c d : Rat) :
  ((a+b+c+d)/4)^2 - (a^2+b^2+c^2+d^2)/16 =
  (a*b+a*c+a*d+b*c+b*d+c*d)/8 := by grind
theorem crossFour (a b c d u v w z : Rat) :
  (a+b+c+d)*(u+v+w+z)-(a*u+b*v+c*w+d*z)=
  a*(v+w+z)+b*(u+w+z)+c*(u+v+z)+d*(u+v+w) := by grind
theorem costBoth (g h k : Rat) :
  2*(g+h)+127*(2*(h+k)) = 2*g+256*h+254*k := by grind
theorem tauRow (e : Rat) : 1/128+(1-1/128)*e=(1+127*e)/128 := by grind
theorem tau32 : (1:Rat)/128+(1-1/128)/32=159/4096 := by grind
theorem tau6 : (1:Rat)/128+(1-1/128)/6=133/768 := by grind
theorem tau3 : (1:Rat)/128+(1-1/128)/3=65/192 := by grind
theorem shiftRow (v d b t e : Rat) :
  (1-t)*(v-e*d)-(b-(t+(1-t)*e)*d)=(1-t)*v-b+t*d := by grind
theorem sumWeights (w z x y : Rat) :
  (w+z)*(w*x^2+z*y^2) - (w*x+z*y)^2 = w*z*(x-y)^2 := by grind
theorem halfLoss (x y a b : Rat) (h : a+b=1) (h' : a-b=x) :
  a*y=(1+x)*y/2 := by grind
theorem traceCone (x y : Rat) (hx : 0 ≤ x) (hy : 0 ≤ y) : 0 ≤ 2*x+y := by grind
theorem dualWell (r x y : Rat) :
  r*(x-y)^2-((r-r^2)*x^2+(r-1)*y^2)=(r*x-y)^2 := by grind
theorem wellIneq (r x y : Rat) :
  (r-r^2)*x^2+(r-1)*y^2 ≤ r*(x-y)^2 := by
  have h := dualWell r x y
  have h' := square (r*x-y)
  grind
theorem edgeRatio (c u : Rat) :
  (c-u)^2+(c+u)^2-2*(c-u)*(c+u)=4*u^2 := by grind
theorem wellCost (x t u r : Rat) :
  (1-r)*x+r*t-(1-u)*x-u*t=(r-u)*(t-x) := by grind
theorem mgf (x a l : Rat) :
  8*a^2*(-l*x/2+a^2*l^2/2)+x^2=(2*a^2*l-x)^2 := by grind
theorem tangent (x p : Rat) : p^2+2*p*(x-p) ≤ x^2 := by
  have h := square (x-p)
  grind
theorem meanProd (x y a b : Rat) :
  2*(x*a+y*b)-(x+y)*(a+b)=(x-y)*(a-b) := by grind
theorem laguerreTrace (k : Rat) :
  (8*k*(k+5/2)/175)*35=(2*k/5)*(4*k+10) := by grind
theorem angle (x y a b : Rat) :
  (x*a+y*b)^2+(x*b-y*a)^2=(x^2+y^2)*(a^2+b^2) := by grind
theorem gammaTail : (836:Nat)*100000*1000<863*100000000 := by decide
theorem jensen : (32:Nat)*(4*61)^4 > (9*64)^4 := by decide
theorem radical : (17*100000-2944:Nat)^2 < 288*100000^2 := by decide
theorem overlap : (8:Nat)^5*1000^4>9^5*863^4 := by decide
theorem clock (x y z : Rat) :
  x+z-2*y=(z-y)-(y-x) := by grind
theorem window (x y a b : Rat) :
  (x*a-y*b)^2+(x*b+y*a)^2=(x^2+y^2)*(a^2+b^2) := by grind

def prefixSum (w : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n+1 => prefixSum w n + (w (n+1) - w n)
theorem commonStart (w : Nat → Rat) (n : Nat) :
  prefixSum w n = w n - w 0 := by
  induction n with
  | zero => rw [prefixSum]; grind
  | succ n ih =>
    rw [prefixSum,ih]
    grind

def offsets (d : Nat) : Nat → Nat
  | 0 => 0
  | n+1 => offsets d n + n*d
theorem lostEnds (d n : Nat) :
  2*offsets d n+n*d=n*n*d := by
  induction n with
  | zero => simp [offsets]
  | succ n ih =>
    rw [offsets]
    grind
end MirrorCone
