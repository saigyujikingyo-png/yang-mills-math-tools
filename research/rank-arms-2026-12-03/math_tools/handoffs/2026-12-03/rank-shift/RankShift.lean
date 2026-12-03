import Std
namespace RankShift
open Std Lean.Grind

theorem entry (p q t : Rat) (h : p ≤ q) (a : 0 ≤ t) : p*t ≤ q*t :=
  Rat.mul_le_mul_of_nonneg_right h a

theorem firstColumn (i m l : Nat) (h : l < m*i) :
    l ≤ m*i := by omega

theorem divisionRemainder (q k r : Nat) (hq : 1 ≤ q) (hr : r < k) :
    q*k + r ≤ q*(2*k) := by
  have a : k ≤ q*k := Nat.le_mul_of_pos_left _ hq
  rw [show q*(2*k)=q*k+q*k by grind]
  omega

theorem smallCount (n k : Nat) (h : n < k) : n ≤ k-1 := by omega

theorem correctionExample : (4:Rat)/9 > 1/3 := by grind

theorem goodComplement (p q u d : Rat) (h : q*u ≤ p*d) :
    min p (q*u) ≤ p*d := by grind

theorem smoothEnvelope (p t r : Rat) (g : 0 ≤ r) (h : 0 ≤ t) :
    min p (p+r*t) = p := by
  have a : 0 ≤ r*t := Rat.mul_nonneg g h
  grind

theorem twoTrial (x y z : Rat) :
    (x-y)*(x-z)=x^2-x*y-x*z+y*z := by grind

theorem secondMark (a b : Rat) :
    a^2+2*a*b+b^2=(a+b)^2 := by grind

theorem deleteCount (w : Rat) (h : 216*w ≤ 1) : 2*(72*w) ≤ 1-72*w := by grind

theorem spinSum (n : Rat) :
    n*(n+2)/2+(n+1)+1/2=(n+1)*(n+3)/2 := by grind

theorem columnConstant (v n b : Rat) :
    (3*v)*(8*n*b)^2/8=24*v*n^2*b^2 := by grind

theorem traceSquare (p q : Rat) :
    (p^2-q^2)^2=(p-q)^2*(p+q)^2 := by grind

theorem hsGap (c : Rat) :
    2-2*c=2*(1-c) := by grind

theorem orientation (a b : Rat) :
    b^2*a+a^2*b=a*b*(a+b) := by grind

theorem labelAcceleration (x y c : Rat) :
    2*x^2-(4*c*x*y-2*c^2*y^2)=2*(x-c*y)^2 := by grind

end RankShift
