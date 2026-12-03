import Std
namespace AngularResidual
open Std Lean.Grind
set_option maxHeartbeats 1500000

theorem square (x : Rat) : 0 ≤ x^2 := by
  cases (Rat.le_total : 0 ≤ x ∨ x ≤ 0) with
  | inl h => exact Rat.pow_nonneg h
  | inr h =>
    have hp : 0 ≤ (-x)^2 := Rat.pow_nonneg (by grind)
    grind

theorem turn (s c r t u : Rat) (h : s^2+c^2=1) :
    (t*c+r*s+u)^2+(r*c-t*s)^2 =
    t^2+r^2+u^2+2*u*(t*c+r*s) := by grind
theorem chord (r d t : Rat) (h : (t+d)^2=t^2+r^2) :
    d*(2*t+d)=r^2 := by grind
theorem mixed (a b z : Rat) :
    2*z*(a-b)-z^2-(a^2+b^2)= -2*a*b-(a-b-z)^2 := by grind
theorem conditioned (m z u : Rat) :
    ((m-z-u)^2+(m-z+u)^2)/2 = (m-z)^2+u^2 := by grind
theorem contact (m z u : Rat) :
    (m-z)^2 ≤ ((m-z-u)^2+(m-z+u)^2)/2 := by
  have h := square u
  have hh := conditioned m z u
  grind
theorem split (u v d : Rat) :
    ((u-v)^2/2)-((u^2+v^2)/2-d)=d-u*v := by grind
theorem scale (b c d : Rat) :
    8*(b-c)-9*d/4=8*(b-c-9*d/32) := by grind
theorem trial (x l k u : Rat) (hl : l=u*k) :
    2*x*l-x^2*k=k*u^2-k*(x-u)^2 := by grind
theorem gain (y b l m k n g t u : Rat) (h : l=u*k) :
    (2*y*(m-n*u)-y^2*g-t) - (2*y*(m-b*l)-y^2*g-t) =
      2*y*(b*k-n)*u := by grind
theorem gainRow (x y b k n l m t : Rat) :
    2*((x-b*y)*l+y*m)-((x-b*y)^2+y^2)*k-2*(x-b*y)*y*n-
        (2*x*l-x^2*k)-t =
    2*y*(m-b*l)-y^2*k-t+2*y*(x-b*y)*(b*k-n)+b^2*y^2*k := by grind
theorem addSquare (y a b u : Rat) (h : a=b*u) :
   2*y*a-y^2*b=b*u^2-b*(y-u)^2 := by grind
theorem slope (l x k : Rat) (hx : 0 < x) (h : 0 < 2*x*l-x^2*k) :
    x*k < 2*l := by
  apply Classical.byContradiction
  intro bad
  have hh : 0 ≤ x*(x*k-2*l) := Rat.mul_nonneg (by grind) (by grind)
  grind
theorem improve (s y u x : Rat) (hs : 0 ≤ s) (hy : 0 ≤ y) (hu : x ≤ 2*u) :
    x*y*s ≤ 2*y*s*u := by
  have h : 0 ≤ s*y*(2*u-x) := Rat.mul_nonneg (Rat.mul_nonneg hs hy) (by grind)
  grind
theorem posTrial (b c d : Rat) (hd : 0 < d) (hc : d/10 < c)
    (hn : 9*d/32 < b-c) : 0 < b := by grind
theorem optimal8 : (18761:Nat)*50000000000000000 < 9380759*100000000000000 := by decide
theorem optimal12 : (71737:Nat)*25000000000000000 < 17934409*100000000000000 := by decide
theorem fixed8 : (37591:Nat)*125000000000000000000 < 46989628147*100000000000000 := by decide
theorem fixed12 : (91524:Nat)*7812500000000000000 < 7150364629*100000000000000 := by decide
theorem lower8 :
    -(7676:Rat)/10^16+(27/1000)*(1/5000)*(348857/10^10)
     = 9380759/50000000000000000 := by grind
theorem lower12 :
    (519421:Rat)/10^15+(27/1000)*(1/5000)*(366584/10^10)
     = 17934409/25000000000000000 := by grind
theorem anisotropic (a b e : Rat) :
    a-4*b+4*e = (a-2*b)-2*(b-2*e) := by grind
theorem five (c d : Rat) : c-4*d+4*c=5*c-4*d := by grind
theorem stencil (a b c d e h f : Rat) :
    (a-b-4*(e-f)+4*(c-h))-4*(d-e) =
    (a-4*d+4*c)-(b-4*f+4*h) := by grind
theorem spectralUpper (e c a b r : Rat) (h : a=e+c) (hb : b ≤ r*a)
    (hs : r ≤ 1) (hc : 0 ≤ c) : b-c ≤ r*e := by
  rw [h] at hb
  have hh : 0 ≤ (1-r)*c := Rat.mul_nonneg (by grind) hc
  grind
theorem spectralLower (e c a b r : Rat) (h : a=e+c) (hb : b ≤ r*a)
    (hr : 0 ≤ r) (hc : c ≤ 0) : b-c ≤ -c+r*e := by
  rw [h] at hb
  have hh : 0 ≤ r*(-c) := Rat.mul_nonneg hr (by grind)
  grind
theorem resolvent (r z c : Rat) (h : c*(1-r)^2=r) :
    (1-r)^2*(1+2*c*(1-z))=1-2*r*z+r^2 := by grind
theorem squareScale (y p : Rat) :
   (1+y^2*p^2) * (1+y^2*p^2) = 1+2*y^2*p^2+y^4*p^4 := by grind
theorem quartic (k e : Rat) :
    24*(e^2/8+e/8+k^2*e+2*k^4/3+4*k^2/3) =
      3*e^2+(3+24*k^2)*e+16*k^4+32*k^2 := by grind
theorem cube : (999998:Nat)*999993 > 999990*1000000 := by decide

def accum (p : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n+1 => accum p n + (p (n+1)-p n)
theorem reveal (p : Nat → Rat) (n : Nat) :
    accum p n=p n-p 0 := by
  induction n with
  | zero => rw [accum]; grind
  | succ n ih => rw [accum,ih]; grind
end AngularResidual
