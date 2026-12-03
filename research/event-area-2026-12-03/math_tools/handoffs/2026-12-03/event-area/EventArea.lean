import Std
namespace EventArea
open Std Lean.Grind
set_option maxHeartbeats 2000000

def leftP (u : Rat) := -668-372*u-702*u^2+1413*u^3-2367*u^4
def rightP (u : Rat) := 1332+444*u+994*u^2-1967*u^3+2893*u^4
def numerator (u : Rat) := 16000000-9*(1-u)*(u*(leftP u)^2+(rightP u)^2)
def trial (u : Rat) := 500*(u-1)+(1-u)^2*(168+132*u-14*u^2+263*u^3)
def slope (u : Rat) := 500-2*(1-u)*(168+132*u-14*u^2+263*u^3)
                            +(1-u)^2*(132-28*u+789*u^2)

theorem firstComp (u : Rat) :
 (1-u)*leftP u = -1000-trial u+2*u*slope u := by
  unfold leftP trial slope
  grind
theorem secondComp (u : Rat) :
 (1-u)*rightP u = 1000-trial u-2*u*slope u := by
  unfold rightP trial slope
  grind
theorem seam : trial 1 = 0 ∧ slope 1 = 500 := by
  unfold trial slope
  grind
theorem monomial (t c : Rat) (i j : Nat) (a : 0 ≤ t) (b : t ≤ 1) (h : 0 ≤ c) :
    0 ≤ c*t^i*(1-t)^j :=
  Rat.mul_nonneg (Rat.mul_nonneg h (Rat.pow_nonneg a)) (Rat.pow_nonneg (by grind))

theorem third0 (t : Rat) (a : 0 ≤ t) (b : t ≤ 1) :
    0 ≤ numerator ((0+t)/3) := by
  have eq : 59049*numerator ((0+t)/3) =
      1888623216*t^0*(1-t)^10 +
      44605142208*t^1*(1-t)^9 +
      215301157056*t^2*(1-t)^8 +
      473625415512*t^3*(1-t)^7 +
      579010060836*t^4*(1-t)^6 +
      449925237684*t^5*(1-t)^5 +
      287990352855*t^6*(1-t)^4 +
      196444830906*t^7*(1-t)^3 +
      113365178748*t^8*(1-t)^2 +
      38156848632*t^9*(1-t)^1 +
      5252526432*t^10*(1-t)^0 := by
    unfold numerator leftP rightP
    grind
  have nn : 0 ≤ 59049*numerator ((0+t)/3) := by
    rw [eq]
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    all_goals exact monomial t _ _ _ a b (by grind)
  grind

theorem third1 (t : Rat) (a : 0 ≤ t) (b : t ≤ 1) :
    0 ≤ numerator ((1+t)/3) := by
  have eq : 59049*numerator ((1+t)/3) =
      5252526432*t^0*(1-t)^10 +
      66893680008*t^1*(1-t)^9 +
      371996661132*t^2*(1-t)^8 +
      1165237200774*t^3*(1-t)^7 +
      2241749270763*t^4*(1-t)^6 +
      2724359585112*t^5*(1-t)^5 +
      2069167961232*t^6*(1-t)^4 +
      928784779560*t^7*(1-t)^3 +
      215275742496*t^8*(1-t)^2 +
      19760055840*t^9*(1-t)^1 +
      1643563440*t^10*(1-t)^0 := by
    unfold numerator leftP rightP
    grind
  have nn : 0 ≤ 59049*numerator ((1+t)/3) := by
    rw [eq]
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    all_goals exact monomial t _ _ _ a b (by grind)
  grind

theorem third2 (t : Rat) (a : 0 ≤ t) (b : t ≤ 1) :
    0 ≤ numerator ((2+t)/3) := by
  have eq : 59049*numerator ((2+t)/3) =
      1643563440*t^0*(1-t)^10 +
      13111212960*t^1*(1-t)^9 +
      155436156576*t^2*(1-t)^8 +
      1247999961816*t^3*(1-t)^7 +
      5420679840864*t^4*(1-t)^6 +
      13948690111560*t^5*(1-t)^5 +
      22614271899003*t^6*(1-t)^4 +
      23530975599762*t^7*(1-t)^3 +
      15344372048112*t^8*(1-t)^2 +
      5740360197696*t^9*(1-t)^1 +
      944784000000*t^10*(1-t)^0 := by
    unfold numerator leftP rightP
    grind
  have nn : 0 ≤ 59049*numerator ((2+t)/3) := by
    rw [eq]
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    apply Rat.add_nonneg
    all_goals exact monomial t _ _ _ a b (by grind)
  grind


theorem fullPolynomial (u : Rat) (a : 0 ≤ u) (b : u ≤ 1) :
    0 ≤ numerator u := by
  by_cases h : 3*u ≤ 1
  · have h0 := third0 (3*u) (by grind) h
    have eq : (0+3*u)/3=u := by grind
    rw [eq] at h0
    exact h0
  · by_cases v : 3*u ≤ 2
    · have h1 := third1 (3*u-1) (by grind) (by grind)
      have eq : (1+(3*u-1))/3=u := by grind
      rw [eq] at h1
      exact h1
    · have h2 := third2 (3*u-2) (by grind) (by grind)
      have eq : (2+(3*u-2))/3=u := by grind
      rw [eq] at h2
      exact h2

theorem basicCalibration (u : Rat) :
   9-(1-u)*(u+9)=u*(8+u) := by grind
theorem sameArea (x y a b t : Rat) :
  (x+t*a)*b-(y+t*b)*a=x*b-y*a := by grind
theorem chord (x y t : Rat) :
  ((1-t)*x+t*y)^2=(1-t)*x^2+t*y^2-t*(1-t)*(x-y)^2 := by grind
theorem cauchy (x y a b : Rat) :
 (x^2+y^2)*(a^2+b^2)-(x*a+y*b)^2=(x*b-y*a)^2 := by grind
theorem angleFactor (b c : Rat) :
 (16/9)*4*b*(2*c+4*b/6)=(128/9)*b*(c+b/3) := by grind
theorem integerForm (b w : Rat) :
 54*(128/9)*b*(w/2+b/3)=128*b*(3*w+2*b) := by grind
theorem upper (c : Rat) :
   (2-2*c)*(2+2*c)=4*(1-c^2) := by grind
theorem eResidual (r c : Rat) :
 r^2-c^2=2*(r-c)*r-(2*(r-c))^2/4 := by grind
theorem hidden (x y m : Rat) :
 (x-m)*(y-m)=x*y-m*(x+y)+m^2 := by grind
theorem loss (r : Rat) : r+(9/16)*r=(25/16)*r := by grind
theorem constant (x : Rat) :
 (9/16)*x-(25/16)*(9/25)*x=0 := by grind
theorem observedRow (x y w : Rat) : w*x-w*y=w*(x-y) := by grind
theorem firstHalf (x y : Rat) :
  (x-y/2)+y*(7/16)=x-y/16 := by grind
theorem phaseNorm (x y u v : Rat) :
 (x*u-y*v)^2+(x*v+y*u)^2=(x^2+y^2)*(u^2+v^2) := by grind
theorem normalize (x y u v : Rat) :
 (x*y)^2-(u*v)^2=(x*y-u*v)*(x*y+u*v) := by grind
end EventArea
