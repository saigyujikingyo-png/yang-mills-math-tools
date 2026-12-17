import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/- Scalar algebra only. No axiom about the Wilson measure. -/
namespace Bath171

theorem fluxSign (a b c : ℝ) : -a-(b-a)+b-c = -c := by ring

theorem routeNorm (u v z : ℝ) :
    (u-v)^2 - (u-z)^2 = (z-v)*(2*u-v-z) := by ring

theorem resolventScale (m d x : ℝ) (hd : 1 ≤ d) :
    m*x*(d+m*x) ≤ d*(m*x)*(1+m*x) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hd) (sq_nonneg (m*x))]

theorem conditionalAdjoint (g w v Dw Dv : ℝ) :
    -(w*Dv + Dw*v) + g*w*v = w*(-Dv+g*v) - Dw*v := by ring

theorem weightGap (x : ℝ) (hx : 8*x ≤ 1) :
    (13:ℝ)/8 ≤ 7/4-x := by linarith

theorem costAdd (v u r s : ℝ) :
    (v*r+u*s)^2 + (v*s-u*r)^2 = (v^2+u^2)*(r^2+s^2) := by ring

theorem majorant (Q a b e : ℝ) (q : Q ≤ a*b+e)
    (bound : b^2 ≤ Q + e) :
    Q ≤ a^2 + 3*e := by
  nlinarith [sq_nonneg (a-b)]

theorem cutGap (y e : ℝ)
    (h : y^2 ≤ 128*e) : y^2/128 ≤ e := by linarith

theorem incidence (g : ℝ) (hg : 0 ≤ g) (h1 : g ≤ 1) :
    1-g ≤ 1-g^2 := by nlinarith

theorem fluxBalance (l a b w : ℝ) :
    (a-b)*w + (l-a)*w + (b-l)*w = 0 := by ring

theorem inverseGradient (M h : ℝ) (hM : h < M) :
    0 < 2*M - 2*h := by linarith

theorem singularPair (c : ℝ) : 2 ≤ 1^2+1^2+c^2 := by nlinarith

theorem cap (r : ℝ) :
    1+(r+2)^2 ≤ 6*(1+r^2) := by
  nlinarith [sq_nonneg (5*r-2)]

theorem volumeCancel (x y u v : ℝ) (h : x+y+u=v) :
    x - (v - y) = -u := by linarith

theorem thirdMoment (x : ℝ) (h2 : x ≤ 2) :
    x^3 ≤ 2*x^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h2) (sq_nonneg x)]

theorem relativeRoot (x y : ℝ) :
    4*(x^3+y^3) - (x+y)^3 = 3*(x+y)*(x-y)^2 := by ring
end Bath171
