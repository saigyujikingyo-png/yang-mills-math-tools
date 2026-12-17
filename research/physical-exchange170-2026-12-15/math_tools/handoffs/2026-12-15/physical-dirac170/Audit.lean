import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Finite scalar identities only. The projection comparisons, inverse moments,
   shell disintegration, Wilson derivatives and limits remain analytic. -/
namespace Dirac170

theorem moveEnd (u v w a b x y z : ℝ) :
    u*(a*x-b*y) + (w*b-v*a)*z = a*(u*x-v*z)-b*(u*y-w*z) := by
  ring

theorem diagonalDeterminant (a b c : ℝ) :
    (0*(0*0-a*a) - c*(c*0-a*b) + b*(c*a-0*b))*(a^2*b^2*c^2) =
      2*(a*b*c)^3 := by
  ring

theorem symmetricCorrection (x y u v a b c : ℝ) :
    (a*x+b*y)*u+(b*x+c*y)*v-((a*u+b*v)*x+(b*u+c*v)*y)=0 := by
  ring

theorem resolventSplit (t r s : ℝ) (h : r=(1+t)*s) :
    t*s^2+(t*s)^2=r*(t*s) := by
  rw [h]
  ring

theorem signedDifference (x y u v : ℝ) :
    (x-u)-(y-v)=(x-y)+(v-u) := by
  ring

theorem crossGain (a b x y : ℝ) :
    a^2*(x+x)^2+2*a*b*(x+y)^2+b^2*(y+y)^2 =
      2*(a+b)*(a*x^2+b*y^2)+2*(a*x+b*y)^2 := by
  ring

theorem smallStaple (x y : ℝ) :
    x^2/2-y^2 ≤ (x+y)^2 := by
  nlinarith only [sq_nonneg (x+2*y)]

theorem schurSquare (a b c u v : ℝ) :
    c*(a*u^2+2*b*u*v+c*v^2)=(a*c-b^2)*u^2+(b*u+c*v)^2 := by
  ring

theorem reservoirAdjoint (q h f : ℝ) :
    q*f-f*(q-h)=f*h := by
  ring

theorem tangent (s t : ℝ) : t*s-s*t=0 := by
  ring

theorem shellWitness (s t m n : ℝ) :
    t*(s-m)-s*(t-n)=s*n-t*m := by
  ring

theorem gaussianOverlap (a : ℝ) :
    9*((3*(1+2*a^2)+6)+(3*(1+2*a^2)+6)-9-9)=108*a^2 := by
  ring

theorem twoOverlaps (a b : ℝ) :
    9*((9+6*a^2)+(9+6*b^2)-18)=54*(a^2+b^2) := by
  ring

theorem singlePhaseDifference (s t m n u v : ℝ)
    (hu : s-m=m*u) (hv : t-n=n*v) :
    s*n-t*m=m*n*(u-v) := by
  calc
    s*n-t*m = (s-m)*n-(t-n)*m := by ring
    _ = m*n*(u-v) := by rw [hu, hv]; ring

theorem spatialTrace (x : ℝ) (hx : 0 ≤ x) (hy : x ≤ 1) :
    2*x^2 ≤ (2+x^2)*x := by
  nlinarith only [mul_nonneg hx (sub_nonneg.mpr hy), mul_nonneg (sq_nonneg x) hx]

end Dirac170
