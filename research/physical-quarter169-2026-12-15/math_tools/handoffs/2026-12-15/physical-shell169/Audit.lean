import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Finite algebra from SH7–9, SH19, SH31–33. No spectral, measure
   disintegration or lattice-limit statements are formalized here. -/
namespace Shell169

/-- SH7 after applying the two commutator terms to a scalar test. -/
theorem extendCross (gj gk gl Bik Bil dk dl dj : ℝ) :
    gj * (Bil * dk - Bik * dl) + (gl * Bik - gk * Bil) * dj =
    Bil * (gj * dk - gk * dj) - Bik * (gj * dl - gl * dj) := by
  ring

/-- SH9 for distinct auxiliary edges, including the term that would remain
    if the two recipient edges shared a face. -/
theorem bridge (gu gv gi gj Buv Bij du dv di dj : ℝ) :
    -gu * Bij * dv - gi * Buv * dj + gv * Bij * du + gj * Buv * di =
    Buv * (gj * di - gi * dj) + Bij * (gv * du - gu * dv) := by
  ring

/-- The three skew columns of one row of the mixed block in SH8. -/
theorem starGram (x y z a b c : ℝ) :
  (y*a-x*b)^2 + (z*a-x*c)^2 + (z*b-y*c)^2 =
    (x^2+y^2+z^2)*(a^2+b^2+c^2) - (x*a+y*b+z*c)^2 := by
  ring

/-- Scalar spectral minimization for the transport cost in SH2. -/
theorem transport (k m q F f r : ℝ) (hm : 0 ≤ m)
    (he : k*f+r=q) (hn : f=m*k*r) :
    f^2 + m*r^2 ≤ F^2 + m*(q-k*F)^2 := by
  rw [← he, hn]
  nlinarith only [sq_nonneg (F-m*k*r), mul_nonneg hm (sq_nonneg (k*(F-m*k*r)))]

/-- The scalar Cauchy inequality in SH19. -/
theorem dualCauchy (a b u v : ℝ) :
    (a*u+b*v)^2 ≤ (a^2+b^2)*(u^2+v^2) := by
  nlinarith only [sq_nonneg (a*v-b*u)]

/-- Sign of the surviving radial coefficient in SH32. -/
theorem signedRadial (x y d z w : ℝ) :
    (x*z - y*(d-z)) - (x*w - y*(d-w)) = (x+y)*(z-w) := by
  ring

/-- The rank-six local witness in SH33, with the mean made explicit. -/
theorem sixStar (a b c d e f : ℝ) :
    let u := (a+b+c+d+e+f)/6
    (a-u)^2+(b-u)^2+(c-u)^2+(d-u)^2+(e-u)^2+(f-u)^2+(2*u)^2 =
       (a^2+b^2+c^2+d^2+e^2+f^2) - (a+b+c+d+e+f)^2/18 := by
  dsimp only
  ring

theorem sixFloor (a b c d e f : ℝ) :
   (2/3 : ℝ)*(a^2+b^2+c^2+d^2+e^2+f^2) ≤
       (a^2+b^2+c^2+d^2+e^2+f^2) - (a+b+c+d+e+f)^2/18 := by
  nlinarith only [sq_nonneg (a-b), sq_nonneg (a-c), sq_nonneg (a-d),
    sq_nonneg (a-e), sq_nonneg (a-f), sq_nonneg (b-c), sq_nonneg (b-d),
    sq_nonneg (b-e), sq_nonneg (b-f), sq_nonneg (c-d), sq_nonneg (c-e),
    sq_nonneg (c-f), sq_nonneg (d-e), sq_nonneg (d-f), sq_nonneg (e-f)]

end Shell169
