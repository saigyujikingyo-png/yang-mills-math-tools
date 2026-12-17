import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Finite identities from EZ8--73. No spectral, Wilson or continuum assumptions. -/
namespace Einstein170

theorem bridgeMean (a b x y : ℝ) :
    (1-b)*((1-a)*x + a*y) + (b-a)*y = (1-a)*((1-b)*x+b*y) := by ring

theorem bridgeVariance (a b : ℝ) :
    (1-b)^2*(a*(1-a)) + (b-a)*(1-b)*(1-a) = b*(1-b)*(1-a)^2 := by ring

theorem heatSquare (a x y z : ℝ) :
    (1-a)*(z-x)^2 + a*(z-y)^2 =
      (z-((1-a)*x+a*y))^2 + a*(1-a)*(x-y)^2 := by ring

theorem heatWeight (s u v ux uxx vxx px pxx a b c : ℝ) :
    s*((uxx*v-u*vxx)*a+v*(u*pxx+2*ux*px)*b) =
      s*(v*(uxx*a+2*ux*b*px+u*(b*pxx+c*px^2))-u*a*vxx)-s*u*v*c*px^2 := by ring

theorem driftGap {x y i o : ℝ} (l : o ≤ x) (r : o ≤ y)
    (s : x ≤ i) (t : y ≤ i) : -(i-o) ≤ x-y ∧ x-y ≤ i-o := by
  constructor <;> linarith

theorem driftSecond {x m o s : ℝ} (ho : 0 ≤ o) (h : o ≤ x) (a : m ≤ s) :
    m-2*o*x+o^2 ≤ s-o^2 := by
  linarith only [a, mul_nonneg ho (sub_nonneg.mpr h)]

theorem split (x y m : ℝ) : (x-y)^2 ≤ 2*(x-m)^2+2*(y-m)^2 := by
  linarith only [sq_nonneg (x+y-2*m)]

theorem supportExclusion {p q : ℝ} (hp : 19/80 ≤ p) (hq : q ≤ 1/20)
    (h : p ≤ q+2/100) : False := by linarith

theorem kernelBound (u v : ℝ) {b : ℝ} (h : 0 ≤ b) (k : b ≤ 1) :
    (u*b)^2 ≤ 2*u*v*b+(u-v)^2*b := by
  linarith only [mul_nonneg (sq_nonneg u) (mul_nonneg h (sub_nonneg.mpr k)),
                 mul_nonneg (sq_nonneg v) h]

theorem resample (x y h k f g m : ℝ) :
    ((1-h)*x+h*f)-((1-k)*y+k*g) =
       (1-h)*(x-y)+(k-h)*(y-m)+h*(f-m)-k*(g-m) := by ring

theorem activeEvent {x s m t : ℝ} (h : m ≤ s) (a : t ≤ x-s) :
    m+t ≤ x := by linarith

theorem priceSquare {s t u : ℝ} (h : 0 ≤ s-t) (k : s-t ≤ u) (p : 0 ≤ t) :
    (s-t)^2 ≤ u*s := by
  linarith only [mul_nonneg h (sub_nonneg.mpr k), mul_nonneg p (le_trans h k)]

theorem absorb {x b e : ℝ} (h : x ≤ b+e*x) (p : 0 ≤ x) (q : e ≤ 1/2) :
    x ≤ 2*b := by
  linarith only [h, mul_le_mul_of_nonneg_right q p]

theorem movingCost (r q b : ℝ) : r^2*r^4*(b*q^2) = b*r^6*q^2 := by ring

theorem likelihood (z m : ℝ) : z^2-2*z*m+1 = (z-1)^2+2*z*(1-m) := by ring

theorem twoJump (p a : ℝ) :
    p*(1-a)^2+(1-p)*a^2 = p*(1-p)+(p-a)^2 := by ring

theorem pairedVariance (p x y : ℝ) :
    p*x^2+(1-p)*y^2-(p*x+(1-p)*y)^2 = p*(1-p)*(x-y)^2 := by ring

theorem voteLow {a t d b : ℝ} (ht : t ≤ a+1) (hd : d ≤ a)
    (h : 4*a ≤ t+d+b) : 2*a-1 ≤ b := by linarith

theorem voteHigh {a t d b : ℝ} (ht : 7*a-2 ≤ t) (hd : d ≤ a)
    (h : t-d-b ≤ 4*a-1) : 2*a-1 ≤ b := by linarith

theorem compete {x y : ℝ} (hx : 2/3 ≤ x) (hy : 2/3 ≤ y)
    (h : x+y ≤ 1+30/1000) : False := by linarith

theorem suppression (r : ℝ) :
    (r/2-1)/2 - r/32 = 7*r/32-1/2 := by ring

#print axioms bridgeMean
#print axioms bridgeVariance
#print axioms heatSquare
#print axioms heatWeight
#print axioms driftGap
#print axioms driftSecond
#print axioms split
#print axioms supportExclusion
#print axioms kernelBound
#print axioms resample
#print axioms activeEvent
#print axioms priceSquare
#print axioms absorb
#print axioms movingCost
#print axioms likelihood
#print axioms twoJump
#print axioms pairedVariance
#print axioms voteLow
#print axioms voteHigh
#print axioms compete
#print axioms suppression

end Einstein170

