import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Scalar parts of EF1–69. No lattice, functional inequality, or continuum
    assertion is treated as a Lean axiom. -/
namespace Fibre171

theorem chord (x : ℝ) : 2*(1-x)-(1-x^2) = (1-x)^2 := by ring

theorem projectionAbsorb (x b u : ℝ) (hx : 0 ≤ x) (hu : u ≤ 1/2)
    (h : x ≤ b+u*x) : x ≤ 2*b := by
  linarith only [h, mul_le_mul_of_nonneg_right hu hx]

theorem bracket (x y s t : ℝ) :
    (x*t-y*s)+(x*(-y)-y*(-x))+(x*(-t)-y*(-s))+
    (s*(-y)-t*(-x))+(s*(-t)-t*(-s))+((-x)*(-t)-(-y)*(-s)) = 2*(x*t-y*s) := by ring

theorem summationParts (a b x y : ℝ) :
    (b-a)*x+b*(y-x) = b*y-a*x := by ring

theorem determinant (d g l h b z : ℝ) :
    (d-g)*(h-3*b/2)+3*l/2 - 3*(z-l)/2 =
    (d-g)*h-3*(d-g)*b/2+3*l-3*z/2 := by ring

theorem barePower (d g d₀ g₀ b : ℝ) :
    -(3/2)*(d₀-g₀)*b - (3/2)*((d-d₀)-(g-g₀))*b = -(3/2)*(d-g)*b := by ring

theorem centerShift (k m x : ℝ) (hp : 0 < m)
    (h : k*m^2 ≤ m*x) : k*m ≤ x := by
  apply le_of_mul_le_mul_left _ hp
  linarith only [h]

theorem interpolation (r b : ℝ) (h : r^3 ≤ b) (p : 0 ≤ r^3) :
    r^6 ≤ b*r^3 := by
  linarith only [mul_le_mul_of_nonneg_right h p]

theorem parentCharge (t u v c : ℝ) (hc : 0 ≤ c) (h : u ≤ t+v) :
    t+c*(v-u) ≥ (1-c)*t := by
  linarith only [mul_le_mul_of_nonneg_left h hc]

theorem trigger (t m a b h k c : ℝ) (hc : 0 ≤ c)
    (hs : a ≤ t+b) (hg : h-a ≤ k) :
    t-m+c*k ≥ c*(h-(m+b))+(1-c)*(t-m) := by
  linarith only [mul_le_mul_of_nonneg_left hs hc, mul_le_mul_of_nonneg_left hg hc]

theorem slope (p q b r c : ℝ) (h : r+4*c*q ≤ b/2) (hp : 0 ≤ p) :
    -(b-r-4*c*q)*p ≤ -(b/2)*p := by
  linarith only [mul_le_mul_of_nonneg_right h hp]

theorem recursion (p q c : ℝ) (h : 16*q ≤ 3*p) (hc : 0 ≤ c) :
    4*c*q ≤ 3*c*p/4 := by
  linarith only [mul_le_mul_of_nonneg_left h hc]

theorem costCount (u k m n t : ℝ) (h : n*t ≤ 4*(u+k)) (hm : 0 ≤ m) :
    n*t/4-k-m ≤ u := by linarith

theorem weightedRank (a b u v : ℝ) :
    (a+b)*(a*u^2+b*v^2)-(a*u+b*v)^2 = a*b*(u-v)^2 := by ring

theorem oldSplit (h x a : ℝ) :
    (1-h)*x = (1-h)*(x-a)+(1-h)*a := by ring

theorem rootSquare (x y : ℝ) : (x+y)^2 ≤ 2*x^2+2*y^2 := by
  linarith only [sq_nonneg (x-y)]

theorem seam (x y h k u v m : ℝ) :
    ((1-h)*x+h*u)-((1-k)*y+k*v) =
       (1-h)*(x-y)+(k-h)*(y-m)+h*(u-m)-k*(v-m) := by ring

theorem seamPower (r q a : ℝ) :
    r^2*r^4*(a*q^2) = q^2*(a*r^6) := by ring

theorem meshPower (r s t : ℝ) (h : r = t*s) :
    t^4*s^6 = r^4*s^2 := by rw [h]; ring

theorem endpointLoss (x y d k : ℝ) (h : 0 ≤ d)
    (a : d-y = x) (b : 0 ≤ x) (c : x ≤ k) :
    0 ≤ d-max y 0 ∧ d-max y 0 ≤ k := by
  rcases le_total y 0 with h₁|h₁
  · rw [max_eq_right h₁]
    constructor <;> linarith
  · rw [max_eq_left h₁]
    constructor <;> linarith

theorem pairCovariance (p u v : ℝ) :
    p*u^2+(1-p)*v^2-(p*u+(1-p)*v)^2 = p*(1-p)*(u-v)^2 := by ring

theorem rootCenter (m h : ℝ) (hp : 0 ≤ h) (hk : h ≤ m) :
    2*m*(m-h) ≤ 2*(m^2-h^2) := by
  linarith only [mul_nonneg hp (sub_nonneg.mpr hk)]

theorem entropyAbsorb (d m x y z : ℝ)
    (h : d ≤ m+x*y+z) (hyp : y^2 ≤ d) : d ≤ 2*m+x^2+2*z := by
  linarith only [h, hyp, sq_nonneg (x-y)]

theorem spectralDerivative (a b x y : ℝ) :
    -2*((a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2) = -2*a*b*(x-y)^2 := by ring

theorem rankKeep (m n a : ℝ) (h : n ≤ a) (k : a ≤ 2*m+(n-m)/2) :
    n ≤ 3*m := by linarith

theorem projectionLoss (x y a : ℝ) (h : x^2 ≤ a) (k : y^2 ≤ 5*a) :
    (x+y)^2 ≤ 12*a := by linarith only [h, k, sq_nonneg (x-y)]

theorem finiteReturn (v a b m r : ℝ)
    (hv : v-a ≤ r) (h : a+m*b ≤ v/2) :
    v/2 ≤ r-m*b := by
  linarith only [hv, h]

theorem duration (m x a b : ℝ) (h : 0 ≤ m)
    (e : x ≤ 1) (h₁ : 1-a ≤ m*x) (h₂ : b = (1-x)*a) :
    1-b ≤ (m+1)*x := by
  linarith only [h₂, mul_le_mul_of_nonneg_left h₁ (sub_nonneg.mpr e),
    mul_nonneg h (sq_nonneg x)]

#print axioms chord
#print axioms projectionAbsorb
#print axioms bracket
#print axioms summationParts
#print axioms determinant
#print axioms barePower
#print axioms centerShift
#print axioms interpolation
#print axioms parentCharge
#print axioms trigger
#print axioms slope
#print axioms recursion
#print axioms costCount
#print axioms weightedRank
#print axioms oldSplit
#print axioms rootSquare
#print axioms seam
#print axioms seamPower
#print axioms meshPower
#print axioms endpointLoss
#print axioms pairCovariance
#print axioms rootCenter
#print axioms entropyAbsorb
#print axioms spectralDerivative
#print axioms rankKeep
#print axioms projectionLoss
#print axioms finiteReturn
#print axioms duration
end Fibre171
