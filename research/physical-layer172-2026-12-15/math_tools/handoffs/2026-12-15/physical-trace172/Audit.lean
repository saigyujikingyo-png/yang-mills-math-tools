import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Finite identities for Trace 172. No analytic, probabilistic,
   gauge-theoretic or asymptotic assertion is imported here. -/
namespace Trace172
open Finset

theorem cutoffMatrix (p q m x y : ℝ) :
    (p*x)*m*(q*y)+(q*y)*m*(p*x)
    = (p^2*x)*m*y+(q^2*y)*m*x - (p-q)^2*m*x*y := by ring

theorem derivativeCost (p dp x dx : ℝ) :
    (dp*x+p*dx)^2 - dx*(2*p*dp*x+p^2*dx) = dp^2*x^2 := by ring

theorem derivativeBridge (r s d z : ℝ) :
    (r*s+d*z)^2 ≤ (r^2+d^2)*(s^2+z^2) := by
  nlinarith only [sq_nonneg (r*z-d*s)]

theorem antisymmetricTrace {ι : Type*} (s : Finset ι)
    (a : ι → ι → ℝ) (h : ∀ i j, a i j = -a j i) :
    ∑ i ∈ s, a i i = 0 := by
  apply sum_eq_zero
  intro i _
  linarith [h i i]

theorem colorVector (x y z : ℝ)
    (h : (x,y,z) = (x,-y,-z)) (k : (x,y,z) = (-x,y,-z)) :
    x=0 ∧ y=0 ∧ z=0 := by
  simp only [Prod.mk.injEq] at h k
  rcases h with ⟨_, hy, hz⟩
  rcases k with ⟨hx, _, _⟩
  exact ⟨by linarith, by linarith, by linarith⟩

theorem twoOrders (a c d g r e b u v p : ℝ)
    (h : d=a-g) (t : c=r+e) :
    (d+b+u)+(a+c+v)+p = 2*a+((b+r)+u+v+p+e-g) := by
  linarith

theorem productDivergence (e de r k l : ℝ) :
    de*r+(e-l)*(-(r*k*r)) = de*r-((e-l)*r)*(k*r) := by ring

theorem centerAdjoint (phi delta ds f w q : ℝ) :
    phi*delta-ds*w*q+f*w*q = phi*delta+(f-ds)*w*q := by ring

theorem saturatedDirection (f g w a : ℝ) :
    (f-a*(f-g))*w = (1-a)*f*w+a*g*w := by ring

theorem firstPass (a b c : ℝ) : (a*b+c)^2 ≤ 2*a^2*b^2+2*c^2 := by
  nlinarith only [sq_nonneg (a*b-c)]

theorem resolventCharge (x m : ℝ) :
    m*x+m*(m*x^2) = m*x*(1+m*x) := by ring

theorem rowConvolution (p a b : ℝ) (hp : 0 ≤ p) :
    2*p*a*b ≤ p*a^2+p*b^2 := by
  nlinarith only [mul_nonneg hp (sq_nonneg (a-b))]

theorem integratedSmoothing (x f y z c : ℝ) (h : x+f ≤ y)
    (hc : 0 ≤ c) (hz : z ≤ c*f/2) :
    c*x+z+c*f/2 ≤ c*y := by
  nlinarith only [mul_le_mul_of_nonneg_left h hc, hz]

theorem rankCorrection (k a e : ℝ) (hk : 0 ≤ k) :
    -(k*(a-e)*a) ≤ k*e^2/4 := by
  nlinarith only [mul_nonneg hk (sq_nonneg (2*a-e))]

theorem rankSign (k x a : ℝ) (hk : 0 ≤ k) (hx : 0 ≤ x) :
    -(k*a*x*a) ≤ 0 := by
  nlinarith only [mul_nonneg (mul_nonneg hk hx) (sq_nonneg a)]

theorem weightedAbsorb (x y z p : ℝ) (hp : p ≤ 1/2)
    (h : x^2 ≤ y+x*z+p*x^2) : x^2 ≤ 4*y+4*z^2 := by
  nlinarith only [h, mul_le_mul_of_nonneg_right hp (sq_nonneg x),
    sq_nonneg (x-2*z)]

theorem times (t k d l : ℝ) :
    k+t*(1+l*d)+l = k+(t+l*(1+t*d)) := by ring

theorem weightedTimes (l b : ℝ) : 2*b^3*l ≤ b^6+l^2 := by
  nlinarith only [sq_nonneg (b^3-l)]

theorem cubicalDual (a b e : ℝ) (h : a^2 ≤ b*a+e*a) :
    a^2 ≤ 2*b^2+2*e^2 := by
  nlinarith only [h, sq_nonneg (a-b-e), sq_nonneg (b-e)]

theorem controlledCosts (x y z : ℝ) (h : x=y+z) :
    2*y^2+2*z^2-x^2=(y-z)^2 := by rw [h]; ring

end Trace172
