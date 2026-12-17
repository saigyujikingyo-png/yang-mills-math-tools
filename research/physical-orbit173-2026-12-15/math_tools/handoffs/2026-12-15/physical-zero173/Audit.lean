import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Finite checks for Zero 173. The measure, heat, and lattice estimates are in the text. -/
namespace Zero173
open Finset

theorem jacobianTime (j q v dv : ℝ) :
    -(dv * j + v * (-q * j)) = (v * q - dv) * j := by ring

theorem cutSource (j q v dv a da : ℝ) :
    -(dv*j*a + v*(-q*j)*a + v*j*da) =
      j*((v*q-dv)*a - v*da) := by ring

theorem storageMean (a b d m : ℝ) (h : a = b + m*d) (hz : b=0) :
    a = m*d := by linarith

theorem storageSlope (t f u q : ℝ) (h : q*t = u-f) :
    f + t*q = u := by linarith

theorem reserveJacobian (q z l : ℝ) (h : z*(1+l) = q) :
    z+l*z=q := by linarith

theorem correctedCell (b s l r c : ℝ) :
    b*(l + (1-s)*r) - b*c =
        b*(l-s*c) + ((s-1)*b)*c - ((s-1)*b)*r := by ring

theorem cutoffCost (x y : ℝ) :
    (x+y)^2 ≤ 2*x^2+2*y^2 := by nlinarith only [sq_nonneg (x-y)]

theorem exponentialWeightArgument (x y c : ℝ) :
    (x-c)^2 ≤ 2*(x-y)^2+2*(y-c)^2 := by
  nlinarith only [sq_nonneg (x-y-(y-c))]

theorem weightAbsorb (x a b : ℝ) (h : x ≤ a+b+x/2) :
    x ≤ 2*a+2*b := by linarith

theorem productHeat (u h p v dv du : ℝ) :
    (u*p+h*v-2*du*dv)-u*p = h*v-2*du*dv := by ring

theorem commutatorSplit (a p q w u : ℝ) :
    a*p - q = (a*w*u-q) - a*(w*u-p) := by ring

theorem liftedDivergence (a f z k q : ℝ) :
    k*(a - f*z)+q*f = k*a+(q-k*z)*f := by ring

theorem wordSum (a b v c d m : ℝ) :
    (v-a*b) + (a-c-d)*b+d*(b-m)-c*(m-b) =
       v-c*m-d*m := by ring

theorem completeFlow (v a c d r s u : ℝ) :
    (v-a*r) + (a-c-d)*r + d*(r-s) - c*(u-r) =
       v - c*u - d*s := by ring

theorem projectionSplit (x y z w : ℝ) :
    (x-y)*z+(y-w)*z=(x-w)*z := by ring

theorem signedDual (a l t : ℝ) (h : t*a=l) : t*l=t^2*a := by
  rw [← h]
  ring

theorem temporalSum (a b x y : ℝ) :
    (a*x+b*y)^2 ≤ (a^2+b^2)*(x^2+y^2) := by
  nlinarith only [sq_nonneg (a*y-b*x)]

theorem frequencyConstraint (d w t p j : ℝ)
    (hp : p = -d*t) (hj : j=w*t) :
    -d*p + w*j=(d^2+w^2)*t := by
  rw [hp,hj]
  ring

theorem frequencyMinimum (d w t u v : ℝ) (h : -d*u+w*v=0) :
    (-d*t+u)^2+(w*t+v)^2 = (d^2+w^2)*t^2+u^2+v^2 := by
  nlinarith only [congrArg (fun x : ℝ => 2*t*x) h]

theorem constantSlot {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (a : ℝ) (hp : ∑ i ∈ s, p i = 0) :
    ∑ i ∈ s, a*p i = 0 := by
  rw [← Finset.mul_sum, hp, mul_zero]

theorem peakSplit (a n : ℝ) :
    n^2/2 ≤ (n-a)^2+a^2 := by nlinarith only [sq_nonneg (n-2*a)]

theorem liftedCharge (x p y z : ℝ)
    (h : x ≤ p+y+z) : x-p-z ≤ y := by linarith

theorem timeChange (a p j t x : ℝ)
    (h : a=p+j) (k : x=t*a) : x=t*p+t*j := by
  rw [k,h]
  ring

theorem clockMass (x : ℝ) : (1+x)^2 ≤ 2*(1+x^2) := by
  nlinarith only [sq_nonneg (1-x)]

theorem twoLowModes (x y f : ℝ) :
    f*x+f*y+(1-f)*(x+y) = x+y := by ring

theorem payFast (a x y k : ℝ) (h : x ≤ a) (g : y ≤ k) :
    x+y ≤ a+k := by linarith

end Zero173
