import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Group

/- Algebra for Return 171. No assertion here about infinite-dimensional
   operators, analytic bounds, conditional distributions or limits. -/
namespace Return171
open Finset

theorem matchingRow (p n : ℝ) (hp : p * (n - 1) = 1) :
    (p-p^2)+2*(n-2)*p^2+(n-2)*p^2 = 4*p*(1-p) := by
  nlinarith only [congrArg (fun x : ℝ => p*x) hp]

theorem covariancePair (a x y : ℝ) (ha : 0 ≤ a) :
    2 * (a*x*y) ≤ a*(x^2+y^2) := by
  nlinarith only [mul_nonneg ha (sq_nonneg (x-y))]

theorem resolventStep (x m : ℝ) (hx : 0 ≤ x) (hm : 1 ≤ m) :
    1+(m+1)*x ≤ 2*(1+m*x) := by
  nlinarith only [mul_nonneg hx (sub_nonneg.mpr hm)]

theorem threeTerms (w g r a z u : ℝ) :
    w*(z-g*r) + (w*g-a)*(r-u) + a*(r-u) = w*(z-g*u) := by
  ring

theorem lossSchur (d m g : ℝ) :
    (1+g*m)*d-d = m*g*d := by
  ring

theorem weightedSkew (g h r w z : ℝ) (hr : r*h=1) :
    r*(h*w-g*z)=w-g*(r*z) := by
  calc
    r*(h*w-g*z) = r*h*w-g*(r*z) := by ring
    _ = w-g*(r*z) := by rw [hr,one_mul]

theorem localCorrection (g h r t x y : ℝ) :
    r*t*(h*x-g*y) = (t*h)*(r*x)-(r*g)*(t*y) := by
  ring

theorem signedAdjoint (a d q p t : ℝ) (h : q=p) :
    t*d-a*q+a*p=t*d := by rw [h]; ring

theorem scatter {ι : Type*} (s : Finset ι) (u v : ι → ℝ) :
    ∑ i ∈ s, ∑ j ∈ s, (u i-u j)*(v i-v j) =
      2*((s.card:ℝ)*(∑ i ∈ s, u i*v i) - (∑ i ∈ s,u i)*(∑ i ∈ s,v i)) := by
  calc
    _ = ∑ i ∈ s, ∑ j ∈ s, ((u i*v i-u i*v j)-(u j*v i-u j*v j)) := by
        apply sum_congr rfl
        intro i _
        apply sum_congr rfl
        intro j _
        ring
    _ = _ := by
      simp only [sum_sub_distrib, sum_const, nsmul_eq_mul, ← mul_sum, ← sum_mul]
      ring

theorem zeroSum (p q r s x y z : ℝ) (h : p+q+r+s=0) :
    p*x+q*y+r*z = p*(x-z)+q*(y-z)-s*z := by
  nlinarith only [congrArg (fun t : ℝ => t*z) h]

theorem determinantRankOne (a b c d : ℝ) :
    (1-a*c)*(1-b*d)-a*d*b*c=1-(a*c+b*d) := by ring

theorem logisticCharge (a b c d : ℝ) (hc : c+d=a+b) :
    (c-a)+(d-b)=0 := by linarith

theorem youngCost (s x a b : ℝ) :
    2*(s*x+a*b) ≤ s^2+x^2+a^2+b^2 := by
  nlinarith only [sq_nonneg (s-x),sq_nonneg (a-b)]

theorem shear {G : Type*} [Group G] (x y : G) :
    ((y*x)*((y*x)⁻¹*y),(y*x)⁻¹*y) = (y,x⁻¹) := by
  apply Prod.ext <;> simp only <;> group

theorem signedTwice {G : Type*} [Group G] (x y : G) :
    let step := fun z : G × G => (z.2,z.1⁻¹)
    step (step (x,y)) = (x⁻¹,y⁻¹) := by rfl

theorem twistedReturn {G : Type*} [Group G] (u x y : G) :
    x*(x⁻¹*u*y)*y⁻¹=u := by group

theorem reflectedRelative {G : Type*} [Group G] (x y h j u : G) :
    (x*h⁻¹*x)*(x⁻¹*u*y)*(y*j⁻¹*y)⁻¹=x*(h⁻¹*u*j)*y⁻¹ := by group

theorem boundaryFixed {G : Type*} [Group G] (x : G) :
    x*x⁻¹*x=x := by group

theorem chamberDifference (t y z b : ℝ)
    (hs : t=y+z) (ht : t ≤ b/8) (hy : b/3 ≤ y) :
    z ≤ -(5*b/24) := by linarith

theorem gateScale (b n : ℝ) :
    b^4*(n*b^2+1) = n*b^6+b^4 := by ring

theorem tangentChange {G : Type*} [Group G] (x a : G) :
    (x*a⁻¹)⁻¹*x*(x⁻¹*a)=a*x⁻¹*a := by group

theorem forwardReverse (a b c s t : ℝ) :
    (b-a+s)-((a-c+t)-(b-c+(t-s)))=2*(b-a) := by ring

theorem positiveExcess (x y h : ℝ) (hh : 0 < h) (hx : x ≤ y) :
    h*(x-h) ≤ y^2 := by
  nlinarith only [sq_nonneg (y-h),sq_nonneg y,
    mul_nonneg (sub_nonneg.mpr hx) (le_of_lt hh)]

theorem resolventDerivative (r k f : ℝ) :
    (-(r*k*r)*r+r*(-(r*k*r)))*f = -2*r^3*k*f := by ring

theorem forceSign (x d q e : ℝ) (h : d=x) :
    (d+q)+(x+e)=2*x+(q+e) := by rw [h]; ring

end Return171
