import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Finite calculations from Current 174. Continuous and probability estimates
   are proved in the accompanying text. -/
namespace Current174
open Finset

theorem defectForm (x q p : ℝ) (h : q * x = 1 - p) :
    p + x*q = 1 := by linarith

theorem freeVariance (first second : ℝ) :
    2 * (1152 * (1 - first)) - 1152 * (1 - 2*first + second) =
      1152 * (1 - second) := by ring

theorem freeThreshold (c v : ℝ) (h : v ≤ 2*c)
    (η : ℝ) (g : 0 ≤ 1-η) :
    2*η*c ≤ 2*c-(1-η)*v := by
  nlinarith only [mul_le_mul_of_nonneg_left h g]

theorem freeLinear32 :
    (576:ℝ)*32 = 18432 ∧ (324:ℝ)*32^2 = 331776 := by
  constructor <;> ring

theorem freeLinear18 :
    (1024:ℝ)*18 = 18432 ∧ (1024:ℝ)*18^2 = 331776 := by
  constructor <;> ring

theorem freeLinear9 :
    (2048:ℝ)*9 = 18432 ∧ (4096:ℝ)*9^2 = 331776 := by
  constructor <;> ring

theorem heatProduct (d m b Δ f db df : ℝ) :
    -2*m*b*f + b*(2*m*f + d*f) + Δ*f - 2*db*df =
        d*b*f + Δ*f - 2*db*df := by ring

theorem mixedCharge (a b x y : ℝ) :
    (a*x+b*y)^2 ≤ (a^2+b^2)*(x^2+y^2) := by
  nlinarith only [sq_nonneg (a*y-b*x)]

theorem neighbourTransfer (x y a b m : ℝ) :
    (x*m*b-a*m*y)+(y*m*a-b*m*x) = 0 := by ring

theorem greenPair (f u w du dw ddu ddw : ℝ) :
    w*(f*du-ddu)-u*(f*dw-ddw) =
     f*(du*w-u*dw)-(ddu*w+du*dw-du*dw-u*ddw) := by ring

theorem lieDivergence (f df b w db dw ddb ddw : ℝ) :
    b*(df*w+f*dw-ddw)-w*(df*b+f*db-ddb) =
      f*(b*dw-w*db)-(db*dw+b*ddw-dw*db-w*ddb) := by ring

theorem stressSplit (a b w u v z : ℝ) :
    a*v*w^2 + 2*b*(z*a*w-u*w^2)-2*a*w*w*v =
    a*v*w^2-2*(a*w)*(w*v)-2*b*w*u*w+2*b*(a*w)*z := by ring

theorem reflectionBound (a b x y : ℝ) :
    ((a*x+b*y)^2 + (a*y-b*x)^2) = (a^2+b^2)*(x^2+y^2) := by ring

theorem moveAction (y z α : ℝ) :
    y - α*z = y - z + (1-α)*z := by ring

theorem fixedShift (t c v z : ℝ) (h : 0 ≤ t) (g : c*t ≤ z) :
    (c-v/2)*t^2 ≤ z*t-v*t^2/2 := by
  nlinarith only [mul_le_mul_of_nonneg_right g h]

theorem jacobianColumn (c d z a t : ℝ) (h : d*(1-t) = c-a*z) :
     d-d*t+a*z = c := by linarith

theorem rankOne (a b c d : ℝ) :
    (1-a*c)*(1-b*d) - (-a*d)*(-b*c) = 1-(a*c+b*d) := by ring

theorem differentialShift (c t a b z η : ℝ) (h : a-c*t=b-η*z) :
    c*t = η*z+(a-b) := by linarith

theorem shiftWeight (x y η : ℝ) :
    (x+η*y)^2 ≤ 2*x^2+2*η^2*y^2 := by
  nlinarith only [sq_nonneg (x-η*y)]

theorem recenter (Y C z η r : ℝ) (h : r=Y-z-C) :
    Y-(1-η)*z-C=r+η*z := by linarith

theorem lineDerivative (j q χ dχ v dv h dh : ℝ) :
    -(dv*j*χ*h + v*(-q*j)*χ*h + v*j*dχ*h+v*j*χ*dh) =
       j*(χ*((v*q-dv)*h-v*dh)-dχ*v*h) := by ring

theorem reserveCharge (w f a b t : ℝ) :
    w*(a-f*t)+b*t = w*a + (b-w*f)*t := by ring

theorem restoreWords (w a d u s b r : ℝ) :
    w-a*b+(a-d-u)*b+u*(b-r)-d*(s-b) = w-u*r-d*s := by ring

theorem heatMark (x y u a d : ℝ) :
    (x-y)+u+(y-a)+d = x+u-(a-d) := by ring

theorem compensatedPair (x y z : ℝ) (h : x = y+z) :
    x^2 ≤ 2*y^2+2*z^2 := by
  rw [h]
  nlinarith only [sq_nonneg (y-z)]

theorem orderedTelescoping (a b c d : ℝ) :
    (b-a)+(c-b)+(d-c) = d-a := by ring

theorem faceRemainder (a b c x y z : ℝ) (h : a+b+c=x+y+z) :
    a-x = -(b-y)-(c-z) := by linarith

theorem commonShift {ι : Type*} (s : Finset ι) (a b : ι → ℝ) (z : ℝ)
    (h : ∑ i ∈ s, b i = 0) :
    ∑ i ∈ s, (a i + z*b i) = ∑ i ∈ s, a i := by
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, h, mul_zero, add_zero]

theorem endpointExtreme (x y v : ℝ) (hx : v ≤ x) (hy : y ≤ v) :
    -(x-y)/2 ≤ v-(x+y)/2 ∧ v-(x+y)/2 ≤ (x-y)/2 := by
  constructor <;> linarith

theorem interpolation (a x y c u : ℝ) (h : x-y=c*u) :
    a+c*u-(x-y) = a := by linarith

theorem markedScale (a i v : ℝ) (h : v*a=i) : v*i=v^2*a := by
  rw [← h]
  ring

theorem heatIntegral (l q : ℝ) :
    2*(9*l*q) = 9/2*(4*l*q) := by ring

theorem heatSign (f d x z a : ℝ) :
    f*x-d*a-(f*x-z*a)=(z-d)*a := by ring

theorem parameterChain (c g h a : ℝ) (he : c*g+h=a) :
    c*g=a-h := by linarith

theorem steinCombination (a v v₀ c t : ℝ) :
    (c-a*v+a*t*v)-a*t*v₀ = c-a*v+a*t*(v-v₀) := by ring

theorem gaussianPairPrice :
    (9:ℝ)/2 + 9/2 = 3^2 := by ring

theorem remainingPrice (p : ℝ) :
    2*(1-p)-(1-p)^2 = 1-p^2 := by ring

theorem weightedSpectralMoment (x y : ℝ) (n : ℕ) :
    (9/2 : ℝ) * (2*x)^(n+1) * y = 9*x*(2*x)^n*y := by
  rw [pow_succ]
  ring

theorem twoSlotStein (a c v t v₀ dx dy db : ℝ) :
    a*((c-a*v)*dx+t*a*v*dy+db)-a^2*v₀*t*dy =
      a*((c-a*v)*dx+a*t*(v-v₀)*dy+db) := by ring

theorem thresholdError (x y z : ℝ) :
    (x-y)^2 + ((z-x)-(z-y))^2 = 2*(x-y)^2 := by ring

theorem sharpVariance {ι : Type*} (s : Finset ι) (d a : ι → ℝ)
    (h : ∀ i ∈ s, d i * d i = d i) :
    ∑ i ∈ s, a i ^ 2 =
      (∑ i ∈ s, (d i * a i)^2) + ∑ i ∈ s, ((1-d i) * a i)^2 := by
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i hi
  nlinarith only [congrArg (fun (x : ℝ) => x*(a i)^2) (h i hi)]

theorem gramInverseFirst (p q r : ℝ) :
    (r*p-q*q = p*r-q^2) ∧ (r*q-q*r = 0) := by
  constructor <;> ring

theorem localInverseDerivative (x y b d e f : ℝ)
    (hx : x*d + y*e = 1) (hy : x*e+y*f = 0) :
    x*(d*b+e)+y*(e*b+f) = b := by
  nlinarith only [congrArg (fun (z : ℝ) => z*b) hx, hy]

theorem signedBandDisjoint (x y v : ℝ) (h : x*y = 0) :
    ((x+y)*v)^2 = (x*v)^2 + (y*v)^2 := by
  nlinarith only [congrArg (fun (z : ℝ) => z*v^2) h]

theorem heatBandVariance (q s : ℝ) :
    s - s*(1-q) = s*q := by ring

end Current174
