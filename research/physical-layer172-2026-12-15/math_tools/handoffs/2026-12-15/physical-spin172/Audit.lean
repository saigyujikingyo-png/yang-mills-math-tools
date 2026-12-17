import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Scalar checks for ES1–100. No field estimate is postulated as a Lean axiom. -/
namespace Spin172

theorem absorb (t b c : ℝ) (ht : 0 ≤ t) (hc : c ≤ 1/2)
    (h : t ≤ b + c*t) : t ≤ 2*b := by
  linarith only [h, mul_le_mul_of_nonneg_right hc ht]

theorem chartUnique (x y : ℝ) (h : x^2 ≤ y*x^2) (hy : y ≤ 1/2) : x = 0 := by
  have a := absorb (x^2) 0 y (sq_nonneg x) hy (by linarith)
  nlinarith

theorem rejectionMass (s : ℝ) (h₁ : 0 ≤ s) (h₂ : s ≤ 1) :
    0 ≤ 1-s ∧ 1-s ≤ 1 ∧ s+(1-s) = 1 := by refine ⟨?_, ?_, ?_⟩ <;> linarith

theorem gaugeDivergence (a b c x y : ℝ) :
    a*x - b*y = (a-b)*c + a*(x-c) - b*(y-c) := by ring

theorem orbitSquare (x y : ℝ) :
    (x+y)^2+(x-y)^2 = 2*(x^2+y^2) := by ring

theorem skew (u v : ℝ) : u*(-v)+v*u = 0 := by ring

theorem rotation (u v c s : ℝ) (h : c^2+s^2=1) :
    (c*u-s*v)^2+(s*u+c*v)^2=u^2+v^2 := by
  calc
    _ = (c^2+s^2)*(u^2+v^2) := by ring
    _ = _ := by rw [h, one_mul]

theorem swap (x y : ℝ) :
    ((x+y)-(x-y))/2 = y ∧ ((x+y)+(x-y))/2 = x := by
  constructor <;> ring

theorem angleProduct (u v a b c s : ℝ) :
    c*(a*u-b*v)-s*(b*u+a*v) =
      (c*a-s*b)*u - (c*b+s*a)*v := by ring

theorem signedPrice (u v p q s : ℝ) (hs : s^2 = 1) :
    ((u-s*q)^2+(v+s*p)^2-u^2-v^2)/2 =
      s*(v*p-u*q) + (p^2+q^2)/2 := by
  linarith only [congrArg (fun z : ℝ => z*(p^2+q^2)) hs]

theorem signedAverage (a b c : ℝ) :
    ((a+b+c)+(a-b+c))/2-a = c := by ring

theorem groupedVariance (p q u v : ℝ) :
    (p^2+q^2)*(u^2+v^2)-(p*u+q*v)^2=(p*v-q*u)^2 := by ring

theorem lineDifference (u e : ℝ) :
    (u+e)^2-u^2 = 2*u*e+e^2 := by ring

theorem powerLipschitz (x y z : ℝ) :
    (x-y)*(x+y-2*z)=(x-z)^2-(y-z)^2 := by ring

theorem shellSlope (r : ℝ) (h : r ≤ 1/2) : 1/2 ≤ 1-r := by linarith

theorem rankOneJacobian (x y a b : ℝ) :
    (1-x*a)*(1-y*b)-x*b*y*a=1-(a*x+b*y) := by ring

theorem timeSupremum (u v k p : ℝ) (h : u-v ≤ k) (m : v ≤ p) :
    u ≤ p+k := by linarith

theorem massDefect (u v t : ℝ) (ht : 0 ≤ t) (h : u ≤ v+t) :
    u-v ≤ t ∧ u ≤ v+2*t := by constructor <;> linarith

theorem weakResolvent (t b u : ℝ) (h : 2*t^2 ≤ b*t+u) :
    t^2 ≤ b^2/4+u := by linarith only [h, sq_nonneg (t-b/2)]

theorem diffusionReadout (p j r : ℝ) (h : r=2*(1-p-j))
    (hr : r ≤ 1/2) (hj : j ≤ 1/2) : 1/4 ≤ p := by linarith

theorem basicScale :
    (27/20 : ℝ)*(1+2/160)+6/80+3/80-3/2 = -33/1600 := by ring

theorem basicArea :
    (1/800 : ℝ)-1/160 = -1/200 ∧
      (1/800 : ℝ)+1/160-1/80 = -1/200 := by constructor <;> ring

theorem basicSum : (3 : ℝ)-4/(27/20) = 1/27 := by ring

theorem basicEndpoint (g : ℝ) :
    (4/3)*(1+2*g)+6*(2*g)+3*(2*g) = 4/3+62*g/3 := by ring

theorem fourthBound (x y : ℝ) :
    x^4 ≤ 16*y^4+4*x^2*(x-y)^2 := by
  rcases le_total (x^2) (4*y^2) with h | h
  · nlinarith only [mul_nonneg (sq_nonneg x) (sq_nonneg (x-y)),
      mul_le_mul_of_nonneg_right h (sq_nonneg x),
      mul_le_mul_of_nonneg_right h (sq_nonneg y)]
  · have q : x^2 ≤ 4*(x-y)^2 := by nlinarith [sq_nonneg (x-2*y)]
    nlinarith only [mul_le_mul_of_nonneg_left q (sq_nonneg x), sq_nonneg (y^2)]

theorem fourSquares (a b c d : ℝ) :
    (a+b+c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  linarith only [sq_nonneg (a-b), sq_nonneg (a-c), sq_nonneg (a-d),
    sq_nonneg (b-c), sq_nonneg (b-d), sq_nonneg (c-d)]

theorem positiveFourSquares (a b c d : ℝ) :
    a^4+b^4+c^4+d^4 ≤ (a^2+b^2+c^2+d^2)^2 := by
  linarith only [sq_nonneg (a*b), sq_nonneg (a*c), sq_nonneg (a*d),
    sq_nonneg (b*c), sq_nonneg (b*d), sq_nonneg (c*d)]

theorem fourthMomentBudget :
    (4/7 : ℝ)+(4/3)*(1+1/14)-2=0 := by ring

theorem cubicBudget :
    (8/3 : ℝ)*(1/14)-2/3 = -10/21 := by ring

theorem determinantBudget :
    (1/7 : ℝ)-1/2= -5/14 := by ring

theorem wallBudget :
    (1/14 : ℝ)-1/7 = -1/14 := by ring

theorem layerPrices (t d b : ℝ) (h : 0 ≤ d) (h₁ : 0 ≤ b) (hk : 1 ≤ t) :
    b*d ≤ b*d*t := by
  simpa only [mul_one] using mul_le_mul_of_nonneg_left hk (mul_nonneg h₁ h)

theorem seamCounts (k x y m : ℝ) (h : x ≤ y) (hm : 0 ≤ m) :
    k+m*x ≤ k+m*y := by
  linarith only [mul_le_mul_of_nonneg_left h hm]

theorem rangeBoundary (p : ℝ) (h : (4/3)*(1+p)+8*p ≤ 2) :
    p ≤ 1/14 := by linarith

theorem gridDensity (x m s : ℝ) (hs : s*x=m) :
    (1-m)+s*x=1 := by linarith

theorem orbitExponent :
    (1/6 : ℝ)*4/3 + (1/3 : ℝ)*4/3 - 2/3=0 := by ring

theorem augmentedCount :
    (1/6 : ℝ)*4/3 + 4/3 - 2 = -4/9 := by ring

theorem chamberWidth :
    2*(1/6 : ℝ) - (1/3 : ℝ)/2 = 1/6 := by ring

theorem extraDeterminant :
    (1/3 : ℝ) - 1/2 = -1/6 := by ring

theorem endpointPrice (m a b : ℝ) (ma : m ≤ a-b) (mb : m ≤ b)
    (h : a+b ≤ 1/2) : m ≤ 1/6 := by linarith

theorem transferRatio (a b z t : ℝ) (h : z*t=8*a*b) :
    z^2*t^2 = 64*(a*b)^2 := by
  calc
    _ = (z*t)^2 := by ring
    _ = _ := by rw [h]; ring

theorem conditionalExcess (p a b : ℝ) (h : p ≤ a) (k : a ≤ b) :
    p ≤ b := le_trans h k

theorem childCharge (a b c : ℝ) (h : b ≤ 1/4)
    (k : 2*a-1/2 ≤ c) :
    4/3*(2*b-c)+4*a-2 ≤ (4*a-2)/3 := by linarith

theorem terminalCharge (a b : ℝ) (h : b ≤ 1/4) (k : a ≤ 1/3) :
    8/3*b+4*a-2 ≤ 0 := by linarith

theorem cubicEndpoint (b : ℝ) (h : b ≤ 1/4) : 8/3*b-2/3 ≤ 0 := by linarith

theorem activeCounts (a b : ℝ) (h : b ≤ 1/4) (k : 11/50 ≤ a) :
    b-4*a ≤ -b ∧ -3*a ≤ -b := by constructor <;> linarith

theorem layerRatio (a b : ℝ) (h : b = a/2) : b-a = -b := by linarith

theorem conditionalBranch (p x y : ℝ) (h : x+y = 1) :
    p+(1-p)*(x+y) = 1 := by rw [h]; ring

theorem skewTrace (a b c : ℝ) : a*b+c*0+b*(-a)=0 := by ring

theorem criticalCoin (z : ℝ) : (2*z+1)^2-4*z^2 = 4*z+1 := by ring

theorem lyChild (e f : ℝ) (he : 0 ≤ e) (hf : 0 ≤ f) :
    -4*e+4/3*(2*e-f) ≤ 0 := by linarith

theorem lyTerminal (f : ℝ) :
    4/3+8/3*(1/4-f/2)-2 = -4*f/3 := by ring

theorem chainExcess (x y : ℝ) :
    2*(x^4+y^4)-(x^2+y^2)^2=(x^2-y^2)^2 := by ring

theorem chainStrict (x y : ℝ) (hne : x^2 ≠ y^2) :
    (x^2+y^2)^2 < 2*(x^4+y^4) := by
  linarith only [chainExcess x y, sq_pos_of_ne_zero (sub_ne_zero.mpr hne)]

#print axioms absorb
#print axioms chartUnique
#print axioms rejectionMass
#print axioms gaugeDivergence
#print axioms orbitSquare
#print axioms skew
#print axioms rotation
#print axioms swap
#print axioms angleProduct
#print axioms signedPrice
#print axioms signedAverage
#print axioms groupedVariance
#print axioms lineDifference
#print axioms powerLipschitz
#print axioms shellSlope
#print axioms rankOneJacobian
#print axioms timeSupremum
#print axioms massDefect
#print axioms weakResolvent
#print axioms diffusionReadout
#print axioms basicScale
#print axioms basicArea
#print axioms basicSum
#print axioms basicEndpoint
#print axioms fourthBound
#print axioms fourSquares
#print axioms positiveFourSquares
#print axioms fourthMomentBudget
#print axioms cubicBudget
#print axioms determinantBudget
#print axioms wallBudget
#print axioms layerPrices
#print axioms seamCounts
#print axioms rangeBoundary
#print axioms gridDensity
#print axioms orbitExponent
#print axioms augmentedCount
#print axioms chamberWidth
#print axioms extraDeterminant
#print axioms endpointPrice
#print axioms transferRatio
#print axioms conditionalExcess
#print axioms childCharge
#print axioms terminalCharge
#print axioms cubicEndpoint
#print axioms activeCounts
#print axioms layerRatio
#print axioms conditionalBranch
#print axioms skewTrace
#print axioms criticalCoin
#print axioms lyChild
#print axioms lyTerminal
#print axioms chainExcess
#print axioms chainStrict
end Spin172
