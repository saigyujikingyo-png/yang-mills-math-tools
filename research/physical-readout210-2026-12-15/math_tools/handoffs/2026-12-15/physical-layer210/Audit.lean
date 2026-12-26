import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite identities in NK210. No assertion about convergence of Gibbs measures. -/
noncomputable section
namespace Layer210
open Finset

theorem weightedAffine (s : Finset ℕ) (u q : ℕ → ℝ) (a b : ℝ)
    (h : ∑ i ∈ s, u i = 0) (m : ∑ i ∈ s, u i * q i = 1) :
    ∑ i ∈ s, u i * (a + q i * b) = b := by
  simp_rw [mul_add, ← mul_assoc, sum_add_distrib, ← sum_mul, m, h]
  ring

theorem weightedNuisance (s : Finset ℕ) (w : ℕ → ℝ) (a : ℝ)
    (h : ∑ i ∈ s, w i = 0) : ∑ i ∈ s, w i * a = 0 := by
  rw [← sum_mul, h, zero_mul]

theorem dualCovariance (s : Finset ℕ) (w x : ℕ → ℝ) (m d : ℝ)
    (h : ∑ i ∈ s, w i * (x i - m) = 0)
    (g : ∑ i ∈ s, w i * (x i - m)^2 = d) (hd : 0 < d) :
    ∑ i ∈ s, (w i * (x i - m) / d) * x i = 1 := by
  calc
    _ = ∑ i ∈ s, (w i * (x i - m)^2 + w i * (x i - m) * m) * (1/d) := by
      apply sum_congr rfl
      intro i _
      ring
    _ = 1 := by
      rw [← sum_mul, sum_add_distrib, ← sum_mul, h, g]
      field_simp
      ring

theorem affineResidual (c a b x y : ℝ) :
    c*y + a + b*x - (c*x + a + b*x) = c*(y-x) := by ring

theorem sphereBasis (a x y z : ℝ) (h : a^2 + x^2 + y^2 + z^2 = 1) :
    2*(1-a) = x^2 + y^2 + z^2 + (1-a)^2 := by linarith

theorem shellRadial (a r u : ℝ) (h : a^2 + r^2*u = 1) (ha : 0 ≤ a) :
    1-a = r^2*u/(1+a) := by
  rw [eq_div_iff (show 1+a ≠ 0 by linarith)]
  linarith

theorem oddRecovery (a s : ℝ) :
    ((a+s)-(-a+s))/2 = a := by ring

theorem evenRecovery (a s : ℝ) :
    ((a+s)+(-a+s))/2 = s := by ring

theorem skewCancellation (x y a b c d e f : ℝ) :
    x*(a*y+b-c)+y*(-a*x+d-e)+f = x*(b-c)+y*(d-e)+f := by ring

theorem restoreCorner (v b a t c h k : ℝ) :
    (v+b-(a*h-k*t))+(a-c)*h = v+b-(c*h-k*t) := by ring

theorem commutatorHS (a b c : ℝ) :
    (2*b)^2+(2*c)^2+(2*a)^2+(2*c)^2+(2*a)^2+(2*b)^2 =
    8*(a^2+b^2+c^2) := by ring

theorem rightUnitNorm (s x y z a b c : ℝ)
    (h : s^2+x^2+y^2+z^2 = 1) :
    (-a*x-b*y-c*z)^2+(s*a+b*z-c*y)^2+
      (s*b+c*x-a*z)^2+(s*c+a*y-b*x)^2 = a^2+b^2+c^2 := by
  linear_combination (a^2+b^2+c^2)*h

theorem crossGram (a b c x y z : ℝ) :
    4*(b*y+c*z)+4*(a*x+c*z)+4*(a*x+b*y) = 8*(a*x+b*y+c*z) := by
  ring

theorem recoverMixed (s : Finset ℕ) (m t : ℕ → ℝ) (l h : ℝ)
    (eh : h = l + ∑ i ∈ s, t i * m i) :
    h - ∑ i ∈ s, t i * m i = l := by linarith

theorem twoInverseLosses (r : ℝ) (h : 0 < r) :
    (1/r^2)*(1/r^4) = 1/r^6 := by field_simp

theorem testedCost (r : ℝ) (h : 0 < r) :
    ((1/r^6)*r)^2 = 1/(r^2)^5 := by field_simp

theorem kernelCancellation (s : Finset ℕ) (k w b : ℕ → ℝ)
    (h : ∀ i ∈ s, k i = w i * b i)
    (g : ∑ i ∈ s, w i * b i = 0) : ∑ i ∈ s, k i = 0 :=
  (sum_congr rfl h).trans g

theorem telescopeProjection (a b c d : ℝ) :
    (a-b)+(b-c)+(c-d)=a-d := by ring

theorem densityRecovery (s : Finset ℕ) (p k x : ℕ → ℝ)
    (h : ∀ i ∈ s, 0 < p i) :
    ∑ i ∈ s, p i * x i * (k i / p i) = ∑ i ∈ s, x i * k i := by
  apply sum_congr rfl
  intro i hi
  have h' := h i hi
  field_simp

theorem weightedAdjointEdge (b p q x y j : ℝ)
    (hb : 0 < b) (hp : 0 < p) (hq : 0 < q) :
    p*x*(-j/(b*p))+q*y*(j/(b*q))=(y-x)*j/b := by field_simp; ring

theorem ratioSquare (p q r a : ℝ) (hp : 0 < p)
    (h : q^2 ≤ a*p*r) : p*(q/p)^2 ≤ a*r := by
  field_simp
  linarith

theorem slotPair (a b g : ℝ) :
    (a+b)*g-b*g=a*g := by ring

theorem twoTermCauchy (a b d e : ℝ) :
    (a*d+b*e)^2 ≤ (a^2+b^2)*(d^2+e^2) := by
  nlinarith [sq_nonneg (a*e-b*d)]

theorem witnessBound (l x y m n r d c : ℝ)
    (hl : l=x+y) (hxy : (x+y)^2 ≤ (m+n)*(r+d))
    (hc : m+n ≤ c) (hr : 0 ≤ r+d) :
    l^2 ≤ c*(r+d) := by
  rw [hl]
  exact hxy.trans (mul_le_mul_of_nonneg_right hc hr)

theorem lowerGram (v b m : ℝ) (hb : 0 < b) (hv : 0 < v)
    (h : v^2 ≤ 4*b*v*m) :
    v/(4*b) ≤ m := by
  rw [div_le_iff₀ (by positivity)]
  apply le_of_mul_le_mul_right _ hv
  linarith

theorem upperVelocityCost (b w j x : ℝ) (hb : 0 ≤ b)
    (h : w ≤ (4*b)^2*x) (g : j ≤ b^5*w) : j ≤ 16*b^7*x := by
  linarith [mul_le_mul_of_nonneg_left h (show 0 ≤ b^5 by positivity)]

theorem projectionResidual (c v u p : ℝ) (h : p=v*u) :
    c - (c - 2*v*u + p) = v*u := by linarith

theorem disjointOrthogonal (s : Finset ℕ) (x y : ℕ → ℝ)
    (h : ∀ i ∈ s, x i * y i = 0) :
    ∑ i ∈ s, (x i+y i)^2 = (∑ i ∈ s, (x i)^2)+(∑ i ∈ s, (y i)^2) := by
  rw [← sum_add_distrib]
  apply sum_congr rfl
  intro i hi
  nlinarith [h i hi]

theorem exactWitnessRemoval (a b z : ℝ) (h : 0 < z) :
    a+b-(a+b)/z*z=0 := by field_simp; ring

theorem varianceGain (a b z : ℝ) (h : 0 < z) :
    2*a*((a+b)/z)-z*((a+b)/z)^2 = (a^2-b^2)/z := by
  field_simp
  ring

theorem positiveGain (a b d : ℝ) (h : d ≤ a-b) (g : d ≤ a+b)
    (hd : 0 ≤ d) : d^2 ≤ a^2-b^2 := by
  nlinarith [mul_le_mul h g hd (hd.trans h)]

theorem rightLimit (n b e : ℝ) (hn : 0 < n)
    (h : n^2*e ≤ b^7) : n*e ≤ b^7/n := by
  rw [le_div_iff₀ hn]
  linarith

theorem localMainTerm (x y z : ℝ) :
    2*x*(x+y)/2 + 2*x*(x+z)/2 = 2*x^2+x*(y+z) := by ring

theorem angularCov (x y a : ℝ) :
    x*(y-x)-(a-1)*x^2 = x*(y-a*x) := by ring

theorem GaussianSignal (c b : ℝ) :
    2*(3*c+3*b)/2 = 6*((c+b)/2) := by ring

theorem WickVariance (m : ℝ) :
    (3*3*m^2+6*m^2)/4-(3*m/2)^2=3*m^2/2 := by ring

theorem crossSquare (x y c d : ℝ)
    (h : x^2 ≤ c) (g : y^2 ≤ d) : (x*y)^2 ≤ c*d := by
  rw [mul_pow]
  exact mul_le_mul h g (sq_nonneg y) ((sq_nonneg x).trans h)

theorem margin (m a : ℝ) (h : 1/4 ≤ m) (ha : a^2 ≤ 9*m^2/8) :
    1 < 6*m-a := by
  have hp : a ≤ 3*m/2 := by
    by_contra ht
    have hg : 3*m/2 < a := lt_of_not_ge ht
    nlinarith [sq_nonneg m]
  linarith

theorem halfThreshold (n count second total : ℝ)
    (hn : 0 ≤ n) (h : n ≤ total)
    (hc : (total-n/2)^2 ≤ count*second) :
    n^2/4 ≤ count*second := by
  nlinarith [mul_nonneg hn (sub_nonneg.mpr h)]

theorem stepDivergence (d l f x : ℝ)
    (h : x = -(2*d*f*l+d^2*l^2)) :
    (f+d*l)^2=f^2-x := by linarith

theorem scalarInverse (x y t : ℝ) (h : 0 < t) :
    (x-y)^2+t*y^2 =
    (t/(1+t))*x^2+(1+t)*(y-x/(1+t))^2 := by
  have hp : 0 < 1+t := by positivity
  field_simp
  ring

theorem maxwellZero (i n : ℝ) (hn : 0 < n) :
    2*((n-i)/n)-(n-(i-1))/n-(n-(i+1))/n=0 := by field_simp; ring

theorem reciprocalDrop (n q : ℝ) (h : 0 < n) (hq : q ≤ n) :
    q/n^2 ≤ 1/n := by
  field_simp
  assumption


theorem allFacesStep (x t y : ℝ) (h : y ≤ t*(4*x)) :
    4*t*x ≤ 2*t*(4*x)-y := by linarith

theorem derivativePower (b : ℝ) :
    b*(b*b*b*b*b)=b^6 := by ring

theorem killAffineFrequency (k : ℝ) (h : k^2=1) :
    k-k^3=0 := by linear_combination -k*h

theorem doubleHarmonic : -((2:ℝ)-2^3)^2 = -36 := by norm_num

theorem sphereFourth (x y : ℝ) (h : x+y=1) :
    1/2 ≤ x^2+y^2 := by nlinarith [sq_nonneg (x-y)]

theorem productHarmonics (x y a b : ℝ) (h : x+y=1) (g : a+b=1) :
    1/4 ≤ (x^2+y^2)*(a^2+b^2) := by
  have h1 := sphereFourth x y h
  have h2 := sphereFourth a b g
  nlinarith [mul_le_mul h1 h2 (show (0:ℝ) ≤ 1/2 by norm_num) (by positivity)]

theorem selectedColumn (x y : ℝ) (h : 1/32 ≤ x) (g : (36*x)^2 ≤ y*x) :
    36^2/32 ≤ y := by
  apply le_of_mul_le_mul_right _ (show 0 < x by linarith)
  nlinarith [mul_le_mul_of_nonneg_right h (show 0 ≤ x by linarith)]

theorem extraGram (x p q y : ℝ) (h : x*y=0) (g : p*q=0) :
    (x+p)*(y+q)=x*q+p*y := by linarith

theorem liftedOrthogonal (s : Finset ℕ) (z d : ℕ → ℝ)
    (h : ∑ i ∈ s, z i * d i = 0) :
    (∑ i ∈ s, (z i + d i)^2)
      = (∑ i ∈ s, (z i)^2)+(∑ i ∈ s, (d i)^2) := by
  simp_rw [add_sq, mul_assoc, sum_add_distrib, ← mul_sum, h]
  ring

#print axioms weightedAffine
#print axioms weightedNuisance
#print axioms dualCovariance
#print axioms affineResidual
#print axioms sphereBasis
#print axioms shellRadial
#print axioms oddRecovery
#print axioms evenRecovery
#print axioms skewCancellation
#print axioms restoreCorner
#print axioms commutatorHS
#print axioms rightUnitNorm
#print axioms crossGram
#print axioms recoverMixed
#print axioms twoInverseLosses
#print axioms testedCost
#print axioms kernelCancellation
#print axioms telescopeProjection
#print axioms densityRecovery
#print axioms weightedAdjointEdge
#print axioms ratioSquare
#print axioms slotPair
#print axioms twoTermCauchy
#print axioms witnessBound
#print axioms lowerGram
#print axioms upperVelocityCost
#print axioms projectionResidual
#print axioms disjointOrthogonal
#print axioms exactWitnessRemoval
#print axioms varianceGain
#print axioms positiveGain
#print axioms rightLimit
#print axioms localMainTerm
#print axioms angularCov
#print axioms GaussianSignal
#print axioms WickVariance
#print axioms crossSquare
#print axioms margin
#print axioms halfThreshold
#print axioms stepDivergence
#print axioms scalarInverse
#print axioms maxwellZero
#print axioms reciprocalDrop
#print axioms allFacesStep
#print axioms derivativePower
#print axioms killAffineFrequency
#print axioms doubleHarmonic
#print axioms sphereFourth
#print axioms productHarmonics
#print axioms selectedColumn
#print axioms extraGram
#print axioms liftedOrthogonal

end Layer210
