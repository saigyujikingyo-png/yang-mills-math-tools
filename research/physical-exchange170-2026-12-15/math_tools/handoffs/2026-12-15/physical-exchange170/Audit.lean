import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/- Only scalar steps. No axiom about any Wilson history or transfer. -/
namespace Exchange170

theorem signedProjection (f g x y : ℝ) :
    (f*x-g*y)^2+(f*y+g*x)^2=(f^2+g^2)*(x^2+y^2) := by ring

theorem energyAverage (D e t u : ℝ) (hd : 0 < D)
    (h : D * t ≤ e) (h₂ : e ≤ D * u) : t ≤ u :=
  le_of_mul_le_mul_left (h.trans h₂) hd

theorem imageRank (mass δ cap r : ℝ) (h : mass ≤ δ + cap*r) (hgood : 1 ≤ 2*(mass-δ)) :
    1 ≤ 2*cap*r := by
  linarith

theorem tensorNorm (x y : ℝ) :
    1-x*y = (1-x)+(1-y)*x := by ring

theorem cutList (a b p q : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hp : a ≤ p) (hq : b ≤ q) :
    a*b ≤ p*q := mul_le_mul hp hq hb (ha.trans hp)

theorem boxCount (n : ℝ) (hn : 2 ≤ n) :
    2*n^2 ≤ 4*n*(n-1) := by nlinarith

theorem spread (t d p : ℝ) (h : d ≤ t) (hp : 0 ≤ p) :
    p*d ≤ p*t := mul_le_mul_of_nonneg_left h hp

theorem schurBound (q g m x z y : ℝ) (hm : 0 ≤ m)
    (hg : 0 ≤ g) (ha : q ≤ x*z) (hb : q ≤ g*x*y) :
    (1+g*m)*q ≤ g*m*x*z+g*x*y := by
  nlinarith only [hb, mul_nonneg (mul_nonneg hg hm) (sub_nonneg.mpr ha)]

theorem completeMin (t b c : ℝ) (ht : 0 < t) (hb : b^2 ≤ c*t) :
    2*b-t ≤ c := by
  apply le_of_mul_le_mul_right _ ht
  nlinarith [sq_nonneg (b-t)]

theorem schurResidue (x y a : ℝ)
    (hy : (1+a)*y ≤ a*x) :
    x ≤ (1+a)*(x-y) := by
  linarith

theorem upperVariance (x d : ℝ) : x- (x-d) - d^2 ≤ d := by
  nlinarith [sq_nonneg d]

theorem windowLimits (n k m : ℝ) (hn : 4*k ≤ n) (hk : 1 ≤ k)
    (hm : 1 ≤ m) : 3*(n-k+k*m) ≤ 4*m*(n-k) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hm) (sub_nonneg.mpr hn),
             mul_nonneg (sub_nonneg.mpr hm) (show 0 ≤ k by linarith)]

theorem activeFirst (n k x : ℝ) (hn : 4*k ≤ n)
    (hx : 0 ≤ x) : (n-1)*3*x ≤ (n-k)*4*x := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hn) hx]

theorem rankOneExact (d g m : ℝ) :
    (1+g*m)*d-m*g*d=d := by ring

theorem wedgeLower (x y : ℝ) (hx : x ≤ 1) (hy : y ≤ 1)
    (hz : 0 ≤ x) (hu : 0 ≤ y) : (1-x)+(1-y) ≤ 2*(1-x*y) := by
  nlinarith [mul_nonneg hz (sub_nonneg.mpr hy), mul_nonneg hu (sub_nonneg.mpr hx)]

theorem wedgeUpper (x y : ℝ) (hx : x ≤ 1) (hy : y ≤ 1) :
    1-x*y ≤ (1-x)+(1-y) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy)]

theorem maxShift (a b c h : ℝ) (ha : a ≤ b+h) (hb : b ≤ c) : a ≤ c+h := by
  linarith
#print axioms signedProjection
#print axioms energyAverage
#print axioms imageRank
#print axioms tensorNorm
#print axioms cutList
#print axioms boxCount
#print axioms spread
#print axioms schurBound
#print axioms completeMin
#print axioms schurResidue
#print axioms upperVariance
#print axioms windowLimits
#print axioms activeFirst
#print axioms rankOneExact
#print axioms wedgeLower
#print axioms wedgeUpper
#print axioms maxShift
end Exchange170
