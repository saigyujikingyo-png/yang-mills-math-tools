import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Data.Real.Basic

/- Scalar steps only, EW4–96. No transfer, DLR, spectral or asymptotic
   assertion is encoded as an extra axiom. -/
noncomputable section
namespace Wall175

theorem margins :
    (1:ℚ)/14-4/64 = 1/112 ∧ (28:ℚ)/64-6/14 = 1/112 ∧
    (3:ℚ)/14+1/29 < 1/4 ∧ (2:ℚ)/29 < 1/14 ∧ (1:ℚ)/32 < 1/31 := by
  norm_num

theorem seams (l b : ℝ) :
    l-254*b=2*b+2*(l/2-128*b) ∧ 4*(l/4)=l ∧
    l/2-8*b=30*(4*b)+(l/2-128*b) := by
  constructor
  · ring
  constructor <;> ring

theorem residual (a d f g h r : ℝ) (he : (1-r)*g=h) :
    (1-r)*a-d = (1-r)*(a-f*g)-(d-f*h) := by
  linear_combination f*he

theorem residualBound (x y u : ℝ) (hl : 0 ≤ u) (hh : u ≤ 1) :
    (u*x-y)^2 ≤ 2*x^2+2*y^2 := by
  have hu : u^2 ≤ 1 := by nlinarith
  have hz := mul_le_mul_of_nonneg_right hu (sq_nonneg x)
  nlinarith [sq_nonneg (u*x+y)]

theorem iidMixture (q r : ℝ) :
    (1-2*q+r)-(1-q)^2=r-q^2 ∧ (q-r)-q*(1-q)=-(r-q^2) := by
  constructor <;> ring

theorem thickRatio (n a b : ℝ) (ha : 0 < a) :
    (n^2/a)*b-n^2=(n^2/a)*(b-a) := by
  field_simp

theorem thickCost (n a : ℝ) (hn : 0 ≤ n) (ha : 0 < a) (ht : n ≤ a) :
    n^2/a ≤ n := by
  rw [div_le_iff₀ ha]
  nlinarith [mul_le_mul_of_nonneg_left ht hn]

theorem totalVariance (x p z : ℝ) :
    (x-z)^2=(x-p)^2+(p-z)^2+2*(x-p)*(p-z) := by ring

theorem droppedMask (v i h : ℝ) (hm : h=0 ∨ h=1) :
    ((1-h)*v)^2 ≤ 2*(v-i)^2+2*((1-h)*i)^2 := by
  rcases hm with hm | hm
  · subst h
    nlinarith [sq_nonneg (v-2*i)]
  · subst h
    nlinarith [sq_nonneg (v-i)]

theorem nearMiss (d e x y b c : ℝ) (hd : 0 ≤ d) (he : 0 ≤ e)
    (h₁ : d ≤ x+b) (h₂ : e ≤ y+c) :
    d*e ≤ 2*x*y+(x-y)^2+b^2+c^2 := by
  have h₃ : d^2 ≤ (x+b)^2 := by nlinarith
  have h₄ : e^2 ≤ (y+c)^2 := by nlinarith
  nlinarith [sq_nonneg (d-e), sq_nonneg (x-b), sq_nonneg (y-c)]

theorem maskSplit (l r u f : ℝ) (h : r*f=0) :
    (l+r)*(u*f)=l*(u*f)+r*((u-1)*f) := by
  linear_combination h

theorem twoStepWeight (x y z : ℝ) :
    (x-z)^2 ≤ 2*((x-y)^2+(y-z)^2) := by
  nlinarith [sq_nonneg (x-2*y+z)]

theorem pairPredict (x y p : ℝ) :
    x*y ≤ 2*p^2+(x-p)^2+(y-p)^2 := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (x-2*p), sq_nonneg (y-2*p)]

theorem binaryEntropy (b u h : ℝ) (hh : u ≤ (b+u/2)*h) :
    u*h/2 ≤ (b+u)*h-u := by linarith

theorem goodMass (s w q : ℝ) (hs : 1/4 ≤ w+s+q)
    (hw : w ≤ 1/16) (hq : q ≤ 1/8) : 1/16 ≤ s := by linarith

theorem rareThreshold (s t q m : ℝ) (ht : s ≤ m+t*q)
    (hq : t*q ≤ s/2) : s/2 ≤ m := by linarith

theorem bitError (a : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1) :
    min a (1-a) ≤ 2*a*(1-a) := by
  by_cases h : a ≤ 1-a
  · rw [min_eq_left h]
    nlinarith [mul_le_mul_of_nonneg_left h ha]
  · rw [min_eq_right (le_of_not_ge h)]
    nlinarith [mul_le_mul_of_nonneg_right (le_of_not_ge h) (sub_nonneg.mpr hb)]

theorem splitPair (p q x y : ℝ) :
    (p+q)*(p*x^2+q*y^2)-(p*x+q*y)^2=p*q*(x-y)^2 := by ring

theorem angle (x y v d : ℝ) (h : x+y ≤ (1+d)*v) :
    (1-d)*v ≤ (v-x)+(v-y) := by linarith

theorem smallFiber (p r x : ℝ) (hx : 0 ≤ x) (hp : p ≤ r) :
    x*p ≤ x*r := mul_le_mul_of_nonneg_left hp hx

theorem rareTransfer (a b c x : ℝ) (ha : a ≤ b+c+x)
    (hb : b ≤ a/4) (hc : c ≤ a/4) : a/2 ≤ x := by linarith

theorem lowPosterior (p : ℝ) (hp : 0 ≤ p) (hl : p ≤ 1/2) :
    p/2 ≤ p*(1-p) := by
  nlinarith [mul_le_mul_of_nonneg_left hl hp]

theorem rareVariance (y t c : ℝ) (ht : t ≤ c/2) (hy : c ≤ y)
    (hc : 0 ≤ c) : c^2/4 ≤ (y-t)^2 := by nlinarith

theorem panelTest (j e c k p : ℝ) (he : 0 < e)
    (h : e*(c-k*p) ≤ 2*j) : c ≤ 2*j/e+k*p := by
  rw [← sub_le_iff_le_add, le_div_iff₀ he]
  nlinarith

theorem evenOdd (a b c d : ℝ) :
    (a+b)*(c+d)+(a-b)*(c-d)=2*(a*c+b*d) ∧
    (a+b)*(c+d)-(a-b)*(c-d)=2*(a*d+b*c) := by
  constructor <;> ring

theorem fluxSigns (x : ℝ) :
    ((1+x)^2+(1-x)^2)/2=1+x^2 ∧
    ((1+x)^2-(1-x)^2)/2=2*x := by
  constructor <;> ring

theorem twoCharges (v k : ℝ) : (v*k)^2=v^2*k^2 := by ring

theorem rowCost (x y : ℝ) : (x-y)^2/2 ≤ x^2+y^2 := by
  nlinarith [sq_nonneg (x+y)]

theorem spectralCost (p v u d : ℝ) (hp : p ≤ v+u)
    (hv : v ≤ d/2) (hu : u ≤ d/2) : p ≤ d := by linarith

theorem twoRates (a b x y : ℝ) :
    -2*((a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2) = -2*a*b*(x-y)^2 := by ring

theorem signedSpectrum (p n r e k : ℝ) (hk : 0 ≤ k)
    (h : -e ≤ p-n) (hr : r ≤ k*(p+n)) :
    r ≤ k*(2*p+e) := by
  have hl : p+n ≤ 2*p+e := by linarith
  exact le_trans hr (mul_le_mul_of_nonneg_left hl hk)

theorem bandCount (small medium large rhs : ℝ)
    (ht : rhs ≤ small+medium+large) (hs : small ≤ rhs/4)
    (hl : large ≤ rhs/4) : rhs/2 ≤ medium := by linarith

theorem overlapSquare (a b : ℝ) (ha : 0 ≤ a) (hb : a ≤ b) :
    a^2 ≤ a*b := by nlinarith [mul_le_mul_of_nonneg_left hb ha]

theorem affinitySplit (a b k n u : ℝ) (ha : a^2 ≤ k) (hb : b^2 ≤ n*u) :
    (a+b)^2 ≤ 2*k+2*n*u := by nlinarith [sq_nonneg (a-b)]

theorem listTail (t r z k : ℝ) (hz : 0 ≤ z) (hk : 0 ≤ k)
    (ht : t ≤ r*z) (hw : k*r ≤ z) : k*t ≤ z^2 := by
  nlinarith [mul_le_mul_of_nonneg_left ht hk, mul_le_mul_of_nonneg_right hw hz]

theorem residualPositive (f b d e : ℝ) (hf : 0 ≤ f) (hb : 0 ≤ b)
    (he : f*(b-d) ≤ e) : -e ≤ f*d := by nlinarith [mul_nonneg hf hb]

theorem transitionTriangle (a b c : ℝ) :
    (a+b+c)^2 ≤ 3*(a^2+b^2+c^2) := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (a-c), sq_nonneg (b-c)]

theorem compressedSign (x : ℝ) (h : |x| ≤ 2) :
    x^2 ≤ 2*|x| := by
  have hp := mul_le_mul_of_nonneg_left h (abs_nonneg x)
  rw [← sq, sq_abs] at hp
  linarith

theorem oppositeSigns (x y : ℝ) :
    ((x+y)^2+(x-y)^2)/2=x^2+y^2 := by ring

theorem diffuseMass (p r t w d : ℝ)
    (hp : 1/4 ≤ p) (hr : r ≤ 1/8) (ht : p ≤ r+t+w)
    (hw : w ≤ d) : 1/8-d ≤ t := by linarith

end Wall175
#print axioms Wall175.margins
#print axioms Wall175.seams
#print axioms Wall175.residual
#print axioms Wall175.residualBound
#print axioms Wall175.iidMixture
#print axioms Wall175.thickRatio
#print axioms Wall175.thickCost
#print axioms Wall175.totalVariance
#print axioms Wall175.droppedMask
#print axioms Wall175.nearMiss
#print axioms Wall175.maskSplit
#print axioms Wall175.twoStepWeight
#print axioms Wall175.pairPredict
#print axioms Wall175.binaryEntropy
#print axioms Wall175.goodMass
#print axioms Wall175.rareThreshold
#print axioms Wall175.bitError
#print axioms Wall175.splitPair
#print axioms Wall175.angle
#print axioms Wall175.smallFiber
#print axioms Wall175.rareTransfer
#print axioms Wall175.lowPosterior
#print axioms Wall175.rareVariance
#print axioms Wall175.panelTest
#print axioms Wall175.evenOdd
#print axioms Wall175.fluxSigns
#print axioms Wall175.twoCharges
#print axioms Wall175.rowCost
#print axioms Wall175.spectralCost
#print axioms Wall175.twoRates
#print axioms Wall175.signedSpectrum
#print axioms Wall175.bandCount
#print axioms Wall175.overlapSquare
#print axioms Wall175.affinitySplit
#print axioms Wall175.listTail
#print axioms Wall175.residualPositive
#print axioms Wall175.transitionTriangle
#print axioms Wall175.compressedSign
#print axioms Wall175.oppositeSigns
#print axioms Wall175.diffuseMass
