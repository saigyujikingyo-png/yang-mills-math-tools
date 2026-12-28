import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Stretch252

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}


/- Moving cuts, two scales, privacy and readout costs. -/





theorem horizontalPeriod (q s : ℝ) : 2*q*s - 2*q*s = 0 := by ring
theorem tangentialPeriod (q s : ℝ) : 2*q*s - 2*q*(-s) = 4*q*s := by ring
theorem tangentialCopies (q s : ℝ) : q*s - q*(-s) = 2*q*s := by ring
theorem reducedPeriod (p q h s : ℝ) (hs : p*h = s) :
    -2*q*s + 4*q*p*(h/2) = 0 ∧ 2*q*s + 4*q*p*(h/2) = 4*q*s := by
  rw [← hs]
  constructor <;> ring
theorem physicalVolume (q s : ℝ) : s*(4*q*s)/2 = (2*q*s)*s := by ring
theorem shiftedCut (a b c z : ℝ) :
    c*(a+b) + c*(z+b) = c*(a+z) + 2*c*b ∧
    c*(z+b) - c*(a+b) = c*(z-a) := by constructor <;> ring
theorem restoreTime (b c z : ℝ) :
    c*(-b+b) = 0 ∧ c*(z+b) = c*z+c*b := by constructor <;> ring
theorem enlargedGap (s m g : ℝ) (hs : 8 ≤ s) (hm : 0 < m) (hg : 0 ≤ g) :
    s/(2*m) ≤ g+(s-4)/m := by
  field_simp
  nlinarith [mul_nonneg hg hm.le]
theorem dipWidth (d a g : ℝ) (ha : 0 ≤ a) (hd : 8*(d+1) ≤ a) (hg : a ≤ g) :
    a/2 ≤ g-2*(d+1) := by linarith
theorem cleanGap (a s m p : ℝ) (ha : a= s/(4*m))
    (hs : 0 < s) (hm : 0 < m) (hp : 16*m < p) :
    4*(s/p) < a := by
  have : 0 < p := by linarith
  rw [ha]
  field_simp
  nlinarith
theorem doubleExponent (i j l : ℝ) (hl : 0 ≤ l) :
    (i+j)*l ≤ 2*max i j*l := by
  exact mul_le_mul_of_nonneg_right (by linarith [le_max_left i j, le_max_right i j]) hl
theorem interpolation (M n t b : ℝ) :
    (1-t)*M + t*(M-n*b) = M-n*(t*b) := by ring
theorem analyticEndpoint (M n t b : ℝ) :
    M-n*(t*b) + n*(t*b/2) = M-n*(t*b/2) := by ring
theorem harmonicBase (x y : ℝ) : 1 ≤ (1:ℝ)^2-y^2+2*|y| + x^2
    ∨ 1 < |y| := by
  by_cases h : 1 < |y|
  · exact Or.inr h
  left
  nlinarith [sq_abs y, abs_nonneg y, sq_nonneg x, mul_nonneg (abs_nonneg y)
    (show 0 ≤ 1-|y| by linarith)]
theorem harmonicCap (x : ℝ) :
    1 ≤ x^2-(1:ℝ)^2+2*1 := by nlinarith [sq_nonneg x]
theorem localDecay (A c x y : ℝ) (h : (A+c)*(x^2-y^2+2*|y|) ≤ c/2) :
    -c+(A+c)*(x^2-y^2+2*|y|) ≤ -c/2 := by linarith
theorem determinantTest (n : ℕ) (A B : Fin n → ℝ) (d : ℝ)
    (hd : ∀ i, A i = B i) (c : Fin n → ℝ) :
    d+∑ j, c j*A j = d+∑ j, c j*B j := by simp only [hd]

theorem gramVanishing (n : ℕ) (A : Fin n → ℝ)
    (h : ∑ i, A i * A i = 0) (j : Fin n) : A j = 0 := by
  have ht : A j*A j ≤ ∑ i, A i*A i :=
    Finset.single_le_sum (f:=fun i => A i*A i)
      (fun i _ => mul_self_nonneg (A i)) (Finset.mem_univ j)
  nlinarith
theorem gridComplement (u v : ℝ) (h : u < v) :
    (u+2)-v < 2 ∧ (u+4)-(v+2)<2 := by constructor <;> linarith
theorem crossCut (u v x y : ℝ) (h : x < v) (k : u < y) :
    (x+2)-v < 2 ∧ (u+4)-(y+2)<2 := by constructor <;> linarith
theorem fairLabel (x y : ℝ) (h : 0 < x+y) :
    |(x-y)/(x+y)| *((x+y)/2) = |x-y|/2 := by
  rw [abs_div,abs_of_pos h]
  field_simp
theorem posteriorError (p : ℝ) :
    2 * min p (1-p) = 1-|2*p-1| := by
  by_cases h : 0 ≤ 2*p-1
  · rw [abs_of_nonneg h, min_eq_right (by linarith : 1-p ≤ p)]
    ring
  rw [abs_of_nonpos (by linarith : 2*p-1 ≤ 0), min_eq_left (by linarith : p ≤ 1-p)]
  ring
theorem twoDecoders (u v p q s e : ℝ) (hu : p ≤ e) (hv : q ≤ e)
    (hw : 1-2*(p+q) ≤ u) (hr : v ≤ s+2*p) :
    1-6*e-s ≤ u-v := by linarith
theorem productLoss (x y z : ℝ) (hy : |y| ≤ 1) :
    x*y ≤ |z|+|x-z| := by
  have a := abs_add_le z (x-z)
  rw [show z+(x-z)=x by ring] at a
  calc
    x*y ≤ |x*y| := le_abs_self _
    _ = |x| *|y| := abs_mul _ _
    _ ≤ |x| *1 := mul_le_mul_of_nonneg_left hy (abs_nonneg x)
    _ ≤ _ := by linarith
theorem conditionalChain (m x y z c r a b : ℝ)
    (h : m = c-x-y+z+r) (hz : 0 ≤ z) (hr : 0 ≤ r)
    (hx : x ≤ a) (hy : y ≤ b) : c-a-b ≤ m := by linarith
theorem finiteMessage (n : ℕ) (F G : Fin n → ℝ) (u e : ℝ)
    (h : ∀ a, u-e ≤ F a) (h' : ∀ a, F a ≤ G a) :
    (n:ℝ)*(u-e) ≤ ∑ a, G a := by
  have h0 := Finset.sum_le_sum (s:=Finset.univ)
    (f:=fun _ : Fin n => u-e) (g:=G) (fun a _ => (h a).trans (h' a))
  simp at h0
  linarith
theorem retainedMargin (r a : ℝ) (hr : a < r/6) : 1-r < 1-6*a := by linarith
theorem binaryParity (x y : ℝ) (hx : x^2=1) (hy : y^2=1) :
    (x*y)^2=1 ∧ (x*y)*x=y := by
  constructor
  · rw [mul_pow,hx,hy,mul_one]
  · linear_combination y*hx
theorem signedCounter (n : ℕ) (h : 2 ≤ (n:ℝ)) (a : ℝ) (ha : 0 < a) :
    a < n*a := by nlinarith

#print axioms horizontalPeriod
#print axioms tangentialPeriod
#print axioms tangentialCopies
#print axioms reducedPeriod
#print axioms physicalVolume
#print axioms shiftedCut
#print axioms restoreTime
#print axioms enlargedGap
#print axioms dipWidth
#print axioms cleanGap
#print axioms doubleExponent
#print axioms interpolation
#print axioms analyticEndpoint
#print axioms harmonicBase
#print axioms harmonicCap
#print axioms localDecay
#print axioms determinantTest
#print axioms gramVanishing
#print axioms gridComplement
#print axioms crossCut
#print axioms fairLabel
#print axioms posteriorError
#print axioms twoDecoders
#print axioms productLoss
#print axioms conditionalChain
#print axioms finiteMessage
#print axioms retainedMargin
#print axioms binaryParity
#print axioms signedCounter

end Stretch252
