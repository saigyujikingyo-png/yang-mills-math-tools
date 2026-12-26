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
namespace Collar212

open Finset

def info (xy w x y : ℝ) : ℝ := xy + w - x - y

theorem chain (abc ac bc ab a b : ℝ) :
    info abc a ab ac - info abc b ab bc = (a+bc)-(b+ac) := by
  unfold info
  ring

theorem chainPoint (xyzv xyv xzv xv zv v : ℝ) :
    info xyzv v xyv zv = info xzv v xv zv + info xyzv xv xyv xzv := by
  unfold info
  ring

theorem peelPair (u v i j k : ℝ) (h : u=i+k) (h' : k=j+v) :
    u-v=i+j := by linarith

theorem partitionSides (l r a b c h t : ℝ) (h₁ : l = a+h)
    (h₂ : h=b+t) (h₃ : t=r+c) : l-r=a+b+c := by linarith

theorem peelUpper (l r a b c v : ℝ) (h : l-r=a+b+c)
    (ha : -v ≤ a) (hb : -v ≤ b) (hc : -v ≤ c) :
    r ≤ l+3*v := by linarith

theorem bothSides (u u' j k v i i' : ℝ) (e : u-u'=i+i')
    (e' : i ≤ j+3*v) (e'' : i' ≤ k+3*v) :
    u ≤ u'+j+k+6*v := by linarith

theorem oneEnd (a b c d n v : ℝ) (ha : a=b-n) (hn : -v ≤ n)
    (hb : b ≤ c+d+3*v) : a ≤ c+d+4*v := by linarith

theorem costCap (s t k l : ℕ) (a : s ≤ 2) (b : t ≤ 2)
    (c : k ≤ 6) (d : l ≤ 6) : s+t ≤ 4 ∧ k+l+2 ≤ 14 :=
  ⟨by linarith, by linarith⟩

theorem endpointCap (u u' y n₁ n₂ v : ℝ) (e : u=u'-n₁)
    (f : u'=y-n₂) (en : -v ≤ n₁) (em : -v ≤ n₂) :
    u ≤ y+2*v := by linarith

theorem signedLedger (u u₁ u₂ y i j n₁ n₂ n₃ : ℝ)
    (e : u=u₁+i-n₁) (f : u₁=u₂+j-n₂) (g : u₂=y-n₃) :
    u=y+(i+j)-(n₁+n₂+n₃) := by linarith

theorem finiteUpper {ι : Type} (s : Finset ι) (f : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, f i ≤ b) : ∑ i ∈ s, f i ≤ s.card*b := by
  calc
    _ ≤ ∑ _i ∈ s, b := Finset.sum_le_sum h
    _ = _ := by simp

theorem finiteLower {ι : Type} (s : Finset ι) (f : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, -b ≤ f i) : -(s.card*b) ≤ ∑ i ∈ s, f i := by
  calc
    _ = ∑ _i ∈ s, -b := by simp
    _ ≤ _ := Finset.sum_le_sum h

theorem tailCover (u y i j d b v k s : ℝ) (e : u=y+i-j)
    (hi : i ≤ s*b) (hj : -(k*v) ≤ j) (hu : d+s*b+k*v < u) : d < y := by
  linarith

theorem menuWeight (p a b c d e : ℝ) (h : p ≤ a+b+c+d+e)
    (q : ℝ) (h1 : a ≤ q) (h2 : b ≤ q) (h3 : c ≤ q) (h4 : d ≤ q)
    (h5 : e ≤ q) : p/5 ≤ q := by linarith

theorem finiteTail (p r u v : ℝ) (h : p ≤ r+u+v) : p-u-v ≤ r := by
  linarith

theorem opposite (abcd abc abd acd bcd ab ac ad bc bd cd a b c d o : ℝ) :
    info abcd bd abd bcd - info abcd ac abc acd =
    info abc b ab bc + info acd d ad cd - info ac o a c -
    info abd a ab ad - info bcd c bc cd + info bd o b d := by
  unfold info
  ring

theorem turnBound (u v b d m x y n a w : ℝ)
    (e : u-v=b+d-m-x-y+n) (hm : -w ≤ m) (hx : -w ≤ x) (hy : -w ≤ y)
    (hn : n ≤ a+2*w) : u ≤ v+b+d+a+5*w := by linarith

theorem basisBound (e r p : ℝ) (h : e ≤ r*p) (hr : 0 ≤ r) (hp : p ≤ 1) :
    e ≤ r := le_trans h (by simpa using mul_le_mul_of_nonneg_left hp hr)

theorem rowMass (m g : ℝ) (h : m*g ≤ 1) (hg : 0 < g) : m ≤ 1/g :=
  (le_div_iff₀ hg).mpr h

theorem rowsSum {ι : Type} (s : Finset ι) (a : ι → ℝ) (u : ℝ)
    (h : ∀ j ∈ s, a j ≤ u) : ∑ j ∈ s, a j ≤ s.card*u :=
  finiteUpper s a u h

theorem residual (x y e : ℝ) (hx : x+y=e) (hy : 0 ≤ y) : x ≤ e := by linarith

theorem truncateSqrt (z d r : ℝ) (h : z^2 ≤ r+d)
    (hd : 0 ≤ d) (hr : 0 ≤ r) : z ≤ Real.sqrt d + Real.sqrt r := by
  have a := Real.sq_sqrt hd
  have b := Real.sq_sqrt hr
  have c := Real.sqrt_nonneg d
  have e := Real.sqrt_nonneg r
  nlinarith [mul_nonneg c e]

theorem rootMass (x d r : ℝ)
    (h : x ≤ Real.sqrt d + Real.sqrt r) :
    x - Real.sqrt r ≤ Real.sqrt d := by linarith

theorem frobeniusGap (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (Real.sqrt x-Real.sqrt y)^2 ≤ |x-y| := by
  rcases le_total x y with h | h
  · rw [abs_of_nonpos (by linarith : x-y ≤ 0)]
    have h' := Real.sqrt_le_sqrt h
    nlinarith [Real.sq_sqrt hx, Real.sq_sqrt hy, Real.sqrt_nonneg x]
  · rw [abs_of_nonneg (by linarith : 0 ≤ x-y)]
    have h' := Real.sqrt_le_sqrt h
    nlinarith [Real.sq_sqrt hx, Real.sq_sqrt hy, Real.sqrt_nonneg y]

theorem residualLimit (p d x y : ℝ) (h : p ≤ d+x+y) (e : ℝ)
    (hx : x ≤ e) (hy : y ≤ e) : p-2*e ≤ d := by linarith

theorem pathMean (n : ℝ) (h : 0 < n) :
    (1/n + (n-1) + (n-1)*(1/n))/n = 1 := by
  have hn : n ≠ 0 := ne_of_gt h
  field_simp
  ring

theorem pathHit (n : ℝ) (h : 0 < n) :
    1-1/n ≤ (1/n+(n-1))/n := by
  have hn : n ≠ 0 := ne_of_gt h
  field_simp
  nlinarith

theorem apertureSign (i j d : ℝ) (h : i-j/2=d) :
    2*i=j+2*d := by linarith

theorem localBudget (z f m d c h b k : ℝ)
    (e : z+f/2-m=d+c/2-h-b-k) (hh : -1 ≤ h)
    (hb : -1 ≤ b) (hk : -1 ≤ k) : z+f/2-m ≤ d+c/2+3 := by linarith

theorem localCost (z f m u v : ℝ) (h : z+f/2-m ≤ u+8*v) (hf : -v ≤ f) :
    z ≤ m+u+17*v/2 := by linarith

theorem rootSum (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    Real.sqrt (x+y) ≤ Real.sqrt x + Real.sqrt y := by
  have h := Real.sqrt_nonneg (x+y)
  have ht := Real.sqrt_nonneg x
  have hu := Real.sqrt_nonneg y
  nlinarith [Real.sq_sqrt hx, Real.sq_sqrt hy, Real.sq_sqrt (add_nonneg hx hy),
    mul_nonneg ht hu]

theorem rateSubstitute (f z m e : ℝ) (hf : 0 ≤ f) (hf' : f ≤ 1)
    (hm : 0 ≤ m) (he : 0 ≤ e) (h : z ≤ m+e) :
    2*Real.sqrt (f*z) ≤ 2*Real.sqrt (f*m) + 2*Real.sqrt e := by
  have h1 : f*z ≤ f*m+e := by nlinarith
  have h2 := Real.sqrt_le_sqrt h1
  linarith [rootSum (f*m) e (mul_nonneg hf hm) he]

theorem rateForce (r t f z : ℝ) (hr : t < r) (hf : 0 ≤ f) (hz : 0 ≤ z)
    (h : r ≤ t+2*Real.sqrt (f*z)) : (r-t)^2 ≤ 4*f*z := by
  nlinarith [Real.sq_sqrt (mul_nonneg hf hz), Real.sqrt_nonneg (f*z)]

theorem positiveSector (r t f z : ℝ) (hr : t < r) (hf : 0 ≤ f)
    (h : (r-t)^2 ≤ 4*f*z) : 0 < f := by
  by_contra e
  have e' : f = 0 := by linarith
  rw [e'] at h
  nlinarith

theorem wallSquare (x y : ℝ) : 2*x*y ≤ x*x+y*y := by nlinarith [sq_nonneg (x-y)]


theorem reflectionSwap (x y : ℝ) (hx : x ≠ 0) :
    (x^2) * (y/x)^2 = y^2 := by field_simp

theorem capOrthogonal {ι : Type} (s : Finset ι) (a b : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i)
    (hb : ∀ i ∈ s, b i ≤ 1) : ∑ i ∈ s, (a i * b i) ≤ ∑ i ∈ s, a i := by
  apply Finset.sum_le_sum
  intro i hi
  simpa using mul_le_mul_of_nonneg_left (hb i hi) (ha i hi)

theorem weightTotal (a b c d e : ℝ) (ha : a=2) (hb : b=1)
    (hc : c=3) (hd : d=2) (he : e=1/2) : a+b+c+d+e=17/2 := by linarith

theorem combinedTolerance (x y e : ℝ) (he : 0 < e) :
    (x+y)^2 ≤ (1+e)*x^2 + (1+1/e)*y^2 := by
  field_simp
  nlinarith [sq_nonneg (e*x-y)]

theorem combinedSum {ι : Type} (s : Finset ι) (p a b : ι → ℝ)
    (e : ℝ) (he : 0 < e)
    (h : ∀ i ∈ s, p i ≤ (a i + b i)^2) :
    ∑ i ∈ s, p i ≤ (1+e) * ∑ i ∈ s, (a i)^2 +
                    (1+1/e) * ∑ i ∈ s, (b i)^2 := by
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro i hi
  exact le_trans (h i hi) (combinedTolerance (a i) (b i) e he)

#print axioms chain
#print axioms chainPoint
#print axioms peelPair
#print axioms partitionSides
#print axioms peelUpper
#print axioms bothSides
#print axioms oneEnd
#print axioms costCap
#print axioms endpointCap
#print axioms signedLedger
#print axioms finiteUpper
#print axioms finiteLower
#print axioms tailCover
#print axioms menuWeight
#print axioms finiteTail
#print axioms opposite
#print axioms turnBound
#print axioms basisBound
#print axioms rowMass
#print axioms rowsSum
#print axioms residual
#print axioms truncateSqrt
#print axioms rootMass
#print axioms frobeniusGap
#print axioms residualLimit
#print axioms pathMean
#print axioms pathHit
#print axioms apertureSign
#print axioms localBudget
#print axioms localCost
#print axioms rootSum
#print axioms rateSubstitute
#print axioms rateForce
#print axioms positiveSector
#print axioms wallSquare
#print axioms reflectionSwap
#print axioms capOrthogonal
#print axioms weightTotal
#print axioms combinedTolerance
#print axioms combinedSum

end Collar212
