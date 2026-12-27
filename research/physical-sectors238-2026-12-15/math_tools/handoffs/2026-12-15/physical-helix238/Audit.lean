import Mathlib.Analysis.MeanInequalities
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- EHX. Only finite sums and the scalar steps after conditioning. -/
noncomputable section
namespace Helix238

open Finset
variable {ι : Type*}

theorem halfFace (β a b c : ℝ) (ha : a = 1) (hb : b = 1) :
    β*(a + b + 2*c)/2 - 2*β = -β*(1-c) := by rw [ha, hb]; ring

theorem trueStep (N M x t : ℤ) (h : N = 2*M) :
    (x+N-t, x+N+t) = (x-t+2*M,x+t+N) := by
  apply Prod.ext <;> dsimp <;> linarith

theorem cutMirror (x t c : ℤ) :
    ((t+c) - (x-c), (t+c) + (x-c)) = (2*c - (x-t),x+t) := by
  apply Prod.ext <;> dsimp <;> ring

theorem posteriorGap (p q e : ℝ) (h : 2*(p-q) ≤ e+e) : p-q ≤ e := by
  linarith

theorem normalizedProduct (x y z : ℝ) (hy : 0 < y) :
    (x / y) * (z / y) * y = x*z / y := by field_simp

theorem hsBound (f q r c g : ℝ)
    (hf : f^2 ≤ q) (hr : q^2 ≤ c*r) (hc : 0 ≤ c) (hg : r ≤ c*g) :
    f^4 ≤ c^2*g := by
  have hq : 0 ≤ q := le_trans (sq_nonneg _) hf
  calc
    f^4 = (f^2)^2 := by ring
    _ ≤ q^2 := pow_le_pow_left₀ (sq_nonneg _) hf 2
    _ ≤ c*r := hr
    _ ≤ c*(c*g) := mul_le_mul_of_nonneg_left hg hc
    _ = c^2*g := by ring

theorem adjointTime (s g : ℝ) :
    (g-s)/2+(3*s-g)/2 = s := by ring

theorem validShortRange (c g s : ℝ) (hg : 2*c ≤ g) (hs : g/2 ≤ s) :
    c ≤ 3*s-g := by linarith

theorem validExponents (τ h L g d : ℝ)
    (hb : h*L ≤ τ-g+h*(d+1)) (ha : τ-g+h*d ≤ h*L)
    (hd : h*(d+1) ≤ g/2) :
    g/2 ≤ τ-h*L ∧ τ-h*L+h*d ≤ g := by constructor <;> linarith

theorem tailRate (d L τ g : ℝ) (hp : 0 < L) (ht : 0 < τ)
    (hd : 0 ≤ d) (h : g*L ≤ 8*d*τ) : d*g/(8*τ) ≤ d^2/L := by
  field_simp
  have e := mul_le_mul_of_nonneg_left h hd
  nlinarith

theorem chebCost (u v : ℝ) (h : u ≤ v) : 6*v+u ≤ 7*v := by linarith

theorem sumCost (s : Finset ι) (c f : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, |f i| ≤ b) :
    |∑ i ∈ s, c i * f i| ≤ (∑ i ∈ s, |c i|)*b := by
  apply le_trans (Finset.abs_sum_le_sum_abs _ _)
  rw [Finset.sum_mul]
  refine Finset.sum_le_sum ?_
  intro i hi
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (h i hi) (abs_nonneg _)

theorem kernelBridge (a b c : ℝ) (hc : 0 ≤ c)
    (ha : c ≤ a) (hb : c ≤ b) : c^2 ≤ a*b := by
  rw [sq]
  exact mul_le_mul ha hb hc (hc.trans ha)

theorem overlapCauchy (s : Finset ι) (r p q : ι → ℝ)
    (hr : ∀ i ∈ s, 0 ≤ r i) (hp : ∀ i ∈ s, r i ≤ p i)
    (hq : ∀ i ∈ s, r i ≤ q i) :
    ∑ i ∈ s, (r i)^2 ≤ ∑ i ∈ s, p i * q i := by
  exact Finset.sum_le_sum (fun i hi => kernelBridge _ _ _
    (hr i hi) (hp i hi) (hq i hi))

theorem spanTwo (a b g : ℝ) : (g+b)+b = g+2*b ∧ (g+a)+a = g+2*a := by
  constructor <;> ring

theorem bayesOverlap (p w d x : ℝ) (h : p ≤ w+d) (hw : w ≤ x) :
    p ≤ x+d := by linarith

theorem conditionalCoin (a b : ℝ) :
    a*(1-b)+(1-a)*b = a+b-2*a*b := by ring

theorem markLoss (p q d : ℝ) (hp : 0 < p) (h : q ≤ p) (he : p-q ≤ d) :
    0 ≤ (p-q)/p ∧ (p-q)/p ≤ d/p := by
  exact ⟨div_nonneg (sub_nonneg.mpr h) hp.le, div_le_div_of_nonneg_right he hp.le⟩

theorem shellOutside (s r : ℝ) (hs : 8*r ≤ s) (hr : 2 < r) :
    s+2 < 2*s-2*r ∧ 2*r+2 < s := by constructor <;> linarith

theorem logChange (a b c : ℝ) : (a-b)-(c-b)=a-c := by ring

theorem testTail (a b v u : ℝ) (h : a-b ≤ v) :
    a ≤ v+u ∨ u < b := by
  by_cases h' : u < b
  · exact Or.inr h'
  · exact Or.inl (by linarith)

theorem increaseTruncation (g n : ℝ) (hn : 0 < n) :
    g*(1-n*g) ≤ 1/(4*n) := by
  apply (le_div_iff₀ (by positivity : 0 < 4*n)).2
  nlinarith [sq_nonneg (1-2*n*g)]

theorem projectionEstimate (u v : ℝ) (hu : 0 ≤ u) (hv : u ≤ 1) :
    u ≤ 2*u-u^2 + 2*|v| := by nlinarith [abs_nonneg v]

theorem productLoss (x y a b : ℝ) (hy : y ≤ 1)
    (ha : 0 ≤ x-a) (hb : 0 ≤ y-b) (h : a ≤ 1) :
    x*y - a*b ≤ (x-a) + (y-b) := by nlinarith

theorem oneStepBound (k w b : ℝ) (hk : 0 ≤ k) (hw : 1-w ≤ b) :
    k*(1-w) ≤ k*b := mul_le_mul_of_nonneg_left hw hk

theorem packWidth (m l : ℝ) (hm : 2 ≤ m) (hl : 1 ≤ (m+1)*l) :
    2/3 ≤ m*l := by
  have h₁ := mul_le_mul_of_nonneg_left hl (show 0 ≤ m by linarith)
  by_contra! h
  have h₂ := mul_lt_mul_of_pos_left h (show 0 < m+1 by linarith)
  nlinarith

theorem physicalRate (m l x b : ℝ) (hl : 0 < l) (hx : 0 ≤ x)
    (hf : 2/3 ≤ m*l) (hb : m*x ≤ b) : x/(2*l) ≤ 3*b/4 := by
  apply (div_le_iff₀ (show 0 < 2*l by positivity)).2
  nlinarith [mul_le_mul_of_nonneg_right hb hl.le, mul_le_mul_of_nonneg_right hf hx]

theorem simultaneous (a b x u v : ℝ) (ha : 0 ≤ a) (hx : 0 ≤ x) (hx' : x ≤ 1)
    (ha' : a ≤ 1) (hu : 0 ≤ u) (hv : 0 ≤ v) (h : x ≤ a+u) (k : x ≤ b+v) :
    x^2 ≤ a*b+u+v := by
  nlinarith [mul_le_mul_of_nonneg_left h hx, mul_le_mul_of_nonneg_left k ha]


theorem sharedMark (h z w : ℝ) (hw : 0 ≤ w) (hw' : w ≤ 1) :
    h - z*w ≤ max 0 (h-z) + h*(1-w) := by
  have e : (h-z)*w ≤ max 0 (h-z)*1 :=
    mul_le_mul (le_max_right _ _) hw' hw (le_max_left _ _)
  linarith

theorem privateMark (h z w : ℝ) (hh : 0 ≤ h) (hh' : h ≤ 1)
    (hz : 0 ≤ z) (hz' : z ≤ 1) :
    h^2 ≤ z*w + max 0 (h-z) + max 0 (h-w) := by
  apply simultaneous z w h _ _ hz hh hh' hz' (le_max_left _ _) (le_max_left _ _)
  · linarith [le_max_right (0 : ℝ) (h-z)]
  · linarith [le_max_right (0 : ℝ) (h-w)]

theorem conditionalSquare (s : Finset ι) (r h : ι → ℝ)
    (hr : ∀ i ∈ s, 0 ≤ r i) (hu : ∑ i ∈ s, r i = 1) :
    (∑ i ∈ s, r i * h i)^2 ≤ ∑ i ∈ s, r i * (h i)^2 := by
  set a := ∑ i ∈ s, r i * h i with ha
  have e : ∑ i ∈ s, (2*a*(r i*h i) - a^2*r i) ≤ ∑ i ∈ s, r i*(h i)^2 := by
    apply Finset.sum_le_sum
    intro i hi
    nlinarith [mul_nonneg (hr i hi) (sq_nonneg (h i-a))]
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, hu, ← ha] at e
  linarith

theorem narrowLoss (b c w v : ℝ) (hc : 1 ≤ c) (hw : w ≤ 1)
    (hv : 1-v ≤ b) : b+(c*w-(c-1)*v-1) ≤ c*b := by
  nlinarith [mul_le_mul_of_nonneg_left hv (show 0 ≤ c-1 by linarith),
             mul_le_mul_of_nonneg_left hw (show 0 ≤ c by linarith)]


theorem pathAffinity (a d : ℝ) (h : 4*d ≤ 2+2*a) (ha : 0 ≤ a) :
    max 0 (2*d-1) ≤ a := max_le ha (by linarith)

theorem clipLoss (h z : ℝ) : h - min h z = max 0 (h-z) := by
  rcases le_total h z with e | e
  · rw [min_eq_left e, max_eq_left (by linarith : h-z ≤ 0)]; ring
  · rw [min_eq_right e, max_eq_right (by linarith : 0 ≤ h-z)]

theorem privateClip (h z : ℝ) (hh : 0 ≤ h) (hz : 0 ≤ z) :
    (min h z)^2 ≤ h*z := by
  exact kernelBridge h z (min h z) (le_min hh hz) (min_le_left _ _) (min_le_right _ _)

theorem optimizeDelta (l c r : ℝ) (hl : 0 < l)
    (h : l ≤ l/2 + c^2/(l/2)*r) : l^2 ≤ 4*c^2*r := by
  field_simp at h
  nlinarith

theorem squareLower (l c u : ℝ) (hu : 0 ≤ u)
    (h : l^2 ≤ 4*c^2*Real.sqrt u) : l^4 ≤ 16*c^4*u := by
  have e := pow_le_pow_left₀ (sq_nonneg _) h 2
  rw [mul_pow, Real.sq_sqrt hu] at e
  nlinarith

theorem fourthPower (a b c v : ℝ) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (h : a ≤ b*c+v) : (max 0 (a-v))^4 ≤ b^4*c^4 := by
  rw [← mul_pow]
  exact pow_le_pow_left₀ (le_max_left _ _) (max_le (by positivity) (by linarith)) 4

theorem graphCount (m : ℤ) : 2*m+2+(m-1)=3*m+1 ∧ 3*m+1-(2*m+1)=m := by
  constructor <;> ring

theorem retainedWalk (a b : ℝ) (hb : 0 ≤ b) : a-b ≤ b+a := by linarith

theorem graphGap (b c d : ℝ) (hb : 0 < b) (hd : 0 ≤ d) (h : d ≤ b*c)
     : (d/b)^2 ≤ c*(d/b) := by
  have hd' : d/b ≤ c := (div_le_iff₀ hb).2 (by nlinarith)
  rw [sq]
  exact mul_le_mul_of_nonneg_right hd' (div_nonneg hd hb.le)

theorem twoSpinTest : ((1 : ℝ) / 2)^2 - 1/2 = -1/4 ∧
    (1-2/7 : ℝ)/4 = 5/28 ∧ (5 : ℝ)/28 < 1/4 := by norm_num

#print axioms halfFace
#print axioms trueStep
#print axioms cutMirror
#print axioms posteriorGap
#print axioms normalizedProduct
#print axioms hsBound
#print axioms adjointTime
#print axioms validShortRange
#print axioms validExponents
#print axioms tailRate
#print axioms chebCost
#print axioms sumCost
#print axioms kernelBridge
#print axioms overlapCauchy
#print axioms spanTwo
#print axioms bayesOverlap
#print axioms conditionalCoin
#print axioms markLoss
#print axioms shellOutside
#print axioms logChange
#print axioms testTail
#print axioms increaseTruncation
#print axioms projectionEstimate
#print axioms productLoss
#print axioms oneStepBound
#print axioms packWidth
#print axioms physicalRate
#print axioms simultaneous
#print axioms sharedMark
#print axioms privateMark
#print axioms conditionalSquare
#print axioms narrowLoss
#print axioms pathAffinity
#print axioms clipLoss
#print axioms privateClip
#print axioms optimizeDelta
#print axioms squareLower
#print axioms fourthPower
#print axioms graphCount
#print axioms retainedWalk
#print axioms graphGap
#print axioms twoSpinTest

end Helix238
