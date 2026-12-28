import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite algebraic and order checks. The conditional laws and spectral limits are in README.md. -/
noncomputable section
namespace Junction253

variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}

theorem endpoints (hl : 2 < l) (hr : l < 4) :
    0 < (l - 2)/2 ∧ (l - 2)/2 < 1 := by constructor <;> linarith

theorem separate (ha : a < 1) : 2*a < 2 ∧ 0 < 2-2*a := by constructor <;> linarith

theorem centered (a b m n : ℝ) :
    (a-m)*(b-n) = a*b-a*n-m*b+m*n := by ring

theorem weightedCenter {ι : Type*} [Fintype ι] (p f g : ι → ℝ)
    (hp : ∑ i, p i = 1) (hf : ∑ i, p i * f i = a)
    (hg : ∑ i, p i * g i = b) :
    ∑ i, p i * (f i - a) * (g i - b) = (∑ i, p i * f i * g i) - a*b := by
  simp only [mul_sub, sub_mul, Finset.sum_sub_distrib]
  simp only [mul_right_comm (p _) a (g _), ← Finset.sum_mul]
  rw [hp, hf, hg]
  ring

theorem meanParity (hd : d = 2*x + y) (hy : 0 ≤ y) :
    d/2 ≤ d-x := by linarith

theorem changeVotes (hu : a ≤ b + 2*e) (hv : b ≤ c + 2*e)
    (hd : d/2 ≤ a) : d/2-4*e ≤ c := by linarith

theorem crossCov (a b c d : ℝ) :
    (a-b)*(c-d) = a*c-a*d-b*c+b*d := by ring

theorem covarianceBlock (a b c d : ℝ) :
    (a*b)*(c*d) = (a*c)*(b*d) := by ring

theorem shiftCount (hm : t/3-1 ≤ m) (hd : d ≤ t/4) (ht : 48 ≤ t) :
    t/16 ≤ m-d := by linarith

theorem rareMass {ι : Type*} [Fintype ι] (p f : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hf : ∀ i, f i ≤ b) :
    ∑ i, p i*f i ≤ (∑ i, p i)*b := by
  rw [Finset.sum_mul]
  exact Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hf i) (hp i)

theorem truncateDensity (hr : 0 ≤ r) (hL : r ≤ l) : r^2 ≤ l*r := by
  simpa only [sq] using mul_le_mul_of_nonneg_right hL hr

theorem cutoffCS (hc : a^2 ≤ b*c) (hb : b ≤ l) (h : 0 ≤ c) :
    a^2 ≤ l*c := hc.trans (mul_le_mul_of_nonneg_right hb h)

theorem highTail (h : a ≤ u+v) (hu : u ≤ x) (hv : v ≤ y) :
    a-x ≤ y := by linarith

theorem recompose (a b c d : ℝ) :
    (a-b) + (b-c) + (c-d) = a-d := by ring

theorem eliminateInterior (hb : 0 < b) (hd : 0 < d) :
    (a*d)/(b*d) = a/b := by field_simp

theorem endpointChain (h : 0 < a) (h' : 0 < b) (h'' : 0 < c) :
    (d/c)*(c/b)*(b/a) = d/a := by field_simp

theorem chargedInfo (h : a=b+c+d) (hb : b ≤ u) (hc : c ≤ v) :
    a-u-v ≤ d := by linarith

theorem conditionalInfo (h : a+b=c) (hb : 0 ≤ b) : a ≤ c := by linarith

theorem quotientSplit (h : q = a+b+c+d) (ha : a ≤ u) (hb : b ≤ v)
    (hc : c ≤ w) : q-u-v-w ≤ d := by linarith

theorem logCut (h : (1-e/2)*n < a) (hk : a-b ≤ (e/2)*n) :
    (1-e)*n < b := by linarith

theorem positiveEntropy (h : a ≤ b+c) (hb : b ≤ d) :
    a-d ≤ c := by linarith

theorem normalizePositive (ha : 1 ≤ a) (hx : 0 ≤ x) :
    0 ≤ x-x/a := by
  have : 0 < a := by linarith
  apply sub_nonneg.mpr
  exact (div_le_iff₀ this).mpr (by nlinarith)

theorem normalizeCost (ha : 1 < a) :
    (1-1/a)*a = a-1 := by
  have : 0 < a := by linarith
  field_simp

theorem envelope {ι : Type*} [Fintype ι] (c v : ι → ℝ)
    (hc : ∀ i, |c i| ≤ 1) : |∑ i, c i*v i| ≤ ∑ i, |v i| := by
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum ?_)
  intro i _
  rw [abs_mul]
  simpa only [one_mul] using mul_le_mul_of_nonneg_right (hc i) (abs_nonneg (v i))

theorem columnBound (h : x*l ≤ 1) (hl : 0 < l) : x ≤ 1/l :=
  (le_div_iff₀ hl).mpr h

theorem envelopeSum {ι : Type*} [Fintype ι] (p g : ι → ℝ)
    (hp : ∀ i, p i ≤ 1/l) (hg : ∀ i, 0 ≤ g i) (h : ∑ i, g i ≤ r)
    (hl : 0 < l) : ∑ i, p i*g i ≤ r/l := by
  calc
    _ ≤ ∑ i, (1/l)*g i := Finset.sum_le_sum fun i _ =>
          mul_le_mul_of_nonneg_right (hp i) (hg i)
    _ = (1/l) * ∑ i, g i := by rw [Finset.mul_sum]
    _ ≤ (1/l)*r := mul_le_mul_of_nonneg_left h (by positivity)
    _ = r/l := by ring

theorem rankLoss (h : a ≤ b+c) (hb : b ≤ d+e) (hd : d ≤ e) (hc : c ≤ r/l) :
    a ≤ 2*e+r/l := by linarith

theorem averagedRank (h : a ≤ b+c) (hb : b ≤ p) (hc : c ≤ 2*d+r/l) :
    a ≤ 2*d+p+r/l := by linarith

theorem eightLogs (v : Fin 8 → ℝ) (h : t < ∑ i, v i) :
    ∃ i, t/8 < v i := by
  by_contra! hf
  have H := Finset.sum_le_sum (s:=Finset.univ) (fun i _ => hf i)
  simp at H
  linarith

theorem densityOne (h : a ≤ b+c) (k : b ≤ l/2) (h' : l < a) :
    l/2 < c := by linarith

theorem projectSplit (h : a=b+c) (hb : b ≤ r) (hc : c ≤ r) :
    a ≤ 2*r := by linarith

theorem tailAmplitude (hy : |y| ≤ 2) : y^2 ≤ 4 := by
  rw [← sq_abs]
  nlinarith [abs_nonneg y]

theorem covarianceBudget (h : a ≤ l*x) (hx : x ≤ r*c) (hl : 0 ≤ l) :
    a ≤ l*r*c := by
  rw [mul_assoc]
  exact h.trans (mul_le_mul_of_nonneg_left hx hl)

theorem triangleSq (x y z : ℝ) : (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (x-z), sq_nonneg (y-z)]

theorem schmidt (h : a ≤ 2*b) (h' : b ≤ 3*(x+y+z))
    (hx : x ≤ d) (hy : y ≤ 4*t) (hz : z ≤ c) :
    a ≤ 6*(d+4*t+c) := by linarith

theorem slowModes (h : a=b+c) (hb : b ≤ u+p) (hc : c ≤ e) :
    a-u-e ≤ p := by linarith

theorem pairTailSharp (hp : 0 < p) :
    (1/p) / (1/(2*p)* (1/(2*p))) = 4*p := by
  field_simp
  ring

theorem affineDifference (a x y b : ℝ) : a*x+b-(a*y+b) = a*(x-y) := by ring

theorem rankFraction (hp : 0 < p) (hr : r ≤ p-1) :
    r/p ≤ 1-1/p := by
  field_simp
  linarith

#print axioms endpoints
#print axioms separate
#print axioms centered
#print axioms weightedCenter
#print axioms meanParity
#print axioms changeVotes
#print axioms crossCov
#print axioms covarianceBlock
#print axioms shiftCount
#print axioms rareMass
#print axioms truncateDensity
#print axioms cutoffCS
#print axioms highTail
#print axioms recompose
#print axioms eliminateInterior
#print axioms endpointChain
#print axioms chargedInfo
#print axioms conditionalInfo
#print axioms quotientSplit
#print axioms logCut
#print axioms positiveEntropy
#print axioms normalizePositive
#print axioms normalizeCost
#print axioms envelope
#print axioms columnBound
#print axioms envelopeSum
#print axioms rankLoss
#print axioms averagedRank
#print axioms eightLogs
#print axioms densityOne
#print axioms projectSplit
#print axioms tailAmplitude
#print axioms covarianceBudget
#print axioms triangleSq
#print axioms schmidt
#print axioms slowModes
#print axioms pairTailSharp
#print axioms affineDifference
#print axioms rankFraction

end Junction253
