import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite steps for FF1–32. The spectral and stochastic inputs remain in the text. -/
noncomputable section
namespace Facet187

-- FF1–4. A weighted binary experiment.
theorem sumRisk {ι : Type} (s : Finset ι) (p q t : ι → ℝ)
    (b : ℝ) (ht : ∀ i ∈ s, 0 ≤ t i ∧ t i ≤ 1) :
    ∑ i ∈ s, min (p i) (b * q i) ≤
    (∑ i ∈ s, p i * t i) + b * ∑ i ∈ s, q i * (1 - t i) := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro i hi
  have ha := mul_le_mul_of_nonneg_right (min_le_left (p i) (b*q i)) (ht i hi).1
  have hb := mul_le_mul_of_nonneg_right (min_le_right (p i) (b*q i))
    (sub_nonneg.mpr (ht i hi).2)
  linarith

theorem weightedGate (p q b : ℝ) :
    min p (b*q) = if p ≤ b*q then p else b*q := by
  split
  next h => exact min_eq_left h
  next h => exact min_eq_right (le_of_not_ge h)

theorem oneScale {a b c k x : ℝ} (hk : 0 < k)
    (h : a + (x/k) * b ≤ c/k) : k*a + x*b ≤ c := by
  field_simp at h
  linarith

theorem allScales (a b c r t : ℝ) (h : a ≤ c) (g : b ≤ r)
    (ht : 0 ≤ t) : a + t*b ≤ c + t*r :=
  add_le_add h (mul_le_mul_of_nonneg_left g ht)

theorem activeSide {a b m r : ℝ} (ha : 0 ≤ a)
    (h : a*b = m) (g : r*r ≤ m) : r ≤ a ∨ r ≤ b := by
  by_cases h1 : r ≤ a
  · exact Or.inl h1
  right
  by_contra h2
  have hr : 0 < r := lt_of_le_of_lt ha (lt_of_not_ge h1)
  have f := mul_le_mul_of_nonneg_left (le_of_not_ge h2) ha
  linarith [mul_lt_mul_of_pos_right (lt_of_not_ge h1) hr]

theorem firstPrice (m r : ℝ) : m*r ≤ max 1 (m*r) := le_max_right _ _

theorem productPrice (m k : ℝ) (h : 0 < k) : k*(m/k) = m := by
  field_simp

theorem secondPrice (m r k : ℝ) (h : 0 < k) (hk : m*r ≤ k) :
    m/k*r ≤ 1 := by
  field_simp
  linarith

theorem productAffinity {a b u v m c : ℝ}
    (h : a^2*u ≤ c) (g : b^2*v ≤ c) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hm : u*v = m) : (a*b)^2*m ≤ c^2 := by
  rw [← hm]
  have z : 0 ≤ c := le_trans (by positivity) h
  have w := mul_le_mul h g (by positivity) z
  linear_combination w

theorem chernoffBlock (x y r : ℝ) (h : x ≤ r) (g : y ≤ r) :
    x+y ≤ 2*r := by linarith

-- FF7–13. Three short windows and the prior mass of a ball.
theorem threeWindows {a u v : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v)
    (h : u ≤ a) (g : v ≤ a) : u*v ≤ a^2 := by
  rw [pow_two]
  exact mul_le_mul h g hv (hu.trans h)

theorem conditionalReject {ι : Type} (s : Finset ι) (p u v : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hu : ∀ i ∈ s, 0 ≤ u i ∧ u i ≤ a)
    (hv : ∀ i ∈ s, 0 ≤ v i ∧ v i ≤ a) :
    ∑ i ∈ s, p i * (u i * v i) ≤ (∑ i ∈ s, p i) * a^2 := by
  rw [Finset.sum_mul]
  apply Finset.sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_left
    (threeWindows (hu i hi).1 (hv i hi).1 (hu i hi).2 (hv i hi).2) (hp i hi)

theorem windowSlack (p a r e : ℝ) (h : p*a^2 ≤ r) (g : e ≤ r) :
    p*a^2 + e ≤ 2*r := by linarith

theorem voteDistance (d x y z : ℝ) (hx : x ≤ d) (hy : y ≤ d) (hz : z ≤ x+y) :
    z ≤ 2*d := by linarith

theorem largerBall (d x y z : ℝ) (hx : x ≤ d) (hy : y ≤ 2*d) (hz : z ≤ x+y) :
    z ≤ 3*d := by linarith

theorem ballContain (d x y z : ℝ) (hx : x ≤ 3*d) (hy : y ≤ 3*d) (hz : z ≤ x+y) :
    z ≤ 6*d := by linarith

theorem markCandidate (p a x y : ℝ) (hp : 0 ≤ p) (ha : 0 < a) (hx : 0 ≤ x)
    (hy : 0 ≤ y) (h : a < x ∨ a < y) : p ≤ p*(x+y)/a := by
  apply (le_div_iff₀ ha).mpr
  apply mul_le_mul_of_nonneg_left _ hp
  rcases h with h|h <;> linarith

theorem ballColumn {ι : Type} (s : Finset ι) (p w : ι → ℝ) (v : ℝ)
    (hv : 0 < v) (hp : ∀ i ∈ s, 0 ≤ p i) (hw : ∀ i ∈ s, v ≤ w i)
    (hs : ∑ i ∈ s, p i ≤ v) : ∑ i ∈ s, p i / w i ≤ 1 := by
  calc
    _ ≤ ∑ i ∈ s, p i / v := by
      apply Finset.sum_le_sum
      intro i hi
      exact div_le_div_of_nonneg_left (hp i hi) hv (hw i hi)
    _ ≤ 1 := by
      simp only [div_eq_mul_inv, ← Finset.sum_mul]
      rw [← div_eq_mul_inv]
      exact (div_le_one hv).mpr hs

theorem averageColumns {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (a : ι → κ → ℝ) (q : κ → ℝ) (hq : ∀ j ∈ t, 0 ≤ q j)
    (ha : ∀ j ∈ t, ∑ i ∈ s, a i j ≤ 1) :
    ∑ i ∈ s, ∑ j ∈ t, q j * a i j ≤ ∑ j ∈ t, q j := by
  rw [Finset.sum_comm]
  apply Finset.sum_le_sum
  intro j hj
  rw [← Finset.mul_sum]
  simpa using mul_le_mul_of_nonneg_left (ha j hj) (hq j hj)

theorem twoVotesAverage (a b r t : ℝ) (ht : 0 < t) (ha : a ≤ r) (hb : b ≤ r) :
    (a+b)/t ≤ 2*r/t := by
  exact div_le_div_of_nonneg_right (by linarith) ht.le

theorem ballLikelihood (p q d : ℝ) (hp : p ≤ q+6*d) (hq : q ≤ p/2) :
    p ≤ 12*d := by linarith

theorem ballWeight (w p r m l : ℝ) (hw : 0 ≤ w) (hp : 0 ≤ p)
    (h : w*l ≤ 2) (g : r ≤ 4*(p*l)) (hm : p ≤ m) : w*r ≤ 8*m := by
  have i := mul_le_mul_of_nonneg_left g hw
  have j := mul_le_mul_of_nonneg_left h hp
  linarith

theorem fourNames (a b c d v : ℝ) (ha : a ≤ v) (hb : b ≤ v)
    (hc : c ≤ v) (hd : d ≤ v) : a+b+c+d ≤ 4*v := by linarith

-- FF14–20. Only one conditional denominator is needed.
theorem commonExtension (x y z h : ℝ) (hh : 0 < h) (hz : 0 ≤ z)
    (g : h*x ≤ 2*y) : x*z ≤ (2/h)*(y*z) := by
  have e := mul_le_mul_of_nonneg_right g hz
  field_simp
  linarith

theorem conditionalBayes (x y p q a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : x ≤ p) (g : y ≤ q) : a*x+b*y ≤ a*p+b*q :=
  add_le_add (mul_le_mul_of_nonneg_left h ha) (mul_le_mul_of_nonneg_left g hb)

theorem lateThreshold (x y c r : ℝ) (h : x ≤ r) (g : y ≤ c*r) :
    x+y ≤ (1+c)*r := by linarith

theorem overlapHalf (u : ℝ) (hu : 0 ≤ u) :
    min 1 u / 2 ≤ u/(1+u) := by
  have hz : 0 < 1+u := by linarith
  rw [le_div_iff₀ hz]
  rcases le_total 1 u with h|h
  · rw [min_eq_left h]
    linarith
  · rw [min_eq_right h]
    nlinarith [mul_le_mul_of_nonneg_left h hu]

theorem overlapUpper (u : ℝ) (hu : 0 ≤ u) :
    u/(1+u) ≤ min 1 u := by
  have hz : 0 < 1+u := by linarith
  apply le_min <;> rw [div_le_iff₀ hz] <;> nlinarith

theorem forwardMix (b u : ℝ) (hb : 0 < b) (hu : 0 < u) :
    u * (b/(b+u)) = b * ((u/b)/(1+u/b)) := by
  field_simp

theorem segmentExcess (p m t e : ℝ) (h : m ≤ t+e) (g : t ≤ p) : m-p ≤ e := by
  linarith

theorem smallDenominator (p m e a : ℝ) (hp : 0 ≤ p) (ha : 0 ≤ a) (hs : a ≤ 1/4)
    (h : p ≤ a*(p+m)) (g : m-p ≤ e) : p ≤ 2*a*e := by
  nlinarith [mul_le_mul_of_nonneg_left g ha, mul_le_mul_of_nonneg_right hs hp]

theorem cutBound (x p m a b e : ℝ) (h : x ≤ p+b*m) (g : m ≤ e)
    (hb : 0 ≤ b) (f : p ≤ a) : x ≤ a+b*e := by
  linarith [mul_le_mul_of_nonneg_left g hb]

theorem coverMean (x y a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : x ≤ a ∨ y ≤ b) : min x y ≤ a+b := by
  rcases h with h|h
  · exact le_trans (min_le_left x y) (by linarith)
  · exact le_trans (min_le_right x y) (by linarith)

-- FF21–31. Stopped and completed risks, Gaussian constants.
theorem stopSplit (a b c d : ℝ) :
    (a+b)+(c+d)-(a+d)-b = c := by ring

theorem stopCompare (a b c d : ℝ) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (h : b ≤ d) (k : c ≤ a) :
    max (a+b) (c+d) ≤ a+d ∧ a+d ≤ a+b+(c+d) := by
  rw [max_le_iff]
  constructor
  · constructor <;> linarith
  · linarith

theorem bridgeBound (a b c d : ℝ) (hb : 0 ≤ b) (hd : 0 ≤ d) (h : c ≤ a) :
    c ≤ a+b ∧ c ≤ c+d := by constructor <;> linarith

theorem bridgeRelative (a b c d : ℝ) (hb : 0 < b) (h : c ≤ a+b)
    (g : d ≤ a) : c/b-1+d/b ≤ 2*a/b := by
  field_simp
  linarith

theorem tailExponent (t a : ℝ) (ht : t ≠ 0) :
    (t+a)^2/(4*t)-a = (t-a)^2/(4*t) := by
  field_simp
  ring

theorem tangentError (t u a : ℝ) (ht : t ≠ 0) (hu : u ≠ 0) :
    (t-a)^2/(4*t) - (u-a)^2/(4*u) - (t-u)*(1-a^2/u^2)/4 =
      a^2*(t-u)^2/(4*t*u^2) := by
  field_simp
  ring

theorem criticalRate (r : ℝ) (hr : r^2 = 2) :
    (3/2+r-1/2)^2 = 2*(3/2+r) := by nlinarith

theorem criticalSlope (r : ℝ) (hr : r^2 = 2) :
    (3*r-4)*(4*(3/2+r)^2) = (3/2+r)^2-1/4 := by
  linear_combination (12*r+19)*hr

theorem logCorrection (r : ℝ) (hr : r^2 = 2) :
    2*(3*r-4)*(1+3*r/4)=1 := by nlinarith

theorem slopePositive (r : ℝ) (hr : r^2 = 2) (h : 0 < r) :
    0 < 3*r-4 := by nlinarith

theorem terminalCap (x y z r : ℝ) (h : x ≤ y) (g : y ≤ x+z)
    (k : z ≤ r) : 0 ≤ y-x ∧ y-x ≤ r := by constructor <;> linarith

theorem mixtureRange (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    0 ≤ x/(x+y) ∧ x/(x+y) ≤ 1 := by
  constructor
  · positivity
  · exact (div_le_one (by positivity)).mpr (by linarith)

theorem approximation (x y r b : ℝ) (hb : 0 ≤ b)
    (h : |x| ≤ 2*r) (g : |y| ≤ 2*r) : |x+b*y| ≤ 2*(1+b)*r := by
  rw [abs_le] at h g ⊢
  constructor <;> nlinarith [mul_le_mul_of_nonneg_left g.1 hb,
    mul_le_mul_of_nonneg_left g.2 hb]

theorem counterexample (n : ℝ) (hn : 2 ≤ n) :
    min (1/n) (n*(1-1/n^2)) + min (1-1/n) (n*(1/n^2)) = 2/n := by
  have h : 0 < n := by linarith
  rw [min_eq_left (by field_simp; nlinarith : 1/n ≤ n*(1-1/n^2)),
      min_eq_right (by field_simp; linarith : n*(1/n^2) ≤ 1-1/n)]
  field_simp
  ring

theorem ordinaryLoss (n : ℝ) (hn : 2 ≤ n) :
    min (1/n) (n*(1-1/n)) + min (1-1/n) (n*(1/n)) = 1 := by
  have h : 0 < n := by linarith
  rw [min_eq_left (by field_simp; nlinarith : 1/n ≤ n*(1-1/n)),
      min_eq_left (by field_simp; linarith : 1-1/n ≤ n*(1/n))]
  ring

-- FF33–37. Balancing the two observable risk curves.
theorem clippedMonotone (a b y : ℝ) (h : a ≤ b) : min a y ≤ min b y := by
  exact min_le_min h le_rfl

theorem changeScale (p x q : ℝ) (hq : 0 < q) :
    q * min p (x/q) = min (q*p) x := by
  rcases le_total p (x/q) with h|h
  · rw [min_eq_left h, min_eq_left]
    simpa [mul_comm] using (le_div_iff₀ hq).mp h
  · rw [min_eq_right h, min_eq_right, mul_div_cancel₀ _ hq.ne']
    simpa [mul_comm] using (div_le_iff₀ hq).mp h

theorem riskCrossing (a b v : ℝ)
    (h : a ≤ v ∧ v ≤ b ∨ b ≤ v ∧ v ≤ a) :
    min a b ≤ v ∧ v ≤ max a b := by
  rcases h with h|h
  · exact ⟨le_trans (min_le_left _ _) h.1, le_trans h.2 (le_max_right _ _)⟩
  · exact ⟨le_trans (min_le_right _ _) h.1, le_trans h.2 (le_max_left _ _)⟩

theorem balancedError (a b x q v : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hq : 0 ≤ q) (hx : 0 ≤ x)
    (h : q*a + x*b ≤ v) : q*a ≤ v ∧ x*b ≤ v := by
  constructor <;> nlinarith

theorem productOverlap (a b q r v x : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hq : 0 ≤ q) (hr : 0 ≤ r)
    (h : q*a ≤ v) (g : r*b ≤ v) (hm : q*r = x) : x*(a*b) ≤ v^2 := by
  rw [← hm]
  have hv : 0 ≤ v := le_trans (mul_nonneg hq ha) h
  have e := mul_le_mul h g (mul_nonneg hr hb) hv
  linear_combination e

theorem inverseBalance (k q u v : ℝ) (hk : 0 < k) (hu : 0 < u)
    (h : q*u ≤ v) : q/k ≤ v/(k*u) := by
  field_simp
  linarith

theorem uniformStop (a b c d e : ℝ) (h : a ≤ c) (g : b ≤ d)
    (i : c ≤ a+e) (j : d ≤ b+e) : max a b ≤ max c d ∧ max c d ≤ max a b+e := by
  constructor
  · exact max_le_max h g
  · exact max_le (le_trans i (add_le_add_left (le_max_left _ _) _))
      (le_trans j (add_le_add_left (le_max_right _ _) _))

#print axioms sumRisk
#print axioms weightedGate
#print axioms oneScale
#print axioms allScales
#print axioms activeSide
#print axioms firstPrice
#print axioms productPrice
#print axioms secondPrice
#print axioms productAffinity
#print axioms chernoffBlock
#print axioms threeWindows
#print axioms conditionalReject
#print axioms windowSlack
#print axioms voteDistance
#print axioms largerBall
#print axioms ballContain
#print axioms markCandidate
#print axioms ballColumn
#print axioms averageColumns
#print axioms twoVotesAverage
#print axioms ballLikelihood
#print axioms ballWeight
#print axioms fourNames
#print axioms commonExtension
#print axioms conditionalBayes
#print axioms lateThreshold
#print axioms overlapHalf
#print axioms overlapUpper
#print axioms forwardMix
#print axioms segmentExcess
#print axioms smallDenominator
#print axioms cutBound
#print axioms coverMean
#print axioms stopSplit
#print axioms stopCompare
#print axioms bridgeBound
#print axioms bridgeRelative
#print axioms tailExponent
#print axioms tangentError
#print axioms criticalRate
#print axioms criticalSlope
#print axioms logCorrection
#print axioms slopePositive
#print axioms terminalCap
#print axioms mixtureRange
#print axioms approximation
#print axioms counterexample
#print axioms ordinaryLoss
#print axioms clippedMonotone
#print axioms changeScale
#print axioms riskCrossing
#print axioms balancedError
#print axioms productOverlap
#print axioms inverseBalance
#print axioms uniformStop

end Facet187
