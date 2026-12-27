import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-! Finite orbit inequalities and the accounting for refinement and selection.
No limiting process or Wilson field is formalized here. -/
noncomputable section
namespace Cascade241
open Finset
variable {ι κ : Type*}

section Orbit
theorem twoSigns (a b c d : ℝ) :
    2 * (a*c + b*d) - (a+b)*(c+d) = (a-b)*(c-d) := by ring

theorem signedPair (a b : ℝ) :
    max (a*b) 0 ≤ max a 0 * max b 0 + max (-a) 0 * max (-b) 0 := by
  rcases le_total a 0 with ha | ha <;> rcases le_total b 0 with hb | hb
  · rw [max_eq_right ha, max_eq_right hb, max_eq_left (neg_nonneg.mpr ha),
        max_eq_left (neg_nonneg.mpr hb), max_eq_left (mul_nonneg_of_nonpos_of_nonpos ha hb)]
    simp
  · rw [max_eq_right ha, max_eq_right (neg_nonpos.mpr hb),
        max_eq_right (mul_nonpos_of_nonpos_of_nonneg ha hb)]
    simp
  · rw [max_eq_right hb, max_eq_right (neg_nonpos.mpr ha),
        max_eq_right (mul_nonpos_of_nonneg_of_nonpos ha hb)]
    simp
  · rw [max_eq_left ha, max_eq_left hb, max_eq_right (neg_nonpos.mpr ha),
        max_eq_right (neg_nonpos.mpr hb), max_eq_left (mul_nonneg ha hb)]
    simp

theorem parityFactor {n a b : ℝ} (hn : 0 < n) :
    (a+b)/(2*n) = ((a/n)+(b/n))/2 := by field_simp

theorem parityUnbounded {p a : ℝ} (ha : 0 < a) (hp : 2*a < p) :
    1 < (p-a)/a := by
  apply (lt_div_iff₀ ha).mpr
  linarith

theorem productOfSums (I : Finset ι) (a b : ι → ℝ)
    (ha : ∀ i ∈ I, 0 ≤ a i) (hb : ∀ i ∈ I, 0 ≤ b i) :
    (∑ i ∈ I, a i*b i) ≤ (∑ i ∈ I, a i)*(∑ i ∈ I, b i) := by
  rw [Finset.sum_mul]
  exact Finset.sum_le_sum (fun i hi =>
    mul_le_mul_of_nonneg_left (Finset.single_le_sum hb hi) (ha i hi))

theorem excludeOne (I : Finset ι) (a b : ι → ℝ)
    (ha : ∀ i ∈ I, 0 ≤ a i) (hb : ∀ i ∈ I, 0 ≤ b i) {i : ι} (hi : i ∈ I) :
    (∑ j ∈ I, a j*b j) ≤ a i*b i +
        ((∑ j ∈ I, a j)-a i)*((∑ j ∈ I, b j)-b i) := by
  classical
  have h := productOfSums (I.erase i) a b
    (fun j hj => ha j (mem_of_mem_erase hj)) (fun j hj => hb j (mem_of_mem_erase hj))
  rw [Finset.sum_erase_eq_sub hi, Finset.sum_erase_eq_sub hi, Finset.sum_erase_eq_sub hi] at h
  linarith

/-- This comparison is uniform in the size of the finite permutation group. -/
theorem majority (I : Finset ι) (a b : ι → ℝ)
    (ha : ∀ i ∈ I, 0 ≤ a i) (hb : ∀ i ∈ I, 0 ≤ b i) :
    max (2*(∑ i ∈ I, a i*b i) - (∑ i ∈ I, a i)*(∑ i ∈ I, b i)) 0 ≤
      ∑ i ∈ I, max (2*a i - ∑ j ∈ I, a j) 0 * max (2*b i - ∑ j ∈ I, b j) 0 := by
  have nonneg : ∀ i ∈ I, 0 ≤ max (2*a i - ∑ j ∈ I, a j) 0 *
      max (2*b i - ∑ j ∈ I, b j) 0 :=
    fun _ _ => mul_nonneg (le_max_right _ _) (le_max_right _ _)
  apply max_le _ (Finset.sum_nonneg nonneg)
  by_cases h : ∀ i ∈ I, 2*a i ≤ ∑ j ∈ I, a j
  · have t := Finset.sum_le_sum (s := I) (fun i hi =>
      mul_le_mul_of_nonneg_right (h i hi) (hb i hi))
    simp_rw [mul_assoc] at t
    rw [← Finset.mul_sum, ← Finset.mul_sum] at t
    exact (sub_nonpos.mpr t).trans (Finset.sum_nonneg nonneg)
  · push Not at h
    obtain ⟨i, hi, hlarge⟩ := h
    apply le_trans _ (Finset.single_le_sum nonneg hi)
    rw [max_eq_left (sub_nonneg.mpr hlarge.le)]
    apply le_trans _ (mul_le_mul_of_nonneg_left (le_max_left _ _) (sub_nonneg.mpr hlarge.le))
    linarith [excludeOne I a b ha hb hi]

/-- Integrate the orbit comparison against arbitrary nonnegative middle masses. -/
theorem finiteOrbit (J : Finset κ) (I : Finset ι)
    (a b : κ → ι → ℝ) (p : κ → ℝ)
    (ha : ∀ z ∈ J, ∀ i ∈ I, 0 ≤ a z i)
    (hb : ∀ z ∈ J, ∀ i ∈ I, 0 ≤ b z i) (hp : ∀ z ∈ J, 0 ≤ p z) :
    max (∑ z ∈ J, p z * (2*(∑ i ∈ I, a z i*b z i) -
      (∑ i ∈ I, a z i)*(∑ i ∈ I, b z i))) 0 ≤
    ∑ z ∈ J, p z * ∑ i ∈ I,
      max (2*a z i-∑ j ∈ I, a z j) 0 * max (2*b z i-∑ j ∈ I, b z j) 0 := by
  apply max_le
  · exact Finset.sum_le_sum (fun z hz => mul_le_mul_of_nonneg_left
      ((le_max_left _ _).trans (majority I (a z) (b z) (ha z hz) (hb z hz))) (hp z hz))
  · exact Finset.sum_nonneg (fun z hz => mul_nonneg (hp z hz)
      ((le_max_right _ _).trans (majority I (a z) (b z) (ha z hz) (hb z hz))))

theorem normalizeBridge {a b w : ℝ} (hw : 0 < w) (h : a ≤ b) :
    a / w ≤ b / w := div_le_div_of_nonneg_right h hw.le

theorem wrongRatio {p q : ℝ} (hp : 0 < p) :
    max (2*p-(p+q)) 0 / p = max (1-q/p) 0 := by
  rcases le_total p q with h | h
  · have u : 1 ≤ q/p := (one_le_div hp).mpr h
    rw [max_eq_right (by linarith : 2*p-(p+q) ≤ 0),
        max_eq_right (by linarith : 1-q/p ≤ 0), zero_div]
  · have u : q/p ≤ 1 := (div_le_one hp).mpr h
    rw [max_eq_left (by linarith : 0 ≤ 2*p-(p+q)),
        max_eq_left (by linarith : 0 ≤ 1-q/p)]
    field_simp
    ring
end Orbit

section Partition

theorem defectClip (r : ℝ) : 1 - max (1-r) 0 = min r 1 := by
  rcases le_total r 1 with h | h
  · rw [max_eq_left (sub_nonneg.mpr h), min_eq_left h]
    ring
  · rw [max_eq_right (sub_nonpos.mpr h), min_eq_right h]
    ring

theorem defectCap {r : ℝ} (h : 0 ≤ r) : 0 ≤ max (1-r) 0 ∧ max (1-r) 0 ≤ 1 :=
  ⟨le_max_right _ _, max_le (by linarith) zero_le_one⟩

theorem refineBudget (I : Finset ι) (p v : ι → ℝ) {u tail : ℝ}
    (hn : 0 ≤ tail) (hs : ∑ i ∈ I, p i = 1) (h : u ≤ ∑ i ∈ I, p i * v i) :
    (∑ i ∈ I, p i * (1-tail*v i)) ≤ 1-tail*u := by
  have t := mul_le_mul_of_nonneg_left h hn
  simp_rw [mul_sub, mul_one, mul_left_comm (p _) tail]
  rw [Finset.sum_sub_distrib, hs, ← Finset.mul_sum]
  linarith

theorem badLeaf {u s a : ℝ} (hu : 0 ≤ u) (hs : s ≤ 1)
    (h : u ≤ 1-a) : a ≤ 1-s*u := by
  linarith [mul_le_mul_of_nonneg_right hs hu]

theorem firstCrossing (n : ℕ) (remaining hit : ℕ → ℝ) {q : ℝ}
    (hh : ∀ k < n, remaining (k+1) + q * hit k ≤ remaining k) :
    remaining n + q * (∑ k ∈ Finset.range n, hit k) ≤ remaining 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    have hprev := ih (fun k hk => hh k (Nat.lt_succ_of_lt hk))
    rw [Finset.sum_range_succ, mul_add]
    linarith [hh n (Nat.lt_succ_self n)]

theorem firstMass (n : ℕ) (remaining hit : ℕ → ℝ) {q : ℝ}
    (hq : 0 < q) (hn : 0 ≤ remaining n)
    (hh : ∀ k < n, remaining (k+1) + q * hit k ≤ remaining k) :
    (∑ k ∈ Finset.range n, hit k) ≤ remaining 0 / q := by
  apply (le_div_iff₀ hq).mpr
  linarith [firstCrossing n remaining hit hh]

theorem productCap (I : Finset ι) (r : ι → ℝ) :
    ∏ i ∈ I, max (1-r i) 0 ≤ Real.exp (-∑ i ∈ I, r i) := by
  rw [← Finset.sum_neg_distrib, Real.exp_sum]
  refine Finset.prod_le_prod (fun i _ => le_max_right _ _) (fun i _ => ?_)
  exact max_le (by linarith [Real.add_one_le_exp (-r i)]) (Real.exp_pos _).le

theorem simultaneousSum (I : Finset ι) (r : ι → ℝ) {q : ℝ}
    (hq : q < 1) (h : 1-q ≤ ∏ i ∈ I, max (1-r i) 0) :
    ∑ i ∈ I, r i ≤ -Real.log (1-q) := by
  have t := Real.log_le_log (sub_pos.mpr hq) (h.trans (productCap I r))
  rw [Real.log_exp] at t
  linarith

theorem countSmall {m q v : ℝ} (hq : 0 < q) (h : m*q ≤ v) :
    m ≤ v/q := (le_div_iff₀ hq).mpr h

theorem expTangent {r q : ℝ} (hr : 0 < r) (hq : 0 < q) :
    q * (Real.log r - Real.log q + 1) ≤ r := by
  have t := Real.log_le_sub_one_of_pos (div_pos hr hq)
  rw [Real.log_div hr.ne' hq.ne'] at t
  apply le_of_le_of_eq (mul_le_mul_of_nonneg_left (by linarith :
    Real.log r - Real.log q + 1 ≤ r / q) hq.le)
  field_simp

theorem weightedEntropy (I : Finset ι) (p r : ι → ℝ) {s : ℝ}
    (hs : 0 < s) (hp : ∀ i ∈ I, 0 < p i) (hr : ∀ i ∈ I, 0 < r i)
    (mass : ∑ i ∈ I, p i = 1) (bound : ∑ i ∈ I, r i ≤ s) :
    ∑ i ∈ I, p i * (-Real.log (r i) + Real.log (p i)) ≥ -Real.log s := by
  have t := Finset.sum_le_sum (s := I) (fun i hi => expTangent (hr i hi) (mul_pos (hp i hi) hs))
  have part : ∀ i ∈ I, p i * s * (Real.log (r i) - Real.log (p i * s) + 1) =
      -s * (p i * (-Real.log (r i) + Real.log (p i))) + (1-Real.log s)*s*(p i) := by
    intro i hi
    rw [Real.log_mul (hp i hi).ne' hs.ne']
    ring
  rw [Finset.sum_congr rfl part, Finset.sum_add_distrib, ← Finset.mul_sum,
      ← Finset.mul_sum, mass] at t
  apply le_of_mul_le_mul_left _ hs
  linarith

/-- Variational form for choosing among overlapping candidates after observation. -/
theorem entropySelection (I : Finset ι) (p w child root : ι → ℝ) {s : ℝ}
    (hs : 0 < s) (hp : ∀ i ∈ I, 0 < p i) (hw : ∀ i ∈ I, 0 < w i)
    (hc : ∀ i ∈ I, 0 < child i) (hr : ∀ i ∈ I, 0 < root i)
    (mass : ∑ i ∈ I, p i = 1)
    (bound : ∑ i ∈ I, w i*(child i / root i) ≤ s) :
    (∑ i ∈ I, p i * (-Real.log (child i))) ≥
      (∑ i ∈ I, p i * (-Real.log (root i))) -
      (∑ i ∈ I, p i * Real.log (p i / w i)) - Real.log s := by
  have t := weightedEntropy I p (fun i => w i*(child i / root i)) hs hp
      (fun i hi => mul_pos (hw i hi) (div_pos (hc i hi) (hr i hi))) mass bound
  have part : ∀ i ∈ I, p i*(-Real.log (w i * (child i / root i))+Real.log (p i)) =
        p i*(-Real.log (child i)) - p i*(-Real.log (root i)) +
        p i*Real.log (p i / w i) := by
    intro i hi
    rw [Real.log_mul (hw i hi).ne' (div_pos (hc i hi) (hr i hi)).ne',
        Real.log_div (hc i hi).ne' (hr i hi).ne', Real.log_div (hp i hi).ne' (hw i hi).ne']
    ring
  rw [Finset.sum_congr rfl part, Finset.sum_add_distrib, Finset.sum_sub_distrib] at t
  linarith

theorem fractionalBudget {s : ℝ} (hs : s < 1) :
    1 + s / (1-s) = 1 / (1-s) := by
  have h : 0 < 1-s := by linarith
  field_simp
  ring

theorem partitionResidual {z t : ℝ} (hz : 0 ≤ z) (hu : z ≤ 1)
    (h : (1-z)*(1+t) ≤ 1) : min 1 t ≤ 2*z := by
  rcases le_total t 1 with h' | h'
  · rw [min_eq_right h']
    nlinarith [mul_le_mul_of_nonneg_left h' hz]
  · rw [min_eq_left h']
    nlinarith [mul_le_mul_of_nonneg_left h' (sub_nonneg.mpr hu)]

theorem selectedRoot {r k v u bad L : ℝ} (hu : 0 < u)
    (hv : 0 ≤ v) (h : L*(u-bad) ≤ u*v) (hq : v-k ≤ r) :
    L * max (1-bad/u) 0 - k ≤ r := by
  rcases le_total (1-bad/u) 0 with h' | h'
  · rw [max_eq_right h', mul_zero]
    linarith
  · rw [max_eq_left h']
    have e : L * (1-bad/u) = L*(u-bad)/u := by field_simp
    rw [e]
    have a := (div_le_iff₀ hu).mpr (show L*(u-bad) ≤ v*u by linarith)
    linarith
end Partition

section Selection
/-- The swapped images must have controlled total multiplicity. -/
theorem imageCost (J : Finset κ) (I : Finset ι) (a : κ → ι → ℝ)
    (p : κ → ℝ) {m : ℝ} (h : ∀ j ∈ J, ∑ i ∈ I, a j i ≤ m)
    (hp : ∀ j ∈ J, 0 ≤ p j) (hs : ∑ j ∈ J, p j = 1) :
    ∑ i ∈ I, ∑ j ∈ J, p j * a j i ≤ m := by
  rw [Finset.sum_comm]
  simp_rw [← Finset.mul_sum]
  calc
    _ ≤ ∑ j ∈ J, p j * m := Finset.sum_le_sum
      (fun j hj => mul_le_mul_of_nonneg_left (h j hj) (hp j hj))
    _ = m := by rw [← Finset.sum_mul, hs, one_mul]

theorem selectedLikelihood (I : Finset ι) (prob shift : ι → ℝ) {q r m : ℝ}
    (hq : 0 < q) (hr : 0 ≤ r) (h : ∀ i ∈ I, q * prob i ≤ r * shift i)
    (hs : ∑ i ∈ I, shift i ≤ m) :
    ∑ i ∈ I, prob i ≤ (r*m)/q := by
  have t := Finset.sum_le_sum h
  rw [← Finset.mul_sum, ← Finset.mul_sum] at t
  apply (le_div_iff₀ hq).mpr
  rw [mul_comm]
  exact t.trans (mul_le_mul_of_nonneg_left hs hr)

theorem cycleRisk {p r b : ℝ} (hb : 0 < b) (h : p/b ≤ r) : p ≤ b*r := by
  linarith [(div_le_iff₀ hb).mp h]

theorem coveredMass (I : Finset ι) (p err : ι → ℝ) {r : ℝ}
    (hp : ∀ i ∈ I, 0 ≤ p i) (hs : ∑ i ∈ I, p i = 1)
    (h : ∀ i ∈ I, err i ≤ r) :
    ∑ i ∈ I, p i * err i ≤ r := by
  calc
    _ ≤ ∑ i ∈ I, p i * r := Finset.sum_le_sum
      (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi))
    _ = r := by rw [← Finset.sum_mul, hs, one_mul]

theorem postSelect {a b s t : ℝ} (h : b ≤ a)
    (ht : 0 ≤ t) (hw : a*t ≤ s) : b*t ≤ s := by
  exact (mul_le_mul_of_nonneg_right h ht).trans hw

theorem energyWeight (I : Finset ι) (w cost len : ι → ℝ) {e : ℝ}
    (hpos : ∀ i ∈ I, 0 < len i) (hw : ∀ i ∈ I, 0 ≤ w i)
    (hs : ∑ i ∈ I, w i = 1) (h : ∀ i ∈ I, cost i ≤ e * len i) :
    ∑ i ∈ I, w i * (cost i / len i) ≤ e :=
  coveredMass I w (fun i => cost i / len i) hw hs
    (fun i hi => (div_le_iff₀ (hpos i hi)).mpr (h i hi))

theorem jointSuccess {p q a b c : ℝ} (h : p ≤ a + b) (g : q ≤ c) :
    p+q ≤ a+b+c := by linarith

theorem twoReplicaRoot {h a D : ℝ} (hd : 2*h ≤ D) :
    Real.exp (2*h-a-D) ≤ Real.exp (-a) := by
  apply Real.exp_le_exp.mpr
  linarith

theorem cycleBound {r q d : ℝ} (h : 0 ≤ d) (hd : d ≤ q) (hr : 0 ≤ r) :
    r*d ≤ r*q ∧ 0 ≤ r*d :=
  ⟨mul_le_mul_of_nonneg_left hd hr, mul_nonneg hr h⟩

theorem geometricTail {x r : ℝ} (hx : x < 1)
    (h : r ≤ x^2 + x*r) : r ≤ x^2 / (1-x) := by
  apply (le_div_iff₀ (by linarith : 0 < 1-x)).mpr
  linarith

theorem twoCycles {K z : ℝ} (hk : 0 < K) (hz : 0 < z) :
    (K^2 / z)⁻¹ = z / K^2 := by field_simp

theorem overlapGap {k e : ℝ} (he : 3*e < k) (hk : 0 < k) :
    e / k < 1/3 := by
  apply (div_lt_iff₀ hk).mpr
  linarith

theorem layerProb {L B : ℝ} (hB : 0 < B) (h : 32*L ≤ B^2) :
    4*L/B^2 ≤ 1/8 := by
  apply (div_le_iff₀ (by positivity : 0 < B^2)).mpr
  linarith

theorem layerCross {x y L : ℝ} (h : x^2+y^2 ≤ 2*L) :
    |x*y| ≤ L := by
  rw [abs_le]
  constructor <;> nlinarith [sq_nonneg (x-y), sq_nonneg (x+y)]

theorem layerLoss {x L d : ℝ} (hL : 0 < L) (hd : L/2 ≤ d) (hx : x ≤ L) :
    x / d ≤ 2 := by
  apply (div_le_iff₀ (by linarith : 0 < d)).mpr
  linarith

theorem layerUnion {a b p : ℝ} (ha : a ≤ 1/2) (hb : b ≤ 1/8)
    (h : 1 ≤ p+a+b) : 3/8 ≤ p := by linarith

theorem twoDimensionalConstant {x : ℝ} (hx : 0 < x) :
    (1/12+1/12)/(4*x) = 1/(24*x) := by
  field_simp
  ring
end Selection
#print axioms twoSigns
#print axioms signedPair
#print axioms parityFactor
#print axioms parityUnbounded
#print axioms productOfSums
#print axioms excludeOne
#print axioms majority
#print axioms finiteOrbit
#print axioms normalizeBridge
#print axioms wrongRatio
#print axioms defectClip
#print axioms defectCap
#print axioms refineBudget
#print axioms badLeaf
#print axioms firstCrossing
#print axioms firstMass
#print axioms productCap
#print axioms simultaneousSum
#print axioms countSmall
#print axioms expTangent
#print axioms weightedEntropy
#print axioms entropySelection
#print axioms fractionalBudget
#print axioms partitionResidual
#print axioms selectedRoot
#print axioms imageCost
#print axioms selectedLikelihood
#print axioms cycleRisk
#print axioms coveredMass
#print axioms postSelect
#print axioms energyWeight
#print axioms jointSuccess
#print axioms twoReplicaRoot
#print axioms cycleBound
#print axioms geometricTail
#print axioms twoCycles
#print axioms overlapGap
#print axioms layerProb
#print axioms layerCross
#print axioms layerLoss
#print axioms layerUnion
#print axioms twoDimensionalConstant
end Cascade241
