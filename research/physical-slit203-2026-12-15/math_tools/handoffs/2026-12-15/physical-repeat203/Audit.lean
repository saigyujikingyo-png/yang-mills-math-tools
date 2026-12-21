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

/- Scalar and finite-sum certificates for DR. No operator statement is axiomatized. -/
noncomputable section
namespace Repeat203
open Finset
variable {ι : Type*}

section Entropy

theorem holderWeights :
    (30:ℝ)/35 + 3/35 + 2/35 = 1 ∧
    (30:ℝ)/35*(3/5)+2/35 = 4/7 ∧ (35:ℝ)*(4/7)=20 := by norm_num

theorem holderPowers (h f g w : ℝ) :
    (30/35)*(6/5*h-1/5*f)+(3/35)*(2*f-g)+(2/35)*(3/2*g-1/2*w) =
      36/35*h-1/35*w := by ring

theorem threshold (a v : ℝ) : (4/7)*a - (20*a+35*v)/35 = -v := by ring

theorem entropyChain (h ht w : ℝ) : (h-ht)+(ht-w)=h-w := by ring

theorem lossEstimate (h ht d a : ℝ) (hd : 0 ≤ d)
    (hh : h-ht+d ≤ 20*a) : (h-ht)/4 ≤ 5*a := by linarith

theorem fisherMix (x y a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (x+y)^2/(a+b) ≤ x^2/a+y^2/b := by
  field_simp
  nlinarith [sq_nonneg (b*x-a*y)]

theorem heatBudget (n b L : ℝ) (hn : 0 < n) (hb : 0 < b) :
    (5*(4*b/n*L))/(b^2/(512*n^2))=10240*(n/b)*L := by
  field_simp
  ring

theorem floorBudget (n b ν L : ℝ) (hb : 0 < b)
    (hv : 0 < ν) (hL : 0 ≤ L) (h : n*ν ≤ 2*b) :
    10240*(n/b)*L ≤ 20480*L/ν := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right h hL]

theorem speedBudget (t w v C : ℝ) (ht : 0 < t) (hv : 0 < v) :
    w/t*(C*t/v) = C*w/v := by field_simp

theorem noncommutingDrop (d s z : ℝ) (hs : 0 ≤ s)
    (h : d^2 ≤ s*z) (hz : z ≤ 2*d) : d ≤ 2*s := by
  by_contra! h1
  have hp : 0 < d := by linarith
  nlinarith [mul_lt_mul_of_pos_right h1 hp, mul_le_mul_of_nonneg_left hz hs]

theorem truncateAffinity (a b t e c : ℝ) (hc : 0 < c)
    (h1 : a ≤ b+2*e) (h2 : b ≤ c*t) (ht : 0 ≤ t) :
    max 0 (a-2*e)/c ≤ t := by
  apply (div_le_iff₀ hc).mpr
  apply max_le
  · exact mul_nonneg ht hc.le
  · linarith

end Entropy

section DoubleRace

theorem winnerRank (w p x D e : ℝ) (he : 0 ≤ e)
    (h : x ≤ e*w) (hd : w ≤ D*p) :
    x ≤ e*D*p := by nlinarith [mul_le_mul_of_nonneg_left hd he]

theorem minProduct (p q x : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hk : x ≤ min p q) : x ≤ Real.sqrt p*Real.sqrt q := by
  rcases le_total (Real.sqrt p) (Real.sqrt q) with h|h
  · have ht := hk.trans (min_le_left _ _)
    nlinarith [Real.sq_sqrt hp, mul_le_mul_of_nonneg_left h (Real.sqrt_nonneg p)]
  · have ht := hk.trans (min_le_right _ _)
    nlinarith [Real.sq_sqrt hq, mul_le_mul_of_nonneg_right h (Real.sqrt_nonneg q)]

theorem pairSum (s : Finset ι) (p : ι → ℝ) :
    ∑ i ∈ s, ∑ j ∈ s, p i*p j = (∑ i ∈ s, p i)^2 := by
  simp_rw [← mul_sum, ← sum_mul, sq]

theorem pairCollision (p q : ℝ) (hp : 0 ≤ p) (h : p ≤ q) : p^2 ≤ q^2 := by
  nlinarith

theorem affinityPerturb (x y e : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hx1 : x ≤ 1) (hy1 : y ≤ 1) (he : 0 ≤ e) (h : x-y ≤ e) :
    x^2-y^2 ≤ 2*e := by
  nlinarith [mul_le_mul_of_nonneg_right h (add_nonneg hx hy),
    mul_le_mul_of_nonneg_left (show x+y ≤ 2 by linarith) he]

theorem purityWeight (s : Finset ι) (m b c : ι → ℝ) (z : ℝ)
    (h : ∀ i ∈ s, m i ≤ z*b i) (hn : ∀ i ∈ s, 0 ≤ c i) :
    ∑ i ∈ s, m i*c i ≤ z*∑ i ∈ s, b i*c i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right (h i hi) (hn i hi)

theorem hashMass (v z m : ℝ) : v+(m^2-v)*z-m^2*z=(1-z)*v := by ring

theorem hashDeviation (v : ι → ℝ) (s : Finset ι) (m : ℝ) :
    ∑ i ∈ s, (v i - m)^2 =
      ∑ i ∈ s, (v i)^2 - 2*m*(∑ i ∈ s, v i)+(s.card:ℝ)*m^2 := by
  simp only [sub_sq, sum_add_distrib, sum_sub_distrib, sum_const, nsmul_eq_mul, mul_sum]
  congr 2
  apply sum_congr rfl
  intro i _
  ring

theorem collisionBudget (D v X : ℝ) :
    X-2*D-3*v + (2*D+v-X) = -2*v := by ring

theorem oneRace (d a r : ℝ) (hd : 0 ≤ d) (h1 : d ≤ 1)
    (ha : a^2 ≤ 1-d^2) (hr : (1-d)/(1+d) ≤ r) :
    a^2/4 ≤ r := by
  refine le_trans ?_ hr
  apply (div_le_div_iff₀ (by norm_num : (0:ℝ)<4)
    (show 0 < 1+d by linarith)).mpr
  have hsq : (1+d)^2 ≤ 4 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right ha (show 0 ≤ 1+d by linarith),
    mul_le_mul_of_nonneg_left hsq (show 0 ≤ 1-d by linarith)]

theorem twoRaces (a r : ℝ) (h : a^2/4 ≤ r) : a^4/16 ≤ r^2 := by
  nlinarith [sq_nonneg (r-a^2/4), mul_nonneg (sq_nonneg a) (sub_nonneg.mpr h)]

theorem mismatch (r d : ℝ) (hr : 1-2*d ≤ r) : 1-r^2 ≤ 4*d := by
  nlinarith [sq_nonneg (1-r)]

theorem independentAllocation (a b c d : ℝ)
    (h : a ≤ b + c) (h1 : c ≤ 2*d) : a ≤ b+2*d := by linarith

theorem varianceExponent (a b t : ℝ) (h : a ≤ t/4) (h1 : b ≤ t/100) :
    b-(t-a) ≤ -(74/100)*t := by linarith

end DoubleRace

section Readout

theorem capBudget (q m X D v h : ℝ) (hm : X-2*D-3*v-h ≤ m)
    (hq : q ≤ 2*(D+2*v+h)) :
    X-6*D-12*v-5*h ≤ m-2*q-v := by linarith

theorem heavyCount (p : ι → ℝ) (s : Finset ι) (z Q : ℝ)
    (hz : 0 < z) (h : ∀ i ∈ s, z ≤ p i) (hs : ∑ i ∈ s, p i ≤ Q) :
    (s.card:ℝ) ≤ Q/z := by
  apply (le_div_iff₀ hz).mpr
  have ha := (sum_le_sum h).trans hs
  simpa [sum_const, nsmul_eq_mul] using ha

theorem lightUnion (p : ι → ℝ) (s : Finset ι) (z Q : ℝ)
    (hz : 0 ≤ z) (h : ∀ i ∈ s, p i ≤ z)
    (hs : (s.card:ℝ) ≤ Q) : ∑ i ∈ s, p i ≤ Q*z := by
  have ha : ∑ i ∈ s, p i ≤ (s.card:ℝ)*z := by
    simpa [sum_const, nsmul_eq_mul] using (sum_le_sum h)
  exact ha.trans (mul_le_mul_of_nonneg_right hs hz)

theorem heavyLoss (Q m e w : ℝ) (hQ : 0 < Q) (hm : 0 < m)
    (he : 0 < e) (hw : w*(Q*e/m) ≤ Q) : w/m ≤ 1/e := by
  field_simp at hw ⊢
  exact hw

theorem jointError (p t prob q u v : ℝ) (hp : p ≤ t-u)
    (ht : t ≤ prob+q*v+u) : p-q*v ≤ prob := by linarith

theorem falseExponent (v b Q m : ℝ) : b ≤ m-2*Q-v ↔ b+2*Q+v ≤ m := by
  constructor <;> intro h <;> linarith

theorem massDiscard (p d : ι → ℝ) (s : Finset ι) (H : ℝ)
    (hH : 0 < H) (hh : ∀ i ∈ s, H*p i ≤ d i) :
    ∑ i ∈ s, p i ≤ (∑ i ∈ s, d i)/H := by
  apply (le_div_iff₀ hH).mpr
  rw [mul_comm, mul_sum]
  exact sum_le_sum hh

theorem signedEstimate (p a r h τ : ℝ) (hh : 0 < h) (hτ : 0 < τ)
    (ha : 0 ≤ a)
    (he : p ≤ r/h+a+h*τ*(1+a)) (ho : 2*h*τ*(1+a)=p-a) :
    (p-a)^2/(4*τ*(1+a)) ≤ r := by
  have ht : (p-a)/2 ≤ r/h := by linarith
  have ht' := (le_div_iff₀ hh).mp ht
  have hpos : 0 < 4*τ*(1+a) := by positivity
  apply (div_le_iff₀ hpos).mpr
  have e : (p-a)^2 = ((p-a)/2*h)*(4*τ*(1+a)) := by
    linear_combination -(p-a)*ho
  exact e.le.trans (mul_le_mul_of_nonneg_right ht' hpos.le)

theorem optimizeRank (p a τ : ℝ) (ha : 0 ≤ a) (ht : 0 < τ) :
    2*((p-a)/(2*τ*(1+a)))*τ*(1+a) = p-a := by
  have h1 : 0 < 1+a := by linarith
  field_simp

theorem sparseScale (t z w : ℝ) (hz : 0 < z)
    (he : z^2=1+t*w) : w/(z/t) ≤ z := by
  field_simp
  nlinarith

end Readout

section Exterior

theorem twoSquares (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem threeSquares (x y z : ℝ) : (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (x-z), sq_nonneg (y-z)]

theorem projectionDrop (m f a : ℝ) (h : m ≤ f) (hh : a ≤ 1-2*f+f) :
    a ≤ 1-m := by linarith

theorem bridgeBound (u : ℝ) (hu : 0 ≤ u) (hu1 : u ≤ 1) :
    2*(1-u)^2+18*u^2 ≤ 18 := by nlinarith

theorem telescope (m : ℕ → ℝ) (n : ℕ) :
    ∑ j ∈ range n, (m j - m (j+1)) = m 0 - m n := by
  induction n with
  | zero => simp
  | succ n ih => rw [sum_range_succ, ih]; ring

theorem bridgeSum (m e : ℕ → ℝ) (n : ℕ)
    (he : ∀ j ∈ range n, e j ≤ 36*(m j-m (j+1)))
    (hm : m 0 ≤ 1) : 2*∑ j ∈ range n, e j ≤ 72*(1-m n) := by
  have ha := sum_le_sum he
  rw [← mul_sum, telescope] at ha
  linarith

theorem bridgeLag (c d a : ℝ) (hd : 0 < d) :
    3*(a+2*c*(72*a/d^2)+a)=(6+432*c/d^2)*a := by
  field_simp
  ring

theorem frequencyCut (m d a : ℝ) (hd : 0 < d) (hm : 0 < m)
    (hh : 288/(d^2*m^2)*a ≤ 72/d^2) : a ≤ (m/2)^2 := by
  field_simp at hh
  nlinarith

theorem lowOverlap (m r h : ℝ) (hm : m ≤ r+h) (hh : h ≤ m/2) :
    m/2 ≤ r := by linarith

theorem lowMass (m r e : ℝ) (hm : 0 ≤ m) (hr : m/2 ≤ r) (he : 0 ≤ e) :
    m^2/4*e ≤ r^2*e := by
  apply mul_le_mul_of_nonneg_right _ he
  nlinarith

end Exterior

section LocalModel

theorem nonzeroRatio (q : ℝ) (hq : 1 < q) :
    (q-1)/(q^2-1)=1/(q+1) := by
  have h1 : 0 < q^2-1 := by nlinarith
  field_simp
  ring

theorem averageTheta (a b q : ℝ) (hq : 0 < q)
    (ha : 0 ≤ a) (hb : 0 ≤ b) :
    a-1+(b-a)/(q+1) ≤ a-1+b/q := by
  apply add_le_add le_rfl
  field_simp
  nlinarith

theorem thetaLeading (a d m : ℝ) :
    2*(m*a+d) - (m*a/2+d) = 3*m*a/2+d := by ring

theorem rectanglePhase (x y r : ℝ) :
    (1-r)*x^2 + r*(x+y)^2 = x^2 + r*(2*x*y+y^2) := by ring

theorem pairedMass (v : ℝ) (hv : 0 < v) :
    1 ≤ (v+1/v)/2 := by
  field_simp
  nlinarith [sq_nonneg (v-1)]

theorem meanPhase (s : Finset ι) (x a w : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hx : ∀ i ∈ s, 1-a i ≤ x i)
    (h1 : ∑ i ∈ s, w i=1) :
    2*(1-∑ i ∈ s, w i*x i) ≤ 2*∑ i ∈ s, w i*a i := by
  have h : ∑ i ∈ s, w i*(1-a i) ≤ ∑ i ∈ s, w i*x i :=
    sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (hx i hi) (hw i hi))
  simp_rw [mul_sub, mul_one, sum_sub_distrib, h1] at h
  linarith

theorem stripEnergy (a m n N p : ℝ) (hn : 0 < n) (hN : 0 < N)
    (hp : 0 < p) (ha : 0 < a) :
    N^2/(2*p^2*n*N/a)*(m/(N/2))*(4*p^2) = 4*a*m/n := by
  field_simp

theorem detourBudget (a b c s g : ℝ) (hc : 0 ≤ c)
    (ha : a ≤ s*g) (hb : b ≤ s*g) :
    3*(a+2*c*b+a) ≤ 6*s*(1+c)*g := by
  nlinarith [mul_le_mul_of_nonneg_left hb hc]

theorem chargeScale (a n N p : ℝ) (hn : 0 < n) (hN : 0 < N)
    (hp : 0 < p) (ha : 0 < a) :
    (4*p^2*n*N)/(2*p^2*n*N/a) = 2*a := by field_simp; norm_num

theorem squaredCoefficients (a c y : ℝ) :
    2*(-2*c*a*y) = -(4*c*a)*y := by ring

theorem mixingWindow (p c : ℝ) (hp : 0 < p) (hc : 2 ≤ c) :
    2*p ≤ 4*c*(p/4) := by nlinarith

theorem reversedLength (T p d : ℝ) (ht : 0 < T) (hd : 0 < d)
    (hp : 0 < p) : p/(p/4*d/T)=4*T/d := by field_simp

end LocalModel


section WholePath

theorem maximalBudget (e a b c : ℝ) (ha : a ≤ 4*(2*e))
    (hb : b ≤ 4*(2*e)) (hc : 4*c ≤ 2*(a+4*b)) :
    c ≤ 20*e := by linarith

theorem discardSum (s : Finset ι) (p d : ι → ℝ) (B : ℝ)
    (hp : ∑ i ∈ s, p i ≤ 1) (hd : ∑ i ∈ s, d i ≤ 20)
    (hB : 0 < B) (he : ∀ i ∈ s, B*p i ≤ 2*p i+2*d i) :
    ∑ i ∈ s, p i ≤ 42/B := by
  apply (le_div_iff₀ hB).mpr
  have h := sum_le_sum he
  rw [← mul_sum, sum_add_distrib, ← mul_sum, ← mul_sum] at h
  linarith

theorem trimCost (x b : ℝ) (hx : 0 ≤ x) :
    x^2-(max (x-b) 0)^2 ≤ 2*b*x := by
  rcases le_total (x-b) 0 with h|h
  · rw [max_eq_right h]
    nlinarith [mul_nonneg hx (show 0 ≤ b-x by linarith)]
  · rw [max_eq_left h]
    nlinarith [sq_nonneg b]

theorem trimPeak (x b : ℝ) (hb : 0 < b) :
    max (x-b) 0 ≤ x^2/b := by
  apply max_le
  · apply (le_div_iff₀ hb).mpr
    nlinarith [sq_nonneg (x-b)]
  · exact div_nonneg (sq_nonneg x) hb.le

theorem trimMean (m A p : ℝ) (hp : 0 < p) (ha : 0 < A)
    (h : m ≤ A*p^2) : m/(A^2*p) ≤ p/A := by
  field_simp
  exact h

theorem lowerClock (a b : ℝ) (ha : 0 < a) (hb : a ≤ b)
    (hb1 : b ≤ 1) : a ≤ a/(a+1-b) := by
  apply (le_div_iff₀ (show 0 < a+1-b by linarith)).mpr
  nlinarith

theorem uniformBase (L U t : ℝ) (hl : L ≤ U) (ht : 0 ≤ t) :
    -(t*U) ≤ -(t*L) := by nlinarith

theorem pathClockCost (a z : ℝ) (ha : 3/4 ≤ a) (ha1 : a ≤ 1)
    (hz : 0 ≤ z) :
    1-(a-z)^2/(1+z)^2 ≤ (1-a^2)+4*z := by
  have h : 0 < (1+z)^2 := by positivity
  have h1 : 1-(a-z)^2/(1+z)^2 ≤ 1-a^2+4*z := by
    have h2 : a^2-4*z ≤ (a-z)^2/(1+z)^2 := by
      apply (le_div_iff₀ h).mpr
      have h3 : 0 ≤ (1-a^2)*(2*z+z^2) :=
        mul_nonneg (by nlinarith) (by positivity)
      nlinarith [h3, mul_nonneg hz (show 0 ≤ 1-a by linarith),
        mul_nonneg (sq_nonneg z) hz]
    linarith
  exact h1

theorem capSplit (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hz : 0 ≤ z) : z*min (x^2) (y^2) ≤ z*(x*y) := by
  apply mul_le_mul_of_nonneg_left _ hz
  rcases le_total x y with h|h
  · exact (min_le_left _ _).trans (by nlinarith)
  · exact (min_le_right _ _).trans (by nlinarith)

theorem totalSplit (s : Finset ι) (x p : ι → ℝ) (A : ℝ)
    (hn : ∀ i ∈ s, 0 ≤ x i)
    (h : ∀ i ∈ s, x i ≤ p i/A) (hp : ∑ i ∈ s, (p i)^2 = 1) :
    ∑ i ∈ s, (x i)^2 ≤ 1/A^2 := by
  calc
    _ ≤ ∑ i ∈ s, (p i/A)^2 := by
      apply sum_le_sum
      intro i hi
      exact pairCollision _ _ (hn i hi) (h i hi)
    _ = 1/A^2 := by simp_rw [div_pow, div_eq_mul_inv, ← sum_mul, hp]

theorem timeFraction (p q d a u : ℝ) (hu : 0 ≤ u)
    (ha : a ≤ p+d) (h : q ≤ a+u*a) :
    q ≤ (1+u)*(p+d) := by nlinarith

end WholePath


section ClipRows

theorem clipMass (q cap mass e : ℝ) (h : q ≤ mass+e)
    (hm : mass ≤ cap) (he : 0 ≤ e) : max 0 (q-cap) ≤ e := by
  apply max_le he
  linarith

theorem clipNormalize (q cap : ℝ) (hq : 0 < q) (hc : cap ≤ q) :
    min 1 (cap/q)*q = cap := by
  rw [min_eq_right (by exact (div_le_one hq).mpr hc)]
  exact div_mul_cancel₀ cap hq.ne'

theorem rowSum (v w r : ι → ℝ) (s : Finset ι)
    (h : ∀ i ∈ s, w i ≤ v i) (hr : ∀ i ∈ s, 0 ≤ r i)
    (τ : ℝ) (hb : ∑ i ∈ s, r i*v i ≤ τ) :
    ∑ i ∈ s, r i*w i ≤ τ :=
  (sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hr i hi))).trans hb

theorem linearRank (p a r τ : ℝ) (h : p ≤ r*τ+2*a)
    (hr : 0 ≤ r) (ht : 0 < τ) : max 0 (p-2*a)/τ ≤ r := by
  apply (div_le_iff₀ ht).mpr
  apply max_le (mul_nonneg hr ht.le)
  linarith

theorem hardRank (p a r m δ : ℝ) (hm : 0 < m)
    (h : p ≤ r/m+2*a+δ) : m*(p-2*a-δ) ≤ r := by
  have h1 : p-2*a-δ ≤ r/m := by linarith
  rw [mul_comm]
  exact (le_div_iff₀ hm).mp h1

theorem rareMargin (p a δ h : ℝ) (hp : h ≤ p)
    (ha : a ≤ h/8) (hd : δ ≤ h/4) : h/2 ≤ p-2*a-δ := by linarith

end ClipRows

#print axioms holderWeights
#print axioms holderPowers
#print axioms threshold
#print axioms entropyChain
#print axioms lossEstimate
#print axioms fisherMix
#print axioms heatBudget
#print axioms floorBudget
#print axioms speedBudget
#print axioms noncommutingDrop
#print axioms truncateAffinity
#print axioms winnerRank
#print axioms minProduct
#print axioms pairSum
#print axioms pairCollision
#print axioms affinityPerturb
#print axioms purityWeight
#print axioms hashMass
#print axioms hashDeviation
#print axioms collisionBudget
#print axioms oneRace
#print axioms twoRaces
#print axioms mismatch
#print axioms independentAllocation
#print axioms varianceExponent
#print axioms capBudget
#print axioms heavyCount
#print axioms lightUnion
#print axioms heavyLoss
#print axioms jointError
#print axioms falseExponent
#print axioms massDiscard
#print axioms signedEstimate
#print axioms optimizeRank
#print axioms sparseScale
#print axioms twoSquares
#print axioms threeSquares
#print axioms projectionDrop
#print axioms bridgeBound
#print axioms telescope
#print axioms bridgeSum
#print axioms bridgeLag
#print axioms frequencyCut
#print axioms lowOverlap
#print axioms lowMass
#print axioms nonzeroRatio
#print axioms averageTheta
#print axioms thetaLeading
#print axioms rectanglePhase
#print axioms pairedMass
#print axioms meanPhase
#print axioms stripEnergy
#print axioms detourBudget
#print axioms chargeScale
#print axioms squaredCoefficients
#print axioms mixingWindow
#print axioms reversedLength
#print axioms maximalBudget
#print axioms discardSum
#print axioms trimCost
#print axioms trimPeak
#print axioms trimMean
#print axioms lowerClock
#print axioms uniformBase
#print axioms pathClockCost
#print axioms capSplit
#print axioms totalSplit
#print axioms timeFraction
#print axioms clipMass
#print axioms clipNormalize
#print axioms rowSum
#print axioms linearRank
#print axioms hardRank
#print axioms rareMargin

end Repeat203
