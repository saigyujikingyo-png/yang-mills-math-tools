import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite steps only. The Wilson inputs, disintegration of the path measure,
   geometry on the torus and the limiting estimates are in README.md. -/
noncomputable section
namespace Gauze185
open Finset

theorem telescopeTensor (a b c d : ℝ) :
    a * b - c * d = (a - c) * b + c * (b - d) := by ring

theorem tiltedPower (a b t : ℝ) (ha : a ≤ b) (ht : 0 ≤ t) :
    t * a ≤ t * b := mul_le_mul_of_nonneg_left ha ht

theorem columnMean {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (r : ι → κ → ℝ) (ht : (t.card : ℝ) ≠ 0)
    (h : ∀ j ∈ t, ∑ i ∈ s, p i * r i j = 1) :
    ∑ i ∈ s, p i * ((∑ j ∈ t, r i j) / t.card) = 1 := by
  simp only [← mul_div_assoc, ← sum_div, mul_sum]
  rw [sum_comm, sum_congr (s₁ := t) (s₂ := t) rfl h]
  simpa using div_self ht

theorem columnDominates {ι : Type*} (s : Finset ι) (r : ι → ℝ)
    (i : ι) (hi : i ∈ s) (hs : (s.card : ℝ) ≤ 4)
    (hp : ∀ j ∈ s, 0 ≤ r j) : r i / 4 ≤ (∑ j ∈ s, r j) / s.card := by
  have hpos : 0 < (s.card : ℝ) := by
    exact_mod_cast card_pos.mpr ⟨i, hi⟩
  have h₁ := single_le_sum hp hi
  rw [div_le_div_iff₀ (by norm_num : (0:ℝ) < 4) hpos]
  nlinarith [mul_le_mul_of_nonneg_left hs (hp i hi)]

theorem rowTail {ι : Type*} (s : Finset ι) (p r : ι → ℝ)
    (A : ℝ) (ha : 0 < A) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hr : ∀ i ∈ s, A ≤ r i) (h : ∑ i ∈ s, p i * r i ≤ 1) :
    ∑ i ∈ s, p i ≤ 1 / A := by
  rw [le_div_iff₀ ha, sum_mul]
  exact le_trans (sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left
    (hr i hi) (hp i hi))) h

theorem closePair (r r' A : ℝ) (ha : 0 ≤ A)
    (h : A ^ 2 < r * r') (hr : 0 ≤ r) : A < r ∨ A < r' := by
  by_contra! hh
  have h₁ := mul_le_mul_of_nonneg_left hh.2 hr
  have h₂ := mul_le_mul_of_nonneg_right hh.1 ha
  nlinarith

theorem farPair (x r s d c : ℝ) (hx : 0 < x) (hd : 0 < d)
    (h : x ^ 2 * (r * s / d) ≤ c) : r * s ≤ c * (d / x ^ 2) := by
  have hx2 : 0 < x ^ 2 := by positivity
  rw [← mul_div_assoc, le_div_iff₀ hx2]
  rw [← mul_div_assoc, div_le_iff₀ hd] at h
  nlinarith

theorem conditionalMean {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, p i ≠ 0) :
    ∑ i ∈ s, p i * (q i / p i) = ∑ i ∈ s, q i := by
  exact sum_congr rfl fun i hi => mul_div_cancel₀ (q i) (hp i hi)

theorem horizontalWidth : (2 : ℝ) * (1 / 512) < 1 / 2 := by norm_num

theorem coreWidth : (17 : ℝ) / 32 < 2 * (9 / 32) := by norm_num

theorem margin (x : ℝ) (hx : |x| ≤ 1/1024) :
    1/64-1/1024 ≤ 1/64+x ∧ 1/64+1/2+x ≤ 17/32-(1/64-1/1024) := by
  rw [abs_le] at hx
  constructor <;> linarith

theorem diagonalCrossing (a b c j : ℝ) :
    (a+(c+b)/2+j/2)-(a+(c-b)/2+j/2) = b ∧
    (a+(c+b)/2+j/2)+(a+(c-b)/2+j/2) = 2*a+c+j := by
  constructor <;> ring

theorem flatCrossing (u v : ℝ) (h : 0 ≤ u*v) (h' : u+v = 0) :
    u = 0 ∧ v = 0 := by
  have hh : v = -u := by linarith
  subst v
  constructor <;> nlinarith

theorem rampEndpoints (h : ℝ) :
    2*(h-h) = 0 ∧ 2*(2*h-h) = 2*h ∧ 2*(-2*h+h) = -2*h := by
  constructor
  · ring
  · constructor <;> ring

theorem positiveRamp (u h : ℝ) (hp : 0 < h) (hu : h ≤ u) :
    0 < u+2*(u-h) := by linarith

theorem timeDifference (p i j k : ℕ) (hi : 0 < i)
    (hi' : i < p) (eq : i + p*j = p*k) : False := by
  rcases le_or_gt k j with h|h
  · have := Nat.mul_le_mul_left p h
    omega
  · have := Nat.mul_le_mul_left p (show j+1 ≤ k by omega)
    rw [Nat.mul_add, Nat.mul_one] at this
    omega

theorem openPath {G : Type*} [Group G] (l u w m r : G) :
    (l*u*m⁻¹)*(m*w*r⁻¹) = l*(u*w)*r⁻¹ := by simp [mul_assoc]

theorem endpointGauge {G : Type*} [Group G] (l r u : G)
    (hr : Commute r u) : l * u * r⁻¹ = u ↔ l = r := by
  rw [mul_inv_eq_iff_eq_mul, ← hr.eq]
  exact mul_right_cancel_iff

theorem fixedProduct {G : Type*} [Group G] (g p v : G) :
    (v*g*p⁻¹) * p * g⁻¹ = v := by simp [mul_assoc]

theorem finiteMixture {ι : Type*} (s : Finset ι) (w p q : ι → ℝ)
    (m : ℝ) (hw : ∀ i ∈ s, m ≤ w i)
    (hn : ∀ i ∈ s, 0 ≤ w i) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hq : ∀ i ∈ s, 0 ≤ q i) :
    m * (∑ i ∈ s, w i * p i * q i) ≤
        (∑ i ∈ s, w i * p i) * (∑ i ∈ s, w i * q i) := by
  rw [mul_sum, sum_mul]
  apply sum_le_sum
  intro i hi
  have h₁ := single_le_sum (s := s) (f := fun j => w j * q j)
    (fun j hj => mul_nonneg (hn j hj) (hq j hj)) hi
  calc
    m * (w i * p i * q i) ≤ w i * (w i * p i * q i) :=
      mul_le_mul_of_nonneg_right (hw i hi)
        (mul_nonneg (mul_nonneg (hn i hi) (hp i hi)) (hq i hi))
    _ = w i * p i * (w i * q i) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left h₁ (mul_nonneg (hn i hi) (hp i hi))

theorem highPair (a b c d γ : ℝ) (hg : γ ≤ 1)
    (ha : a^2+c^2 = 1) (hb : b^2+d^2 = 1) :
    a*b+(1-γ)*(c*d) ≤ 1-γ*(1-(a^2+b^2)/2) := by
  nlinarith [sq_nonneg (a-b), mul_nonneg (sub_nonneg.mpr hg) (sq_nonneg (c-d)),
    congrArg (fun x : ℝ => γ*x) ha, congrArg (fun x : ℝ => γ*x) hb]

theorem listError (q e γ : ℝ) (hγ : 0 < γ)
    (h : 1-e ≤ 1-γ*(1-q)) : 1-q ≤ e/γ := by
  rw [le_div_iff₀ hγ]
  linarith

theorem smallList {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (z D : ℝ) (hd : 0 < D) (hz : 0 ≤ z) (hn : (s.card : ℝ) ≤ D)
    (hp : ∀ i ∈ s, D * p i ≤ z) : ∑ i ∈ s, p i ≤ z := by
  apply le_of_mul_le_mul_left _ hd
  rw [mul_sum]
  calc
    _ ≤ ∑ _i ∈ s, z := sum_le_sum hp
    _ = (s.card : ℝ) * z := by simp
    _ ≤ _ := mul_le_mul_of_nonneg_right hn hz

theorem sampleCost (D p r : ℝ) (hr : r ≠ 0) :
    (r / p) / (D * r) = 1 / (p * D) := by
  by_cases hp : p = 0
  · simp [hp]
  by_cases hd : D = 0
  · simp [hd]
  field_simp

theorem listToPrior (p p' s e : ℝ) (hs : p ≤ s)
    (h : |p-p'| ≤ e) : 1-s ≤ 1-p'+e := by
  rw [abs_le] at h
  linarith

theorem cycleLower (v a z : ℝ) (ha : 0 ≤ a) (hv : 1-z ≤ v) :
    (1-z)*a ≤ v*a := mul_le_mul_of_nonneg_right hv ha

theorem columnSplit (a b : ℝ) (ha : 2/3 ≤ a) (hb : 2/3 ≤ b) :
    5/4 < a+b := by linarith

theorem lostColumn (a b : ℝ) (ha : 3/4 ≤ a) (hb : b < 2/3) :
    1/12 < a-b := by linarith

theorem twoRows {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (h : ∀ i ∈ s, p i ≤ 5/4) (ht : 4/3 ≤ ∑ i ∈ s, p i) :
    2 ≤ s.card := by
  have hh := sum_le_sum (s := s) h
  rw [sum_const, nsmul_eq_mul] at hh
  by_contra! hc
  have h' : (s.card : ℝ) ≤ 1 := by exact_mod_cast (show s.card ≤ 1 by omega)
  linarith

theorem chargeColumns {ι κ : Type*} (rows : Finset ι) (cols : Finset κ)
    (u : ι → κ → ℕ) (b : ι → ℕ)
    (hb : ∀ i ∈ rows, 2 * ∑ j ∈ cols, u i j ≤ b i)
    (hu : ∀ j ∈ cols, 2 ≤ ∑ i ∈ rows, u i j) :
    4 * cols.card ≤ ∑ i ∈ rows, b i := by
  have hh := sum_le_sum hu
  rw [sum_comm, sum_const, smul_eq_mul] at hh
  have hh' := sum_le_sum hb
  rw [← mul_sum] at hh'
  omega

theorem rowAlternatives (d b : ℕ) (hd : 1 ≤ d) (hb : b ≤ d) (he : 2 ∣ b) :
    2+b+(if (d = 1 ∧ b = 0) ∨ (d = 2 ∧ b = 2) then 0 else 2) ≤ 2*d := by
  split <;> omega

theorem countRows {ι : Type*} (rows : Finset ι) (d b : ι → ℕ)
    (hd : ∀ i ∈ rows, 1 ≤ d i) (hb : ∀ i ∈ rows, b i ≤ d i)
    (he : ∀ i ∈ rows, 2 ∣ b i) (c : ℕ) (hc : 4*c ≤ ∑ i ∈ rows, b i) :
    rows.card + 2*c + (∑ i ∈ rows,
      if (d i = 1 ∧ b i = 0) ∨ (d i = 2 ∧ b i = 2) then 0 else 1) ≤
      ∑ i ∈ rows, d i := by
  have t (i : ι) (hi : i ∈ rows) :
      2+b i+2*(if (d i = 1 ∧ b i = 0) ∨ (d i = 2 ∧ b i = 2) then 0 else 1)
      ≤ 2*d i := by
    have hh := rowAlternatives _ _ (hd i hi) (hb i hi) (he i hi)
    split <;> split at hh <;> omega
  have hh := sum_le_sum t
  simp only [sum_add_distrib, ← mul_sum, sum_const, smul_eq_mul] at hh
  omega

theorem rawFloor (n r c x m e bad : ℕ) (hr : x ≤ r+e)
    (hc : 8*m ≤ 2*c+e) (hn : r+2*c+bad ≤ n) :
    x+8*m+bad ≤ n+2*e := by omega

theorem recoveryCost (n r a b : ℕ) (h : r+a ≤ n) (h' : n ≤ r+b) :
    a ≤ b := by omega

theorem twoPointOrbit {ι : Type*} [DecidableEq ι] (s : Finset ι)
    (f : ι → ι) (x : ι) (hx : x ∈ s) (hf : f x ∈ s)
    (hne : f x ≠ x) (hs : s.card = 2) : s = {x, f x} := by
  symm
  apply eq_of_subset_of_card_le
  · intro y hy
    simp only [mem_insert, mem_singleton] at hy
    rcases hy with h|h
    · exact h.symm ▸ hx
    · exact h.symm ▸ hf
  · simp [hs, Ne.symm hne]

theorem chargedPair {ι κ : Type*} (f : ι → ι) (g : ι → κ)
    (x y : ι) (hy : y = x ∨ y = f x) (hne : g (f x) ≠ g x)
    (h : g y = g x) : y = x := by
  rcases hy with t|t
  · exact t
  · exact False.elim (hne (t ▸ h))

theorem equivariantOrigin {G H : Type*} [AddGroup G] [AddGroup H]
    (f q : G → H) (h : ∀ x g, f (g+x) = q g + f x) (h₀ : f 0 = 0) :
    f = q := by
  funext x
  simpa [h₀] using h 0 x

theorem naturalCount (a m : ℕ) :
    a+16*m = (a+8*m)+8*m ∧ a+m+7*m = a+8*m := by omega

theorem goodDiameter (u v z : ℝ) (hu : u ≤ 1/32) (hv : v ≤ 1/32)
    (h : z ≤ u+v) : z ≤ 1/16 := by linarith

theorem labelSeparation (a b c d e : ℝ)
    (ha : a ≤ 1/32) (hb : b ≤ 1/32) (hc : c ≤ 1/32) (hd : d ≤ 1/32)
    (h : 1 ≤ a+b+c+d+e) : 7/8 ≤ e := by linarith

theorem consumesCluster (a b c : ℝ) (ha : a < 1/8) (hb : b ≤ 1/16)
    (hc : c ≤ a+b) : c < 1/4 := by linarith

theorem uniqueCluster (a b c : ℝ) (ha : a < 1/4) (hb : b < 1/4)
    (hc : c ≤ a+b) (h : 7/8 ≤ c) : False := by linarith

theorem chargeOutliers {ι : Type*} (s : Finset ι) (bad stolen : ι → ℝ)
    (b : ℝ) (hb : ∑ i ∈ s, bad i ≤ b)
    (hh : ∀ i ∈ s, stolen i ≤ 2*bad i) :
    b + (∑ i ∈ s, stolen i) ≤ 3*b := by
  have h := sum_le_sum hh
  rw [← mul_sum] at h
  linarith

theorem latentTransfer (A B C : ℝ) (ha : 0 ≤ A) (hb : 0 ≤ B) :
    C*(A+B)-A*B ≤ C*(A+B) := by nlinarith

theorem projectedSum {ι : Type*} (s : Finset ι) (x y : ι → ℝ)
    (a b : ℝ) (hx : ∑ i ∈ s, x i ^ 2 ≤ a) (hy : ∑ i ∈ s, y i ^ 2 ≤ b) :
    (∑ i ∈ s, x i*y i)^2 ≤ a*b := by
  have ha : 0 ≤ a := (sum_nonneg (fun i _ => sq_nonneg (x i)) : 0 ≤ ∑ i ∈ s,
    x i^2).trans hx
  exact (sum_mul_sq_le_sq_mul_sq s x y).trans
    (mul_le_mul hx hy (sum_nonneg fun i _ => sq_nonneg (y i)) ha)

theorem clippedTail (low high u C d r v : ℝ)
    (hu : 0 < u) (hl : low ≤ u/2) (hp : u ≤ low+high)
    (hr : 0 < r) (hc : 0 < C) (hd : 0 < d) (hv : high^2 ≤ v * (C*d/r)) :
    u^2*r/(4*C*d) ≤ v := by
  rw [← mul_div_assoc, le_div_iff₀ hr] at hv
  rw [div_le_iff₀ (by positivity : 0 < 4*C*d)]
  have hh : u^2 ≤ 4*high^2 := by nlinarith
  calc
    u^2*r ≤ (4*high^2)*r := mul_le_mul_of_nonneg_right hh hr.le
    _ = 4*(high^2*r) := by ring
    _ ≤ 4*(v*(C*d)) := mul_le_mul_of_nonneg_left hv (by norm_num)
    _ = v*(4*C*d) := by ring

theorem aboveCount {ι : Type*} (s : Finset ι) (r : ι → ℝ)
    (t : ℝ) (ht : 0 ≤ t) (h : ∀ i ∈ s, r i ≤ 1) :
    ∑ i ∈ s, (max 0 (r i-t))^2 ≤ (s.card : ℝ) := by
  have hh := sum_le_sum (s := s) (g := fun _ => (1:ℝ)) (fun i hi => by
    have hu : max 0 (r i-t) ≤ 1 := max_le (by norm_num) (by linarith [h i hi])
    exact show (max 0 (r i-t))^2 ≤ (1:ℝ) by
      nlinarith [le_max_left (0:ℝ) (r i-t)])
  simpa using hh

theorem fluxLimit : ((1:ℝ)/2)^(-6:ℤ) * ((1:ℝ)/3)^3 = 64/27 := by norm_num

theorem varianceGap (p q : ℝ) : (p+q)^2-4*p*q = (p-q)^2 := by ring

theorem maxwellRatio (s : ℝ) (h : 0 < s) : 2*s/(3*s) = 2/3 := by field_simp

theorem twoLoop : (2:ℝ)-40*(1/20) = 0 := by norm_num

theorem conformalGap (z : ℝ) :
    (1+3*z)*(1+3*z^3)-(1+3*z^2)^2 = 3*z*(1-z)^2 := by ring

theorem ultravioletPair (a b x y : ℝ) :
    (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2 = a*b*(x-y)^2 := by ring

theorem anchorGauge {G : Type*} [Group G] (p u g : G) :
    (g*p)⁻¹ * (g*u) = p⁻¹*u := by simp [mul_assoc]

theorem visibleSector (x y : Bool) :
    x = false ∨ y = false ∨ (x ^^ y) = false := by
  cases x <;> cases y <;> decide

theorem sectorFloor (X m δ : ℝ) :
    (X - 7*m - δ) + 15*(m-δ) = X + 8*m - 16*δ := by ring

theorem posteriorQuadratic {ι : Type*} (s : Finset ι) (p : ι → ℝ) (r : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hr : ∀ i ∈ s, p i ≤ r)
    (htot : ∑ i ∈ s, p i = 1) :
    1-r ≤ 1-∑ i ∈ s, p i^2 := by
  have h := sum_le_sum (s := s) (f := fun i => p i ^ 2)
    (g := fun i => r * p i) (fun i hi => by
      rw [sq]
      exact mul_le_mul_of_nonneg_right (hr i hi) (hp i hi))
  rw [← mul_sum, htot, mul_one] at h
  linarith

theorem pairSelector (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    min (x^2) (y^2) ≤ x*y := by
  rcases le_total x y with h|h
  · exact (min_le_left _ _).trans (by nlinarith)
  · exact (min_le_right _ _).trans (by nlinarith)

theorem orbitAverage {ι : Type*} (s : Finset ι) (p u v : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    2*(∑ i ∈ s, p i * (u i*v i)) ≤
        (∑ i ∈ s, p i * u i ^ 2) + ∑ i ∈ s, p i * v i ^ 2 := by
  rw [mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i hi
  nlinarith [mul_nonneg (hp i hi) (sq_nonneg (u i-v i))]

theorem oneBitFiber (x y z v w t : Bool) :
    (x ^^ y ^^ z) = (v ^^ w ^^ t) ↔
    (z ^^ t) = ((x ^^ v) ^^ (y ^^ w)) := by
  cases x <;> cases y <;> cases z <;> cases v <;> cases w <;> cases t <;> decide

theorem gridSums {ι : Type*} [Fintype ι] {G : Type*} [AddCommGroup G]
    (h v : ι → G) (σ τ : Equiv.Perm ι) :
    (∑ i, (h (σ i) + v (τ i))) = (∑ i, h i) + (∑ i, v i) := by
  rw [Finset.sum_add_distrib, Equiv.sum_comp σ h, Equiv.sum_comp τ v]

theorem sevenAgreements {ι G H : Type*} [AddCommGroup G] [AddCommGroup H]
    (s : Finset ι) (f : G →+ H) (u : ι → G) (y : H)
    (hc : s.card = 7) (h : ∀ i ∈ s, f (u i) = y) (hy : y + y = 0) :
    f (∑ i ∈ s, u i) = y := by
  rw [map_sum, sum_congr (s₁ := s) (s₂ := s) rfl h, sum_const, hc]
  rw [show (7:ℕ) = 2 + 2 + 2 + 1 by decide]
  simp only [add_smul, two_smul, hy, one_smul, zero_add]

theorem gridMargins : (1:ℝ)/7 + 1/(7*64) < 1/4 ∧ (7:ℝ)/512 < 1/64 ∧
    (1:ℝ)/7 + 1/(7*64) < 2/7 := by norm_num

theorem coarseCommonMass {ι : Type*} (s : Finset ι) (a b c : ι → ℝ)
    (ha : ∀ i ∈ s, c i ≤ a i) (hb : ∀ i ∈ s, c i ≤ b i) :
    ∑ i ∈ s, c i ≤ ∑ i ∈ s, min (a i) (b i) := by
  exact sum_le_sum fun i hi => le_min (ha i hi) (hb i hi)

theorem minorantPerturb (a b a' b' : ℝ) :
    min a b ≤ min a' b' + (|a-a'| + |b-b'|) := by
  rcases le_total a' b' with h|h
  · rw [min_eq_left h]
    linarith [min_le_left a b, le_abs_self (a-a'), abs_nonneg (b-b')]
  · rw [min_eq_right h]
    linarith [min_le_right a b, le_abs_self (b-b'), abs_nonneg (a-a')]

theorem repairBlock (a b c d : Bool) (h : (a ^^ b ^^ c ^^ d) = false) :
    ∃ x y z : Bool, (a ^^ x) = false ∧ (b ^^ x ^^ y) = false ∧
        (c ^^ y ^^ z) = false ∧ (d ^^ z) = false := by
  refine ⟨a, a ^^ b, d, ?_⟩
  cases a <;> cases b <;> cases c <;> cases d <;> simp_all

theorem goodUnchanged {ι : Type*} [DecidableEq ι] (s b c : Finset ι)
    (hs : s.card = 7) (hb : b.card ≤ 2) (hc : c.card ≤ 2) :
    3 ≤ (s \ (b ∪ c)).card := by
  have h₁ := card_union_le b c
  have h₂ := le_card_sdiff (b ∪ c) s
  omega

theorem pairTraceDefect (x m t : ℝ) :
    (16*x - 48*m) - (4*x + 12*t) = 12*(x-4*m-t) := by ring

theorem projectedSpectrum (x m : ℝ) :
    (x-7*m) + 4*m + 6*m + 4*m = x+7*m ∧
    4*(x-7*m) + 3*4*m + 2*6*m + 4*m = 4*x ∧
    4^2*(x-7*m) + 3^2*4*m + 2^2*6*m + 4*m = 16*x-48*m := by
  constructor
  · ring
  · constructor <;> ring

theorem collisionUpper {ι : Type*} (s : Finset ι) (p : ι → ℝ) (j : ι)
    (hj : j ∈ s) :
    1 - ∑ i ∈ s, p i ^ 2 ≤ 2*(1-p j) := by
  have h := single_le_sum (s := s) (f := fun i => p i^2)
    (fun i _ => sq_nonneg (p i)) hj
  nlinarith [sq_nonneg (1-p j)]

theorem ordinaryOverlap (x m : ℝ) : (x-7*m)+3*m = x-4*m := by ring

theorem penalty (n d x a b : ℝ) (ha : 0 ≤ a)
    (h₁ : d-n ≤ a) (h₂ : x ≤ b + max (n-d) 0) :
    d+x-b-a ≤ n := by
  rcases le_total 0 (n-d) with h|h
  · rw [max_eq_left h] at h₂
    linarith
  · rw [max_eq_right h] at h₂
    linarith

theorem conditionalTransfer (a b x y : ℝ) (ha : 0 ≤ a)
    (hb : 0 ≤ b) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    min a b * |x-y| ≤ |a*x-b*y| + |a-b| * (x+y) := by
  rcases le_total a b with h|h
  · rw [min_eq_left h, ← show |a*(x-y)| = a * |x-y| by rw [abs_mul, abs_of_nonneg ha]]
    have h' := abs_add_le (a*x-b*y) ((b-a)*y)
    rw [abs_mul, abs_of_nonneg hy, abs_sub_comm b a] at h'
    rw [show a*(x-y) = (a*x-b*y)+(b-a)*y by ring]
    nlinarith [mul_nonneg (abs_nonneg (a-b)) hx]
  · rw [min_eq_right h, ← show |b*(x-y)| = b * |x-y| by rw [abs_mul, abs_of_nonneg hb]]
    have h' := abs_add_le (a*x-b*y) ((b-a)*x)
    rw [abs_mul, abs_of_nonneg hx, abs_sub_comm b a] at h'
    rw [show b*(x-y) = (a*x-b*y)+(b-a)*x by ring]
    nlinarith [mul_nonneg (abs_nonneg (a-b)) hy]

theorem liftList {ι κ : Type*} [DecidableEq κ] (s : Finset ι) (f : ι → Finset κ)
    (n : ℕ) (h : ∀ i ∈ s, (f i).card ≤ n) :
    (s.biUnion f).card ≤ n * s.card := by
  have hh := (Finset.card_biUnion_le).trans (sum_le_sum h)
  simpa [Nat.mul_comm] using hh

theorem oneResidual (x y z w m n : Bool) (h : m = false ∨ n = false) :
    ∃ a b c : Bool, (m && a) = (m && x) ∧ (n && b) = (n && y) ∧
       (a ^^ b) = z ∧ (a ^^ b ^^ c) = w := by
  rcases h with hm|hn
  · subst m
    refine ⟨y ^^ z, y, z ^^ w, ?_⟩
    cases y <;> cases z <;> cases w <;> simp
  · subst n
    refine ⟨x, x ^^ z, z ^^ w, ?_⟩
    cases x <;> cases z <;> cases w <;> simp

theorem twoResiduals (x y z w : Bool) :
    ∃ a b : Bool, (x ^^ y ^^ a) = z ∧ (x ^^ y ^^ b) = w := by
  refine ⟨x ^^ y ^^ z, x ^^ y ^^ w, ?_⟩
  cases x <;> cases y <;> cases z <;> cases w <;> decide

theorem twoTripleActions (x y z w : Bool) (h : (x ^^ y) = z) :
    ∃ c : Bool, (x ^^ y) = z ∧ (x ^^ y ^^ c) = w := by
  refine ⟨z ^^ w, h, ?_⟩
  rw [h]
  cases z <;> cases w <;> decide

end Gauze185
#print axioms Gauze185.telescopeTensor
#print axioms Gauze185.tiltedPower
#print axioms Gauze185.columnMean
#print axioms Gauze185.columnDominates
#print axioms Gauze185.rowTail
#print axioms Gauze185.closePair
#print axioms Gauze185.farPair
#print axioms Gauze185.conditionalMean
#print axioms Gauze185.horizontalWidth
#print axioms Gauze185.coreWidth
#print axioms Gauze185.margin
#print axioms Gauze185.diagonalCrossing
#print axioms Gauze185.flatCrossing
#print axioms Gauze185.rampEndpoints
#print axioms Gauze185.positiveRamp
#print axioms Gauze185.timeDifference
#print axioms Gauze185.openPath
#print axioms Gauze185.endpointGauge
#print axioms Gauze185.fixedProduct
#print axioms Gauze185.finiteMixture
#print axioms Gauze185.highPair
#print axioms Gauze185.listError
#print axioms Gauze185.smallList
#print axioms Gauze185.sampleCost
#print axioms Gauze185.listToPrior
#print axioms Gauze185.cycleLower
#print axioms Gauze185.columnSplit
#print axioms Gauze185.lostColumn
#print axioms Gauze185.twoRows
#print axioms Gauze185.chargeColumns
#print axioms Gauze185.rowAlternatives
#print axioms Gauze185.countRows
#print axioms Gauze185.rawFloor
#print axioms Gauze185.recoveryCost
#print axioms Gauze185.twoPointOrbit
#print axioms Gauze185.chargedPair
#print axioms Gauze185.equivariantOrigin
#print axioms Gauze185.naturalCount
#print axioms Gauze185.goodDiameter
#print axioms Gauze185.labelSeparation
#print axioms Gauze185.consumesCluster
#print axioms Gauze185.uniqueCluster
#print axioms Gauze185.chargeOutliers
#print axioms Gauze185.latentTransfer
#print axioms Gauze185.projectedSum
#print axioms Gauze185.clippedTail
#print axioms Gauze185.aboveCount
#print axioms Gauze185.fluxLimit
#print axioms Gauze185.varianceGap
#print axioms Gauze185.maxwellRatio
#print axioms Gauze185.twoLoop
#print axioms Gauze185.conformalGap
#print axioms Gauze185.ultravioletPair
#print axioms Gauze185.anchorGauge
#print axioms Gauze185.visibleSector
#print axioms Gauze185.sectorFloor
#print axioms Gauze185.posteriorQuadratic
#print axioms Gauze185.pairSelector
#print axioms Gauze185.orbitAverage
#print axioms Gauze185.oneBitFiber
#print axioms Gauze185.gridSums
#print axioms Gauze185.sevenAgreements
#print axioms Gauze185.gridMargins
#print axioms Gauze185.coarseCommonMass
#print axioms Gauze185.minorantPerturb
#print axioms Gauze185.repairBlock
#print axioms Gauze185.goodUnchanged
#print axioms Gauze185.pairTraceDefect
#print axioms Gauze185.projectedSpectrum
#print axioms Gauze185.collisionUpper
#print axioms Gauze185.ordinaryOverlap
#print axioms Gauze185.penalty
#print axioms Gauze185.conditionalTransfer
#print axioms Gauze185.liftList
#print axioms Gauze185.oneResidual
#print axioms Gauze185.twoResiduals
#print axioms Gauze185.twoTripleActions
