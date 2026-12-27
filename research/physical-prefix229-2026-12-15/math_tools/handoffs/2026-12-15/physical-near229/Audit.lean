import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite estimates used in the Wilson calculations. -/
noncomputable section
namespace Near229
open Finset
variable {ι κ : Type*}

/- Pairwise Schur bounds on the high information sector. -/
theorem twoFactors (p a b q r δ z : ℝ)
    (ha : δ*q ≤ a) (hb : δ*r ≤ b) (hb0 : 0 ≤ b)
    (hq : 0 ≤ δ*q) (h : a*b ≤ z*p) :
    δ^2*(q*r) ≤ z*p := by
  calc
    _ = δ*r*(δ*q) := by ring
    _ ≤ b*a := mul_le_mul hb ha hq hb0
    _ = a*b := mul_comm _ _
    _ ≤ z*p := h

theorem trimMarkov (s : Finset ι) (a b : ι → ℝ) (δ : ℝ)
    (hb : ∑ i ∈ s, b i ≤ 1) (hd : 0 ≤ δ)
    (h : ∀ i ∈ s, a i ≤ δ*b i) :
    ∑ i ∈ s, a i ≤ δ := by
  refine (sum_le_sum h).trans ?_
  rw [← mul_sum]
  simpa using mul_le_mul_of_nonneg_left hb hd

theorem tensorFactor (s : Finset ι) (t : Finset κ) (a : ι → ℝ) (b : κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, a i*b j) = (∑ i ∈ s, a i)*(∑ j ∈ t, b j) := by
  simp_rw [← mul_sum, ← sum_mul]

theorem packBounds (s : Finset ι) (a b q : ι → ℝ) (c : ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (hc : 0 ≤ c) (h : ∀ i ∈ s, (q i)^2 ≤ c*a i*b i) :
    (∑ i ∈ s, q i)^2 ≤ c*(∑ i ∈ s, a i)*(∑ i ∈ s, b i) := by
  rw [mul_sum s a c]
  exact sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (fun i hi => mul_nonneg hc (ha i hi)) hb h

theorem schurCut (s : Finset ι) (t : Finset κ)
    (p q : ι → κ → ℝ) (u : ι → ℝ) (v : κ → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ p i j)
    (hc : 0 ≤ c)
    (h : ∀ i ∈ s, ∀ j ∈ t,
      (q i j)^2 ≤ c*(p i j*(u i)^2)*(p i j*(v j)^2)) :
    (∑ i ∈ s, ∑ j ∈ t, q i j)^2 ≤
      c*(∑ i ∈ s, (∑ j ∈ t, p i j)*(u i)^2)*
      (∑ j ∈ t, (∑ i ∈ s, p i j)*(v j)^2) := by
  simp_rw [sum_mul]
  rw [sum_comm (s := t) (t := s) (f := fun j i => p i j * v j ^ 2)]
  exact packBounds s _ _ _ c
    (fun i hi => sum_nonneg (fun j hj => mul_nonneg (hp i hi j hj) (sq_nonneg _)))
    (fun i hi => sum_nonneg (fun j hj => mul_nonneg (hp i hi j hj) (sq_nonneg _))) hc
    (fun i hi => packBounds t _ _ _ c
       (fun j hj => mul_nonneg (hp i hi j hj) (sq_nonneg _))
       (fun j hj => mul_nonneg (hp i hi j hj) (sq_nonneg _))
       hc (h i hi))

theorem schurEntry (p a b f g z : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hp : 0 ≤ p)
    (h : a*b ≤ z*p) :
    (Real.sqrt p * f * g)^2 ≤ z*(p*(f/Real.sqrt a)^2)*(p*(g/Real.sqrt b)^2) := by
  rw [mul_pow, mul_pow, Real.sq_sqrt hp, div_pow, div_pow, Real.sq_sqrt ha.le,
    Real.sq_sqrt hb.le]
  field_simp
  have hx := mul_le_mul_of_nonneg_right h (mul_nonneg hp (mul_nonneg (sq_nonneg f) (sq_nonneg g)))
  linarith

theorem cutNormalization (p u : ℝ) (h : 0 < p) :
    p*(u/Real.sqrt p)^2 = u^2 := by
  rw [div_pow, Real.sq_sqrt h.le]
  field_simp

theorem fiberCauchy (s : Finset ι) (p r z h : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hr : ∀ i ∈ s, 0 ≤ r i)
    (hz : ∀ i ∈ s, (z i)^2 ≤ p i*r i) :
    (∑ i ∈ s, z i*h i)^2 ≤ (∑ i ∈ s, p i) * ∑ i ∈ s, r i*(h i)^2 := by
  exact sum_sq_le_sum_mul_sum_of_sq_le_mul s hp
    (fun i hi => mul_nonneg (hr i hi) (sq_nonneg (h i))) (fun i hi => by
      rw [mul_pow, ← mul_assoc]
      exact mul_le_mul_of_nonneg_right (hz i hi) (sq_nonneg (h i)))

theorem gapSlice (s : Finset ι) (t : Finset κ)
    (p z m : ι → κ → ℝ) (q : ι → ℝ) (w : κ → ℝ) (L c : ℝ)
    (hp : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ p i j)
    (hm : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ m i j) (hL : 0 ≤ L)
    (h : ∀ i ∈ s, ∀ j ∈ t, (z i j)^2 ≤ p i j * m i j)
    (hq : ∀ i ∈ s, (∑ j ∈ t, p i j) ≤ L*q i)
    (ht : ∀ j ∈ t, ∑ i ∈ s, q i*m i j ≤ c*w j) :
    (∑ i ∈ s, (∑ j ∈ t, z i j)^2) ≤ L*c*(∑ j ∈ t, w j) := by
  calc
    _ ≤ ∑ i ∈ s, L*q i*(∑ j ∈ t, m i j) := by
      refine sum_le_sum fun i hi => ?_
      exact (sum_sq_le_sum_mul_sum_of_sq_le_mul t (hp i hi) (hm i hi) (h i hi)).trans
        (mul_le_mul_of_nonneg_right (hq i hi) (sum_nonneg (hm i hi)))
    _ = L * ∑ j ∈ t, ∑ i ∈ s, q i*m i j := by
      rw [sum_comm (s := t) (t := s)]
      simp_rw [mul_assoc, ← mul_sum]
    _ ≤ L*c*(∑ j ∈ t, w j) := by
      rw [mul_assoc, mul_sum t w c]
      exact mul_le_mul_of_nonneg_left (sum_le_sum ht) hL

theorem averageRank (t : Finset κ) (g : κ → ℝ) (w : ℝ)
    (h : ∀ j ∈ t, g j ≤ w) :
    (∑ j ∈ t, g j) ≤ (t.card : ℝ)*w := by simpa using sum_le_sum h

/- False tuples grouped by the set of coordinates supplied by the anchor. -/
theorem mergeWrong (s : Finset ι) (a : ℝ) (q : ι → ℝ) :
    (∑ i ∈ s, a*q i) = a*(∑ i ∈ s, q i) := (mul_sum s q a).symm

theorem overlapLoss (p q : ℝ) :
    (if q < p then q else p) = min p q := by
  split_ifs with h
  · exact (min_eq_right h.le).symm
  · exact (min_eq_left (not_lt.mp h)).symm

theorem rootOverlap (p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    min p q ≤ Real.sqrt p * Real.sqrt q := by
  rw [← Real.sqrt_mul hp]
  apply Real.le_sqrt_of_sq_le
  rw [pow_two]
  exact mul_le_mul (min_le_left p q) (min_le_right p q) (le_min hp hq) hp

theorem rootAdd {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) :
    Real.sqrt (x + y) ≤ Real.sqrt x + Real.sqrt y := by
  apply (Real.sqrt_le_iff).mpr
  exact ⟨by positivity, by
    nlinarith [Real.sq_sqrt hx, Real.sq_sqrt hy,
      mul_nonneg (Real.sqrt_nonneg x) (Real.sqrt_nonneg y)]⟩

theorem unionSqrt (s : Finset ι) (v : ι → ℝ) (hv : ∀ i ∈ s, 0 ≤ v i) :
    Real.sqrt (∑ i ∈ s, v i) ≤ ∑ i ∈ s, Real.sqrt (v i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert a s ha ih =>
    rw [sum_insert ha, sum_insert ha]
    exact (rootAdd (hv a (mem_insert_self ..)) (sum_nonneg fun i h =>
      hv i (mem_insert_of_mem h))).trans
      (add_le_add_right (ih (fun i h => hv i (mem_insert_of_mem h))) _)

theorem variational (x y : ℝ) : 2*x*y-y^2 ≤ x^2 := by nlinarith [sq_nonneg (x-y)]

theorem quadraticWitness (s : Finset ι) (p q : ι → ℝ) :
    2*(∑ i ∈ s, p i*q i)-(∑ i ∈ s, (q i)^2) ≤ ∑ i ∈ s, (p i)^2 := by
  rw [mul_sum, ← sum_sub_distrib]
  exact sum_le_sum (fun i _ => by linarith [variational (p i) (q i)])

theorem decisionBound (e c f α u v : ℝ) (h : α-(u+v) ≤ c-f) (hf : u+v ≤ e) :
    α-e ≤ c-f := by linarith


/- The common mask uses the geometric mean of the two density ratios. -/
theorem geometricTrim (s : Finset ι) (p u v h : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hu : ∀ i ∈ s, 0 ≤ u i)
    (hv : ∀ i ∈ s, 0 ≤ v i)
    (ha : ∑ i ∈ s, p i*u i ≤ 1) (hb : ∑ i ∈ s, p i*v i ≤ 1)
    (he : ∀ i ∈ s, (h i)^2 = u i*v i) :
    ∑ i ∈ s, p i*h i ≤ 1 := by
  have hs : (∑ i ∈ s, p i*h i)^2 ≤ (∑ i ∈ s, p i*u i)*(∑ i ∈ s, p i*v i) :=
    sum_sq_le_sum_mul_sum_of_sq_le_mul s
      (fun i hi => mul_nonneg (hp i hi) (hu i hi))
      (fun i hi => mul_nonneg (hp i hi) (hv i hi))
      (fun i hi => by rw [mul_pow, he i hi]; exact le_of_eq (by ring))
  have hj := mul_le_mul ha hb
    (sum_nonneg fun i hi => mul_nonneg (hp i hi) (hv i hi)) zero_le_one
  nlinarith

theorem onGeometricMask (q p a b h z : ℝ)
    (hc : a*b ≤ z*p)
    (hd : h^2*q = a*b) (he : 0 < h) :
    h*q ≤ z*(p*(1/h)) := by
  rw [← hd] at hc
  field_simp
  nlinarith

theorem geometricInterpolation (s : Finset ι) (p h z : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hh : ∀ i ∈ s, 0 < h i) :
    (∑ i ∈ s, p i*z i)^2 ≤
      (∑ i ∈ s, (p i/Real.sqrt (h i))*|z i|) *
      (∑ i ∈ s, (p i*Real.sqrt (h i))*|z i|) := by
  exact sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (fun i hi => mul_nonneg (div_nonneg (hp i hi) (Real.sqrt_nonneg _)) (abs_nonneg _))
    (fun i hi => mul_nonneg (mul_nonneg (hp i hi) (Real.sqrt_nonneg _)) (abs_nonneg _))
    (fun i hi => by
      have hs := Real.sqrt_pos.mpr (hh i hi)
      apply le_of_eq
      field_simp
      nlinarith only [congrArg (fun x : ℝ => p i ^ 2 * x) (sq_abs (z i))])

theorem fractionalNorm (x a b w : ℝ)
    (hx : x^2 ≤ a*b) (ha' : a^2 ≤ 1) (hb' : b^2 ≤ w) :
    x^2 ≤ Real.sqrt w := by
  apply Real.le_sqrt_of_sq_le
  calc
    _ ≤ (a*b)^2 := pow_le_pow_left₀ (sq_nonneg _) hx 2
    _ ≤ w := by
      rw [mul_pow]
      simpa using (mul_le_mul ha' hb' (sq_nonneg _) zero_le_one)

/- The permutation experiment. -/
theorem centeredRow (s : Finset ι) (w : ι → ℝ) (a : ℝ)
    (h : ∑ i ∈ s, w i = 1) :
    ∑ i ∈ s, (w i - a)^2 = (∑ i ∈ s, (w i)^2) - 2*a + s.card*a^2 := by
  simp_rw [show ∀ x : ℝ, (x-a)^2 = x^2 - 2*a*x + a^2 by intros; ring]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, h, sum_const, nsmul_eq_mul]
  ring

theorem relativeGain (n col η : ℝ) (hn : 1 < n)
    (h : η*(n-1)=n*col-1) (hcol : col ≤ 1) (hl : 1 ≤ n*col) :
    0 ≤ η ∧ η ≤ col := by
  have hm : 0 < n-1 := by linarith
  constructor
  · exact nonneg_of_mul_nonneg_left (by linarith : 0 ≤ η*(n-1)) hm
  · exact (mul_le_mul_iff_left₀ hm).mp (by linarith : η*(n-1) ≤ col*(n-1))

theorem matrixOrbits (n a b c d η : ℝ) (hn : 1 < n)
    (hrow : a+(n-1)*b=0) (hcol : a+(n-1)*c=0) (hboth : b+(n-1)*d=0)
    (hvar : n^2*a=η*(n-1)) :
    a-b-c+d = η/(n-1) := by
  have hm : 0 < n-1 := by linarith
  apply (eq_div_iff hm.ne').mpr
  apply (mul_right_cancel₀ hm.ne')
  linear_combination hvar - (n-1)*hrow - (n-1)*hcol - hrow + (n-1)*hboth

theorem centeredAction [DecidableEq ι] [DecidableEq κ] (s : Finset ι) (t : Finset κ) (u : ι → κ → ℝ)
    (i : ι) (j : κ) (hi : i ∈ s) (hj : j ∈ t)
    (hr : ∀ x ∈ s, ∑ y ∈ t, u x y = 0)
    (hc : ∀ y ∈ t, ∑ x ∈ s, u x y = 0) (a b c d : ℝ) :
    (∑ x ∈ s, ∑ y ∈ t, (a*(if x = i then 1 else 0 : ℝ)*
      (if y = j then 1 else 0 : ℝ) + b*(if x = i then 1 else 0 : ℝ) +
      c*(if y = j then 1 else 0 : ℝ) + d) * u x y) = a*u i j := by
  classical
  simp_rw [add_mul, sum_add_distrib]
  have hy : (∑ x ∈ s, ∑ y ∈ t, c*(if y = j then 1 else 0 : ℝ)*u x y) = 0 := by
    rw [sum_comm]
    exact sum_eq_zero fun y hy => by rw [← mul_sum, hc y hy, mul_zero]
  rw [hy]
  have hx : (∑ x ∈ s, ∑ y ∈ t, b*(if x = i then 1 else 0 : ℝ)*u x y) = 0 :=
    sum_eq_zero fun x hx => by rw [← mul_sum, hr x hx, mul_zero]
  have hz : (∑ x ∈ s, ∑ y ∈ t, d*u x y) = 0 :=
    sum_eq_zero fun x hx => by rw [← mul_sum, hr x hx, mul_zero]
  rw [hx, hz]
  simp [mul_ite, ite_mul, hi, hj]

theorem scalarCompression (s : Finset ι) (w η : ι → ℝ) (z : ℝ) :
    (∑ i ∈ s, w i*(η i*z)) = (∑ i ∈ s, w i*η i)*z := by
  rw [sum_mul]
  simp_rw [mul_assoc]

theorem mapToTrace (q t η ε b : ℝ) (ht : 0 < t) (he : 0 < ε)
    (hm : ε*(t-q) ≤ η) (hu : η ≤ b) :
    1 - b/(ε*t) ≤ q/t := by
  field_simp
  linarith

theorem boundedAssembly (s : Finset ι) (v a η w : ι → ℝ)
    (hw : ∀ i ∈ s, 0 < w i) (ha : ∀ i ∈ s, 0 ≤ a i)
    (he : ∀ i ∈ s, 0 ≤ η i) (h : ∀ i ∈ s, (v i)^2 ≤ η i*a i) :
    (∑ i ∈ s, v i)^2 ≤ (∑ i ∈ s, w i*η i)*(∑ i ∈ s, a i/w i) := by
  exact sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (fun i hi => mul_nonneg (hw i hi).le (he i hi))
    (fun i hi => div_nonneg (ha i hi) (hw i hi).le)
    (fun i hi => (h i hi).trans_eq (by have := hw i hi; field_simp))

theorem assemblyCost (t η e q c : ℝ) (hη : 0 < η) (ht : 0 < t)
    (hq : t-Real.sqrt t*e ≤ q) (ho : e ≤ Real.sqrt t)
    (hl : q^2 ≤ η*c) : t*(Real.sqrt t-e)^2/η ≤ c := by
  rw [div_le_iff₀ hη, mul_comm c η]
  have hm := mul_nonneg (Real.sqrt_nonneg t) (sub_nonneg.mpr ho)
  have hh : Real.sqrt t * (Real.sqrt t-e) ≤ q := by
    nlinarith [Real.sq_sqrt ht.le]
  have hp := pow_le_pow_left₀ hm hh 2
  rw [mul_pow, Real.sq_sqrt ht.le] at hp
  exact hp.trans hl

theorem centeredProjection {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (x y z : E) (h : inner ℝ (x-y) z = 0) : inner ℝ x z = inner ℝ y z := by
  rw [inner_sub_left] at h
  exact sub_eq_zero.mp h

theorem dualProjection {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (x y : E) : 2 * inner ℝ x y - ‖y‖^2 ≤ ‖x‖^2 := by
  have hx := sq_nonneg ‖x-y‖
  rw [norm_sub_sq_real] at hx
  linarith

theorem scoreClipped (x y h : ℝ) (hx : |x| ≤ h) (hy : |y| ≤ h) :
    |x^2-y^2| ≤ 2*h*|x-y| := by
  rw [sq_sub_sq, abs_mul]
  exact mul_le_mul_of_nonneg_right (by linarith [abs_add_le x y]) (abs_nonneg _)

theorem scoreCapacity (x t u : ℝ) (hl : 0 ≤ u) (hr : u ≤ 1) :
    (x-t)*u ≤ max (x-t) 0 := by
  rcases le_total x t with h | h
  · exact (mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr h) hl).trans (le_max_right _ _)
  · exact (mul_le_of_le_one_right (sub_nonneg.mpr h) hr).trans (le_max_left _ _)

theorem scoreMax (x t : ℝ) :
    (x-t)*(if t < x then 1 else 0) = max (x-t) 0 := by
  split_ifs with h
  · rw [mul_one, max_eq_left (sub_nonneg.mpr h.le)]
  · rw [mul_zero, max_eq_right (sub_nonpos.mpr (not_lt.mp h))]

theorem omissionExpand (s : Finset ι) (π : ι → ℝ) :
    (∑ i ∈ s, (1-π i)^2) = s.card - 2*(∑ i ∈ s, π i) + ∑ i ∈ s, (π i)^2 := by
  simp_rw [show ∀ z : ℝ, (1-z)^2 = 1-2*z+z^2 by intros; ring]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, sum_const, nsmul_eq_mul, mul_one]

theorem concentratedOmissions (s : Finset ι) (π : ι → ℝ) (b : ℝ)
    (h : ∑ i ∈ s, π i = b) :
    b^2 ≤ s.card * ∑ i ∈ s, (π i)^2 := by
  rw [← h]
  have hc := sum_sq_le_sum_mul_sum_of_sq_le_mul (R := ℝ) s
    (f := fun _ => 1) (g := fun i => (π i)^2) (r := π)
    (fun _ _ => zero_le_one) (fun _ _ => sq_nonneg _)
    (fun i _ => by simp)
  simpa using hc

theorem spreadOmissions (s : Finset ι) (π : ι → ℝ) (b N : ℝ)
    (h : ∑ i ∈ s, π i = b) (he : ∀ i ∈ s, π i = 0 ∨ π i = 1/N) :
    (∑ i ∈ s, (π i)^2) = b/N := by
  rw [← h, sum_div]
  refine sum_congr rfl (fun i hi => ?_)
  rcases he i hi with hh | hh
  · simp [hh]
  · rw [hh]; ring

theorem energyGap (b N T F η x : ℝ) (hη : 0 ≤ η) (hT : 0 < T)
    (hF : 0 < F) (hx : b^2 ≤ F*x) :
    η/T*(b^2/F-b/N) ≤ η/T*(T-2*b+x) - η/T*(T-2*b+b/N) := by
  rw [← mul_sub]
  exact mul_le_mul_of_nonneg_left (by linarith [(div_le_iff₀ hF).mpr (show b^2 ≤ x*F by linarith)])
    (div_nonneg hη hT.le)

theorem commonGap (b N η : ℝ) (hb : 0 < b) (hn : 0 < N) :
    η/(N*b)*(b^2/b-b/N) = η*(N-1)/N^2 := by
  field_simp

theorem twoLawCost (a b c d w x y : ℝ) (h : w ≤ a-b)
    (hx : |a-c| ≤ x) (hy : |b-d| ≤ y) :
    w-(c-d) ≤ x+y := by
  linarith [le_abs_self (a-c), neg_le_abs (b-d)]

/- A cyclic four-fold product transfers the bound from the tilted test to purity. -/
theorem alternateCycle (a b c d a₁ a₂ b₁ b₂ c₁ c₂ d₁ d₂ : ℝ)
    (ha : a^2 = a₁*a₂) (hb : b^2 = b₁*b₂)
    (hc : c^2 = c₁*c₂) (hd : d^2 = d₁*d₂)
    (hx : 0 ≤ a₁*b₂*c₁*d₂) (hy : 0 ≤ a₂*b₁*c₂*d₁) :
    2*(a*b*c*d) ≤ a₁*b₂*c₁*d₂ + a₂*b₁*c₂*d₁ := by
  have he : (a*b*c*d)^2 = (a₁*b₂*c₁*d₂)*(a₂*b₁*c₂*d₁) := by
    rw [mul_pow, mul_pow, mul_pow, ha, hb, hc, hd]; ring
  have ht : (2*(a*b*c*d))^2 ≤ (a₁*b₂*c₁*d₂ + a₂*b₁*c₂*d₁)^2 := by
    rw [mul_pow, he]
    nlinarith [sq_nonneg (a₁*b₂*c₁*d₂ - a₂*b₁*c₂*d₁)]
  exact le_of_sq_le_sq ht (add_nonneg hx hy)

theorem crossTrace (s : Finset ι) (a : ι → ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, a i j*a j i) ≤ ∑ i ∈ s, ∑ j ∈ s, (a i j)^2 := by
  have hh : (∑ i ∈ s, ∑ j ∈ s, a i j*a j i) ≤
      ∑ i ∈ s, ∑ j ∈ s, ((a i j)^2/2+(a j i)^2/2) :=
    sum_le_sum fun i _ => sum_le_sum fun j _ => by nlinarith [sq_nonneg (a i j-a j i)]
  simp_rw [sum_add_distrib, ← sum_div] at hh
  rw [sum_comm (f := fun i j => (a j i)^2)] at hh
  linarith

theorem crossContraction (s : Finset ι) (t : Finset κ)
    (a b : ι → κ → ℝ) (c : ℝ)
    (ha : ∑ i ∈ s, ∑ j ∈ t, (a i j)^2 ≤ 1)
    (hc : 0 ≤ c)
    (hb : ∀ f : κ → ℝ, ∑ i ∈ s, (∑ j ∈ t, b i j*f j)^2 ≤ c*(∑ j ∈ t, (f j)^2)) :
    (∑ i ∈ s, ∑ l ∈ s, (∑ j ∈ t, b l j*a i j)^2) ≤ c := by
  apply (sum_le_sum (fun i (_ : i ∈ s) => hb (a i))).trans
  rw [← mul_sum]
  simpa using mul_le_mul_of_nonneg_left ha hc

theorem purityRank (s : Finset ι) (v : ι → ℝ) (c : ℝ)
    (h : ∑ i ∈ s, (v i)^4 ≤ c) :
    (∑ i ∈ s, (v i)^2)^2 ≤ s.card*c := by
  have hb := concentratedOmissions s (fun i => (v i)^2) _ rfl
  simp_rw [← pow_mul] at hb
  exact hb.trans (mul_le_mul_of_nonneg_left h (by positivity))

theorem puritySynthesis (s : Finset ι) (b v : ι → ℝ) :
    (∑ i ∈ s, v i*b i)^2 ≤ (∑ i ∈ s, (v i)^2)*(∑ i ∈ s, (b i)^2) := by
  exact sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (fun _ _ => sq_nonneg _) (fun _ _ => sq_nonneg _)
    (fun i _ => (mul_pow (v i) (b i) 2).le)

theorem scaledLoss (p q a b u : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (ha : 0 ≤ a) (hu : 0 < u) (he : p^2*q ≤ a*b^2) :
    3*min p q ≤ a/u^2 + 2*(|b| *u) := by
  let w := min p q
  have hw : 0 ≤ w := le_min hp hq
  have hc : w^2*w ≤ a*b^2 :=
    (mul_le_mul (pow_le_pow_left₀ hw (min_le_left _ _) 2)
      (min_le_right _ _) hw (sq_nonneg _)).trans he
  by_cases hb : b = 0
  · rw [hb] at hc
    have hw0 : w = 0 := by
      by_contra hn
      have hwp := lt_of_le_of_ne hw (Ne.symm hn)
      nlinarith [mul_pos (sq_pos_of_ne_zero hn) hwp]
    change 3*w ≤ _
    rw [hw0, mul_zero]
    positivity
  have hpos : 0 < (|b| *u)^2 := by positivity
  have hz := mul_nonneg (sq_nonneg (w-|b| *u))
    (show 0 ≤ w+2*(|b| *u) by positivity)
  apply (mul_le_mul_iff_left₀ hpos).mp
  change 3*w*(|b| *u)^2 ≤ _
  rw [add_mul, show a/u^2*(|b| *u)^2 = a*b^2 by
    rw [mul_pow, sq_abs]; field_simp]
  nlinarith

theorem optimizeLoss (u a b : ℝ) (hu : 0 < u) (he : u^3*b=a) :
    a/u^2 + 2*(b*u) = 3*(b*u) := by
  rw [← he]; field_simp; ring

theorem factorialMoment (q k n c x : ℝ) (hk : 0 < k) (hx : 0 < x)
    (h : q ≤ k-1+n*c/k) (he : x^2 = n*c)
    (hl : x ≤ k) (hu : k-1 ≤ x) : q ≤ 2*x := by
  have hm : n*c/k ≤ x := by
    rw [div_le_iff₀ hk]
    nlinarith [mul_le_mul_of_nonneg_left hl hx.le]
  linarith

theorem fixedFraction (s : Finset ι) (a : ι → ℝ) (u : ℝ)
    (h : ∀ i ∈ s, u ≤ a i) :
    s.card*u ≤ ∑ i ∈ s, a i := by simpa using sum_le_sum h

theorem lossLower (n p q r η : ℝ) (hn : 1 < n)
    (h : p-r ≤ q) (he : η*(n-1)=n*q-1) :
    (n*(p-r)-1)/(n-1) ≤ η := by
  have hn' : 0 < n-1 := by linarith
  rw [div_le_iff₀ hn', he]
  linarith [mul_le_mul_of_nonneg_left h (by linarith : 0 ≤ n)]

theorem scaleTrace (d a q : ℝ) (hd : 0 < d)
    (h : |q-1/d| ≤ a) :
    1-d*a ≤ d*q ∧ d*q ≤ 1+d*a := by
  have hh := mul_le_mul_of_nonneg_left h hd.le
  rw [← abs_of_pos hd, ← abs_mul, abs_of_pos hd, mul_sub, mul_one_div_cancel hd.ne'] at hh
  exact ⟨by linarith [neg_le_abs (d*q-1)], by linarith [le_abs_self (d*q-1)]⟩

theorem lazySpectrum (x : ℝ) (h : |x| ≤ 1/2) :
    1/4 ≤ (1+x)/2 ∧ (1+x)/2 ≤ 3/4 := by
  exact ⟨by linarith [neg_le_abs x], by linarith [le_abs_self x]⟩

theorem walshFour (a b c d : ℝ) :
    ((a+b+c+d)/4)^2+((a-b+c-d)/4)^2+
    ((a+b-c-d)/4)^2+((a-b-c+d)/4)^2=(a^2+b^2+c^2+d^2)/4 := by ring

theorem noReset (n : ℕ) (ε : ℝ) (hu : ε ≤ 1) :
    1 - n*ε ≤ (1-ε)^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    exact le_trans (by nlinarith [mul_nonneg (Nat.cast_nonneg (α := ℝ) n) (sq_nonneg ε)])
      (mul_le_mul_of_nonneg_right ih (sub_nonneg.mpr hu))

theorem smallEvidence (l w s : ℝ) (hw : 0 ≤ w)
    (hs : 0 < s) (h : w ≤ l^2) :
    (if 0 < l then w/l else 0) ≤ s + w/s := by
  split_ifs with hpos
  · rcases lt_or_ge l s with hh | hh
    · have hm : w/l ≤ l := (div_le_iff₀ hpos).mpr (by linarith)
      exact le_trans (le_trans hm hh.le) (le_add_of_nonneg_right (by positivity))
    · exact (div_le_div_of_nonneg_left hw hs hh).trans (le_add_of_nonneg_left hs.le)
  · positivity

/- Complete finite matrix version of the four-cycle estimate. -/
theorem matrixPurity (s : Finset ι) (t : Finset κ) (a b f : ι → κ → ℝ)
    (c : ℝ) (hc : 0 ≤ c)
    (ha : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ a i j)
    (hb : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ b i j)
    (hf : ∀ i ∈ s, ∀ j ∈ t, (f i j)^2 = a i j*b i j)
    (hHS : ∑ i ∈ s, ∑ j ∈ t, (a i j)^2 ≤ 1)
    (hop : ∀ v : κ → ℝ, ∑ i ∈ s, (∑ j ∈ t, b i j*v j)^2 ≤ c*(∑ j ∈ t, (v j)^2)) :
    (∑ i ∈ s, ∑ l ∈ s, (∑ j ∈ t, f i j*f l j)^2) ≤ c := by
  let K := fun i l => ∑ j ∈ t, b l j*a i j
  calc
    _ ≤ ∑ i ∈ s, ∑ l ∈ s, K i l*K l i := by
      refine sum_le_sum (fun i hi => sum_le_sum (fun l hl => ?_))
      exact sum_sq_le_sum_mul_sum_of_sq_le_mul t
        (fun j hj => mul_nonneg (hb l hl j hj) (ha i hi j hj))
        (fun j hj => mul_nonneg (hb i hi j hj) (ha l hl j hj))
        (fun j hj => by
          rw [mul_pow, hf i hi j hj, hf l hl j hj]
          exact le_of_eq (by ring))
    _ ≤ ∑ i ∈ s, ∑ l ∈ s, (K i l)^2 := crossTrace s K
    _ ≤ c := crossContraction s t a b c hHS hc hop

theorem normalizedPurity (s : Finset ι) (v : ι → ℝ) (α c : ℝ)
    (hα : 0 < α) (hv : ∑ i ∈ s, (v i)^4 ≤ c) :
    (∑ i ∈ s, (v i/Real.sqrt α)^4) ≤ c/α^2 := by
  have hs : (Real.sqrt α)^4 = α^2 := by
    rw [show (4 : ℕ) = 2*2 by rfl, pow_mul, Real.sq_sqrt hα.le]
  simp_rw [div_pow, hs, ← sum_div]
  exact div_le_div_of_nonneg_right hv (sq_nonneg α)

theorem signalGain (n z a v q η : ℝ) (hn : 1 < n)
    (h : a-v ≤ q) (hq : 0 ≤ q) (he : η*(n-1)=n*q-1)
    (hv : v ≤ z) :
    a-z-1/(n-1) ≤ η := by
  have hu : 0 < n-1 := by linarith
  have hlow : q-1/(n-1) ≤ η := by
    field_simp
    linarith
  linarith

theorem signDifference (m : ℝ) (h : |m| ≤ 1) :
    m^2/2 ≤ 1-Real.sqrt (1-m^2) ∧ 1-Real.sqrt (1-m^2) ≤ m^2 := by
  have hx : m^2 ≤ 1 := by nlinarith [sq_abs m, abs_nonneg m]
  have hs := Real.sq_sqrt (show 0 ≤ 1-m^2 by linarith)
  have hp := Real.sqrt_nonneg (1-m^2)
  constructor
  · nlinarith [sq_nonneg (1-Real.sqrt (1-m^2))]
  · nlinarith [sq_nonneg m, mul_nonneg hp (sq_nonneg m)]

theorem singleSign (m : ℝ) (h : |m| ≤ 1) : m^2 ≤ |m| := by
  nlinarith [sq_abs m, abs_nonneg m]

theorem transportCost (a b c u v x y : ℝ)
    (h : a ≤ x+c+y) (ha : u ≤ a) (hb : b ≤ Real.sqrt v) (hc : c ≤ b) :
    (u-Real.sqrt v)/2 ≤ (x+y)/2 := by linarith

theorem signCoupling {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (x y : E) (h : inner ℝ (x-y) y = 0) :
    ‖x-y‖^2 = ‖x‖^2 - ‖y‖^2 := by
  rw [inner_sub_left, real_inner_self_eq_norm_sq] at h
  rw [norm_sub_sq_real]
  linarith

theorem independentMatch (s : Finset ι) (w z : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hz : ∀ i ∈ s, |z i| ≤ 1) :
    |∑ i ∈ s, w i*z i| ≤ ∑ i ∈ s, w i := by
  refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun i hi => ?_)
  rw [abs_mul, abs_of_nonneg (hw i hi)]
  exact mul_le_of_le_one_right (hw i hi) (hz i hi)

theorem mixtureFinite (r l : ℝ) (hr : |r| ≤ l) (hl : 0 < l) : r^2/l ≤ l := by
  rw [div_le_iff₀ hl, ← pow_two]
  simpa using pow_le_pow_left₀ (abs_nonneg r) hr 2


/- Fixed-frame Wilson steps. -/
theorem fieldCost {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (x y : E) (hx : ‖x‖ = 1) (hy : ‖y‖ = 1) :
    1 - inner ℝ x y = ‖x-y‖^2/2 := by
  rw [norm_sub_sq_real, hx, hy]
  ring

theorem stepTriangle (s : Finset ι) (a b c : ι → ℝ) (β : ℝ) (hβ : 0 ≤ β) :
    β/2*(∑ i ∈ s, (a i-c i)^2) ≤
      2*(β/2*∑ i ∈ s, (a i-b i)^2) + 2*(β/2*∑ i ∈ s, (b i-c i)^2) := by
  have h : (∑ i ∈ s, (a i-c i)^2) ≤
      ∑ i ∈ s, (2*(a i-b i)^2+2*(b i-c i)^2) :=
    sum_le_sum fun i _ => by nlinarith [sq_nonneg (a i+c i-2*b i)]
  rw [sum_add_distrib, ← mul_sum, ← mul_sum] at h
  linarith [mul_le_mul_of_nonneg_left h hβ]

theorem endChange (x y a b c e : ℝ) (h : |x-y| ≤ e)
    (hl : |a| ≤ e) (hr : |b| ≤ e) :
    |(x+(a+b)/2+c) - (y+c)| ≤ 2*e := by
  rw [abs_le] at h hl hr ⊢
  constructor <;> linarith

theorem obstructionCost (x y z a b c e w : ℝ)
    (ha : |x-a| ≤ 2*e) (hb : |y-b| ≤ 2*e) (hc : |z-c| ≤ 2*e)
    (hd : x ≤ 2*y+2*z) (hw : w ≤ a-2*b-2*c) :
    w/10 ≤ e := by
  rw [abs_le] at ha hb hc
  linarith

theorem softSignExcess (p u : ℝ) (h : 2*u ≤ p) : p ≤ 2*|p-u| := by
  linarith [le_abs_self (p-u)]

theorem recoveredMass (p q a : ℝ) (hp : q ≤ 1/2)
    (ha : 0 ≤ a) (hq : p ≤ a*q) : p ≤ a*(1-q) := by
  nlinarith [mul_le_mul_of_nonneg_left hp ha]


theorem centeredDecision (n p c f e : ℝ) (hn : 1 < n)
    (h : p-e ≤ c-f) (hf : f ≤ e) :
    p-(1+2/(n-1))*e ≤ c-(n+1)/(n-1)*f := by
  have h0 : 0 < n-1 := by linarith
  field_simp
  linarith [mul_le_mul_of_nonneg_left h h0.le]

theorem centeredSlot (n s : ℝ) (hn : 1 < n) :
    (2*(s-1/n)-(1-1/n))/(1-1/n) = s-(n+1)/(n-1)*(1-s) := by
  have hx : 0 < n := by linarith
  have hy : 0 < n-1 := by linarith
  have hz : 0 < 1-1/n := by field_simp; linarith
  field_simp
  ring

end Near229

#print axioms Near229.twoFactors
#print axioms Near229.trimMarkov
#print axioms Near229.tensorFactor
#print axioms Near229.packBounds
#print axioms Near229.schurCut
#print axioms Near229.schurEntry
#print axioms Near229.cutNormalization
#print axioms Near229.fiberCauchy
#print axioms Near229.gapSlice
#print axioms Near229.averageRank
#print axioms Near229.mergeWrong
#print axioms Near229.overlapLoss
#print axioms Near229.rootOverlap
#print axioms Near229.rootAdd
#print axioms Near229.unionSqrt
#print axioms Near229.variational
#print axioms Near229.quadraticWitness
#print axioms Near229.decisionBound
#print axioms Near229.geometricTrim
#print axioms Near229.onGeometricMask
#print axioms Near229.geometricInterpolation
#print axioms Near229.fractionalNorm
#print axioms Near229.centeredRow
#print axioms Near229.relativeGain
#print axioms Near229.matrixOrbits
#print axioms Near229.centeredAction
#print axioms Near229.scalarCompression
#print axioms Near229.mapToTrace
#print axioms Near229.boundedAssembly
#print axioms Near229.assemblyCost
#print axioms Near229.centeredProjection
#print axioms Near229.dualProjection
#print axioms Near229.scoreClipped
#print axioms Near229.scoreCapacity
#print axioms Near229.scoreMax
#print axioms Near229.omissionExpand
#print axioms Near229.concentratedOmissions
#print axioms Near229.spreadOmissions
#print axioms Near229.energyGap
#print axioms Near229.commonGap
#print axioms Near229.twoLawCost
#print axioms Near229.alternateCycle
#print axioms Near229.crossTrace
#print axioms Near229.crossContraction
#print axioms Near229.purityRank
#print axioms Near229.puritySynthesis
#print axioms Near229.scaledLoss
#print axioms Near229.optimizeLoss
#print axioms Near229.factorialMoment
#print axioms Near229.fixedFraction
#print axioms Near229.lossLower
#print axioms Near229.scaleTrace
#print axioms Near229.lazySpectrum
#print axioms Near229.walshFour
#print axioms Near229.noReset
#print axioms Near229.smallEvidence
#print axioms Near229.matrixPurity
#print axioms Near229.normalizedPurity
#print axioms Near229.signalGain
#print axioms Near229.signDifference
#print axioms Near229.singleSign
#print axioms Near229.transportCost
#print axioms Near229.signCoupling
#print axioms Near229.independentMatch
#print axioms Near229.mixtureFinite
#print axioms Near229.fieldCost
#print axioms Near229.stepTriangle
#print axioms Near229.endChange
#print axioms Near229.obstructionCost
#print axioms Near229.softSignExcess
#print axioms Near229.recoveredMass
#print axioms Near229.centeredDecision
#print axioms Near229.centeredSlot
