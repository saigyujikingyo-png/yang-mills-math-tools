import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset

/- Finite identities for NRW. The continuum statements are in the manuscript. -/
noncomputable section
namespace Narrow258
open Finset
variable {α β : Type*}
variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}

/- NRW3. The terms are entropies of the indicated nested reports. -/
theorem chainTrim (ha hb hc hd he hf hg hh : ℝ) :
    hc + hd - he - hh =
    (ha + hb - hf - hh) + (hc + hf - hg - ha) +
    (hd + hg - he - hb) := by ring

theorem addWall (h1 : a ≤ b + c) (h2 : c ≤ d) (h3 : d ≤ e) :
    a ≤ b + e := by linarith

/- NRW4–5. One coordinate face of the contraction in the z direction. -/
theorem cartanFace (hc : (a-b) - (x-y) + (u-v) = 0) :
    x-y-(u-v) = a-b := by linarith

theorem cutoffProduct (c cx cy a ax b by' : ℝ) :
    (cx*ax-c*a)-(cy*by'-c*b) =
    c*((ax-a)-(by'-b))+(cx-c)*ax-(cy-c)*by' := by ring

theorem weightedShift [Fintype α] (σ : Equiv.Perm α) (χ g : α → ℝ) :
    ∑ i, χ i * (g (σ i)-g i)^2 =
    (∑ i, (χ (σ.symm i)-χ i)*(g i)^2) -
       2*(∑ i, χ i*g i*(g (σ i)-g i)) := by
  have hs := Equiv.sum_comp σ (fun i => χ (σ.symm i)*(g i)^2)
  simp only [Equiv.symm_apply_apply] at hs
  calc
    _ = (∑ i, χ i*(g (σ i))^2) - (∑ i, χ i*(g i)^2) -
          2*(∑ i, χ i*g i*(g (σ i)-g i)) := by
            rw [← sum_sub_distrib, mul_sum, ← sum_sub_distrib]
            apply sum_congr rfl
            intro i _
            ring
    _ = _ := by
            rw [hs, ← sum_sub_distrib]
            simp only [sub_mul]

theorem energyEstimate (hshift : a = b-2*c) (h1 : b ≤ e) (h2 : -e ≤ c) :
    a ≤ 3*e := by linarith

theorem lineMeanSq (I : Finset α) (f : α → ℝ) :
    (∑ i ∈ I, f i)^2 ≤ (I.card : ℝ) * ∑ i ∈ I, (f i)^2 := by
  simpa using sum_mul_sq_le_sq_mul_sq I (fun _ => (1 : ℝ)) f

theorem linePin (I : Finset α) (v : α → ℝ) (x : ℝ) :
    (I.card : ℝ)*x^2 ≤ 2*(∑ i ∈ I, (v i)^2) + 2*(∑ i ∈ I, (x-v i)^2) := by
  have h := sum_le_sum (s := I) (f := fun _ => x^2)
    (g := fun i => 2*(v i)^2+2*(x-v i)^2)
    (fun i _ => by nlinarith [sq_nonneg (x-2*v i)])
  simpa only [sum_const, nsmul_eq_mul, sum_add_distrib, ← mul_sum] using h

theorem lineBalance (hr : 0 < r) (hn : 0 < n) (h : n^2 ≤ r)
    (hc : 0 ≤ c) (hx : n*x^2 ≤ c+c*n^2/r) : x^2 ≤ 2*c/n := by
  have hq : c*n^2/r ≤ c := by
    rw [div_le_iff₀ hr]
    exact mul_le_mul_of_nonneg_left h hc
  rw [le_div_iff₀ hn]
  linarith

/- NRW6–11. Orthogonality, row errors, and the dual tests on K. -/
theorem orthogonalSum (I : Finset α) (v w : α → ℝ)
    (ho : ∑ i ∈ I, v i*w i = 0) :
    ∑ i ∈ I, (v i+w i)^2 = (∑ i ∈ I, v i^2)+(∑ i ∈ I, w i^2) := by
  have hs : (∑ i ∈ I, (v i+w i)^2) =
      ∑ i ∈ I, (v i^2+w i^2+2*(v i*w i)) := by
    apply sum_congr rfl
    intro i _
    ring
  rw [hs, sum_add_distrib, sum_add_distrib, ← mul_sum, ho]
  ring

theorem largerSupport (hsmall : r = a+b) (hbig : s = c+b)
    (h : c ≤ a) : s ≤ r := by linarith

theorem normalEquations (I : Finset α) (v w z : α → ℝ)
    (ho : ∑ i ∈ I, v i*(w i-z i) = 0) :
    (∑ i ∈ I, v i*w i) = ∑ i ∈ I, v i*z i := by
  simp only [mul_sub, sum_sub_distrib] at ho
  exact sub_eq_zero.mp ho

theorem rowError (I : Finset α) (u v : α → ℝ)
    (h : ∑ i ∈ I, (u i-v i)^2 ≤ e) (f : α → ℝ) :
    (∑ i ∈ I, (u i-v i)*f i)^2 ≤ e*∑ i ∈ I, f i^2 := by
  exact (sum_mul_sq_le_sq_mul_sq I (fun i => u i-v i) f).trans
    (mul_le_mul_of_nonneg_right h (by positivity))

theorem frameLower (h : a ≤ b*c) (hb : 0 < b) : a/b ≤ c := by
  rw [div_le_iff₀ hb, mul_comm c]
  exact h

/- NRW12–18. Stereographic coordinates and the cost of a block. -/
theorem unitSphere (ht : 0 ≤ t) :
    ((1-t)/(1+t))^2+4*t/(1+t)^2=1 := by
  field_simp
  ring

theorem stereographicInverse (ht : 0 ≤ t) :
    (2*x/(1+t))/(1+(1-t)/(1+t)) = x := by
  have h : 1+(1-t)/(1+t) = 2/(1+t) := by
    field_simp
    ring
  rw [h]
  field_simp

theorem varianceError (I : Finset α) (f : α → ℝ)
    (m : α → α → ℝ) (h : ∀ i ∈ I, ∀ j ∈ I, |m i j| ≤ e) :
    ∑ i ∈ I, ∑ j ∈ I, |f i*f j*m i j| ≤ (∑ i ∈ I, |f i|)^2 * e := by
  rw [sq, sum_mul, sum_mul]
  apply sum_le_sum
  intro i hi
  rw [mul_sum, sum_mul]
  apply sum_le_sum
  intro j hj
  rw [abs_mul, abs_mul]
  exact mul_le_mul_of_nonneg_left (h _ hi _ hj) (by positivity)

theorem threeErrors (x y z : ℝ) :
    (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (y-z), sq_nonneg (x-z)]

theorem stripeCost (ha : a ≤ n*x) (hb : b ≤ m*y)
    (hm : m ≤ n*t) (hy : 0 ≤ y) :
    a+b ≤ n*(x+t*y) := by
  linarith [mul_le_mul_of_nonneg_right hm hy]

theorem gaussianWeight (h : 2*d ≤ a/b) (hb : 0 < b)
    (h' : a ≤ c*b) : d ≤ c/2 := by
  have := (div_le_iff₀ hb).mpr h'
  linarith


/- NRW22–29. Flag costs, conditional normalizations, and recurrences. -/
theorem entropySplit (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    Real.log (a/b) = Real.log (a/c)+Real.log (c/b) := by
  rw [Real.log_div ha.ne' hb.ne', Real.log_div ha.ne' hc.ne',
    Real.log_div hc.ne' hb.ne']
  ring

theorem restrictedPenalty (ha : 0 < a) (hb : 0 < b)
    (hp : 0 < p) :
    a*Real.log ((a/p)/b) = a*Real.log (a/b) - a*Real.log p := by
  rw [Real.log_div (div_pos ha hp).ne' hb.ne', Real.log_div ha.ne' hp.ne',
    Real.log_div ha.ne' hb.ne']
  ring

theorem averageKernel (I : Finset α) (p f : α → ℝ)
    (hp : ∀ i ∈ I, 0 ≤ p i) (hs : ∑ i ∈ I, p i = 1)
    (hf : ∀ i ∈ I, a ≤ b*f i) :
    a ≤ b*(∑ i ∈ I, p i*f i) := by
  calc
    a = ∑ i ∈ I, p i*a := by rw [← sum_mul, hs, one_mul]
    _ ≤ ∑ i ∈ I, p i*(b*f i) := by
          exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (hf i hi) (hp i hi))
    _ = _ := by
          rw [mul_sum]
          apply sum_congr rfl
          intro i _
          ring

theorem goodBad (hi : i ≤ h+x+y) (hx : x ≤ d+e) (hy : y ≤ d+h+b*p) :
    i ≤ 2*d+2*h+b*p+e := by linarith

theorem weightMargin (hb : 0 < b) (hp : 0 < p) (h : 2*p^2*x ≤ 1) :
    b*p*x ≤ b/(2*p) := by
  rw [le_div_iff₀ (by positivity : 0 < 2*p)]
  linarith [mul_le_mul_of_nonneg_left h hb.le]

theorem shellChain (hs : 0 < s) :
    (r/s)^3*(s/t)^3 = (r/t)^3 := by
  rw [← mul_pow]
  congr 1
  field_simp

theorem recurse (x c e : ℝ) (n : ℕ)
    (h : x ≤ e + c * ∑ i ∈ range n, e*(1+c)^i) :
    x ≤ e*(1+c)^n := by
  have hs : e + c*(∑ i ∈ range n, e*(1+c)^i) = e*(1+c)^n := by
    clear h
    induction n with
    | zero => simp
    | succ n ih =>
      rw [sum_range_succ, mul_add, ← add_assoc, ih, pow_succ]
      ring
  exact h.trans_eq hs

theorem disjointMove (ha : 0 ≤ a) (hb : 0 < b) (he : x ≤ a)
    (h : 6*(a+b) < d) :
    x+4*a+4*b < d := by linarith

/- NRW30–35. Moving both full conditioning columns. -/
theorem conditionalJoin (h : x = a+b-c) (hc : 0 ≤ c) : x ≤ a+b := by
  linarith

theorem shrinkRows (hi : q*i = a+b-c) (hj : q*j = d+e-f)
    (hd : 0 ≤ d) (h : f ≤ c) :
    q*(i-j) ≤ a+b-e := by linarith

theorem tcConditional (h : t = a+b-c) (hc : 0 ≤ c) (hb : b ≤ e) :
    t ≤ a+e := by linarith

theorem widthTranslate (f : ℕ → ℝ) (n r : ℕ) :
    (∑ i ∈ range n, (f (r+i)-f i)) =
    (∑ i ∈ range r, (f (n+i)-f i)) := by
  have a := Finset.sum_range_add f r n
  have b := Finset.sum_range_add f n r
  rw [Nat.add_comm n r] at b
  rw [sum_sub_distrib, sum_sub_distrib]
  linarith

theorem widthBound (f : ℕ → ℝ) (n r : ℕ)
    (hf : ∀ i, 0 ≤ f i) (hg : ∀ i, f i ≤ x) :
    (∑ i ∈ range n, (f (r+i)-f i)) ≤ (r : ℝ)*x := by
  rw [widthTranslate]
  calc
    _ ≤ ∑ _i ∈ range r, x := by
      apply sum_le_sum
      intro i _
      linarith [hf i, hg (n+i)]
    _ = _ := by simp

theorem averagedCost (hn : 0 < n) (hq : 0 < q)
    (h : n*q*(x-y) ≤ n*a+r*(q*b+c)) :
    x-y ≤ a/q+(r/n)*b+(r/n)*(c/q) := by
  have ht := (le_div_iff₀ (mul_pos hq hn)).mpr (show (x-y)*(q*n) ≤
      n*a+r*(q*b+c) by linarith)
  apply ht.trans_eq
  field_simp
  ring

theorem twoPowers (hn : 0 < n) (hr : 0 < r) :
    (r/n)*(n/r)^3 = (n/r)^2 := by field_simp

theorem thickCost (hk : 0 < k) (hr : 0 < r) :
    (r/k)*(k^3/(k/r)) = k*r^2 := by field_simp

/- NRW36–40. Projected likelihoods and errors before selection. -/
theorem anchorEvent (I : Finset α) (p f g : α → ℝ)
    (hc : 0 ≤ c) (hp : ∀ i ∈ I, 0 ≤ p i) (hf : ∀ i ∈ I, f i ≤ b)
    (hg : ∀ i ∈ I, b ≤ c*g i) (h : ∑ i ∈ I, p i*g i ≤ 1) :
    (∑ i ∈ I, p i*f i) ≤ c := by
  calc
    _ ≤ ∑ i ∈ I, p i*(c*g i) := by
      exact sum_le_sum (fun i hi =>
        mul_le_mul_of_nonneg_left ((hf i hi).trans (hg i hi)) (hp i hi))
    _ = c*∑ i ∈ I, p i*g i := by
      rw [mul_sum]
      apply sum_congr rfl
      intro i _
      ring
    _ ≤ c := by simpa using mul_le_mul_of_nonneg_left h hc

theorem projectedRatio (ha : 0 < a) (hb : 0 < b) :
    a*(c/(a/b)) = b*c := by field_simp

theorem fourTerm (ha : a ≤ t) (hb : b ≤ t) (hc : -t ≤ c) (hd : -t ≤ d) :
    a+b-c-d ≤ 4*t := by linarith

theorem swapBound (hx : h ≤ x) (hy : h ≤ y) (hz : h ≤ z) (hw : h ≤ w)
    (hh : 0 ≤ h) : h^4 ≤ x*y*(z*w) := by
  have h1 := mul_le_mul hx hy hh (hh.trans hx)
  have h2 := mul_le_mul hz hw hh (hh.trans hz)
  have h0 := mul_nonneg hh hh
  calc
    _ = (h*h)*(h*h) := by ring
    _ ≤ _ := mul_le_mul h1 h2 h0 (h0.trans h1)

theorem privateBudget (hb : 0 < b) (hk : 0 < k)
    (hnk : k^3 ≤ n) (hp : 0 ≤ p) (h : p*n ≤ r*k^2/b) :
    p ≤ r/(k*b) := by
  have h1 := mul_le_mul_of_nonneg_left hnk hp
  have h2 : p*k^3*b ≤ r*k^2 := (le_div_iff₀ hb).mp (h1.trans h)
  rw [le_div_iff₀ (mul_pos hk hb)]
  apply le_of_mul_le_mul_right _ (pow_pos hk 2)
  linarith

end Narrow258

#print axioms Narrow258.chainTrim
#print axioms Narrow258.addWall
#print axioms Narrow258.cartanFace
#print axioms Narrow258.cutoffProduct
#print axioms Narrow258.weightedShift
#print axioms Narrow258.energyEstimate
#print axioms Narrow258.lineMeanSq
#print axioms Narrow258.linePin
#print axioms Narrow258.lineBalance
#print axioms Narrow258.orthogonalSum
#print axioms Narrow258.largerSupport
#print axioms Narrow258.normalEquations
#print axioms Narrow258.rowError
#print axioms Narrow258.frameLower
#print axioms Narrow258.unitSphere
#print axioms Narrow258.stereographicInverse
#print axioms Narrow258.varianceError
#print axioms Narrow258.threeErrors
#print axioms Narrow258.stripeCost
#print axioms Narrow258.gaussianWeight
#print axioms Narrow258.entropySplit
#print axioms Narrow258.restrictedPenalty
#print axioms Narrow258.averageKernel
#print axioms Narrow258.goodBad
#print axioms Narrow258.weightMargin
#print axioms Narrow258.shellChain
#print axioms Narrow258.recurse
#print axioms Narrow258.disjointMove
#print axioms Narrow258.conditionalJoin
#print axioms Narrow258.shrinkRows
#print axioms Narrow258.tcConditional
#print axioms Narrow258.widthTranslate
#print axioms Narrow258.widthBound
#print axioms Narrow258.averagedCost
#print axioms Narrow258.twoPowers
#print axioms Narrow258.thickCost
#print axioms Narrow258.anchorEvent
#print axioms Narrow258.projectedRatio
#print axioms Narrow258.fourTerm
#print axioms Narrow258.swapBound
#print axioms Narrow258.privateBudget
