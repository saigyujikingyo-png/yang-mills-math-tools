import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset

/- COL. Finite entropy identities and deterministic estimates only. -/
noncomputable section
namespace Collars259
open Finset
variable {α γ : Type*}
variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}

/- Moving conditions and revealing the two collars. -/
theorem expandSide (ha : a = b+c) (hc : 0 ≤ c) : b ≤ a := by linarith

theorem chainBound (I : Finset α) (f g : α → ℝ)
    (hf : ∀ i ∈ I, f i ≤ g i) (hg : ∀ i ∈ I, g i ≤ b) :
    ∑ i ∈ I, f i ≤ (I.card : ℝ)*b := by
  simpa using sum_le_sum (s := I) (f := f) (g := fun _ => b)
    (fun i hi => (hf i hi).trans (hg i hi))

theorem chainSplit (hs hsf hsab hab haf hall : ℝ) :
    hab + hsab - hs - hall =
      (hsf + hsab - hs - haf) + (hab + haf - hsf - hall) := by ring

theorem twoCollars (hk hx hy hxy hkb hxb hyb hxyb : ℝ) :
    (hx + hyb - hk - hxyb) + (hy + hxb - hk - hxyb) =
    (hxy + hkb - hk - hxyb) + (hx + hy - hk - hxy) +
    (hxb + hyb - hkb - hxyb) := by ring

theorem gapPair (hu hv huv hall huvx huvy : ℝ) :
    hu + hv - huv = hu + hv - hall +
      (hall-huvy) + (hall-huvx) + (huvx+huvy-huv-hall) := by ring

theorem cancelGaps (ha : a ≤ b+c) (hb : b = u+v)
    (hx : x+y = c+v+w) (hw : 0 ≤ w) : a ≤ u+x+y := by linarith

/- Balancing, including an odd period. -/
theorem slideOne (f : ℕ → ℝ)
    (hf : Antitone (fun i => f (i+1) - f i)) (a b : ℕ) (hle : a ≤ b) :
    f a + f (b+1) ≤ f (a+1) + f b := by
  have := hf hle
  dsimp only at this
  linarith

theorem slideMany (f : ℕ → ℝ)
    (hf : Antitone (fun i => f (i+1) - f i)) (a b t : ℕ)
    (hle : a+t ≤ b) : f a + f (b+t) ≤ f (a+t) + f b := by
  induction t generalizing a with
  | zero => simp
  | succ t ih =>
    rw [← Nat.add_assoc]
    have ha : a ≤ b+t := by omega
    have h := ih (a+1) (by omega)
    rw [show a+t.succ = a+1+t by omega]
    exact (slideOne f hf a (b+t) ha).trans h

theorem balancedFloor (f : ℕ → ℝ)
    (hf : Antitone (fun i => f (i+1) - f i)) (a b : ℕ) (hle : a ≤ b) :
    f a + f b ≤ f ((a+b)/2) + f ((a+b+1)/2) := by
  let t := (a+b)/2-a
  let u := (a+b+1)/2
  have h := slideMany f hf a u t (by dsimp [u,t]; omega)
  rw [show u+t = b by dsimp [u,t]; omega,
      show a+t = (a+b)/2 by dsimp [t]; omega] at h
  exact h

theorem balancedCut (h1 : a ≤ b+c+d) (h2 : b ≤ u)
    (h3 : u+v = s) (h4 : 0 ≤ v) (h5 : s ≤ t) : a ≤ t+c+d := by linarith

/- Local axial test, line averaging and boundary summation. -/
theorem secondShift (h1 : x = b-a) (h2 : y = a-c) :
    x-y = b+c-2*a := by linarith

theorem squareShift : b^2*y-a^2*x = a^2*(y-x)+(b-a)*(b+a)*y := by ring

theorem cutoffCost (hu : 0 ≤ u) (hx : |b-a| ≤ u) :
    |b^2-a^2| ≤ u*(2*|a|+u) := by
  have h : |b+a| ≤ 2*|a|+u := by
    rw [show b+a = (b-a)+2*a by ring]
    have := abs_add_le (b-a) (2*a)
    rw [abs_mul, abs_of_pos (by norm_num : (0:ℝ)<2)] at this
    linarith
  rw [show b^2-a^2 = (b-a)*(b+a) by ring, abs_mul]
  exact mul_le_mul hx h (abs_nonneg _) hu

theorem absorbGradient (h : x^2 ≤ a*x + b) : x^2 ≤ a^2+2*b := by
  nlinarith [sq_nonneg (x-a)]

theorem lineCauchy (I : Finset α) (f : α → ℝ) :
    (∑ i ∈ I, f i)^2 ≤ (I.card : ℝ)*∑ i ∈ I, (f i)^2 := by
  simpa using sum_mul_sq_le_sq_mul_sq I (fun _ => (1:ℝ)) f

theorem lineAverage (I : Finset α) (f : α → ℝ)
    (h : ∀ i ∈ I, (x-f i)^2 ≤ u) (he : ∑ i ∈ I, (f i)^2 ≤ v) :
    (I.card : ℝ)*x^2 ≤ 2*v+2*I.card*u := by
  have hs := sum_le_sum (s := I) (f := fun _ => x^2)
    (g := fun i => 2*(f i)^2+2*u)
    (fun i hi => by nlinarith [h i hi, sq_nonneg (x-2*f i)])
  simp only [sum_const, nsmul_eq_mul, sum_add_distrib, ← mul_sum] at hs
  linarith

theorem rowProjection (h : a ≤ b) (h1 : b^2 ≤ u) (ha : 0 ≤ a) :
    a^2 ≤ u := by nlinarith

/- Reading the grid, controlling the two incidence sums and the score. -/
theorem anchorCharge (hs : s = b-4*h) :
    3*b/2-3*s/2 = 6*h := by linarith

theorem compareKernel (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) :
    Real.log (p/q) = Real.log (p/r)+Real.log (r/q) := by
  rw [Real.log_div hp.ne' hq.ne', Real.log_div hp.ne' hr.ne',
      Real.log_div hr.ne' hq.ne']
  ring

theorem incidenceBound (I : Finset α) (J : Finset γ)
    (a : α → γ → ℝ) (x : γ → ℝ)
    (hr : ∀ i ∈ I, ∑ j ∈ J, |a i j| ≤ r)
    (hc : ∀ j ∈ J, ∑ i ∈ I, |a i j| ≤ c)
    (hr0 : 0 ≤ r) :
    ∑ i ∈ I, (∑ j ∈ J, a i j * x j)^2 ≤ r*c*∑ j ∈ J, x j^2 := by
  calc
    _ ≤ ∑ i ∈ I, r*(∑ j ∈ J, |a i j| * x j^2) := by
      apply sum_le_sum
      intro i hi
      let b := fun j => Real.sqrt |a i j|
      have hsq (j) : b j ^ 2 = |a i j| := Real.sq_sqrt (abs_nonneg _)
      have h := sum_mul_sq_le_sq_mul_sq J b (fun j => b j * |x j|)
      simp only [mul_pow, hsq, sq_abs, ← mul_assoc, ← sq] at h
      apply le_trans _ (h.trans (mul_le_mul_of_nonneg_right (hr i hi) (by positivity)))
      have h' := abs_sum_le_sum_abs (fun j => a i j * x j) J
      simp only [abs_mul] at h'
      nlinarith [abs_nonneg (∑ j ∈ J, a i j*x j), sq_abs (∑ j ∈ J, a i j*x j)]
    _ ≤ _ := by
      rw [← mul_sum, sum_comm, mul_assoc]
      apply mul_le_mul_of_nonneg_left _ hr0
      rw [mul_sum]
      apply sum_le_sum
      intro j hj
      rw [← sum_mul]
      exact mul_le_mul_of_nonneg_right (hc j hj) (sq_nonneg _)

theorem dualTest (ha : a ≤ b*c) (hb : 0 < b) : a/b ≤ c := by
  rw [div_le_iff₀ hb, mul_comm c]
  exact ha

theorem fourErrors :
    (a+b+c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (a-c), sq_nonneg (a-d),
    sq_nonneg (b-c), sq_nonneg (b-d), sq_nonneg (c-d)]

theorem blockSum (I : Finset α) (f v : α → ℝ)
    (hf : ∀ i ∈ I, f i ≤ a * v i + b) (he : ∑ i ∈ I, v i ≤ e) (ha : 0 ≤ a) :
    ∑ i ∈ I, f i ≤ a*e + I.card*b := by
  have h := sum_le_sum hf
  rw [sum_add_distrib, ← mul_sum, sum_const, nsmul_eq_mul] at h
  linarith [mul_le_mul_of_nonneg_left he ha]

theorem factorCost :
    h^4*h*(h^4*x + y + z) = h^9*x + h^5*(y+z) := by ring

theorem scalePowers (ht : 1 ≤ t) :
    (t^9*t^2 = (t^11 : ℝ)) ∧
    (t^5*(t^11)^5*t^2 ≤ (t^11)^6) ∧
    (t^5*(t^11)^28*t^2 ≤ (t^11)^240) := by
  constructor
  · ring
  constructor
  · rw [← pow_mul, ← pow_mul, ← pow_add, ← pow_add]
    exact pow_le_pow_right₀ ht (by decide)
  · rw [← pow_mul, ← pow_mul, ← pow_add, ← pow_add]
    exact pow_le_pow_right₀ ht (by decide)

/- Simultaneous choices on a cycle of blocks. -/
theorem guardInsert (h1 : a+b = c+d) (h2 : 0 ≤ b) (h3 : c ≤ e) :
    a ≤ e+d := by linarith

theorem triangleClose (hi hj hk hij hik hjk hijk : ℝ) :
    (hij + hik - hi - hijk) - (hj + hk - hjk) =
      (hij + hjk - hj - hijk) - (hi + hk - hik) := by ring

theorem terminalTerm (a b c d : ℝ) :
    (a-b)-(c-d) = (a-c)-(b-d) := by ring

theorem anchorCompare (h1 : a = u+x-y) (h2 : b = u+v-w)
    (hv : -v ≤ t) (hy : -y ≤ s) : a ≤ b+w+x+t+s := by linarith

theorem negativeSum (I : Finset α) (f : α → ℝ)
    (h : ∀ i ∈ I, -f i ≤ t) : -(∑ i ∈ I, f i) ≤ I.card*t := by
  rw [← sum_neg_distrib]
  simpa using sum_le_sum (s := I) (f := fun i => -f i) (g := fun _ => t) h

theorem conditionalProduct (ha hb hs hab qa qb qs qab : ℝ)
    (hq : qab+qs = qa+qb) :
    hab+hs-ha-hb = (hab-qab)+(hs-qs)-(ha-qa)-(hb-qb) := by linarith

theorem projectionCost (hi : i = a+s-b-c) (hs : s-a ≤ t)
    (hb : -b ≤ t) (hc : -c ≤ t) : i ≤ 2*a+3*t := by linarith

theorem projectIntegral (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    a*((b/c)/(a/c)) = b := by field_simp

theorem tailUnion (h1 : a ≤ b+c) (h2 : b ≤ u) (h3 : c ≤ v) :
    a ≤ u+v := by linarith

theorem tiltTransfer (hi : i = a+x+y-z-w)
    (hx : x ≤ m+t) (hy : y ≤ m+t) (hz : -z ≤ t) (hw : -w ≤ t) :
    i ≤ a+2*m+4*t := by linarith



theorem permutationFlux [Fintype α] (σ : Equiv.Perm α) (g w : α → ℝ) :
    ∑ i, w i ^2 * g i * (g (σ i) - 2*g i + g (σ.symm i)) =
    -(∑ i, w i ^2 * (g (σ i)-g i)^2) -
    ∑ i, (w (σ i)^2-w i^2)*g (σ i)*(g (σ i)-g i) := by
  have hs := Equiv.sum_comp σ
    (fun i => w i ^2*g i*(g i-g (σ.symm i)))
  simp only [Equiv.symm_apply_apply] at hs
  calc
    _ = (∑ i, w i^2*g i*(g (σ i)-g i)) -
        ∑ i, w i^2*g i*(g i-g (σ.symm i)) := by
          rw [← sum_sub_distrib]
          apply sum_congr rfl
          intro i _
          ring
    _ = _ := by
          rw [← hs, ← sum_sub_distrib, ← sum_neg_distrib, ← sum_sub_distrib]
          apply sum_congr rfl
          intro i _
          ring

theorem pivotSign (h : 0 < a) (g : 0 < b) :
    Real.exp (-(Real.log (a/b))) = b/a := by
  rw [Real.exp_neg, Real.exp_log (div_pos h g), inv_div]

theorem guardedDensity (i l t v : ℝ) (h : i ≤ 2*l+3*t) (hlt : l ≤ v) :
    i ≤ 2*v+3*t := by linarith

end Collars259

#print axioms Collars259.expandSide
#print axioms Collars259.chainBound
#print axioms Collars259.chainSplit
#print axioms Collars259.twoCollars
#print axioms Collars259.gapPair
#print axioms Collars259.cancelGaps
#print axioms Collars259.slideOne
#print axioms Collars259.slideMany
#print axioms Collars259.balancedFloor
#print axioms Collars259.balancedCut
#print axioms Collars259.secondShift
#print axioms Collars259.squareShift
#print axioms Collars259.cutoffCost
#print axioms Collars259.absorbGradient
#print axioms Collars259.lineCauchy
#print axioms Collars259.lineAverage
#print axioms Collars259.rowProjection
#print axioms Collars259.anchorCharge
#print axioms Collars259.compareKernel
#print axioms Collars259.incidenceBound
#print axioms Collars259.dualTest
#print axioms Collars259.fourErrors
#print axioms Collars259.blockSum
#print axioms Collars259.factorCost
#print axioms Collars259.scalePowers
#print axioms Collars259.guardInsert
#print axioms Collars259.triangleClose
#print axioms Collars259.terminalTerm
#print axioms Collars259.anchorCompare
#print axioms Collars259.negativeSum
#print axioms Collars259.conditionalProduct
#print axioms Collars259.projectionCost
#print axioms Collars259.projectIntegral
#print axioms Collars259.tailUnion
#print axioms Collars259.tiltTransfer
#print axioms Collars259.permutationFlux
#print axioms Collars259.pivotSign
#print axioms Collars259.guardedDensity
