import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Exact finite components of NH4–32. -/
noncomputable section
namespace Holonomy180
open Finset

theorem empiricalExponent (t : ℝ) :
    t/128*t - 17*(t/128)^2 - t^2/256 = 47*t^2/16384 := by ring

theorem densityChange (a b t : ℝ) (h : t^2 ≤ 1) :
    b^2*t^2 ≤ 2*a^2*t^2 + 2*(a-b)^2 := by
  nlinarith [sq_nonneg ((2*a-b)*t), mul_nonneg (sq_nonneg (a-b)) (sub_nonneg.mpr h)]

theorem productSums {ι : Type*} (s : Finset ι) (a b : ι → ℝ) :
    (∑ z ∈ s ×ˢ s, a z.1*b z.2) = (∑ i ∈ s, a i)*(∑ i ∈ s, b i) := by
  rw [sum_product, sum_mul]
  exact sum_congr rfl fun _ _ => by rw [mul_sum]

theorem centering {ι : Type*} (s : Finset ι) (p x : ι → ℝ) (m c : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hm : ∑ i ∈ s, p i*x i = m) :
    (∑ i ∈ s, p i*(x i-m)^2) + (m-c)^2 = ∑ i ∈ s, p i*(x i-c)^2 := by
  have he : (∑ i ∈ s, p i*(x i-c)^2) =
      (∑ i ∈ s, p i*(x i-m)^2) + 2*(m-c)*(∑ i ∈ s, p i*x i)
                     + (c^2-m^2)*(∑ i ∈ s, p i) := by
    rw [mul_sum, mul_sum, ← sum_add_distrib, ← sum_add_distrib]
    exact sum_congr rfl fun _ _ => by ring
  rw [he, hp, hm]
  ring

theorem halfProjection (s f g a b : ℝ) (hs : s^2 = 1) :
    (f + s*g)*(a + s*b)/4 = (f*a+g*b+s*(f*b+g*a))/4 := by
  nlinarith [congrArg (fun x : ℝ => x*g*b) hs]

theorem parityRectangle (a b c d : ℝ)
    (ha : a^2 = 1) (hb : b^2 = 1) (hc : c^2 = 1) (hd : d^2 = 1) :
    (a*b-c*d)^2 = 2*(1-a*b*c*d) := by
  rw [sub_sq, mul_pow, mul_pow, ha,hb,hc,hd]
  ring

def kernelEnergy {ι κ : Type*} (s : Finset ι) (t : Finset κ) (p : ι → ℝ)
    (x y : ι → κ → ℝ) : ℝ :=
  ∑ z ∈ s ×ˢ s, (p z.1*p z.2)*(∑ k ∈ t, x z.1 k*y z.2 k)^2

def moment {ι κ : Type*} (s : Finset ι) (p : ι → ℝ) (x : ι → κ → ℝ) (w : κ × κ) : ℝ :=
  ∑ i ∈ s, p i*x i w.1*x i w.2

theorem gramExpansion {ι κ : Type*} (s : Finset ι) (t : Finset κ) (p : ι → ℝ)
    (x y : ι → κ → ℝ) :
    kernelEnergy s t p x y = ∑ w ∈ t ×ˢ t, moment s p x w * moment s p y w := by
  unfold kernelEnergy moment
  calc
    _ = ∑ z ∈ s ×ˢ s, ∑ w ∈ t ×ˢ t,
          (p z.1*x z.1 w.1*x z.1 w.2) * (p z.2*y z.2 w.1*y z.2 w.2) := by
      apply sum_congr rfl
      intro z _
      rw [sq, ← productSums, mul_sum]
      exact sum_congr rfl fun _ _ => by ring
    _ = _ := by
      rw [sum_comm]
      exact sum_congr rfl fun w _ => productSums s
        (fun i => p i*x i w.1*x i w.2) (fun i => p i*y i w.1*y i w.2)

theorem gramBound {ι κ : Type*} (s : Finset ι) (t : Finset κ) (p : ι → ℝ)
    (x y : ι → κ → ℝ) :
    2*kernelEnergy s t p x y ≤ kernelEnergy s t p x x + kernelEnergy s t p y y := by
  rw [gramExpansion, gramExpansion, gramExpansion, mul_sum, ← sum_add_distrib]
  exact sum_le_sum fun w _ => by nlinarith [sq_nonneg (moment s p x w - moment s p y w)]

theorem gramDefect {ι κ : Type*} (s : Finset ι) (t : Finset κ) (p : ι → ℝ)
    (x y : ι → κ → ℝ) :
    kernelEnergy s t p x x + kernelEnergy s t p y y - 2*kernelEnergy s t p x y =
      ∑ w ∈ t ×ˢ t, (moment s p x w - moment s p y w)^2 := by
  rw [gramExpansion, gramExpansion, gramExpansion, mul_sum,
      ← sum_add_distrib, ← sum_sub_distrib]
  exact sum_congr rfl fun _ _ => by ring

theorem mixedOdd (a b c : ℝ) (hb : b^2 ≤ 1) :
    b^4 ≤ b^2*(a^2+c^2)/2 + max (b^2-|a*c|) 0 := by
  have h1 : |a*c| ≤ (a^2+c^2)/2 := by
    rw [abs_mul]
    nlinarith [sq_nonneg (|a|-|c|), sq_abs a, sq_abs c]
  have h2 := le_max_left (b^2-|a*c|) (0 : ℝ)
  have h3 := le_max_right (b^2-|a*c|) (0 : ℝ)
  have h4 := mul_le_mul_of_nonneg_left h1 (sq_nonneg b)
  have h5 := mul_le_mul_of_nonneg_left h2 (sq_nonneg b)
  nlinarith [mul_le_mul_of_nonneg_right hb h3]

theorem triangleParity (a b c : ℝ) :
    0 ≤ a*b ∨ 0 ≤ b*c ∨ 0 ≤ a*c := by
  by_contra! h
  have e : 0 < (a*b)*(b*c) := mul_pos_of_neg_of_neg h.1 h.2.1
  nlinarith [mul_nonpos_of_nonpos_of_nonneg h.2.2.le (sq_nonneg b)]

theorem simultaneousFlip (p : ℝ) :
    2*p*(1-p) = (1-(1-2*p)^2)/2 := by ring

theorem binaryCeiling (p : ℝ) : 2*p*(1-p) ≤ 1/2 := by
  nlinarith [sq_nonneg (1-2*p)]

theorem splitCost (r b : ℝ) (hr : r ≤ 1/2) (hb : b ≤ 1) :
    r ≤ (1-b)/2 + r*b := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hr) (sub_nonneg.mpr hb)]

theorem fourCost (r b h : ℝ) (hx : h ≤ 3/2 + 3*r) (hy : h ≤ 9/4)
    (hb : 0 ≤ b) (hu : b ≤ 1) :
    h ≤ 9/4 - 3*b/4 + 3*r*b := by
  nlinarith [mul_le_mul_of_nonneg_right hx hb, mul_le_mul_of_nonneg_right hy (sub_nonneg.mpr hu)]

theorem positivePosterior (q d e u : ℝ)
    (h : 0 ≤ q-2*d+e) (hd : u ≤ d) (he : e ≤ u) : u ≤ q := by linarith

theorem weightedLoss {ι : Type*} (s : Finset ι) (c p : ι → ℝ) :
    (∑ i ∈ s, c i*p i) - (∑ i ∈ s, c i*(p i)^2) =
      ∑ i ∈ s, c i*p i*(1-p i) := by
  rw [← sum_sub_distrib]
  exact sum_congr rfl fun _ _ => by ring

theorem thresholdCover (b u v h : ℝ) (hu : 0 ≤ u) (hb : 0 ≤ b)
    (h1 : 1-u ≤ v) (h2 : b ≤ h) :
    b ≤ h*u+b*v := by
  nlinarith [mul_le_mul_of_nonneg_right h2 hu, mul_le_mul_of_nonneg_left h1 hb]

theorem powerPrice (t : ℝ) (h : 0 ≤ t) (h' : t ≤ 1) (s : ℕ) :
    1-(1-t)^s ≤ s*t := by
  induction s with
  | zero => simp
  | succ s ih =>
    rw [pow_succ, Nat.cast_succ]
    have hu : (1-t)^s ≤ 1 := pow_le_one₀ (sub_nonneg.mpr h') (by linarith)
    nlinarith [mul_le_mul_of_nonneg_right hu h]

theorem integerResidual (t : ℝ) (h : 0 ≤ t) (h' : t ≤ 1) (s : ℕ) :
    (1-(1-t)^s)^2 ≤ s*t := by
  have hu : (1-t)^s ≤ 1 := pow_le_one₀ (sub_nonneg.mpr h') (by linarith)
  nlinarith [powerPrice t h h' s, pow_nonneg (sub_nonneg.mpr h') s]

theorem sevenAverage (x y : ℝ) :
    (7*x + (8*y-x))/14 = 3*x/7+4*y/7 := by ring

theorem heatConvexity (t : ℝ) :
    (1+3*t)*(1+3*t^3)-(1+3*t^2)^2 = 3*t*(1-t)^2 := by ring

theorem squareTransport {G : Type*} [AddCommGroup G] (a b c d : G) (h : a+b = c+d) :
    a-c = d-b := by
  rw [sub_eq_sub_iff_add_eq_add]
  exact h.trans (add_comm c d)

theorem cycleTransport {G : Type*} [AddCommGroup G] (a b c : G) :
    (a-b)+(b-c) = a-c := sub_add_sub_cancel a b c

theorem squaredPairs (p u v w x : ℝ) (h : u+v = p) (h' : w+x = 1-p) :
    1-(u^2+v^2+w^2+x^2) ≤ 1/2 + p*(1-p) := by
  have a : (u+v)^2 = p^2 := by rw [h]
  have b : (w+x)^2 = (1-p)^2 := by rw [h']
  nlinarith [sq_nonneg (u-v), sq_nonneg (w-x)]

theorem threeDiameter (d : ℝ) (h : 0 ≤ d) (h' : d ≤ 2) :
    2*d ≤ d*(4-d) := by
  nlinarith [mul_nonneg h (sub_nonneg.mpr h')]

theorem fourDiameter (d : ℝ) (h : 0 ≤ d) (h' : d ≤ 3) :
    d ≤ d*(4-d) := by
  nlinarith [mul_nonneg h (sub_nonneg.mpr h')]

theorem fourOrdinary (g d e : ℝ) (h : e ≤ 9*g/4) (h' : e ≤ 3*g/2+3*d) :
    e ≤ 18/5*((g+d)/2) := by linarith

theorem ordinarySharp :
    (9/4 : ℝ) = 18/5*(5/8) ∧ (9/4 : ℝ) = 3/2+3*(1/4) := by norm_num

theorem octetBound (g d e : ℝ) (h : e ≤ 3*g) (h' : e ≤ 3*g/2+9*d/2) :
    e ≤ 9/2*((g+d)/2) := by linarith

theorem sameBlockDifference {G : Type*} [AddCommGroup G] (a b c d : G)
    (hx : (a = c ∧ b ≠ d) ∨ (a ≠ c ∧ b = d)) : a-b ≠ c-d := by
  intro h
  rw [sub_eq_sub_iff_add_eq_add] at h
  rcases hx with ⟨h1,h2⟩|⟨h1,h2⟩
  · subst c
    exact h2 (add_left_cancel h).symm
  · subst d
    exact h1 (add_right_cancel h)

end Holonomy180

#print axioms Holonomy180.empiricalExponent
#print axioms Holonomy180.densityChange
#print axioms Holonomy180.productSums
#print axioms Holonomy180.centering
#print axioms Holonomy180.halfProjection
#print axioms Holonomy180.parityRectangle
#print axioms Holonomy180.gramExpansion
#print axioms Holonomy180.gramBound
#print axioms Holonomy180.gramDefect
#print axioms Holonomy180.mixedOdd
#print axioms Holonomy180.triangleParity
#print axioms Holonomy180.simultaneousFlip
#print axioms Holonomy180.binaryCeiling
#print axioms Holonomy180.splitCost
#print axioms Holonomy180.fourCost
#print axioms Holonomy180.positivePosterior
#print axioms Holonomy180.weightedLoss
#print axioms Holonomy180.thresholdCover
#print axioms Holonomy180.powerPrice
#print axioms Holonomy180.integerResidual
#print axioms Holonomy180.sevenAverage
#print axioms Holonomy180.heatConvexity
#print axioms Holonomy180.squareTransport
#print axioms Holonomy180.cycleTransport
#print axioms Holonomy180.squaredPairs
#print axioms Holonomy180.threeDiameter
#print axioms Holonomy180.fourDiameter
#print axioms Holonomy180.fourOrdinary
#print axioms Holonomy180.ordinarySharp
#print axioms Holonomy180.octetBound
#print axioms Holonomy180.sameBlockDifference
