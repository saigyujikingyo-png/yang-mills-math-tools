import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.Ring.Pow
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! ORB 第 234 轮。两个候选报告共用一次选择，随后两行异列拒绝。
有限代数与均值消元。连续条件核、群积分与渐近费用由 README 证明。 -/

noncomputable section
namespace Orbit234
open Finset
variable {ι κ : Type*}

/- ORB3–5. Normalizing factors and the joint conditional resampling law. -/
theorem outerCancellation (u v a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (a*b*u)/(a*b*u + b*a*v) = u/(u+v) := by
  rw [mul_comm b a, ← mul_add, mul_div_mul_left _ _ (by positivity)]

theorem rowScale (a b x y c : ℝ) (hc : 0 < c) :
    (c*a/x)/(c*a/x+c*b/y) = (a/x)/(a/x+b/y) := by
  rw [mul_div_assoc c a x, mul_div_assoc c b y, ← mul_add, mul_div_mul_left _ _ hc.ne']

theorem resampleBoth (s : Finset ι) (w f : ι → ℝ)
    (hw : 0 < ∑ i ∈ s, w i) :
    (∑ i ∈ s, w i*((∑ j ∈ s, w j*f j)/(∑ j ∈ s, w j))) =
      ∑ i ∈ s, w i*f i := by
  rw [← sum_mul, mul_div_cancel₀ _ hw.ne']

/- ORB6. The common output and the residual, including both columns. -/
theorem commonResidual (F R U a b : ℝ) (hf : 0 < F) (hr : 0 < R) (hu : 0 < U) :
    F/(F+U)*(a/F) + (1-F/(F+U))*
    (F*(U-R)/(U*(F+R))*(a/F)+R*(F+U)/(U*(F+R))*(b/R)) = (a+b)/(F+R) := by
  field_simp
  ring

theorem residualProbabilities (F R U : ℝ)
    (hf : 0 < F) (hr : 0 < R) (h : R ≤ U) :
    0 ≤ F*(U-R)/(U*(F+R)) ∧ 0 ≤ R*(F+U)/(U*(F+R)) ∧
      F*(U-R)/(U*(F+R))+R*(F+U)/(U*(F+R)) = 1 := by
  have hu := hr.trans_le h
  have hd : 0 ≤ U-R := sub_nonneg.mpr h
  refine ⟨by positivity, by positivity, ?_⟩
  field_simp
  ring

theorem replayMass (q : ℕ → ℝ) (p : ℝ) (h₀ : q 0 = 0)
    (h : ∀ i, q (i+1) = p+(1-p)*q i) (n : ℕ) : 1-q n = (1-p)^n := by
  induction n with
  | zero => simp [h₀]
  | succ n ih =>
    rw [h, pow_succ, ← ih]
    ring

/- ORB7–8. Sum the collision estimate in the competitor's column only. -/
theorem sumAcrossColumns (s : Finset ι) (u d : ι → ℝ) (v : ι → ι → ℝ)
    (h : ∀ i ∈ s, ∀ j ∈ s, v i j ≤ u i*u j*d j) :
    (∑ i ∈ s, ∑ j ∈ s, v i j) ≤
    (∑ i ∈ s, u i)*(∑ j ∈ s, u j*d j) := by
  rw [sum_mul]
  refine sum_le_sum fun i hi => ?_
  rw [mul_sum]
  refine sum_le_sum fun j hj => ?_
  rw [← mul_assoc]
  exact h i hi j hj

theorem reciprocalCauchy (s : Finset ι) (p f u : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hf : ∀ i ∈ s, 0 < f i)
    (hu : ∀ i ∈ s, 0 ≤ u i) :
    (∑ i ∈ s, p i*f i)^2 ≤
      (∑ i ∈ s, p i*(f i/(f i+u i))) *
      (∑ i ∈ s, p i*(f i*(f i+u i))) := by
  refine sum_sq_le_sum_mul_sum_of_sq_le_mul s ?_ ?_ ?_
  · intro i hi
    exact mul_nonneg (hp i hi) (div_nonneg (hf i hi).le (add_nonneg (hf i hi).le (hu i hi)))
  · intro i hi
    exact mul_nonneg (hp i hi) (mul_nonneg (hf i hi).le (add_nonneg (hf i hi).le (hu i hi)))
  · intro i hi
    have h : 0 < f i + u i := add_pos_of_pos_of_nonneg (hf i hi) (hu i hi)
    apply le_of_eq
    field_simp

theorem rowWaiting (p u v d e c w : ℝ)
    (hp : 0 < p) (hu : 0 < u) (hv : 0 < v) (hc : 0 < c)
    (h₁ : (c*(u+v))^2 ≤ p*w) (h₂ : w ≤ c^2*(u+v)*(u*d+v*e)) :
    1/p ≤ u/(u+v)*d + v/(u+v)*e := by
  have h := h₁.trans (mul_le_mul_of_nonneg_left h₂ hp.le)
  field_simp
  apply le_of_mul_le_mul_left _ (by positivity : 0 < c^2*(u+v))
  nlinarith only [h]

theorem cutAverage (s : Finset ι) (ρ η a : ι → ℝ) (μ : ℝ)
    (he : ∀ i ∈ s, 0 < η i) :
    (∑ i ∈ s, (ρ i*η i/μ)*(a i/η i)) = (∑ i ∈ s, ρ i*a i)/μ := by
  simp_rw [div_eq_mul_inv]
  rw [sum_mul]
  refine sum_congr rfl fun i hi => ?_
  have h := he i hi
  field_simp

/- ORB10–11. The inserted slot tilts the mean. A fresh mean limits both tails. -/
theorem plantedMean (s : Finset ι) (w : ι → ℝ) (p F n : ℝ) :
    (∑ i ∈ s, p*w i/F)/n = p*((∑ i ∈ s, w i)/n)/F := by
  simp_rw [div_eq_mul_inv, ← sum_mul, ← mul_sum]
  ring

theorem pilotTilt (x y : ℝ) (hy : 0 < y) :
    y*min 1 (x/y) = min x y := by
  rcases le_total x y with h|h
  · rw [min_eq_left h, min_eq_right ((div_le_one hy).2 h), mul_div_cancel₀ _ hy.ne']
  · rw [min_eq_right h, min_eq_left ((one_le_div hy).2 h), mul_one]

theorem pilotDirect (x y : ℝ) (hy : 0 < y) :
    y*min x y ≤ x*y := by
  rw [mul_comm]
  exact mul_le_mul_of_nonneg_right (min_le_left _ _) hy.le

theorem pilotInverse (x y : ℝ) (hy : 0 < y) : min x y/y ≤ 1 :=
  (div_le_one hy).2 (min_le_right _ _)

theorem pilotQuadratic (x y : ℝ) :
    (x+y)/2-1/8-(x-y)^2/2 ≤ min x y := by
  apply le_min
  · nlinarith [sq_nonneg (x-y+1/2)]
  · nlinarith [sq_nonneg (x-y-1/2)]

theorem pilotAverage (s : Finset ι) (p x y : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hm : ∑ i ∈ s, p i = 1)
    (hx : ∑ i ∈ s, p i*x i = 1) (hy : ∑ i ∈ s, p i*y i = 1)
    (v : ℝ) (hv : ∑ i ∈ s, p i*(x i-y i)^2 = 2*v) :
    7/8-v ≤ ∑ i ∈ s, p i*min (x i) (y i) := by
  calc
    _ = ∑ i ∈ s, (p i*x i/2+p i*y i/2-p i/8-p i*(x i-y i)^2/2) := by
      simp_rw [div_eq_mul_inv, sum_sub_distrib, sum_add_distrib, ← sum_mul, hx, hy, hm, hv]
      ring
    _ ≤ _ := by
      refine sum_le_sum fun i hi => ?_
      calc
        _ = p i*((x i+y i)/2-1/8-(x i-y i)^2/2) := by ring
        _ ≤ _ := mul_le_mul_of_nonneg_left (pilotQuadratic _ _) (hp i hi)

theorem pilotRate (m n : ℝ) (hn : 0 < n) (h : 8*m ≤ n) :
    3/4 ≤ 7/8-(m-1)/n := by
  have hv : (m-1)/n ≤ 1/8 := by rw [div_le_iff₀ hn]; linarith
  linarith

/- ORB12. Finite partial sums suffice for the two geometric estimates. -/
theorem tailBounds (q : ℕ → ℝ) (h₀ : q 0 ≤ 1)
    (h : ∀ i, q (i+1) ≤ q i/4) (hpos : ∀ i, 0 ≤ q i) (n : ℕ) :
    (∑ i ∈ range n, q i) ≤ 4/3 ∧
    (∑ i ∈ range n, (2:ℝ)^i*q i) ≤ 2 := by
  have step : (∑ i ∈ range n, q i) + (4/3)*q n ≤ 4/3 ∧
      (∑ i ∈ range n, (2:ℝ)^i*q i) + 2*(2:ℝ)^n*q n ≤ 2 := by
    induction n with
    | zero => simpa using h₀
    | succ n ih =>
      rw [sum_range_succ, sum_range_succ, pow_succ]
      have hw := mul_le_mul_of_nonneg_left (h n) (by positivity : 0 ≤ (2:ℝ)^n)
      constructor <;> linarith [ih.1, ih.2, h n]
  have hn := hpos n
  exact ⟨by linarith [step.1], by linarith [step.2, mul_nonneg (by positivity : 0 ≤ (2:ℝ)^n) hn]⟩

theorem stoppedMoment (s : Finset ι) (reach val : ι → ℝ) (B : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ reach i) (hv : ∀ i ∈ s, val i ≤ 1)
    (ht : (∑ i ∈ s, reach i) ≤ B) :
    (∑ i ∈ s, reach i*val i) ≤ B := by
  exact le_trans (sum_le_sum fun i hi =>
    mul_le_of_le_one_right (hp i hi) (hv i hi)) ht


/- ORB13–14. Independent rows, rejection of repeated columns, and both corrections. -/
theorem distinctColumns (a b c d x y s t : ℝ) :
    (a/x/s)*(d/y/t) + (b/y/s)*(c/x/t) = (a*d+b*c)/(x*y*s*t) := by
  simp only [div_eq_mul_inv, mul_inv_rev]
  ring

theorem keepLayout (a b c d x y s t : ℝ)
    (hx : 0 < x) (hy : 0 < y) (hs : 0 < s) (ht : 0 < t) :
    ((a/x/s)*(d/y/t))/((a*d+b*c)/(x*y*s*t)) = a*d/(a*d+b*c) := by
  rw [show (a/x/s)*(d/y/t) = (a*d)/(x*y*s*t) by field_simp]
  simp only [div_eq_mul_inv, mul_inv_rev, inv_inv]
  field_simp

theorem signedChoice (a b f g : ℝ) (ha : 0 < a) (hb : 0 < b) :
    a/(a+b)*f-b/(a+b)*g = (f-(b/a)*g)/(1+b/a) := by
  field_simp

theorem signedFixed (a b f : ℝ) (ha : 0 < a) (hb : 0 < b) :
    a/(a+b)*f-b/(a+b)*(-f) = f := by
  field_simp
  ring

theorem pairAcceptance (u v : ℝ)
    (hu : 1 ≤ u) (hv : 1 ≤ v) (hU : u ≤ 4/3) (hV : v ≤ 4/3) :
    1/2 ≤ u*v/2 ∧ u*v/2 ≤ 8/9 := by
  have lo := mul_le_mul hu hv (by norm_num) (by linarith : 0 ≤ u)
  have hi := mul_le_mul hU hV (by linarith : 0 ≤ v) (by norm_num)
  constructor <;> linarith

theorem pairCorrection (a b u v : ℝ) (ha : 0 < a) (hb : 0 < b) :
    a*b*((u/a)*(v/b)/2) = u*v/2 := by field_simp

/- ORB15. The term due to each report, with both same-column terms explicit. -/
theorem rowCosts (a b c d x y A B C D : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x*y*((a/x*A+b/y*B)*(c/x+d/y) + (a/x+b/y)*(c/x*C+d/y*D)) =
      a*d*(A+D)+b*c*(B+C)+a*c*(y/x)*(A+C)+b*d*(x/y)*(B+D) := by
  field_simp
  ring

theorem divideByHit (a b x y s t T : ℝ)
    (hs : 0 < s) (ht : 0 < t) :
    (a/s+b/t)/(T/(x*y*s*t)) = x*y*(a*t+s*b)/T := by
  simp only [div_eq_mul_inv, mul_inv_rev, inv_inv]
  field_simp

theorem symmetrize (a b c d f g : ℝ) (h : f = g) :
    (a*d*f+b*c*g)/2 = (a*d+b*c)/2*f := by rw [h]; ring

theorem orbitCancellation (T v : ℝ) (hT : 0 < T) :
    T/2*(v/T) = v/2 := by field_simp

/- ORB16–17. The two pilot seeds are independent. Integrate out the unused left
   block and the unused right report before charging a single ordinary circle. -/
theorem independentRatio (s : Finset ι) (t : Finset κ)
    (p x : ι → ℝ) (q y : κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, p i*q j*(x i/y j)) =
      (∑ i ∈ s, p i*x i)*(∑ j ∈ t, q j/y j) := by
  rw [sum_mul]
  refine sum_congr rfl fun i _ => ?_
  rw [mul_sum]
  refine sum_congr rfl fun j _ => ?_
  ring

theorem pilotRatio (u v K z w : ℝ) (hK : 0 ≤ K)
    (hz : 0 ≤ z) (h₁ : u ≤ K*z) (h₂ : v ≤ K/w) (hv : 0 ≤ v) :
    u*v ≤ K^2*(z/w) := by
  calc
    _ ≤ (K*z)*v := mul_le_mul_of_nonneg_right h₁ hv
    _ ≤ (K*z)*(K/w) := mul_le_mul_of_nonneg_left h₂ (mul_nonneg hK hz)
    _ = _ := by ring

theorem sameColumn (s : Finset ι) (t : Finset κ)
    (g : ι → ℝ) (z : κ → ℝ) (r a d : ℝ) (hr : 0 < r)
    (hg : ∑ i ∈ s, g i = r) (hz : ∑ j ∈ t, z j = 1) :
    (∑ i ∈ s, ∑ j ∈ t, a*g i*(z j/r)*d) = a*d := by
  calc
    _ = ∑ i ∈ s, ∑ j ∈ t, g i*(a*d/r)*z j := by
      refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
      ring
    _ = _ := by
      simp_rw [← mul_sum, hz, mul_one, ← sum_mul, hg]
      field_simp

theorem sameColumnAll (s : Finset ι) (t : Finset κ)
    (g d : ι → κ → ℝ) (z : κ → ℝ)
    (hr : ∀ r ∈ t, 0 < z r) (hg : ∀ r ∈ t, ∑ i ∈ s, g i r = z r)
    (hz : ∑ r ∈ t, z r = 1) :
    (∑ r ∈ t, ∑ i ∈ s, ∑ j ∈ s, ∑ v ∈ t,
      g i r*g j r*(z v/z r)*d i r) =
      ∑ r ∈ t, ∑ i ∈ s, g i r*d i r := by
  refine sum_congr rfl fun r h => sum_congr rfl fun i _ => ?_
  exact sameColumn s t (fun j => g j r) z (z r) (g i r) (d i r) (hr r h) (hg r h) hz

theorem distinctColumn (s : Finset ι) (t : Finset κ)
    (g : ι → κ → ℝ) (a d : ℝ) (hg : ∑ i ∈ s, ∑ j ∈ t, g i j = 1) :
    (∑ i ∈ s, ∑ j ∈ t, a*g i j*d) = a*d := by
  simp_rw [← sum_mul, ← mul_sum, hg, mul_one]

theorem totalRows (x y z w A K : ℝ)
    (hx : x ≤ 2*A) (hy : y ≤ 2*A)
    (hz : z ≤ 2*K^2*A) (hw : w ≤ 2*K^2*A) :
    (x+y+z+w)/2 ≤ 2*(1+K^2)*A := by linarith

/- ORB18–19. A single density comparison and additive costs. -/
theorem trueLaw (a b c : ℝ) (hb : 0 ≤ b) (hc : 3/4 ≤ c)
    (hA : a ≤ 4/3) (hB : b ≤ 4/3) :
    a*b/c ≤ (4/3)^3 := by
  rw [div_le_iff₀ (by linarith : 0 < c)]
  linarith [mul_le_mul hA hB hb (by norm_num : (0:ℝ) ≤ 4/3)]

theorem addCosts (s : Finset ι) (p c d : ι → ℝ) (C D : ℝ)
    (hc : ∑ i ∈ s, p i*c i ≤ C) (hd : ∑ i ∈ s, p i*d i ≤ D) :
    (∑ i ∈ s, p i*(c i+d i)) ≤ C+D := by
  simp_rw [mul_add, sum_add_distrib]
  exact add_le_add hc hd

#print axioms outerCancellation
#print axioms rowScale
#print axioms resampleBoth
#print axioms commonResidual
#print axioms residualProbabilities
#print axioms replayMass
#print axioms sumAcrossColumns
#print axioms reciprocalCauchy
#print axioms rowWaiting
#print axioms cutAverage
#print axioms plantedMean
#print axioms pilotTilt
#print axioms pilotDirect
#print axioms pilotInverse
#print axioms pilotQuadratic
#print axioms pilotAverage
#print axioms pilotRate
#print axioms tailBounds
#print axioms stoppedMoment
#print axioms distinctColumns
#print axioms keepLayout
#print axioms signedChoice
#print axioms signedFixed
#print axioms pairAcceptance
#print axioms pairCorrection
#print axioms rowCosts
#print axioms divideByHit
#print axioms symmetrize
#print axioms orbitCancellation
#print axioms independentRatio
#print axioms pilotRatio
#print axioms sameColumn
#print axioms sameColumnAll
#print axioms distinctColumn
#print axioms totalRows
#print axioms trueLaw
#print axioms addCosts

end Orbit234
