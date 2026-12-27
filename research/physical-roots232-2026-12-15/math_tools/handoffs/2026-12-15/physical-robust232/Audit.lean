import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- RBT232. Finite identities and inequalities only. -/
noncomputable section
namespace Robust232
open Finset
variable {ι κ : Type*}

/- Conditional ratios and change of measure. -/
theorem highRatio (x y u : ℝ) (h : 1 < u) (hxy : u*y ≤ x) :
    x ≤ u / (u-1) * (x-y) := by
  rw [div_mul_eq_mul_div, le_div_iff₀ (by linarith : 0 < u-1)]
  nlinarith

theorem lowRatio (x y u : ℝ) (h : 1 < u) (hxy : u*x ≤ y) :
    x ≤ 1 / (u-1) * (y-x) := by
  rw [div_mul_eq_mul_div, le_div_iff₀ (by linarith : 0 < u-1)]
  nlinarith

theorem ratioUnion (x y a t : ℝ)
    (hx : x ≤ t/(t-1)*a) (hy : y ≤ 1/(t-1)*a) :
    x+y ≤ a*((t+1)/(t-1)) := by
  have h := add_le_add hx hy
  rwa [← add_mul, ← add_div, mul_comm _ a] at h

theorem incrementDensity (A u v w x : ℝ) (h : x ≤ A)
    (hu : u ≤ Real.exp x) (hv : Real.exp (-x) ≤ v)
    (hw : Real.exp (-x) ≤ w) :
    u/(v*w) ≤ Real.exp (3*A) := by
  have hden := mul_le_mul hv hw (Real.exp_pos _).le ((Real.exp_pos _).le.trans hv)
  calc
    _ ≤ Real.exp x / (Real.exp (-x) * Real.exp (-x)) :=
      div_le_div₀ (Real.exp_pos _).le hu (by positivity) hden
    _ ≤ Real.exp (3*A) := by
      rw [← Real.exp_add, ← Real.exp_sub, Real.exp_le_exp]
      linarith

theorem scoreShift (a b c d t : ℝ)
    (ha : |a| ≤ t) (hb : |b| ≤ t) (hc : |c| ≤ t) (hd : |d| ≤ t) :
    |a+b-c-d| ≤ 4*t := by
  rw [abs_le] at *
  constructor <;> linarith

theorem referenceBase (p u b : ℝ) (hu : 0 < u) (hb : 0 < b) :
    (b*u)*((p/b)/u)=p := by field_simp

theorem oneRootRatio (p q b : ℝ) (hp : 0 < p) (hb : 0 < b) :
    (q/b)/(p/b)=q/p := by field_simp

theorem oneRootCharge (s : Finset ι) (p q b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hb : ∀ i ∈ s, 0 < b i) :
    ∑ i ∈ s, q i * Real.log ((q i / b i)/(p i / b i)) =
    ∑ i ∈ s, q i * Real.log (q i / p i) :=
  sum_congr rfl fun i hi => by rw [oneRootRatio _ _ _ (hp i hi) (hb i hi)]

theorem cappedEntry (u r : ℝ) (hu : 0 < u) (hr : 0 < r) :
    (u/r) * Real.exp (-max (Real.log (u/r)) 0) = min 1 (u/r) := by
  have h : 0 < u / r := by positivity
  by_cases h1 : u/r ≤ 1
  · rw [max_eq_right (Real.log_nonpos h.le h1), neg_zero, Real.exp_zero,
        mul_one, min_eq_right h1]
  · have h2 := le_of_not_ge h1
    rw [max_eq_left (Real.log_nonneg h2), Real.exp_neg, Real.exp_log h,
        mul_inv_cancel₀ h.ne', min_eq_left h2]

theorem capOneBlock (x y t : ℝ) (hx : 0 ≤ x) (hx' : x ≤ t) :
    min 1 x * min 1 y ≤ t := by
  have h := mul_le_mul_of_nonneg_left (min_le_left (1:ℝ) y) (le_min zero_le_one hx)
  rw [mul_one] at h
  exact h.trans ((min_le_right _ _).trans hx')

theorem restrictedIntegral (s : Finset ι) (p u b f : ι → ℝ)
    (hu : ∀ i ∈ s, 0 < u i) (hb : ∀ i ∈ s, 0 < b i) :
    ∑ i ∈ s, (b i * u i) * ((p i / b i) / u i) * f i =
      ∑ i ∈ s, p i * f i :=
  sum_congr rfl fun i hi => by rw [referenceBase _ _ _ (hu i hi) (hb i hi)]

theorem finiteCover (s : Finset ι) (t : Finset κ)
    (q : ι → ℝ) (w : ι → κ → ℝ) (c : κ → ℝ) :
    ∑ i ∈ s, q i * ∑ j ∈ t, w i j * c j =
    ∑ j ∈ t, (∑ i ∈ s, q i * w i j) * c j := by
  simp_rw [mul_sum, ← mul_assoc]
  rw [sum_comm]
  simp_rw [sum_mul]

theorem diagonalBudget (D R G B U ρ C : ℝ)
    (hD : D=R-G+ρ) (hG : -C-B ≤ G) (hR : R+B ≤ U) :
    D ≤ ρ+C+U := by linarith

/- The new costs are localized to slots incident to edited roots. -/
theorem dualChange (s : Finset ι) (r q a z : ι → ℝ)
    (h : ∑ i ∈ s, r i*a i = ∑ i ∈ s, q i*a i) :
    (∑ i ∈ s, r i * (a i-z i)) =
    (∑ i ∈ s, q i * (a i-z i)) + ∑ i ∈ s, (q i-r i) * z i := by
  simp_rw [mul_sub, sub_mul, sum_sub_distrib, h]
  ring

theorem incidentBudget (s : Finset ι) (p f u : ι → ℝ) (Ω b : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hΩ : 0 ≤ Ω)
    (hu : ∀ i ∈ s, |f i| ≤ u i*Ω) (h : ∑ i ∈ s, p i*u i ≤ b) :
    |∑ i ∈ s, p i*f i| ≤ b*Ω := by
  calc
    _ ≤ ∑ i ∈ s, |p i * f i| := abs_sum_le_sum_abs _ _
    _ ≤ ∑ i ∈ s, p i * u i * Ω := by
      apply sum_le_sum
      intro i hi
      rw [abs_mul, abs_of_nonneg (hp i hi), mul_assoc]
      exact mul_le_mul_of_nonneg_left (hu i hi) (hp i hi)
    _ ≤ _ := by rw [← sum_mul]; exact mul_le_mul_of_nonneg_right h hΩ

theorem perturbation (D D' e x y b : ℝ)
    (hd : D'-D = -e+x-y) (he : 0 ≤ e) (hx : |x| ≤ b) (hy : |y| ≤ b) :
    D' ≤ D + 2*b := by
  rw [abs_le] at hx hy
  linarith

theorem flagEntropy (a b x m : ℝ) :
    a*(x-m*b) = a*x - m*(a*b) := by ring

theorem flaggedMass (s : Finset ι) (p a : ι → ℝ) :
    (∑ i ∈ s, p i * a i) + (∑ i ∈ s, p i * (1-a i)) = ∑ i ∈ s, p i := by
  rw [← sum_add_distrib]
  exact sum_congr rfl fun i _ => by ring

/- One calibration draw and capped likelihood ratios. -/
theorem pilotMin (p q c : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) (hc : 0 ≤ c) :
    min 1 c * min p q ≤ min p (c*q) := by
  apply le_min
  · exact (mul_le_of_le_one_left (le_min hp hq) (min_le_left _ _)).trans (min_le_left _ _)
  · exact mul_le_mul (min_le_right _ _) (min_le_right _ _) (le_min hp hq) hc

theorem pilotTotal (s : Finset ι) (p q : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 ≤ q i) (hc : 0 ≤ c) :
    min 1 c * ∑ i ∈ s, min (p i) (q i) ≤ ∑ i ∈ s, min (p i) (c*q i) := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => pilotMin _ _ c (hp i hi) (hq i hi) hc

theorem pilotRatio (p q c C : ℝ) (hq : 0 < q) (hc : 0 < c) (hC : 0 < C) :
    (C*p/q)/(C*c)=p/(c*q) := by field_simp

theorem acceptedMeasure (p q c : ℝ) (hq : 0 < q) (hc : 0 < c) :
    q * min 1 (p/(c*q)) = min p (c*q) / c := by
  rcases le_total p (c*q) with h | h
  · rw [min_eq_right ((div_le_one (by positivity : 0 < c*q)).mpr h), min_eq_left h]
    field_simp
  · rw [min_eq_left ((one_le_div (by positivity : 0 < c*q)).mpr h), min_eq_right h]
    field_simp

theorem acceptLower (a c u l : ℝ) (hc : 0 < c) (hu : 0 ≤ u)
    (hl : l ≤ 1) (hlc : l ≤ c) (hcl : c*l ≤ 1) (ha : min 1 c*u ≤ a) :
    l*u ≤ a ∧ l*u ≤ a/c := by
  constructor
  · exact (mul_le_mul_of_nonneg_right (le_min hl hlc) hu).trans ha
  · rw [le_div_iff₀ hc, show l*u*c=c*l*u by ring]
    exact (mul_le_mul_of_nonneg_right
      (le_min hcl (mul_le_of_le_one_right hc.le hl)) hu).trans ha

theorem cappedKL (s : Finset ι) (g p : ι → ℝ) (α : ℝ)
    (hα : 0 < α) (hg : ∀ i ∈ s, 0 < g i)
    (hnorm : ∑ i ∈ s, g i = 1) (hm : ∀ i ∈ s, g i * α ≤ p i) :
    ∑ i ∈ s, g i * Real.log (g i / p i) ≤ - Real.log α := by
  calc
    _ ≤ ∑ i ∈ s, g i * Real.log (1/α) := by
      apply sum_le_sum
      intro i hi
      have hgi := hg i hi
      have hpi := lt_of_lt_of_le (mul_pos hgi hα) (hm i hi)
      apply mul_le_mul_of_nonneg_left _ hgi.le
      exact Real.log_le_log (by positivity) ((div_le_div_iff₀ hpi hα).mpr
        (by rw [one_mul]; exact hm i hi))
    _ = _ := by rw [← sum_mul, hnorm, one_mul, one_div, Real.log_inv]

/- The band family. -/
theorem triangle (w : ℕ) :
    2 * ∑ b ∈ range w, ((b:ℝ)+1) = (w:ℝ)*(w+1:ℝ) := by
  induction w with
  | zero => simp
  | succ w ih =>
    rw [sum_range_succ, mul_add, ih, Nat.cast_succ]
    ring

theorem edgeMass (w : ℕ) (hw : 0 < (w:ℝ)) :
    ∑ b ∈ range w, (2*((b:ℝ)+1))/((w:ℝ)*(w+1:ℝ)) = 1 := by
  rw [← sum_div, ← mul_sum, triangle, div_self (by positivity)]

theorem shiftAverage (w : ℕ) (hw : 0 < (w:ℝ)) :
    ∑ b ∈ range w, 3*((b:ℝ)+1)/(4*(w:ℝ)) = 3*((w:ℝ)+1)/8 := by
  rw [← sum_div, ← mul_sum, div_eq_iff (by positivity : 4*(w:ℝ) ≠ 0)]
  nlinarith [triangle w]

theorem marginGap (w b : ℝ) (hw : 0 < w) :
    3*(w+1)/8 * (2*(b+1)/(w*(w+1))) = (b+1)*3/(4*w) := by field_simp; ring

theorem injection (N g : ℝ) (hN : 0 < N) (hg : 0 < g) :
    (g/(N+g))*N=(1-g/(N+g))*g := by field_simp; ring

theorem displacement (α w g N : ℝ) (h : α*N=(1-α)*g) :
    (1-α)*(w-g)+α*N=(1-α)*w := by rw [h]; ring

theorem rareCost (L t c h : ℝ) (hL : 0 < L) (hh : L*t-h ≤ c) :
    t ≤ (c+h)/L := by rw [le_div_iff₀ hL]; nlinarith

theorem offsetIndicator (y b w N : ℤ) (hy : y ≤ N+w-1) (hb : 0 ≤ b) :
    (if y=b+w then (0:ℤ) else 1) ≤ w-(y-b) +
        N * (if y-b ≤ w then 0 else 1) := by
  by_cases he : y=b+w
  · rw [if_pos he, if_pos (by omega : y-b ≤ w), mul_zero]; omega
  · rw [if_neg he]
    split
    · rw [mul_zero]; omega
    · rw [mul_one]; omega

theorem indicatorAverage (s : Finset ι) (p b y x z : ι → ℝ) (w N : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1)
    (h : ∀ i ∈ s, x i ≤ w-(y i-b i)+N*z i) :
    ∑ i ∈ s, p i*x i ≤ w-(∑ i ∈ s, p i*(y i-b i)) + N*∑ i ∈ s, p i*z i := by
  calc
    _ ≤ ∑ i ∈ s, p i*(w-(y i-b i)+N*z i) :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi)
    _ = _ := by
      simp_rw [mul_add, mul_sub, mul_left_comm (p _) N, sum_add_distrib, sum_sub_distrib]
      rw [← sum_mul, hn, one_mul, ← mul_sum]

theorem readoutCap (z p q : ℝ) (hz : z ≤ p) (hp : 0 < p) (hq : 0 < q) :
    z / (p*q) ≤ 1/q := by rw [div_le_div_iff₀ (by positivity) hq, one_mul]
                          exact mul_le_mul_of_nonneg_right hz hq.le

theorem diffuseMass : (3/4:ℝ)*(3/4)=9/16 := by norm_num
theorem endpointMass : (1/4:ℝ)*(3/4 + (1/4)*(1/4))=13/64 := by norm_num
theorem endpointLift : (1:ℝ)+(3/4)*(1/(1/4)-1)=13/4 := by norm_num

/- Deletion sampling, the comparison experiment and selection. -/
theorem deleteLikelihood (l a p q h : ℝ) (hl : 0 < l) (ha : 0 < a)
    (hq : 0 < q) (hh : 0 < h) :
    ((a*p/h)/(l*q/h))*(l/a)=p/q := by field_simp

theorem likelihoodProduct (s : Finset ι) (p q z g c : ι → ℝ)
    (h : ∀ i ∈ s, p i/q i = z i/g i * c i) :
    (∏ i ∈ s, p i)/(∏ i ∈ s, q i) =
    (∏ i ∈ s, z i)/(∏ i ∈ s, g i) * ∏ i ∈ s, c i := by
  rw [← prod_div_distrib, ← prod_div_distrib, ← prod_mul_distrib]
  exact prod_congr rfl h

theorem smoothing (x y a b c : ℝ) (hc : 0 ≤ c) :
    a + b*(x+y) + c*x*y ≤ a + b*((x+y)/2+(x+y)/2) + c*((x+y)/2)*((x+y)/2) := by
  nlinarith [mul_nonneg hc (sq_nonneg (x-y))]

theorem exponentBudget (n r m d u : ℝ) (hu : 0 ≤ u)
    (hm : 0 ≤ m) (hd : d ≤ m) (hn : 0 ≤ n) (hr : u*n/3 ≤ r) :
    2*m*n*u^2 + 3*d*u*r - r*(32*m*u) ≤ -23*m*u*r := by
  have hu' : 0 ≤ r := le_trans (by positivity) hr
  have h₁ := mul_le_mul_of_nonneg_right hr (show 0 ≤ m*u by positivity)
  have h₂ := mul_le_mul_of_nonneg_right hd (show 0 ≤ u*r by positivity)
  nlinarith

theorem changeLaw (s : Finset ι) (p q : ι → ℝ) (c : ℝ)
    (h : ∀ i ∈ s, p i ≤ c*q i) :
    ∑ i ∈ s, p i ≤ c*∑ i ∈ s, q i := by
  rw [mul_sum]
  exact sum_le_sum h

theorem splitSample (a b c t : ℝ) (ha : |a-b| ≤ t/4) (hb : |b-c| ≤ t/2) :
    |a-c| ≤ 3*t/4 := by
  rw [abs_le] at *
  constructor <;> linarith

theorem discrepancy (r p q t : ℝ) (hp : |p-r| ≤ t) (hq : |q-r| ≤ t) :
    p-q ≤ 2*t := by
  rw [abs_le] at hp hq
  linarith

theorem compatible (x y z a b : ℝ)
    (h : x ≤ y+z) (hy : y ≤ 2*a) (hz : z ≤ 2*b) : x ≤ 2*(a+b) := by linarith

theorem selectedRadius (x y z a b : ℝ)
    (h : x ≤ y+z) (hy : y ≤ 2*(a+b)) (hz : z ≤ 2*a) (hb : b ≤ a) :
    x ≤ 6*a := by linarith

theorem fourMarginals (p q x y z t : ℝ) (hp : p ≤ q+x+y+z)
    (hq : q ≤ t) (hx : x ≤ t) (hy : y ≤ t) (hz : z ≤ t) : p ≤ 4*t := by linarith

/- Integrated weights under a common pointwise error. -/
theorem positiveIntegral (s : Finset ι) (p k k' : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, k' i ≤ c*k i) :
    ∑ i ∈ s, p i*k' i ≤ c * ∑ i ∈ s, p i*k i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [mul_left_comm c]
  exact mul_le_mul_of_nonneg_left (h i hi) (hp i hi)

theorem normalizedEnvelope (p q a b c : ℝ) (hp : 0 ≤ p) (hc : 0 ≤ c)
    (ha : 0 < a) (hb : 0 < b) (hq : q ≤ c*p) (hn : a ≤ c*b) :
    q/b ≤ c^2*(p/a) := by
  rw [← mul_div_assoc, div_le_div_iff₀ hb ha]
  calc
    q*a ≤ c*p*a := mul_le_mul_of_nonneg_right hq ha.le
    _ ≤ c*p*(c*b) := mul_le_mul_of_nonneg_left hn (by positivity)
    _ = _ := by ring

theorem latticeCount (t x y z : ℝ) :
    6*(4*t*x*y*z)=4*(6*t*x*y*z) := by ring

theorem gridCharge (s : Finset ι) (p x u : ι → ℝ) (Δ Ω b : ℝ)
    (hm : ∑ i ∈ s, p i = 1) (hp : ∀ i ∈ s, 0 ≤ p i) (hΩ : 0 ≤ Ω)
    (hx : ∀ i ∈ s, |x i| ≤ Δ+u i*Ω) (hb : ∑ i ∈ s, p i*u i ≤ b) :
    |∑ i ∈ s, p i*x i| ≤ Δ+b*Ω := by
  calc
    _ ≤ ∑ i ∈ s, |p i*x i| := abs_sum_le_sum_abs _ _
    _ ≤ ∑ i ∈ s, p i*Δ + ∑ i ∈ s, p i*u i*Ω := by
      rw [← sum_add_distrib]
      apply sum_le_sum
      intro i hi
      rw [abs_mul, abs_of_nonneg (hp i hi), mul_assoc, ← mul_add]
      exact mul_le_mul_of_nonneg_left (hx i hi) (hp i hi)
    _ ≤ _ := by
      rw [← sum_mul, hm, one_mul, ← sum_mul]
      exact add_le_add le_rfl (mul_le_mul_of_nonneg_right hb hΩ)

end Robust232

#print axioms Robust232.highRatio
#print axioms Robust232.lowRatio
#print axioms Robust232.ratioUnion
#print axioms Robust232.incrementDensity
#print axioms Robust232.scoreShift
#print axioms Robust232.referenceBase
#print axioms Robust232.oneRootRatio
#print axioms Robust232.oneRootCharge
#print axioms Robust232.cappedEntry
#print axioms Robust232.capOneBlock
#print axioms Robust232.restrictedIntegral
#print axioms Robust232.finiteCover
#print axioms Robust232.diagonalBudget
#print axioms Robust232.dualChange
#print axioms Robust232.incidentBudget
#print axioms Robust232.perturbation
#print axioms Robust232.flagEntropy
#print axioms Robust232.flaggedMass
#print axioms Robust232.pilotMin
#print axioms Robust232.pilotTotal
#print axioms Robust232.pilotRatio
#print axioms Robust232.acceptedMeasure
#print axioms Robust232.acceptLower
#print axioms Robust232.cappedKL
#print axioms Robust232.triangle
#print axioms Robust232.edgeMass
#print axioms Robust232.shiftAverage
#print axioms Robust232.marginGap
#print axioms Robust232.injection
#print axioms Robust232.displacement
#print axioms Robust232.rareCost
#print axioms Robust232.offsetIndicator
#print axioms Robust232.indicatorAverage
#print axioms Robust232.readoutCap
#print axioms Robust232.diffuseMass
#print axioms Robust232.endpointMass
#print axioms Robust232.endpointLift
#print axioms Robust232.deleteLikelihood
#print axioms Robust232.likelihoodProduct
#print axioms Robust232.smoothing
#print axioms Robust232.exponentBudget
#print axioms Robust232.changeLaw
#print axioms Robust232.splitSample
#print axioms Robust232.discrepancy
#print axioms Robust232.compatible
#print axioms Robust232.selectedRadius
#print axioms Robust232.fourMarginals
#print axioms Robust232.positiveIntegral
#print axioms Robust232.normalizedEnvelope
#print axioms Robust232.latticeCount
#print axioms Robust232.gridCharge
