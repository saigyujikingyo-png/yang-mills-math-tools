import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite sums and scalar estimates. The transfer geometry and continuum
   operations are proved separately in README.md. -/
noncomputable section
namespace Bow214

open Finset

-- The four squares have entries q(i,j), q(i,k), q(h,j), q(h,k).
theorem fourSquares {ι κ : Type} (s : Finset ι) (t : Finset κ) (q : ι → κ → ℝ)
    (i : ι) (j : κ) :
    ∑ h ∈ s, ∑ k ∈ t, q i j * q i k * q h j * q h k =
      q i j * ∑ h ∈ s, q h j * ∑ k ∈ t, q i k * q h k := by
  simp only [mul_sum]
  apply sum_congr rfl
  intro h _
  apply sum_congr rfl
  intro k _
  ring

theorem fourMass {ι κ : Type} (s : Finset ι) (t : Finset κ) (q : ι → κ → ℝ) :
    ∑ i ∈ s, ∑ h ∈ s, ∑ j ∈ t, ∑ k ∈ t, q i j*q i k*q h j*q h k =
      ∑ i ∈ s, ∑ h ∈ s, (∑ j ∈ t, q i j*q h j)^2 := by
  apply sum_congr rfl
  intro i _
  apply sum_congr rfl
  intro h _
  rw [sq, sum_mul]
  apply sum_congr rfl
  intro j _
  rw [mul_sum]
  apply sum_congr rfl
  intro k _
  ring

theorem weightCell (q s u v z b : ℝ) (hs : 0 < s) (hz : 0 < z) (hq : 0 < q) :
    (b*q*u*v/z)^2 / (q*s/z) = b^2/z*(u*v)^2*(q/s) := by
  field_simp

theorem completeCell {ι : Type} (t : Finset ι) (q : ι → ℝ)
    (s u v z b : ℝ) (hs : 0 < s) (hz : 0 < z)
    (hq : ∀ i ∈ t, 0 < q i) (h : ∑ i ∈ t, q i = s) :
    ∑ i ∈ t, (b*q i*u*v/z)^2/(q i*s/z) = b^2/z*(u*v)^2 := by
  calc
    _ = ∑ i ∈ t, b^2/z*(u*v)^2*(q i/s) :=
      sum_congr rfl (fun i hi => weightCell _ _ _ _ _ _ hs hz (hq i hi))
    _ = _ := by rw [← mul_sum, ← sum_div, h, div_self hs.ne', mul_one]

theorem weightSquare {ι : Type} (s : Finset ι) (u : ι → ℝ)
    (c : ℝ) (h : ∑ i ∈ s, (u i)^2 = 1) :
    ∑ i ∈ s, ∑ j ∈ s, c*(u i*u j)^2 = c := by
  simp only [mul_pow, ← mul_sum, h, mul_one]

theorem projectedSquare {ι κ : Type} (xs : Finset ι) (ys : Finset κ)
    (f p : ι → κ → ℝ) (hp : ∀ i ∈ xs, ∀ j ∈ ys, 0 < p i j) :
    ∑ i ∈ xs, (∑ j ∈ ys, f i j)^2 / (∑ j ∈ ys, p i j) ≤
      ∑ i ∈ xs, ∑ j ∈ ys, (f i j)^2/p i j :=
  sum_le_sum fun i hi => sq_sum_div_le_sum_sq_div ys (f i) (hp i hi)

theorem selectedMass {ι : Type} (s : Finset ι) (f p : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (c : ℝ) (h : ∑ i ∈ s, (f i)^2/p i ≤ c^2) :
    (∑ i ∈ s, f i)^2 ≤ c^2*∑ i ∈ s, p i := by
  have e := sum_sq_le_sum_mul_sum_of_sq_le_mul (r := f)
    (f := fun i => (f i)^2/p i) (g := p) s
    (fun i hi => div_nonneg (sq_nonneg _) (hp i hi).le)
    (fun i hi => (hp i hi).le)
    (fun i hi => (div_mul_cancel₀ ((f i)^2) (hp i hi).ne').symm.le)
  exact e.trans (mul_le_mul_of_nonneg_right h (sum_nonneg fun i hi => (hp i hi).le))

theorem poleTail {ι : Type} (s : Finset ι) (f p : ι → ℝ) (q : ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hf : ∀ i ∈ s, 0 ≤ f i)
    (h : ∀ i ∈ s, q*p i ≤ f i) :
    q*∑ i ∈ s, f i ≤ ∑ i ∈ s, (f i)^2/p i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [le_div_iff₀ (hp i hi)]
  nlinarith only [mul_le_mul_of_nonneg_right (h i hi) (hf i hi)]

-- A normalized column of S₁ and an arbitrary coarsening.
theorem normalizeColumn {ι : Type} (s : Finset ι) (u : ι → ℝ)
    (r : ℝ) (hr : 0 < r) (h : ∑ i ∈ s, (u i)^2 = r) :
    ∑ i ∈ s, (u i / Real.sqrt r)^2 = 1 := by
  simp only [div_pow, Real.sq_sqrt hr.le, ← sum_div, h, div_self hr.ne']

theorem columnMixture (a b d r : ℝ) (hd : 0 < d) (hr : 0 < r) :
    r*(d/r)*(a/Real.sqrt d)*(b/Real.sqrt d) = a*b := by
  rw [mul_div_cancel₀ _ hr.ne']
  have q := Real.sq_sqrt hd.le
  have hx := Real.sqrt_pos.mpr hd
  field_simp
  rw [q]
  ring

theorem reportBound {ι : Type} (s : Finset ι) (w u v : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) :
    ∑ i ∈ s, w i*u i*v i ≤
     Real.sqrt (∑ i ∈ s, w i*(u i)^2) * Real.sqrt (∑ i ∈ s, w i*(v i)^2) := by
  have a (i) (h : i ∈ s) := mul_nonneg (hw i h) (sq_nonneg (u i))
  have b (i) (h : i ∈ s) := mul_nonneg (hw i h) (sq_nonneg (v i))
  have q := sum_sq_le_sum_mul_sum_of_sq_le_mul s a b
    (r := fun i => w i*u i*v i) (fun i _ => le_of_eq (by ring))
  rw [← Real.sqrt_mul (sum_nonneg a)]
  have t := Real.sqrt_le_sqrt q
  rw [Real.sqrt_sq_eq_abs] at t
  exact (le_abs_self _).trans t

theorem reportUnit {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (w : ι → ℝ) (a : ι → κ → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (one : ∑ i ∈ s, w i = 1)
    (ha : ∀ i ∈ s, ∑ j ∈ t, (a i j)^2 = 1) :
    ∑ j ∈ t, (Real.sqrt (∑ i ∈ s, w i*(a i j)^2))^2 = 1 := by
  calc
    _ = ∑ j ∈ t, ∑ i ∈ s, w i*(a i j)^2 := by
      exact sum_congr rfl (fun j _ => Real.sq_sqrt (sum_nonneg
        (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))))
    _ = 1 := by
      rw [sum_comm]
      refine Eq.trans ?_ one
      exact sum_congr rfl (fun i hi => by rw [← mul_sum, ha i hi, mul_one])

theorem weightedVariance {ι : Type} (s : Finset ι) (w f : ι → ℝ)
    (u : ℝ) (hw : ∑ i ∈ s, w i = 1) :
    ∑ i ∈ s, w i*(f i-u)^2 =
     (∑ i ∈ s, w i*(f i)^2) - 2*u*(∑ i ∈ s, w i*f i) + u^2 := by
  calc
    _ = ∑ i ∈ s, (w i*(f i)^2-2*u*(w i*f i)+u^2*w i) :=
      sum_congr rfl (fun _ _ => by ring)
    _ = _ := by rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hw, mul_one]

theorem normedReportError {ι : Type} (s : Finset ι) (b m : ι → ℝ)
    (h : ∑ i ∈ s, (b i)^2 = 1)
    (h0 : ∀ i ∈ s, 0 ≤ m i) (h1 : ∀ i ∈ s, m i ≤ b i) :
    (∑ i ∈ s, (b i-m i)^2) ≤ 1-∑ i ∈ s, (m i)^2 := by
  rw [← h, ← sum_sub_distrib]
  apply sum_le_sum
  intro i hi
  nlinarith only [mul_le_mul_of_nonneg_left (h1 i hi) (h0 i hi)]

theorem quantizedError (b m n t c : ℝ) (hc : 0 ≤ c)
    (h : b^2 ≤ 1-m) (h1 : 1-m ≤ t) (h2 : n ≤ 2*c*b) :
    n ≤ 2*c*Real.sqrt t := by
  have hh := Real.sqrt_le_sqrt (h.trans h1)
  rw [Real.sqrt_sq_eq_abs] at hh
  exact h2.trans (mul_le_mul_of_nonneg_left ((le_abs_self _).trans hh) (by positivity))

theorem thermalTail {ι : Type} (s : Finset ι) (u : ι → ℝ) (m a : ℝ)
    (hm : 0 < m) (hu : ∀ i ∈ s, 0 ≤ u i)
    (h : ∀ i ∈ s, m*u i ≤ a) (hs : ∑ i ∈ s, u i ≤ a) :
    ∑ i ∈ s, (u i)^2 ≤ a^2/m := by
  rw [le_div_iff₀ hm, sum_mul]
  have na : 0 ≤ a := le_trans (sum_nonneg hu) hs
  calc
    _ ≤ ∑ i ∈ s, a*u i := by
      refine sum_le_sum ?_
      intro i hi
      nlinarith only [mul_le_mul_of_nonneg_right (h i hi) (hu i hi)]
    _ ≤ _ := by rw [← mul_sum, sq]; exact mul_le_mul_of_nonneg_left hs na


-- Folding a pair of anchor orientations, without projecting the physical trace.
theorem gramPlane (a b c d : ℝ) :
    (a^2+b^2)*(c^2+d^2)=(a*c+b*d)^2+(a*d-b*c)^2 := by ring

theorem evenOdd (a b c d : ℝ) :
    ((a+b)/2)^2+((a-b)/2)^2=(a^2+b^2)/2 ∧
    (a+b)/2*((c+d)/2)+(a-b)/2*((c-d)/2)=(a*c+b*d)/2 := by
  constructor <;> ring

theorem foldedProduct (a b c d f : ℝ) (hf : 0 ≤ f)
    (hp : 0 ≤ a*c+b*d) (h : f^2=(a^2+b^2)*(c^2+d^2)) :
    0 ≤ f-(a*c+b*d) ∧ f-(a*c+b*d) ≤ |a*d-b*c| := by
  rw [gramPlane] at h
  have t := sq_abs (a*d-b*c)
  constructor
  · nlinarith [sq_nonneg (a*d-b*c)]
  · nlinarith [mul_nonneg hp (abs_nonneg (a*d-b*c)),
      abs_nonneg (a*d-b*c)]

theorem storedBoth (a b c d f : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (h : 4*f^2=(a^2+b^2)*(c^2+d^2)) : f ≤ (a*c+b*d+a*d+b*c)/2 := by


  have w := mul_nonneg (mul_nonneg ha hb) (mul_nonneg hc hd)
  have p : 0 ≤ a*c+b*d+a*d+b*c := by positivity
  have e : 4*f^2 ≤ (a*c+b*d+a*d+b*c)^2 := by
    nlinarith only [h,w,mul_nonneg (mul_nonneg ha ha) (mul_nonneg hc hd),
      mul_nonneg (mul_nonneg hb hb) (mul_nonneg hc hd),
      mul_nonneg (mul_nonneg ha hb) (sq_nonneg c),
      mul_nonneg (mul_nonneg ha hb) (sq_nonneg d)]
  nlinarith

theorem projectionChoice (a f g x y : ℝ) (h0 : a ≤ f) (h1 : f-a ≤ x) (h2 : f-a ≤ y)
    (h3 : f ≤ g) : 0 ≤ f-a ∧ f-a ≤ min (min x y) (g-a) := by
  exact ⟨sub_nonneg.mpr h0, le_min (le_min h1 h2) (sub_le_sub_right h3 a)⟩

theorem traceOddCauchy {ι : Type} (s : Finset ι) (u v : ι → ℝ) :
    (∑ i ∈ s, |u i| * v i)^2 ≤ (∑ i ∈ s, (u i)^2)*(∑ i ∈ s, (v i)^2) := by
  simpa only [sq_abs] using sum_mul_sq_le_sq_mul_sq s (fun i => |u i|) v

theorem oddInterpolation {ι : Type} (s : Finset ι) (x : ι → ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) :
    (∑ i ∈ s, (x i)^2)^3 ≤ (∑ i ∈ s, x i)^2 * (∑ i ∈ s, (x i)^4) := by
  have h := sum_sq_le_sum_mul_sum_of_sq_le_mul (r:=fun i => (x i)^2)
    s hx (g:=fun i => (x i)^3) (fun i hi => pow_nonneg (hx i hi) _)
      (fun _ _ => le_of_eq (by ring))
  have g := sum_mul_sq_le_sq_mul_sq s x (fun i => (x i)^2)
  simp only [← pow_mul, show 2*2=4 by decide,
    show ∀ y : ℝ, y*y^2 = y^3 from fun _ => by ring] at g
  have a := pow_le_pow_left₀ (sq_nonneg _) h 2
  rw [mul_pow] at a
  have b := a.trans (mul_le_mul_of_nonneg_left g (sq_nonneg _))
  have nn : 0 ≤ ∑ i ∈ s, (x i)^2 := sum_nonneg fun _ _ => sq_nonneg _
  rcases nn.eq_or_lt with he | hp
  · rw [← he, zero_pow (by decide)]
    exact mul_nonneg (sq_nonneg _) (sum_nonneg fun _ _ => by positivity)
  · apply le_of_mul_le_mul_left _ hp
    nlinarith only [b]

-- Conditional product probes. The weights in the two sums use the actual
-- conditional marginals of p, not a uniform substitute.
theorem productOverlap {ι : Type} (s : Finset ι) (p u v : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hu : ∑ i ∈ s, p i * (u i)^2 ≤ 1)
    (hv : ∑ i ∈ s, p i * (v i)^2 ≤ 1) :
    ∑ i ∈ s, p i * u i * v i ≤ 1 := by
  have t := sum_sq_le_sum_mul_sum_of_sq_le_mul
    (r:=fun i => p i*u i*v i) (f:=fun i => p i*(u i)^2)
    (g:=fun i => p i*(v i)^2) s
    (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
    (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
    (fun _ _ => le_of_eq (by ring))
  have h := mul_le_mul hu hv
    (sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)) zero_le_one
  nlinarith only [t.trans h]

theorem finiteHolder {ι : Type} (s : Finset ι) (w x y : ι → ℝ)
    (a : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 1)
    (hw : ∀ i ∈ s, 0 ≤ w i)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hy : ∀ i ∈ s, 0 ≤ y i)
    (h1 : ∑ i ∈ s, w i*x i ≤ 1) (h2 : ∑ i ∈ s, w i*y i ≤ 1) :
    ∑ i ∈ s, w i*((x i)^a*(y i)^(1-a)) ≤ 1 := by
  have t : 0 ≤ 1-a := by linarith
  calc
    _ ≤ ∑ i ∈ s, (a*(w i*x i)+(1-a)*(w i*y i)) := by
      refine sum_le_sum ?_
      intro i hi
      have h := Real.geom_mean_le_arith_mean2_weighted ha t (hx i hi)
        (hy i hi) (by ring)
      exact (mul_le_mul_of_nonneg_left h (hw i hi)).trans_eq (by ring)
    _ ≤ 1 := by
      rw [sum_add_distrib, ← mul_sum, ← mul_sum]
      nlinarith only [mul_le_mul_of_nonneg_left h1 ha, mul_le_mul_of_nonneg_left h2 t]

theorem highExponent (e : ℝ) (h : 0 < e) :
    (1-e)/2+(1+e)/2=1 ∧
    (2*e/(1+e))*((1+e)/2)=e ∧
    (1-2*e/(1+e))*((1+e)/2)=(1-e)/2 := by
  have p : 0 < 1+e := by positivity
  refine ⟨by ring, ?_, ?_⟩
  · field_simp
  · field_simp
    ring

theorem highSmall (e : ℝ) (h : 0 < e) (he : e ≤ 1/3) :
    0 < 2*e/(1+e) ∧ 2*e/(1+e) ≤ 1/2 := by
  refine ⟨by positivity, ?_⟩
  rw [div_le_iff₀ (by positivity)]
  linarith

theorem highLarge (e : ℝ) (he : 1/3 ≤ e) (h : e ≤ 1/2) :
    0 ≤ 2*(1-2*e/(1+e)) ∧ 2*(1-2*e/(1+e)) ≤ 1 := by
  have p : 0 < 1+e := by linarith
  constructor
  · have t : 2*e/(1+e) ≤ 1 := (div_le_iff₀ p).mpr (by linarith)
    linarith
  · have t : 1/2 ≤ 2*e/(1+e) := (le_div_iff₀ p).mpr (by linarith)
    linarith

theorem highPower (d x y k t g : ℝ)
    (h0 : d = x-y) (h1 : y-g ≤ t*k) : x-g ≤ d+t*k := by linarith

theorem negativeLog (u : ℝ) (hu : 0 < u) : -u*Real.log u ≤ Real.exp (-1) := by
  have h := Real.add_one_le_exp (-1-Real.log u)
  rw [Real.exp_sub, Real.exp_log hu] at h
  have g := (le_div_iff₀ hu).mp h
  linarith

theorem lossExp (a u : ℝ) (hu : 0 < u) :
    u-u*Real.exp a ≤ -u*a := by
  nlinarith only [mul_le_mul_of_nonneg_left (Real.add_one_le_exp a) hu.le]

theorem lowerAllowance (u d v r : ℝ) (hu : 0 < u) (hr : 0 ≤ r) :
    u-u*Real.exp (r*(Real.log u-d-v)) ≤ r*(u*(d+v)+Real.exp (-1)) := by
  have h := lossExp (r*(Real.log u-d-v)) u hu
  have t := mul_le_mul_of_nonneg_left (negativeLog u hu) hr
  nlinarith only [h,t]


theorem powerTangent (x y e : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (he : 0 < e) (he' : e < 1) :
    (1-e)*(x-y) ≤ x^e*(x^(1-e)-y^(1-e)) := by
  have t := Real.geom_mean_le_arith_mean2_weighted he.le
    (show 0 ≤ 1-e by linarith) hx hy (by ring)
  rw [mul_sub (x^e), ← Real.rpow_add_of_nonneg hx he.le (show 0 ≤ 1-e by linarith),
      show e + (1-e) = 1 by ring, Real.rpow_one]
  linarith

theorem powerAllowance (x y e m u : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (he : 0 < e) (he' : e < 1) (hm : x ≤ m) (hu : 0 ≤ u)
    (h : x^(1-e)-y^(1-e) ≤ u) :
    x-y ≤ (m^e*u)/(1-e) := by
  rw [le_div_iff₀ (by linarith), mul_comm]
  exact (powerTangent x y e hx hy he he').trans
    ((mul_le_mul_of_nonneg_left h (Real.rpow_nonneg hx _)).trans
      (mul_le_mul_of_nonneg_right (Real.rpow_le_rpow hx hm he.le) hu))

theorem averageTest {ι : Type} (s : Finset ι) (w a d : ι → ℝ)
    (u : ℝ) (hw : ∀ i ∈ s, 0 ≤ w i) (hw' : ∑ i ∈ s, w i = 1)
    (h : ∀ i ∈ s, a i ≤ d i+u) :
    ∑ i ∈ s, w i*a i ≤ (∑ i ∈ s, w i*d i)+u := by
  calc
    _ ≤ ∑ i ∈ s, w i*(d i+u) :=
       sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hw i hi))
    _ = _ := by simp only [mul_add, sum_add_distrib, ← sum_mul, hw', one_mul]

theorem positiveEvent (p a r c : ℝ) (hp : p ≤ a) (ha : a ≤ r+c) :
    p-r ≤ c := by linarith

theorem gateTotal (g h t d a b c : ℝ)
    (h1 : t ≤ a+b+g) (h2 : g-h ≤ c) (h3 : d=t-h) : d ≤ a+b+c := by linarith

theorem inverseAllowance (s t c p r : ℝ)
    (hc : 0 ≤ c) (h : s^2 ≤ c^2*p) (ht : t ≤ s+r) :
    t ≤ c*Real.sqrt p+r := by
  have q := Real.sqrt_le_sqrt h
  rw [Real.sqrt_sq_eq_abs, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq hc] at q
  linarith [le_abs_self s]

theorem matchedTrace (z b : ℝ) (hz : 0 < z) (hb : z ≤ b) :
    1/(8*(b^2/z)) ≤ 1/(8*z) := by
  have p : 0 < b := by linarith
  rw [one_div, one_div, inv_le_inv₀ (by positivity) (by positivity)]
  have h : z ≤ b^2/z := by rw [le_div_iff₀ hz]; nlinarith
  linarith

theorem fixedCost (c d v b : ℝ) (hc : 0 ≤ c)
    (h : 1/(8*c) ≤ d+v) (hp : 0 < c) (he : v ≤ b) : 1 ≤ 8*c*(d+b) := by
  have t := (div_le_iff₀ (by positivity)).mp h
  nlinarith only [t,mul_le_mul_of_nonneg_left he hc]

-- Orthogonal scaling of the top singular pair.
theorem fixedScale (m : ℝ) (hm : 2 < m) :
    (m-2)/(2*m)+1/m=1/2 ∧
    (m-1)/m-(m-2)/(2*m)=1/2 ∧
    ((m-2)/m)*(m/(m-1))=(m-2)/(m-1) := by
  have hm' : 0 < m := by linarith
  have p : 0 < m-1 := by linarith
  constructor
  · field_simp
    ring
  constructor
  · field_simp
    ring
  · field_simp

theorem pairNorm {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (a : ι → ℝ) (b : κ → ℝ) (F : ι → κ → ℝ)
    (ha : ∀ i ∈ s, ∑ j ∈ t, F i j = a i)
    (hb : ∀ j ∈ t, ∑ i ∈ s, F i j = b j) :
    ∑ i ∈ s, a i = ∑ j ∈ t, b j := by
  calc
    _ = ∑ i ∈ s, ∑ j ∈ t, F i j := sum_congr rfl fun i h => (ha i h).symm
    _ = _ := by rw [sum_comm]; exact sum_congr rfl hb

theorem schurBound {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (w : ι → κ → ℝ) (a f : ι → ℝ) (b g : κ → ℝ) (r : ℝ)
    (hw : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ w i j)
    (ha : ∀ i ∈ s, ∑ j ∈ t, w i j = r*a i)
    (hb : ∀ j ∈ t, ∑ i ∈ s, w i j = r*b j)
    (hf : ∑ i ∈ s, a i*(f i)^2 = 1)
    (hg : ∑ j ∈ t, b j*(g j)^2 = 1) :
    ∑ i ∈ s, ∑ j ∈ t, w i j*f i*g j ≤ r := by
  have e : ∑ i ∈ s, ∑ j ∈ t, w i j*(f i)^2 = r := by
    calc
      _ = r*∑ i ∈ s, a i*(f i)^2 := by
        rw [mul_sum]
        exact sum_congr rfl fun i h => by rw [← sum_mul, ha i h, mul_assoc]
      _ = r := by rw [hf, mul_one]
  have q : ∑ i ∈ s, ∑ j ∈ t, w i j*(g j)^2 = r := by
    rw [sum_comm]
    calc
      _ = r*∑ j ∈ t, b j*(g j)^2 := by
        rw [mul_sum]
        exact sum_congr rfl fun j h => by rw [← sum_mul, hb j h, mul_assoc]
      _ = r := by rw [hg, mul_one]
  have v : ∑ i ∈ s, ∑ j ∈ t, 2*(w i j*f i*g j) ≤
       ∑ i ∈ s, ∑ j ∈ t, (w i j*(f i)^2+w i j*(g j)^2) := by
    refine sum_le_sum ?_
    intro i hi
    refine sum_le_sum ?_
    intro j hj
    nlinarith only [mul_nonneg (hw i hi j hj) (sq_nonneg (f i-g j))]
  simp only [← mul_sum, sum_add_distrib, e, q] at v
  linarith

theorem ratioContraction {ι : Type} (s : Finset ι) (w a b : ι → ℝ)
    (u : ℝ) (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∀ i ∈ s, a i ≤ u*b i) :
    ∑ i ∈ s, w i*a i ≤ u*∑ i ∈ s, w i*b i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => (mul_le_mul_of_nonneg_left (h i hi)
    (hw i hi)).trans_eq (by ring)

theorem contractionRemainder (m u v : ℝ) (hm : 2 < m) (h : v ≤ u+v/(m-1)) :
    v ≤ (m-1)/(m-2)*u := by
  have p : 0 < m-1 := by linarith
  have t : v-u ≤ v/(m-1) := by linarith
  have k := (le_div_iff₀ p).mp t
  rw [div_mul_eq_mul_div, le_div_iff₀ (by linarith)]
  nlinarith

theorem rawMatchWeights (m : ℝ) (h : 3 ≤ m) :
    (m-3)/(m-1)+2/(m*(m-1))+2/m=1 ∧
    ((m-3)/(m-1))/m+2/(m*(m-1))=1/m := by
  have a : 0 < m := by linarith
  have b : 0 < m-1 := by linarith
  constructor <;> field_simp <;> ring

theorem interpolation {ι : Type} (s : Finset ι) (u x y z : ι → ℝ)
    (a b c : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (one : a+b+c=1)
    (hu : ∀ i ∈ s, 0 ≤ u i) (hx : ∀ i ∈ s, 0 ≤ x i)
    (hy : ∀ i ∈ s, 0 ≤ y i) (hz : ∀ i ∈ s, 0 ≤ z i)
    (h1 : ∑ i ∈ s, u i*x i ≤ 1) (h2 : ∑ i ∈ s, u i*y i ≤ 1)
    (h3 : ∑ i ∈ s, u i*z i ≤ 1) :
    ∑ i ∈ s, u i*((x i)^a*(y i)^b*(z i)^c) ≤ 1 := by
  calc
    _ ≤ ∑ i ∈ s, (a*(u i*x i)+b*(u i*y i)+c*(u i*z i)) := by
      refine sum_le_sum ?_
      intro i hi
      have h := Real.geom_mean_le_arith_mean3_weighted ha hb hc (hx i hi)
          (hy i hi) (hz i hi) one
      exact (mul_le_mul_of_nonneg_left h (hu i hi)).trans_eq (by ring)
    _ ≤ 1 := by
      rw [sum_add_distrib, sum_add_distrib, ← mul_sum, ← mul_sum, ← mul_sum]
      nlinarith only [mul_le_mul_of_nonneg_left h1 ha,
        mul_le_mul_of_nonneg_left h2 hb, mul_le_mul_of_nonneg_left h3 hc, one]


-- One common menu may be minimized before averaging the wall reports.
theorem selectMenu {ι κ : Type}
    (s : Finset ι) (w u a : ι → ℝ) (g : ι → κ → ℝ)
    (pick : ι → κ) (loss : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hn : ∑ i ∈ s, w i = 1)
    (h : ∀ i ∈ s, ∀ j, a i ≤ g i j+loss)
    (pickVal : ∀ i ∈ s, u i = g i (pick i)) :
    ∑ i ∈ s, w i*a i ≤ (∑ i ∈ s, w i*u i)+loss := by
  apply averageTest s w a u loss hw hn
  intro i hi
  rw [pickVal i hi]
  exact h i hi _

theorem passShare (p t q : ℝ) (ht : t < 1)
    (h : p ≤ q+(1-q)*t) : (p-t)/(1-t) ≤ q := by
  rw [div_le_iff₀ (by linarith)]
  linarith

theorem shareWithExcess (m a d : ℝ) (hc : d ≤ m-a)
    (ha : 1 ≤ a) : d ≤ m-1 := by linarith

theorem exactSmallBox {ι : Type} (s : Finset ι)
    (f p : ι → ℝ) (x : ℝ) (hf : 0 ≤ x)
    (h : ∀ i ∈ s, p i ≤ f i) : x*(∑ i ∈ s, p i) ≤ x*(∑ i ∈ s, f i) :=
  mul_le_mul_of_nonneg_left (sum_le_sum h) hf

-- Smooth positive subset table and the fixed-rank check.
theorem bitSquare (a t : ℝ) (h : a^2 = a) :
    (a+t)^2 = (1+2*t)*a+t^2 := by nlinarith

theorem subsetPair (a b t : ℝ) :
    (a+t)*(b+t) = a*b+t*(a+b)+t^2 := by ring

theorem weightedSubsetSquare (a b t : ℝ) (ha : a^2=a) (hb : b^2=b) :
    (a+t)^2*(b+t)^2 =
      (1+2*t)^2*(a*b)+t^2*(1+2*t)*(a+b)+t^4 := by
  rw [bitSquare a t ha, bitSquare b t hb]
  ring

theorem anyPairSum {ι : Type} (s : Finset ι) (u v : ι → ℝ) :
    ∑ i ∈ s, ∑ j ∈ s, (u i*u j)*(v i*v j) = (∑ i ∈ s, u i*v i)^2 := by
  rw [sq, sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  apply sum_congr rfl
  intro j _
  ring

theorem hyperStep (k j : ℝ) (hj : 0 ≤ j) (hk : j+1 ≤ k) :
    (k-j)^2 ≤ k^2-j := by nlinarith

theorem thirdMoment (x : ℝ) :
    x^3=x*(x-1)*(x-2)+3*x*(x-1)+x := by ring

theorem fourthMoment (x : ℝ) :
    x^4=x*(x-1)*(x-2)*(x-3)+6*x*(x-1)*(x-2)+7*x*(x-1)+x := by ring

theorem cornerOdds (u v t k : ℝ) (hv : 0 < v)
    (hk : 0 < k) :
    (u/k)/((v/k)*(v/k)) = k*u/v^2 ∧
    (t/(k*(k-1)))/((v/k)*(v/k)) = k*t/((k-1)*v^2) := by
  constructor
  · field_simp
  · by_cases h : k-1=0
    · simp [h]
    field_simp

theorem twoContacts : (1:ℝ)-(1-(5:ℝ)/15)^2=5/9 := by norm_num

theorem walshSigns (c d a b : ℝ) (ha : a=c+d) (hb : b=c-d) :
    (a^2+b^2)/2 = c^2+d^2 := by rw [ha, hb]; ring


-- A common density for several cuts. All information variables below are
-- unnormalized scalar costs after applying the entropy chain rule.
theorem symmetryCost (s x y a b l : ℝ) (hs : 2 ≤ s) (hl : 0 ≤ l)
    (h : x = y+l) (hb : b ≤ a+l) :
    y+b/(s-1) ≤ x+a/(s-1) := by
  have hp : 0 < s-1 := by linarith
  rw [h]
  field_simp
  nlinarith

theorem residualCost (s d x y z : ℝ) (hs : 2 ≤ s) (hx : x ≤ d)
    (hy : y ≤ d) (hz : 0 ≤ z) :
    (s-2)/(s-1)*d ≤ s/(s-1)*d-(x+y-z)/(s-1) := by
  have hp : 0 < s-1 := by linarith
  field_simp
  linarith

theorem trialIdentity (s x y z q : ℝ) (hs : 1 < s)
    (eqn : q=(1-1/s)*x+y/s) :
    z-x+(z-y)/(s-1) = s/(s-1)*(z-q) := by
  have hp : 0 < s-1 := by linarith
  have hp' : 0 < s := by linarith
  rw [eqn]
  field_simp
  ring

theorem productFitCost (x y z a b c : ℝ) :
    (x+y-z)-(a+b-c) = (x-a)+(y-b)-(z-c) := by ring

theorem logRatioSpan (a b c q : ℝ)
    (ha : |a| ≤ q) (hb : |b| ≤ q) (hc : |c| ≤ q) :
    |a+b-c| ≤ 3*q := by
  rw [abs_le] at *
  constructor <;> linarith

theorem jointContraction (s e r : ℝ) (hs : 3 < s) (h : r ≤ e+3*r/s) :
    r ≤ s*e/(s-3) := by
  have hp : 0 < s := by linarith
  have h1 : r-e ≤ 3*r/s := by linarith
  rw [le_div_iff₀ hp] at h1
  rw [le_div_iff₀ (by linarith : 0 < s-3)]
  linarith

theorem jointError (n e a b x y : ℝ) (he : 0 < 1-e)
    (h : (1-e)*(x-y) ≤ n*a*b) : x ≤ y+n*a*b/(1-e) := by
  rw [← sub_le_iff_le_add', le_div_iff₀ he]
  linarith

-- A positive kernel dominated entrywise by the full transfer.
theorem matrixDomination {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (a b : ι → κ → ℝ) (x : κ → ℝ) (h : κ → ℝ)
    (ha : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ a i j)
    (hab : ∀ i ∈ s, ∀ j ∈ t, a i j ≤ b i j)
    (hx : ∀ j ∈ t, |x j| ≤ h j) :
    ∑ i ∈ s, (∑ j ∈ t, a i j*x j)^2 ≤
      ∑ i ∈ s, (∑ j ∈ t, b i j*h j)^2 := by
  refine sum_le_sum ?_
  intro i hi
  have e : |∑ j ∈ t, a i j*x j| ≤ ∑ j ∈ t, b i j*h j := by
    apply le_trans (abs_sum_le_sum_abs _ _)
    refine sum_le_sum ?_
    intro j hj
    rw [abs_mul, abs_of_nonneg (ha i hi j hj)]
    exact mul_le_mul (hab i hi j hj) (hx j hj) (abs_nonneg _)
      ((ha i hi j hj).trans (hab i hi j hj))
  have p := pow_le_pow_left₀ (abs_nonneg _) e 2
  rwa [sq_abs] at p

theorem gateEnergy {ι : Type} (s : Finset ι) (x y d : ι → ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hy : ∀ i ∈ s, x i ≤ y i) :
    ∑ i ∈ s, (x i)^2 ≤
      (∑ i ∈ s, d i*x i)+(∑ i ∈ s, (y i-d i)*x i) := by
  rw [← sum_add_distrib]
  refine sum_le_sum ?_
  intro i hi
  nlinarith only [mul_le_mul_of_nonneg_right (hy i hi) (hx i hi)]

theorem clippedCell (f d n : ℝ) (hf : 0 ≤ f) (hd : 0 ≤ d) (hn : 0 ≤ n) :
    0 ≤ max (f-n*d) 0 ∧ max (f-n*d) 0 ≤ f ∧
    f-max (f-n*d) 0 ≤ n*d ∧ n*(d*max (f-n*d) 0) ≤ f^2 := by
  rcases le_total (f-n*d) 0 with h | h
  · rw [max_eq_right h]
    exact ⟨le_rfl, hf, by linarith, by nlinarith⟩
  · rw [max_eq_left h]
    exact ⟨h, sub_le_self _ (mul_nonneg hn hd), by linarith,
      by nlinarith only [sq_nonneg (n*d), sq_nonneg (f-n*d), mul_nonneg hf h]⟩

theorem clippedProjection {ι : Type} (s : Finset ι) (f d : ι → ℝ)
    (n : ℝ) (hn : 0 < n) (hf : ∀ i ∈ s, 0 ≤ f i) (hd : ∀ i ∈ s, 0 ≤ d i)
    (h : ∑ i ∈ s, (f i)^2 = 1) :
    ∑ i ∈ s, d i * max (f i-n*d i) 0 ≤ 1/n := by
  rw [le_div_iff₀ hn, mul_comm, mul_sum]
  refine le_trans ?_ h.le
  exact sum_le_sum fun i hi =>
    (clippedCell (f i) (d i) n (hf i hi) (hd i hi) hn.le).2.2.2

theorem twoClips (n d e f h u v a b : ℝ)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hf : u ≤ f) (hh : v ≤ h)
    (hl : f-u ≤ n*d) (hr : h-v ≤ n*e)
    (ha : 0 ≤ a) (hb : a ≤ b) :
    f*a*h ≤ u*b*v+n*(d*a*h+f*a*e) := by
  have h0 : 0 ≤ h := hv.trans hh
  have f0 : 0 ≤ f := hu.trans hf
  nlinarith only [
    mul_le_mul_of_nonneg_right hl (mul_nonneg ha h0),
    mul_le_mul_of_nonneg_right hr (mul_nonneg f0 ha),
    mul_nonneg (mul_nonneg (sub_nonneg.mpr hf) ha) (sub_nonneg.mpr hh),
    mul_le_mul_of_nonneg_right hb (mul_nonneg hu hv)]

theorem clippedTransfer (x y c d n k l : ℝ)
    (a : x ≤ y+n*(c+d)) (b : y ≤ k+1/n^2) (h : c+d = l) :
    x ≤ k+1/n^2+n*l := by rw [← h]; linarith

theorem unitPlateau (t k a b c d x y : ℝ)
    (hc : 0 ≤ c) (hd : 0 ≤ d) (ht : 0 ≤ t)
    (hu : a^2+c^2 ≤ 1) (hv : b^2+d^2 ≤ 1)
    (h : (1+t)*k ≤ 1) (hx : x ≤ a*b+k*c*d) (hy : y ≤ k*c*d) :
    x+t*y ≤ 1 := by
  nlinarith only [hu,hv,hx,mul_le_mul_of_nonneg_left hy ht,
    mul_le_mul_of_nonneg_right h (mul_nonneg hc hd),
    sq_nonneg (a-b), sq_nonneg (c-d)]

theorem plateauBack (t x g w : ℝ) (ht : 0 < t) (h : x+t*g ≤ 1+w) :
    g ≤ (1-x+w)/t := by
  rw [le_div_iff₀ ht]
  linarith

theorem nonnegativeDiag {ι : Type} (s : Finset ι) (f g : ι → ℝ) :
    ∑ i ∈ s, f i*g i ≤
      Real.sqrt (∑ i ∈ s, (f i)^2)*Real.sqrt (∑ i ∈ s, (g i)^2) := by
  have t := sum_mul_sq_le_sq_mul_sq s f g
  have k := Real.sqrt_le_sqrt t
  rw [Real.sqrt_sq_eq_abs, Real.sqrt_mul (sum_nonneg fun _ _ => sq_nonneg _)] at k
  exact (le_abs_self _).trans k

theorem weightedReturn (s p x y z : ℝ) (hs : 0 < s) (hz : 0 < z)
    (hp : p=s^2/z) :
    p*x*y*Real.sqrt z/Real.sqrt p = s*x*y := by
  rw [hp, Real.sqrt_div (sq_nonneg _), Real.sqrt_sq hs.le]
  have a := Real.sqrt_pos.mpr hz
  field_simp
  rw [Real.sq_sqrt hz.le]
  ring

theorem pathCost (h p r q a b z : ℝ) :
    h-p+(r-a-b)/2-z/2=(h-p)-(q-r)/2+(q-a-b)/2-z/2 := by ring

theorem pathCostSeparation (a b c d : ℝ) :
    (a-b)/2+(c-d)/2=(a+c)/2-(b+d)/2 := by ring


-- Alternating even traces, pointwise domination, and sign tests.
theorem positivePairing {ι : Type} (s : Finset ι) (w a b : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∀ i ∈ s, a i ≤ b i) :
    ∑ i ∈ s, w i*a i ≤ ∑ i ∈ s, w i*b i :=
  sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hw i hi)

theorem evenMomentStep (x y z : ℝ) (n : ℕ)
    (hy : 0 ≤ y) (hz : 0 ≤ z)
    (h : x^(n+1) ≤ z+x^n*y) : (max (x-y) 0)^(n+1) ≤ z := by
  rcases le_total (x-y) 0 with a | a
  · rw [max_eq_right a, zero_pow (by omega)]
    exact hz
  rw [max_eq_left a, pow_succ]
  rw [pow_succ] at h
  have h0 := pow_le_pow_left₀ a (sub_le_self x hy) n
  nlinarith only [h, mul_le_mul_of_nonneg_right h0 a]

theorem returnMoment (n : ℕ) (x y z b : ℝ)
    (hy : 0 ≤ y) (hx : x ≤ y+b) (h : z ≤ y^n*x) :
    z ≤ y^(n+1)+y^n*b := by
  rw [pow_succ]
  nlinarith only [h, mul_le_mul_of_nonneg_left hx (pow_nonneg hy n)]

theorem powerWeights (s z v g : ℝ) (hs : 0 < s) (hz : 0 < z) (hv : 0 < v) :
    (s^2/z)*(z/v)*(g/s)=s*g/v ∧
    (s^2/z)*((z/v)*(g/s))^2=z*g^2/v^2 := by
  constructor <;> field_simp

theorem returnProjectionError {ι : Type} (s : Finset ι)
    (d p a b : ι → ℝ) (h : ∀ i ∈ s, p i ≤ d i)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, a i ≤ b i) :
    0 ≤ ∑ i ∈ s, (d i-p i)*a i ∧
    ∑ i ∈ s, (d i-p i)*a i ≤ ∑ i ∈ s, (d i-p i)*b i := by
  have ht (i) (hi : i ∈ s) := sub_nonneg.mpr (h i hi)
  exact ⟨sum_nonneg fun i hi => mul_nonneg (ht i hi) (ha i hi),
    positivePairing s _ _ _ ht hb⟩

theorem traceSubtraction (x z e r y : ℝ)
    (h : x ≤ z-r+e) (hz : 0 < z) (hy : y ≤ x/z) :
    y-1+r/z ≤ e/z := by
  have b := (le_div_iff₀ hz).mp hy
  rw [← le_sub_iff_add_le, ← sub_div, le_div_iff₀ hz]
  linarith

theorem phaseMoment (n : ℕ) (s z t u e x r : ℝ) (ht : 1 ≤ t)
    (h : x ≤ z+(t^n-1)*u) (hu : u ≤ s+e) (hz : z ≤ r+s) :
    x ≤ r+t^n*s+(t^n-1)*e := by
  have tt := one_le_pow₀ ht (n := n)
  nlinarith only [h, hz, mul_le_mul_of_nonneg_left hu (sub_nonneg.mpr tt)]

theorem phaseModulus (b a c : ℝ) (hb : 0 ≤ b) (ha : 0 ≤ a) (hc : |c| ≤ 1) :
    |b+c*a| ≤ b+a := by
  apply le_trans (abs_add_le _ _)
  rw [abs_mul, abs_of_nonneg ha, abs_of_nonneg hb]
  nlinarith only [mul_le_mul_of_nonneg_right hc ha]

theorem signedCell (a b : ℝ) :
    |a| * b-a*b = 2*(max (-a) 0)*b := by
  rcases le_total a 0 with h | h
  · rw [abs_of_nonpos h, max_eq_left (neg_nonneg.mpr h)]
    ring
  · rw [abs_of_nonneg h, max_eq_right (neg_nonpos.mpr h)]
    ring

theorem signTotal {ι : Type} (s : Finset ι) (v a : ι → ℝ) :
    (∑ i ∈ s, |v i| * a i)-(∑ i ∈ s, v i*a i)=
      2*∑ i ∈ s, max (-v i) 0*a i := by
  rw [← sum_sub_distrib, mul_sum]
  refine sum_congr rfl ?_
  intro i hi
  rw [signedCell]
  ring

theorem signLower (r a b e z : ℝ) (h : |r-a|+b ≤ r+e)
    (hz : b-a=2*z) : 2*z ≤ e := by linarith [le_abs_self (r-a)]


-- Powers of the true wall marginal and the one-wall filter.
theorem spectralDifference {ι : Type} (s : Finset ι)
    (w v : ι → ℝ) (k : ℕ) :
    (∑ i ∈ s, (w i)^2*(v i)^(2*k))-(∑ i ∈ s, (w i)^2*(v i)^(2*k+1)) =
      ∑ i ∈ s, ((v i)^k*w i)^2*(1-v i) := by
  rw [← sum_sub_distrib]
  apply sum_congr rfl
  intro i _
  rw [pow_succ, mul_pow, ← pow_mul, mul_comm k 2]
  ring

theorem oneWallPower {ι : Type} (s : Finset ι)
    (w v : ι → ℝ) (h : ℝ) (k : ℕ) (hv : ∀ i ∈ s, v i ≤ h) :
    (1-h)*(∑ i ∈ s, ((v i)^k*w i)^2) ≤
     ∑ i ∈ s, ((v i)^k*w i)^2*(1-v i) := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  nlinarith only [mul_le_mul_of_nonneg_right (hv i hi) (sq_nonneg ((v i)^k*w i))]

theorem inverseSpectralScale {ι : Type} (s : Finset ι)
    (w v : ι → ℝ) (t : ℝ) (k : ℕ) (ht : 0 ≤ t)
    (hv : ∀ i ∈ s, t < v i) :
    (∑ i ∈ s, (w i*(t/v i)^k)^2) ≤ ∑ i ∈ s, (w i)^2 := by
  apply sum_le_sum
  intro i hi
  have hp := ht.trans_lt (hv i hi)
  have hm : (t/v i)^k ≤ 1 := pow_le_one₀ (div_nonneg ht hp.le)
    ((div_le_one hp).mpr (hv i hi).le)
  rw [mul_pow]
  apply mul_le_of_le_one_right (sq_nonneg _)
  exact pow_le_one₀ (pow_nonneg (div_nonneg ht hp.le) k) hm

theorem scaledEntry (w t a : ℝ) (ha : 0 < a) (k : ℕ) :
    a^k*(w*(t/a)^k)=t^k*w := by
  rw [div_pow]
  field_simp

theorem momentSqueeze (t r p q z u v : ℝ) (k : ℕ)
    (hz : 0 ≤ z) (hr : r ≤ p+q)
    (h : t^(k+1)*u ≤ z*r) (hq : q ≤ v) :
    t^(k+1)*u ≤ z*(p+v) :=
  h.trans (mul_le_mul_of_nonneg_left (by linarith) hz)

theorem filterTail {ι : Type} (s : Finset ι) (f w : ι → ℝ)
    (n : ℝ) (hn : 0 < n) (hw : ∀ i ∈ s, 0 ≤ w i)
    (h : ∀ i ∈ s, n*w i ≤ f i) (hu : ∑ i ∈ s, (f i)^2 ≤ 1) :
    (∑ i ∈ s, (w i)^2) ≤ 1/n^2 := by
  rw [le_div_iff₀ (by positivity : 0 < n^2), sum_mul]
  apply le_trans _ hu
  apply sum_le_sum
  intro i hi
  rw [mul_comm, ← mul_pow]
  exact pow_le_pow_left₀ (mul_nonneg hn.le (hw i hi)) (h i hi) 2

theorem filterThreshold (f w n r b : ℝ)
    (hn : 0 ≤ n) (hb : 0 < b) (hf : f ≤ n*w) (hr : b*w ≤ r) :
    f ≤ n/b*r := by
  rw [div_mul_eq_mul_div, le_div_iff₀ hb]
  nlinarith only [mul_le_mul_of_nonneg_right hf hb.le,
    mul_le_mul_of_nonneg_left hr hn]

theorem filterResponse (x y n b p q t : ℝ)
    (h : x ≤ n/b*p+q/n) (hy : y ≤ x*t) (ht : 0 ≤ t) :
    y ≤ (n/b*p+q/n)*t := hy.trans (mul_le_mul_of_nonneg_right h ht)

theorem oppositeMarkers (x y a b : ℝ)
    (eq : x-y=a-b) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    |x-y| ≤ a+b := by rw [eq, abs_le]; constructor <;> linarith

theorem splitTrace {ι : Type} (s : Finset ι) (m w : ι → ℝ)
    (k : ℕ) (t : ℝ)
    (ht : ∀ i ∈ s, t^(2*k) ≤ (w i)^(2*k))
    (hm : ∀ i ∈ s, 0 ≤ m i) :
    t^(2*k)*(∑ i ∈ s, m i) ≤ ∑ i ∈ s, m i*(w i)^(2*k) := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => (mul_comm _ _).le.trans
    (mul_le_mul_of_nonneg_left (ht i hi) (hm i hi))

theorem darkTraceUpper {ι : Type} (s : Finset ι) (u : ι → ℝ)
    (k : ℕ) (t : ℝ) (hu : ∀ i ∈ s, 0 ≤ u i)
    (ht : ∀ i ∈ s, u i ≤ t) :
    (∑ i ∈ s, (u i)^(2*k+2)) ≤
      t^(2*k)*(∑ i ∈ s, (u i)^2) := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [pow_add]
  exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (hu i hi) (ht i hi) _)
    (sq_nonneg _)


-- Squaring one wall ratio leaves the conditional bridge untouched.
theorem oneWallTotal {ι : Type} (s : Finset ι) (w h : ι → ℝ)
    (b : ℝ) (hw : ∀ i ∈ s, 0 < w i)
    (hb : 0 < b) (hu : ∑ i ∈ s, (h i)^2 = b) :
    ∑ i ∈ s, (w i)^2*(h i/w i)^2/b = 1 := by
  rw [← sum_div]
  have hh : ∑ i ∈ s, (w i)^2*(h i/w i)^2 = b := by
    refine Eq.trans ?_ hu
    apply sum_congr rfl
    intro i hi
    have ht := hw i hi
    field_simp
  rw [hh, div_self hb.ne']

theorem preserveConditional (p q c : ℝ) (hq : 0 < q) (hc : 0 < c) :
    c*p/(c*q) = p/q := by field_simp

theorem oneWallPass {ι : Type} (s : Finset ι) (p r : ι → ℝ)
    (b : ℝ) (hb : 0 < b) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hr : ∀ i ∈ s, b ≤ r i) :
    b^2*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, (r i)^2*p i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right
    (pow_le_pow_left₀ hb.le (hr i hi) 2) (hp i hi)

theorem ratioSecondBound {ι : Type} (s : Finset ι) (p r : ι → ℝ)
    (b z : ℝ) (hb : 0 < b) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hr : ∀ i ∈ s, (r i)^2 ≤ z) (hu : ∑ i ∈ s, (r i)^2*p i=b) :
    (∑ i ∈ s, ((r i)^2/b)^2*p i) ≤ z/b := by
  calc
    _ ≤ ∑ i ∈ s, (z/b^2)*((r i)^2*p i) := by
      apply sum_le_sum
      intro i hi
      have ht := mul_le_mul_of_nonneg_right (hr i hi)
        (mul_nonneg (sq_nonneg (r i)) (hp i hi))
      field_simp
      linarith
    _ = z/b := by rw [← mul_sum, hu]; field_simp

#print axioms fourSquares
#print axioms fourMass
#print axioms weightCell
#print axioms completeCell
#print axioms weightSquare
#print axioms projectedSquare
#print axioms selectedMass
#print axioms poleTail
#print axioms normalizeColumn
#print axioms columnMixture
#print axioms reportBound
#print axioms reportUnit
#print axioms weightedVariance
#print axioms normedReportError
#print axioms quantizedError
#print axioms thermalTail
#print axioms gramPlane
#print axioms evenOdd
#print axioms foldedProduct
#print axioms storedBoth
#print axioms projectionChoice
#print axioms traceOddCauchy
#print axioms oddInterpolation
#print axioms productOverlap
#print axioms finiteHolder
#print axioms highExponent
#print axioms highSmall
#print axioms highLarge
#print axioms highPower
#print axioms negativeLog
#print axioms lossExp
#print axioms lowerAllowance
#print axioms powerTangent
#print axioms powerAllowance
#print axioms averageTest
#print axioms positiveEvent
#print axioms gateTotal
#print axioms inverseAllowance
#print axioms matchedTrace
#print axioms fixedCost
#print axioms fixedScale
#print axioms pairNorm
#print axioms schurBound
#print axioms ratioContraction
#print axioms contractionRemainder
#print axioms rawMatchWeights
#print axioms interpolation
#print axioms selectMenu
#print axioms passShare
#print axioms shareWithExcess
#print axioms exactSmallBox
#print axioms bitSquare
#print axioms subsetPair
#print axioms weightedSubsetSquare
#print axioms anyPairSum
#print axioms hyperStep
#print axioms thirdMoment
#print axioms fourthMoment
#print axioms cornerOdds
#print axioms twoContacts
#print axioms walshSigns
#print axioms symmetryCost
#print axioms residualCost
#print axioms trialIdentity
#print axioms productFitCost
#print axioms logRatioSpan
#print axioms jointContraction
#print axioms jointError
#print axioms matrixDomination
#print axioms gateEnergy
#print axioms clippedCell
#print axioms clippedProjection
#print axioms twoClips
#print axioms clippedTransfer
#print axioms unitPlateau
#print axioms plateauBack
#print axioms nonnegativeDiag
#print axioms weightedReturn
#print axioms pathCost
#print axioms pathCostSeparation
#print axioms positivePairing
#print axioms evenMomentStep
#print axioms returnMoment
#print axioms powerWeights
#print axioms returnProjectionError
#print axioms traceSubtraction
#print axioms phaseMoment
#print axioms phaseModulus
#print axioms signedCell
#print axioms signTotal
#print axioms signLower
#print axioms spectralDifference
#print axioms oneWallPower
#print axioms inverseSpectralScale
#print axioms scaledEntry
#print axioms momentSqueeze
#print axioms filterTail
#print axioms filterThreshold
#print axioms filterResponse
#print axioms oppositeMarkers
#print axioms splitTrace
#print axioms darkTraceUpper
#print axioms oneWallTotal
#print axioms preserveConditional
#print axioms oneWallPass
#print axioms ratioSecondBound

end Bow214
