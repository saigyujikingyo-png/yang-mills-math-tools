import Mathlib.Data.Real.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite and scalar parts of the bridge identities. See README for the measure arguments. -/
noncomputable section
namespace Cavity192
open Finset

theorem jointRatio (A D B F Z M N : ℝ)
    (hD : 0 < D) (hF : 0 < F) (hZ : 0 < Z) (hM : 0 < M) (hN : 0 < N) :
    (A * D * B * F / Z) / ((F * M / Z) * (D * N / Z)) =
      Z * A * B / (M * N) := by field_simp

theorem redraw (p u v : ℝ) (hp : 0 < p) (hu : 0 < u) (hv : 0 < v) :
    p / (p / (u * v)) = u * v := by field_simp

theorem conditionalRatio (p u v : ℝ) (hu : 0 < u) (hv : 0 < v) :
    (p / u) / v = p / (u * v) := by field_simp

theorem carrySource {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∑ i ∈ s, q i = 1) :
    ∑ i ∈ s, p i * (q i / p i) = 1 := by
  rw [← hq]
  apply sum_congr rfl
  intro i hi
  have h := hp i hi
  field_simp

theorem oneBridge {ι : Type*} (s : Finset ι) (p q d : ι → ℝ)
    (hd : ∀ i ∈ s, 0 < d i)
    (ha : ∀ i ∈ s, p i = d i * q i) (hq : ∑ i ∈ s, q i = 1) :
    ∑ i ∈ s, p i / d i = 1 := by
  calc
    _ = ∑ i ∈ s, q i := by
      apply sum_congr rfl
      intro i hi
      have h := hd i hi
      rw [ha i hi]
      field_simp
    _ = 1 := hq

/- With the exterior fixed, p and q are the old and new cut marginals.
   The conditional filling k is common.  Its q-mixture is ρ. -/
theorem redrawPredictor {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p q : ι → ℝ) (k : ι → κ → ℝ) (ρ a : κ → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∀ i ∈ s, 0 < q i)
    (hm : ∀ y ∈ t, ρ y = ∑ i ∈ s, q i * k i y)
    (hρ : ∀ y ∈ t, 0 < ρ y) (ha : ∑ y ∈ t, a y = 1) :
    (∑ y ∈ t, (∑ i ∈ s, p i * k i y / (p i / q i)) * (a y / ρ y)) = 1 := by
  refine Eq.trans ?_ (carrySource t ρ a hρ ha)
  apply sum_congr rfl
  intro y hy
  congr 1
  rw [hm y hy]
  apply sum_congr rfl
  intro i hi
  have h₁ := hp i hi
  have h₂ := hq i hi
  field_simp

theorem staleEndpoint :
    (9:ℝ)/16 * (27/34 * (9/10) + 7/34 * (1/2)) +
       7/16 * (27/34 * (1/2) + 7/34 * (1/10)) = 437/680 ∧
    (437:ℝ)/680 * ((25/34)/(5/8)) + 243/680 * ((9/34)/(3/8)) = 1457/1445 ∧
    (1457:ℝ)/1445 > 1 := by norm_num

theorem mixtureSum {ι : Type*} (s : Finset ι) (u r : ι → ℝ)
    (hu : ∑ i ∈ s, u i = 1) (hr : ∀ i ∈ s, r i = 1) :
    ∑ i ∈ s, u i * r i = 1 := by
  rw [← hu]
  apply sum_congr rfl
  intro i hi
  rw [hr i hi, mul_one]

theorem sourceCost (k p d L : ℝ) (hk : L*p ≤ k) (hp : 0 < p) (hd : 0 < d) :
    L * (1/d) ≤ k / p / d := by
  rw [← mul_div_assoc, mul_one]
  exact div_le_div_of_nonneg_right ((le_div_iff₀ hp).mpr hk) hd.le

theorem outerGate (Q K R W b : ℝ) (hQ : Q ≤ 2 * R)
    (hb : 0 ≤ b*W) (hK : b * W * R ≤ K) :
    b * W / 2 * Q ≤ K := by
  linarith [mul_le_mul_of_nonneg_left hQ hb]

theorem sourceMarkov {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (z : ℝ)
    (h : ∀ i ∈ s, z*p i ≤ q i) (hq : ∑ i ∈ s, q i ≤ 1) :
    z * (∑ i ∈ s, p i) ≤ 1 := by
  rw [mul_sum]
  exact (sum_le_sum h).trans hq

theorem nestedFirst {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (z : ℝ)
    (hz : 0 ≤ z) (h : ∀ i ∈ s, p i ≤ z*q i) (hq : ∑ i ∈ s, q i ≤ 1) :
    ∑ i ∈ s, p i ≤ z := by
  calc
    _ ≤ ∑ i ∈ s, z*q i := sum_le_sum h
    _ = z * (∑ i ∈ s, q i) := (mul_sum ..).symm
    _ ≤ z := by simpa using mul_le_mul_of_nonneg_left hq hz

theorem commonRoot (g f e d : ℝ) (hg : d-e-f ≤ g) :
    d-6*e-f ≤ g-e-2*e-2*e := by linarith

theorem crossRatio (a b c d e f g h m n x y z : ℝ)
    (hc : 0 < c) (hd : 0 < d) (hg : 0 < g) (hh : 0 < h)
    (hm : 0 < m) (hn : 0 < n) (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) :
    ((z*a*e/(m*x)) * (z*b*f/(n*y))) / ((z*c*g/(m*y)) * (z*d*h/(n*x))) =
       (a*b/(c*d)) * (e*f/(g*h)) := by field_simp

theorem endpointScale (a b c d s t u v : ℝ)
    (hc : 0 < c) (hd : 0 < d) (hs : 0 < s) (ht : 0 < t)
    (hu : 0 < u) (hv : 0 < v) :
    ((s*a*u)*(t*b*v))/((s*c*v)*(t*d*u)) = a*b/(c*d) := by field_simp

theorem swapLaw (a b c d : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    a*b/(a*b/(c*d))=c*d := by field_simp

theorem exchangePosterior (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    q / (p+q) = 1 / (1+p/q) := by
  have hs : 0 < p+q := by positivity
  field_simp
  ring

theorem fourFactors (a b c d : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    1 / ((a*b)/(c*d)) = (1/a)*(1/b)*c*d := by field_simp

theorem fourCauchy {ι : Type*} (s : Finset ι) (a b c d : ι → ℝ) :
    (∑ i ∈ s, a i*b i*(c i*d i))^4 ≤
      (∑ i ∈ s, a i^4) * (∑ i ∈ s, b i^4) *
      ((∑ i ∈ s, c i^4) * (∑ i ∈ s, d i^4)) := by
  have h₁ := sum_mul_sq_le_sq_mul_sq s (fun i => a i*b i) (fun i => c i*d i)
  have h₂ := sum_mul_sq_le_sq_mul_sq s (fun i => (a i)^2) (fun i => (b i)^2)
  have h₃ := sum_mul_sq_le_sq_mul_sq s (fun i => (c i)^2) (fun i => (d i)^2)
  simp only [← mul_pow, ← pow_mul] at h₂ h₃
  have t := pow_le_pow_left₀ (sq_nonneg _) h₁ 2
  rw [← pow_mul, mul_pow] at t
  exact t.trans (mul_le_mul h₂ h₃ (sq_nonneg _) (le_trans (sq_nonneg _) h₂))

theorem weightedFourth (x a b c d : ℝ) (hx : x^4 = a*b*c*d) (p : ℝ) :
    (p*x)^4 = (p*a)*(p*b)*(p*c)*(p*d) := by
  rw [mul_pow, hx]
  ring

theorem partnerQuantile (x w e : ℝ) (he : 0 < e) (hw : 0 ≤ w) (h : e*x ≤ w) :
    x ≤ w/e ∧ 0 ≤ w/e := by
  exact ⟨(le_div_iff₀ he).mpr (by linarith), div_nonneg hw he.le⟩

theorem positivePartner (q h e : ℝ) (hq : 2*e ≤ q) (hh : h ≤ e) :
    e ≤ q-h := by linarith

theorem quantileFourth (x w e d L : ℝ) (hx : 0 ≤ x) (he : 0 < e)
    (h : e*x ≤ w) (h₄ : w^4 ≤ d/L) : e^4 * x^4 ≤ d/L := by
  rw [← mul_pow]
  exact (pow_le_pow_left₀ (by positivity) h 4).trans h₄

theorem weightCost {ι : Type*} (s : Finset ι) (p q d : ι → ℝ) (e L : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, e^4*(q i)^4 ≤ d i/L) :
    e^4 * (∑ i ∈ s, p i * (q i)^4) ≤ (∑ i ∈ s, p i * d i) / L := by
  rw [mul_sum, sum_div]
  apply sum_le_sum
  intro i hi
  rw [mul_left_comm, mul_div_assoc]
  exact mul_le_mul_of_nonneg_left (h i hi) (hp i hi)

theorem threshold (m D e L : ℝ) (he : 0 < e) (hL : 0 < L)
    (h : e^4*m ≤ D/L) (hD : D ≤ 1/(e*L)) :
    e^5*L^2*m ≤ 1 := by
  rw [le_div_iff₀ hL] at h
  have t := h.trans hD
  rw [le_div_iff₀ (by positivity : 0 < e*L)] at t
  linarith

theorem oneBad (q z t : ℝ) (ht : 0 < t) (hz : z = 1/t)
    (h : q ≤ z) : q*t ≤ 1 := (le_div_iff₀ ht).mp (by simpa [hz] using h)

theorem commonLaw (d g p q : ℝ) (hd : 0 < d) (hg : 0 < g)
    (h : d*g ≤ p+q) (hq : q ≤ d*g/2) : d*g ≤ 2*p ∧ 0 < p := by
  constructor <;> nlinarith

theorem logTangent (d z : ℝ) (hd : 0 < d) (hz : 0 < z) :
    1 + Real.log z - z/d ≤ Real.log d := by
  have h := Real.log_le_sub_one_of_pos (div_pos hz hd)
  rw [Real.log_div hz.ne' hd.ne'] at h
  linarith

theorem geometricMean {ι : Type*} (s : Finset ι) (d : ι → ℝ) (z : ℝ)
    (hd : ∀ i ∈ s, 0 < d i) (hz : 0 < z)
    (h : z * (∑ i ∈ s, 1 / d i) ≤ (s.card:ℝ)) :
    (s.card:ℝ) * Real.log z ≤ ∑ i ∈ s, Real.log (d i) := by
  have t := sum_le_sum (fun i hi => logTangent (d i) z (hd i hi) hz)
  simp_rw [← mul_one_div z] at t
  rw [sum_sub_distrib, ← mul_sum, sum_const, nsmul_eq_mul] at t
  linarith

theorem powerCounting (m p : ℕ) :
    (m+1)*p + m*(p+1) = 2*m*p + m + p := by ring

theorem halfArm (r s w : ℝ) (h : w ≤ r*s) (hr : 0 ≤ r) (hs : 0 ≤ s) :
    w ≤ (max r s)^2 := by
  rw [sq]
  exact h.trans (mul_le_mul (le_max_left ..) (le_max_right ..) hs (hr.trans (le_max_left ..)))

theorem firstLine (A x y : ℝ) (h : 0 ≤ (A-x)*(y-1)) :
    x*y ≤ x + A*(y-1) := by linarith

theorem orderedFactors (a b t u : ℝ) (ha : 1 ≤ a) (hb : 1 ≤ b)
    (ht : 0 ≤ t) (hu : t ≤ u) :
    (a-1)*(b-1)*t*(1-u) ≤ (a-1)*(b-1)*t*(1-t) := by
  exact mul_le_mul_of_nonneg_left (by linarith)
    (mul_nonneg (mul_nonneg (by linarith) (by linarith)) ht)

theorem maxVariance (r s t : ℝ) :
    (1+(r^2-1)*t)*(1+(s^2-1)*t) -
          (r+s)^2*t*(1-t) = (1-(1+r*s)*t)^2 := by ring

theorem crossLimit (r s : ℝ) :
    (r+s)^2 + (r^2-1)*(s^2-1) = (1+r*s)^2 := by ring

theorem contractionUpper (r s a b : ℝ) (hr : 1 ≤ r) (hs : 1 ≤ s)
    (ha : 0 ≤ a) (hb : a ≤ b) :
    1 + (r^2-1)*(s^2-1)*a*(1-b) / ((1+(r^2-1)*a)*(1+(s^2-1)*b)) ≤
        (1+r*s)^2 / (r+s)^2 := by
  have hu : 0 ≤ r^2-1 := by nlinarith
  have hv : 0 ≤ s^2-1 := by nlinarith
  have hb₀ := ha.trans hb
  have hp : 0 < (1+(r^2-1)*a)*(1+(s^2-1)*b) := by positivity
  have hq : 0 < (r+s)^2 := by positivity
  have h₁ : (r+s)^2*a*(1-b) ≤ (r+s)^2*a*(1-a) :=
    mul_le_mul_of_nonneg_left (by linarith) (by positivity)
  have h₂ : (r+s)^2*a*(1-a) ≤ (1+(r^2-1)*a)*(1+(s^2-1)*a) :=
    sub_nonneg.mp ((maxVariance r s a).symm ▸ sq_nonneg (1-(1+r*s)*a))
  have h₃ : (1+(r^2-1)*a)*(1+(s^2-1)*a) ≤ (1+(r^2-1)*a)*(1+(s^2-1)*b) :=
    mul_le_mul_of_nonneg_left (add_le_add_right (mul_le_mul_of_nonneg_left hb hv) 1)
      (by positivity)
  rw [← crossLimit, add_div, div_self hq.ne']
  apply add_le_add_right
  rw [div_le_div_iff₀ hp hq]
  have bound := mul_le_mul_of_nonneg_left (h₁.trans (h₂.trans h₃)) (mul_nonneg hu hv)
  linarith

theorem composeRatio (r s : ℝ) (hr : 0 < r) (hs : 0 < s) :
    (1/r + 1/s)/(1+(1/r)*(1/s)) = (r+s)/(1+r*s) := by
  field_simp
  ring

theorem sumSlabs (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (ha' : a < 1) (hb' : b < 1) :
    a/(1-a) + b/(1-b) ≤ (a+b)/(1+a*b) / (1-(a+b)/(1+a*b)) := by
  have h1 : 0 < 1-a := by linarith
  have h2 : 0 < 1-b := by linarith
  have h3 : 0 < 1+a*b := by positivity
  have h4 : 0 < 1-(a+b)/(1+a*b) := by
    rw [sub_pos, div_lt_iff₀ h3]
    nlinarith [mul_pos h1 h2]
  have k : (a+b)/(1+a*b) / (1-(a+b)/(1+a*b)) = (a+b)/((1-a)*(1-b)) := by
    rw [div_eq_div_iff h4.ne' (mul_pos h1 h2).ne']
    field_simp
    ring
  rw [k]
  field_simp
  nlinarith

theorem constantSlab (x : ℝ) :
    (1+x)/(1+1*x) = 1 ∨ x = -1 := by
  by_cases h : x = -1
  · exact Or.inr h
  · left
    rw [one_mul, div_self]
    exact fun he => h (by linarith)

theorem fractionLower (s k : ℝ) (hs : 0 ≤ s) (hk : k < 1)
    (h : s ≤ k/(1-k)) : s/(1+s) ≤ k := by
  rw [div_le_iff₀ (by linarith : 0 < 1+s)]
  rw [le_div_iff₀ (by linarith : 0 < 1-k)] at h
  linarith

theorem finiteScale (d w u : ℝ) (hd : 0 < d) (h : d*w ≤ u) :
    w ≤ u/d := (le_div_iff₀ hd).mpr (by linarith)

theorem normalPrior (p X t : ℝ) (hp : 1 ≤ X*p) (ht : 0 ≤ t) (ht' : t ≤ 1) :
    t^2 ≤ X*(p*t) := by nlinarith [mul_le_mul_of_nonneg_right hp ht]

theorem heatJoin (x y p : ℝ) :
    x*(y+(1-y)*p)+(1-x)*p = x*y + (1-x*y)*p := by ring

theorem graphRatio (r N : ℝ) (hr : r < 1) (hN : 0 < N) :
    (r+(1-r)/N)/((1-r)/N) = 1 + N*r/(1-r) := by
  have h : 0 < 1-r := by linarith
  field_simp
  ring

theorem graphTrace (N : ℝ) (hN : 1 ≤ N) :
    (N-1)/N^3 ≤ 1/N^2 := by
  have hp : 0 < N := by linarith
  field_simp
  linarith

theorem stageBound (t r : ℝ) (ht' : t ≤ 1) :
    r*t ≤ r*t + 1-t ∧ 0 ≤ 1-t := by constructor <;> linarith

theorem graphScale (n : ℝ) (hn : 1 ≤ n) :
    (1+3*n) ≤ 4*n ∧ 3*n ≤ 1+3*n := by constructor <;> linarith

theorem compactRatio (a b : ℝ) : (a+b)^2-4*a*b=(a-b)^2 := by ring

theorem fluxLimit : ((4:ℝ)/3)^3=64/27 := by norm_num

theorem thermalStrict (p q u v : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2=p*q*u*v*(u-v)^2 := by ring

theorem formalZero : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem highMode (x : ℝ) (h : x^2=1/2) : 8*x^2=4 := by linarith


theorem badRows {ι : Type*} (s : Finset ι) (a v : ι → ℝ) (z c D : ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hz : 0 ≤ z)
    (hv : ∀ i ∈ s, D ≤ z*v i) (hc : ∑ i ∈ s, a i * v i ≤ c) :
    D * (∑ i ∈ s, a i) ≤ z*c := by
  calc
    _ ≤ z * ∑ i ∈ s, a i * v i := by
      rw [mul_sum, mul_sum]
      apply sum_le_sum
      intro i hi
      rw [mul_comm D, mul_left_comm z]
      exact mul_le_mul_of_nonneg_left (hv i hi) (ha i hi)
    _ ≤ z*c := mul_le_mul_of_nonneg_left hc hz

theorem rowCount (d z a e : ℝ) (hd : 0 < d) (he : e < 3*d/4)
    (ha : 2*d ≤ a + 2*e) (hz : a^2 ≤ 2*z) :
    d^2 < 8*z := by
  nlinarith [mul_pos (by linarith : 0 < a-d/2) (by linarith : 0 < a+d/2)]

theorem conditionalMarkov (q d z c : ℝ) (hd : 0 < d) (hz : 0 < z)
    (hq : q^2*(d*z/16)*c ≤ 1) (h : 1024/(d^3*z) ≤ c) :
    q^2 ≤ (d/8)^2 := by
  have h₀ : 0 < d^3*z := by positivity
  rw [div_le_iff₀ h₀] at h
  have h₁ := mul_le_mul_of_nonneg_left h (sq_nonneg q)
  have h₂ := mul_le_mul_of_nonneg_right hq (sq_nonneg d)
  nlinarith

/- FCV24. f is the square root of the true density. q is the crossed density.
   The pointwise bound uses the bridge cap followed by arithmetic-geometric mean. -/
theorem twoConditionalRoots {ι : Type*} (s : Finset ι) (p f : ι → ℝ)
    (q : ι → ι → ℝ) (g : ℝ) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hn : ∑ i ∈ s, p i = 1) (hr : ∀ i ∈ s, ∑ j ∈ s, p j * q i j = 1)
    (hc : ∀ i ∈ s, ∀ j ∈ s, 2 * g * f i * f j ≤ q i j + q j i) :
    g * (∑ i ∈ s, p i * f i)^2 ≤ 1 := by
  have row : ∑ i ∈ s, ∑ j ∈ s, p i * (p j * q i j) = 1 := by
    simp_rw [← mul_sum]
    exact mixtureSum s p _ hn hr
  have col : ∑ i ∈ s, ∑ j ∈ s, p i * (p j * q j i) = 1 := by
    rw [sum_comm]
    refine Eq.trans ?_ row
    exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => mul_left_comm ..
  have bound : 2 * (g * (∑ i ∈ s, p i * f i)^2) ≤ 1 + 1 := by
    calc
      _ ≤ ∑ i ∈ s, ∑ j ∈ s, (p i * (p j * q i j) + p i * (p j * q j i)) := by
        rw [sq, sum_mul_sum]
        simp_rw [mul_sum]
        apply sum_le_sum
        intro i hi
        apply sum_le_sum
        intro j hj
        have h := mul_le_mul_of_nonneg_left (hc i hi j hj) (mul_nonneg (hp i hi) (hp j hj))
        linarith
      _ = 1 + 1 := by simp_rw [sum_add_distrib, row, col]
  linarith

theorem bottleneck (x y r : ℝ) (h : x*y ≤ r^2) (hr : 0 ≤ r) :
    x ≤ r ∨ y ≤ r := by
  by_contra! hc
  nlinarith [mul_pos (sub_pos.mpr hc.1) (sub_pos.mpr hc.2)]

theorem slabCost (k s b : ℝ) (hs : 0 ≤ s)
    (h : s/(1+s) ≤ k) (hk : k ≤ 1/2) (hb : k ≤ b) :
    s ≤ 2*b := by
  rw [div_le_iff₀ (by linarith : 0 < 1+s)] at h
  nlinarith

theorem clipSum {ι : Type*} (s : Finset ι) (f : ι → ℝ) (z : ℝ) :
    (∑ i ∈ s, min 1 (z*f i)) ≤ z * (∑ i ∈ s, f i) := by
  rw [mul_sum]
  exact sum_le_sum fun i _ => min_le_right ..

theorem secondMoment (m a : ℝ) (hm : 2*a ≤ m) (ha : 0 ≤ a) :
    m^2 ≤ 4*(m-a)^2 := by nlinarith

theorem probabilityLimit (m a p : ℝ) (ha : 0 ≤ a) (hp : 0 < p)
    (h : p*(m-a)^2 ≤ m) : m ≤ max (2*a) (4/p) := by
  rcases le_total m (2*a) with h' | h'
  · exact h'.trans (le_max_left ..)
  · apply le_trans _ (le_max_right ..)
    rw [le_div_iff₀ hp]
    by_contra! H
    have hm : 0 < m := by nlinarith
    have h₁ := mul_le_mul_of_nonneg_right (secondMoment m a h' ha) hp.le
    nlinarith [mul_lt_mul_of_pos_right H hm]

theorem independentVariance (p q : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 1)
    (h : q ≤ p) : q-p^2 ≤ p ∧ p^2 ≤ p := by constructor <;> nlinarith

theorem cutGain (x c z : ℝ) (hx : 0 ≤ x) (hz : 0 ≤ z)
    (h : x ≤ c) : x*z ≤ c*z ∧ 0 ≤ x*z := by
  exact ⟨mul_le_mul_of_nonneg_right h hz, mul_nonneg hx hz⟩

theorem heatDiameter (M a : ℝ) (hM : 1 ≤ M) (ha : 0 < a) :
    1/(M*a) * (M*a) = 1 := by
  have hp : 0 < M := by linarith
  field_simp

theorem factorValue (n : ℝ) : (1+3*n)^2*(1+3*n)^2=(1+3*n)^4 := by ring


#print axioms jointRatio
#print axioms redraw
#print axioms conditionalRatio
#print axioms carrySource
#print axioms oneBridge
#print axioms redrawPredictor
#print axioms staleEndpoint
#print axioms mixtureSum
#print axioms sourceCost
#print axioms outerGate
#print axioms sourceMarkov
#print axioms nestedFirst
#print axioms commonRoot
#print axioms crossRatio
#print axioms endpointScale
#print axioms swapLaw
#print axioms exchangePosterior
#print axioms fourFactors
#print axioms fourCauchy
#print axioms weightedFourth
#print axioms partnerQuantile
#print axioms positivePartner
#print axioms quantileFourth
#print axioms weightCost
#print axioms threshold
#print axioms oneBad
#print axioms commonLaw
#print axioms logTangent
#print axioms geometricMean
#print axioms powerCounting
#print axioms halfArm
#print axioms firstLine
#print axioms orderedFactors
#print axioms maxVariance
#print axioms crossLimit
#print axioms contractionUpper
#print axioms composeRatio
#print axioms sumSlabs
#print axioms constantSlab
#print axioms fractionLower
#print axioms finiteScale
#print axioms normalPrior
#print axioms heatJoin
#print axioms graphRatio
#print axioms graphTrace
#print axioms stageBound
#print axioms graphScale
#print axioms compactRatio
#print axioms fluxLimit
#print axioms thermalStrict
#print axioms formalZero
#print axioms highMode
#print axioms badRows
#print axioms rowCount
#print axioms conditionalMarkov
#print axioms twoConditionalRoots
#print axioms bottleneck
#print axioms slabCost
#print axioms clipSum
#print axioms secondMoment
#print axioms probabilityLimit
#print axioms independentVariance
#print axioms cutGain
#print axioms heatDiameter
#print axioms factorValue

end Cavity192
