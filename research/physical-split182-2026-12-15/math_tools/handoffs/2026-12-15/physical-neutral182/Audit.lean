import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite sums, the bounded kernel test, projection defects, and shell costs.
   The geometric transport and the Wilson limits are separate arguments. -/
noncomputable section
namespace Neutral182
open Finset

theorem fourSigns (a b c d : ℝ) :
    ((a+b+c+d)/4)^2 + ((a-b+c-d)/4)^2 +
    ((a+b-c-d)/4)^2 + ((a-b-c+d)/4)^2 = (a^2+b^2+c^2+d^2)/4 := by ring

theorem equalShift {G : Type*} [AddCommGroup G] (x y z : G) :
    (x+z)-(y+z) = x-y := by simp

theorem omittedColumns (L : ℕ) :
    2*(14*L) + 2*(2*L) = 32*L ∧ 2*(4*L)+2*(4*L) = 16*L := by
  constructor <;> ring

theorem dualSquare (k g : ℝ) : 2*g*k - g^2 = k^2 - (k-g)^2 := by ring

theorem optimalClip (k g B : ℝ) (hl : -B ≤ g) (hr : g ≤ B) :
    2*g*k - g^2 ≤ 2*(max (-B) (min B k))*k - (max (-B) (min B k))^2 := by
  rcases le_total B k with h|h
  · rw [min_eq_left h, max_eq_right (hl.trans hr)]
    nlinarith [mul_nonneg (sub_nonneg.mpr hr) (sub_nonneg.mpr h)]
  rw [min_eq_right h]
  rcases le_total k (-B) with l|l
  · rw [max_eq_left l]
    nlinarith [mul_nonneg (sub_nonneg.mpr hl) (sub_nonneg.mpr l)]
  rw [max_eq_right l]
  nlinarith [sq_nonneg (g-k)]

theorem clipLoss (k v B : ℝ) (hl : -B ≤ v) (hr : v ≤ B) :
    k^2 - (k-v)^2 ≤ 2*(max (-B) (min B k))*k - (max (-B) (min B k))^2 ∧
    2*(max (-B) (min B k))*k - (max (-B) (min B k))^2 ≤ k^2 := by
  constructor
  · rw [← dualSquare]
    exact optimalClip k v B hl hr
  · rw [dualSquare]
    exact sub_le_self _ (sq_nonneg _)

theorem rowClip {ι : Type*} (s : Finset ι) (p g : ι → ℝ) (B : ℝ)
    (hb : 0 ≤ B) (hp : ∀ i ∈ s, 0 ≤ p i) (hg : ∀ i ∈ s, |g i| ≤ B)
    (hr : ∑ i ∈ s, p i * |g i| ≤ 1) :
    ∑ i ∈ s, p i * g i ^ 2 ≤ B := by
  have h := mul_le_mul_of_nonneg_right hr hb
  rw [sum_mul, one_mul] at h
  refine le_trans (sum_le_sum fun i hi => ?_) h
  rw [mul_assoc, ← sq_abs (g i)]
  exact mul_le_mul_of_nonneg_left (by
    rw [sq]
    exact mul_le_mul_of_nonneg_left (hg i hi) (abs_nonneg _)) (hp i hi)

theorem marginalExpansion (p q x y g : ℝ) :
    (p+x)*(q+y)*g^2 - p*q*g^2 = x*q*g^2 + p*y*g^2 + x*y*g^2 := by ring

theorem weightedError {ι : Type*} (s : Finset ι) (d f : ι → ℝ) (B : ℝ)
    (h : ∀ i ∈ s, |f i| ≤ B) :
    |∑ i ∈ s, d i*f i| ≤ (∑ i ∈ s, |d i|)*B := by
  rw [sum_mul]
  refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun i hi => ?_)
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (h i hi) (abs_nonneg _)

theorem uniformCost (B d c : ℝ) (hb : 0 ≤ B) (hd : 0 ≤ d) (hc : B*d ≤ c) :
    4*B*d + B^2*d^2 ≤ 4*c + c^2 := by
  nlinarith [pow_le_pow_left₀ (mul_nonneg hb hd) hc 2]

theorem boundedDifference (a b B : ℝ) (ha : |a| ≤ B) (hb : |b| ≤ B) :
    (a-b)^2 ≤ 2*B*|a-b| := by
  have h := (abs_sub a b).trans (add_le_add ha hb)
  rw [← sq_abs (a-b), sq]
  exact mul_le_mul_of_nonneg_right (by linarith) (abs_nonneg _)

theorem compression (p q a b : ℝ) :
    (p^2+q^2)/2 - (a^2+b^2)/2 =
      (p-q)^2/4 + (((p+q)/2)^2-((a+b)/2)^2) - (a-b)^2/4 := by ring

theorem compressionSum {ι : Type*} (s : Finset ι) (p q a b : ι → ℝ) :
    (∑ i ∈ s, ((p i^2+q i^2)/2 - (a i^2+b i^2)/2)) =
    (∑ i ∈ s, (p i-q i)^2/4) +
    (∑ i ∈ s, (((p i+q i)/2)^2-((a i+b i)/2)^2)) -
    (∑ i ∈ s, (a i-b i)^2/4) := by
  rw [← sum_add_distrib, ← sum_sub_distrib]
  exact sum_congr rfl fun i _ => compression _ _ _ _

theorem varianceSplit {ι : Type*} (s : Finset ι) (p f : ι → ℝ)
    (hp : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, p i*(f i - ∑ j ∈ s, p j*f j)^2 =
    (∑ i ∈ s, p i*f i^2) - (∑ i ∈ s, p i*f i)^2 := by
  set m := ∑ j ∈ s, p j*f j
  calc
    _ = ∑ i ∈ s, (p i*f i^2 - p i*f i*(2*m) + p i*m^2) := by
      apply sum_congr rfl
      intro i _
      ring
    _ = _ := by
      rw [sum_add_distrib, sum_sub_distrib, ← sum_mul, ← sum_mul, hp]
      change _ - m*(2*m) + 1*m^2 = _ - m^2
      ring

theorem pairDefect (r s a b c d : ℝ) (h : r-s = a/4+b-c/4)
    (hb : 0 ≤ b) (hc : c ≤ d) :
    a ≤ 4*(r-s)+d := by linarith

theorem traceLoss (u : ℝ) (hu : 0 ≤ u) (hv : u ≤ 1) :
    1-u ≤ 1-u^2 ∧ 1-u^2 ≤ 2*(1-u) := by
  constructor <;> nlinarith [sq_nonneg (1-u)]

theorem traceBound {ι : Type*} (s : Finset ι) (x : ι → ℝ) :
    (∑ i ∈ s, x i)^2 ≤ (s.card : ℝ)*(∑ i ∈ s, x i^2) := by
  simpa using sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) x

theorem collisionDefect (p a x C : ℝ) (hp : 0 < p) (hc : p ≤ C)
    (ha : a ≤ p) (hx : x = a/p) : p-a ≤ C*(1-x) := by
  rw [hx]
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr hc) (sub_nonneg.mpr ha)]

theorem jointOverlap (p q r : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hr : 0 ≤ r) (ha : r ≤ p) (hb : r ≤ q) :
    r - r^2/max p q ≤ r-r^2/p+(r-r^2/q) := by
  rcases le_total p q with h|h
  · rw [max_eq_right h]
    have : r^2/p ≤ r := (div_le_iff₀ hp).2 (by nlinarith)
    linarith
  rw [max_eq_left h]
  have : r^2/q ≤ r := (div_le_iff₀ hq).2 (by nlinarith)
  linarith

theorem finiteOrbit {ι : Type*} (s : Finset ι) (x : ι → ℝ)
    (hc : s.card ≤ 8) :
    (∑ i ∈ s, x i)^2 ≤ 8*(∑ i ∈ s, x i^2) := by
  refine (traceBound s x).trans (mul_le_mul_of_nonneg_right ?_ (by positivity))
  exact_mod_cast hc

theorem rankBreakdown (X m : ℝ) :
    X-7*m+7*m = X ∧ X-7*m+7/2*(m+m) = X ∧ X-7*m+3*m = X-4*m := by
  constructor
  · ring
  constructor <;> ring

theorem threeDeficits (X m x a b : ℝ)
    (hx : x ≤ X-7*m) (ha : a ≤ m) (hb : b ≤ m) :
    X-7*m-x ≤ X - (x+(7:ℝ)/2*(a+b)) ∧
    7/2*(m-a) ≤ X - (x+(7:ℝ)/2*(a+b)) ∧
    7/2*(m-b) ≤ X - (x+(7:ℝ)/2*(a+b)) := by
  constructor
  · linarith
  constructor <;> linarith

theorem generatorSplit (z a b u v : ℝ)
    (ha : a ≤ z) (hb : b ≤ z) (hu : u ≤ a) (hv : v ≤ b) :
    u+v ≤ 2*z := by linarith

theorem regularShift (x y z u : ℝ) (a : |x-y| ≤ u) (b : |y-z| ≤ u) :
    |x-z| ≤ 2*u := by
  have h := abs_sub_le x y z
  linarith

theorem compressionEigen (x r : ℝ) (hx : 0 ≤ x) (hr : 0 ≤ r)
    (h : x^2 ≤ r) : x ≤ Real.sqrt r := by
  exact (Real.le_sqrt hx hr).mpr h

theorem listWeight {ι : Type*} (s : Finset ι) (p a : ι → ℝ) (δ : ℝ)
    (hp : ∀ i ∈ s, δ ≤ p i) (ha : ∀ i ∈ s, 0 ≤ a i) :
    δ * (∑ i ∈ s, a i) ≤ ∑ i ∈ s, p i*a i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hp i hi) (ha i hi)

theorem discardedWeight {ι : Type*} (s : Finset ι) (p : ι → ℝ) (δ : ℝ)
    (hp : ∀ i ∈ s, p i ≤ δ) :
    ∑ i ∈ s, p i ≤ (s.card : ℝ)*δ := by
  simpa using sum_le_sum (s:=s) (f:=p) (g:=fun _ => δ) hp

theorem mostLikely {ι : Type*} (s : Finset ι) (p : ι → ℝ) {i : ι} (hi : i ∈ s) :
    p i ^ 2 ≤ ∑ j ∈ s, p j ^ 2 := by
  exact single_le_sum (f:=fun j => p j ^ 2) (fun _ _ => by positivity) hi

theorem crossLaw (δ e R g u v B : ℝ) (hδ : 0 < δ) (hR : 0 < R)
    (hg : g*δ ≤ B) (hu : u*R ≤ e+v*δ) :
    g + u ≤ B/δ + (e+v*δ)/R := by
  exact add_le_add ((le_div_iff₀ hδ).2 hg) ((le_div_iff₀ hR).2 hu)

theorem crossSetting (z B e n m : ℝ) (hz : 0 < z) (hb : 0 < B)
    (he : 0 ≤ e) (hm : 0 ≤ m) :
    n*B/(z*B) + (e+m*z*B)/(z*(e+(m+1)*z*B)) ≤ (n+1)/z := by
  have hd : 0 < e+(m+1)*z*B := by positivity
  rw [show n*B/(z*B) = n/z by field_simp, add_div n 1 z]
  apply add_le_add le_rfl
  rw [div_le_div_iff₀ (by positivity) hz]
  nlinarith [show 0 < z*z*B by positivity]

theorem shellRatio (a b c d u v : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hu : 1/a ≤ u) (hv : 1/b ≤ u) (hw : c ≤ v) (hz : d ≤ v) :
    1/(a*b/(c*d)) ≤ u^2*v^2 := by
  have h1 := mul_le_mul hu hv (by positivity) (by linarith [show 0 < 1/a by positivity])
  have h2 := mul_le_mul hw hz hd.le (by linarith)
  calc
    _ = (1/a*(1/b))*(c*d) := by field_simp
    _ ≤ (u*u)*(v*v) := mul_le_mul h1 h2 (by positivity) (mul_self_nonneg _)
    _ = _ := by ring

theorem costFromPosterior (q ε u : ℝ) (hq : 0 ≤ q) (he : 0 ≤ ε)
    (hu : q ≤ u) :
    q^2*(ε+Real.sqrt q)^2 ≤ u^2*(ε+Real.sqrt u)^2 := by
  have h := Real.sqrt_le_sqrt hu
  exact mul_le_mul (pow_le_pow_left₀ hq hu 2)
      (pow_le_pow_left₀ (by positivity) (add_le_add le_rfl h) 2)
      (by positivity) (by positivity)

theorem twoSided (p a x y : ℝ) (hu : 0 ≤ a)
    (hx : x ≤ p) (hy : y ≤ p) : a*(x+y) ≤ 2*a*p := by
  nlinarith

theorem subsetExamples (m k : ℝ) (hk : 0 < k) (hm : 1 < m) :
    1 + (m-1)*((m-k)/(k*(m-1)))^2 = 1 + (m-k)^2/(k^2*(m-1)) := by
  have h : 0 < m-1 := by linarith
  field_simp

theorem hiddenCost (m d r : ℝ)
    (hm : 1 < m) (h : r = d + (1-d)/(m-1)) :
    (1-d)*(1-r) = (1-d)^2*(m-2)/(m-1) := by
  have h1 : 0 < m-1 := by linarith
  rw [h]
  field_simp
  ring

theorem matchedMass (δ η n : ℝ) :
    (1-η)*((1-δ)*n+δ)+η = (1-(δ+η*(1-δ)))*n+δ+η*(1-δ) := by ring

theorem lowCollision (n : ℝ) (hn : 1 < n) :
    (1/n)^2 + (1-1/n)^2/(n^2-1) = 2/(n*(n+1)) := by
  have ha : 0 < n := by linarith
  have hb : 0 < n^2-1 := by nlinarith
  field_simp
  ring

theorem conformalGap (r : ℝ) :
    (1+3*r)*(1+3*r^3)-(1+3*r^2)^2 = 3*r*(1-r)^2 := by ring

theorem units : (2:ℝ)-40*(1/20) = 0 ∧ (4/3:ℝ)^3 = 64/27 := by norm_num

theorem twoFrequencies (p q a b : ℝ) :
    (p+q)*(p*a^2+q*b^2)-(p*a+q*b)^2 = p*q*(a-b)^2 := by ring

theorem meanSquareAgainst {ι : Type*} (s : Finset ι) (p u : ι → ℝ)
    (hp : ∑ i ∈ s, p i = 1) (a : ℝ) :
    ∑ i ∈ s, p i*(u i-a)^2 =
      (∑ i ∈ s, p i*u i^2) - 2*(∑ i ∈ s, p i*u i)*a + a^2 := by
  calc
    _ = ∑ i ∈ s, (p i*u i^2 - p i*u i*(2*a) + p i*a^2) := by
      apply sum_congr rfl
      intro i _
      ring
    _ = _ := by
      rw [sum_add_distrib, sum_sub_distrib, ← sum_mul, ← sum_mul, hp]
      ring

theorem independentColumns {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p u : ι → ℝ) (q v : κ → ℝ) (hp : ∑ i ∈ s, p i = 1)
    (hq : ∑ j ∈ t, q j = 1) (hpos : ∀ j ∈ t, 0 ≤ q j) :
    ∑ i ∈ s, p i*(u i - ∑ k ∈ s, p k*u k)^2 ≤
      ∑ j ∈ t, q j*(∑ i ∈ s, p i*(u i-v j)^2) := by
  calc
    _ = ∑ j ∈ t, q j*(∑ i ∈ s, p i*(u i - ∑ k ∈ s, p k*u k)^2) := by
      rw [← sum_mul, hq, one_mul]
    _ ≤ _ := by
      apply sum_le_sum
      intro j hj
      apply mul_le_mul_of_nonneg_left _ (hpos j hj)
      rw [varianceSplit s p u hp, meanSquareAgainst s p u hp (v j)]
      nlinarith [sq_nonneg ((∑ k ∈ s, p k*u k)-v j)]

theorem entropyAbsorb (D c a b : ℝ) (hd : 0 ≤ D)
    (h : D ≤ c*(a+b*D)) (hsmall : 2*c*b ≤ 1) : D ≤ 2*c*a := by
  linarith [mul_le_mul_of_nonneg_right hsmall hd]

theorem offDiagonalSum {ι : Type*} (s : Finset ι) (x : ι → ℝ) (m : ℝ)
    (hn : ∀ i ∈ s, 0 ≤ x i) (hm : ∀ i ∈ s, x i ≤ m) :
    ∑ i ∈ s, x i^2 ≤ (∑ i ∈ s, x i)*m := by
  rw [sum_mul]
  apply sum_le_sum
  intro i hi
  rw [sq]
  exact mul_le_mul_of_nonneg_left (hm i hi) (hn i hi)

theorem leftoverSquare (m z r : ℝ) (hm : 0 ≤ m) (hz : 0 ≤ z)
    (h : r ≤ z*m) : z^2 ≤ (z+m)^2-(m^2+r) := by nlinarith

theorem quarterEvent (a b c : ℝ)
    (ha : 0 ≤ a) (h : c ≤ a^2) (hsmall : 4*b^2 ≤ c) :
    c/4 ≤ (a-b)^2 := by
  have h1 : 2*b ≤ a := by
    by_contra! h2
    nlinarith
  nlinarith [mul_nonneg (sub_nonneg.mpr h1) ha]

theorem scoreDomination (g k u B : ℝ) (hg : |g| ≤ B) (hu : |k| ≤ u) :
    2*g*k-g^2 ≤ 2*(max (-B) (min B u))*u-(max (-B) (min B u))^2 := by
  have h : g*k ≤ |g| * u := by
    apply le_trans (le_abs_self (g*k))
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_left hu (abs_nonneg _)
  have h1 := optimalClip u |g| B (by linarith [abs_nonneg g]) hg
  rw [sq_abs] at h1
  linarith

theorem negativeHeat (k W : ℝ) (h : 0 ≤ W) :
    (max (-k) 0)^2 ≤ (k-W)^2 := by
  rcases le_total k 0 with u|u
  · rw [max_eq_left (by linarith : 0 ≤ -k)]
    nlinarith [mul_nonpos_of_nonpos_of_nonneg u h]
  rw [max_eq_right (by linarith : -k ≤ 0)]
  nlinarith [sq_nonneg (k-W)]

theorem signedKernel (k d : ℝ) (h : |k| ≤ d) :
    k^2-k*d ≤ 2*d*max (-k) 0 := by
  rcases le_total k 0 with hk|hk
  · rw [abs_of_nonpos hk] at h
    rw [max_eq_left (by linarith : 0 ≤ -k)]
    nlinarith [mul_nonpos_of_nonpos_of_nonneg hk (sub_nonneg.mpr h)]
  rw [abs_of_nonneg hk] at h
  rw [max_eq_right (by linarith : -k ≤ 0)]
  nlinarith

theorem heatColumns {ι : Type*} (s : Finset ι) (k d : ι → ℝ)
    (hk : ∀ i ∈ s, |k i| ≤ d i) :
    ∑ i ∈ s, (k i^2-k i*d i) ≤
      2*Real.sqrt ((∑ i ∈ s, d i^2)*(∑ i ∈ s, (max (-k i) 0)^2)) := by
  have h := sum_mul_sq_le_sq_mul_sq s d (fun i => max (-k i) 0)
  calc
    _ ≤ ∑ i ∈ s, 2*(d i*max (-k i) 0) := by
      apply sum_le_sum
      intro i hi
      rw [← mul_assoc]
      exact signedKernel _ _ (hk i hi)
    _ ≤ _ := by
      rw [← mul_sum]
      apply mul_le_mul_of_nonneg_left _ (by norm_num)
      exact le_trans (le_abs_self _) ((Real.le_sqrt (abs_nonneg _) (by positivity)).mpr
        (by rw [sq_abs]; exact h))

theorem heatDensity (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a-b)^2 ≤ |a^2-b^2| := by
  rcases le_total a b with h|h
  · apply le_trans _ (neg_le_abs (a^2-b^2))
    nlinarith
  apply le_trans _ (le_abs_self (a^2-b^2))
  nlinarith

theorem pairedSquare {ι : Type*} (s : Finset ι) (d g : ι → ℝ) :
    ∑ i ∈ s, ∑ j ∈ s, d i*d j*g i*g j = (∑ i ∈ s, d i*g i)^2 := by
  rw [sq, sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  apply sum_congr rfl
  intro j _
  ring

theorem boundedAffinity {ι : Type*} (s : Finset ι) (x y : ι → ℝ)
    (hx : ∑ i ∈ s, x i^2 = 1) (hy : ∑ i ∈ s, y i^2 = 1) :
    |∑ i ∈ s, x i*y i| ≤ 1 := by
  have h := sum_mul_sq_le_sq_mul_sq s x y
  rw [hx, hy, one_mul] at h
  rw [abs_le]
  constructor <;> nlinarith

theorem pairedDensity (a b p : ℝ) (h : |b| ≤ 1) :
    p^2*a^2 ≤ 2*p^2*(a-b)^2 + 2*p^2 := by
  have hs : b^2 ≤ 1 := by nlinarith [sq_abs b, abs_nonneg b]
  have hi : a^2 ≤ 2*(a-b)^2+2 := by nlinarith [sq_nonneg (a-2*b)]
  linarith [mul_le_mul_of_nonneg_left hi (sq_nonneg p)]

theorem liftPrior (p q a b u v : ℝ) (hp : 0 < p) (hq : q ≤ 8*p)
    (hb : 0 ≤ b) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hx : p*a ≤ q*u) (hy : p*b ≤ q*v) (h : 0 ≤ q) :
    p*a*b ≤ 8*q*u*v := by
  have h1 := mul_le_mul hx hy (by positivity) (by positivity)
  have h2 := mul_le_mul_of_nonneg_right hq (show 0 ≤ q*u*v by positivity)
  apply le_of_mul_le_mul_left _ hp
  linarith

theorem affineDistance (q : ℝ) (h : 0 < q) :
    1/(q+1)-1/(q*(q+1)) = (q-1)/(q*(q+1)) ∧
    q/(q+1)+1/(q*(q+1)) = 1-(q-1)/(q*(q+1)) := by
  constructor <;> field_simp
  ring

end Neutral182

#print axioms Neutral182.fourSigns
#print axioms Neutral182.equalShift
#print axioms Neutral182.omittedColumns
#print axioms Neutral182.dualSquare
#print axioms Neutral182.optimalClip
#print axioms Neutral182.clipLoss
#print axioms Neutral182.rowClip
#print axioms Neutral182.marginalExpansion
#print axioms Neutral182.weightedError
#print axioms Neutral182.uniformCost
#print axioms Neutral182.boundedDifference
#print axioms Neutral182.compression
#print axioms Neutral182.compressionSum
#print axioms Neutral182.varianceSplit
#print axioms Neutral182.pairDefect
#print axioms Neutral182.traceLoss
#print axioms Neutral182.traceBound
#print axioms Neutral182.collisionDefect
#print axioms Neutral182.jointOverlap
#print axioms Neutral182.finiteOrbit
#print axioms Neutral182.rankBreakdown
#print axioms Neutral182.threeDeficits
#print axioms Neutral182.generatorSplit
#print axioms Neutral182.regularShift
#print axioms Neutral182.compressionEigen
#print axioms Neutral182.listWeight
#print axioms Neutral182.discardedWeight
#print axioms Neutral182.mostLikely
#print axioms Neutral182.crossLaw
#print axioms Neutral182.crossSetting
#print axioms Neutral182.shellRatio
#print axioms Neutral182.costFromPosterior
#print axioms Neutral182.twoSided
#print axioms Neutral182.subsetExamples
#print axioms Neutral182.hiddenCost
#print axioms Neutral182.matchedMass
#print axioms Neutral182.lowCollision
#print axioms Neutral182.conformalGap
#print axioms Neutral182.units
#print axioms Neutral182.twoFrequencies
#print axioms Neutral182.meanSquareAgainst
#print axioms Neutral182.independentColumns
#print axioms Neutral182.entropyAbsorb
#print axioms Neutral182.offDiagonalSum
#print axioms Neutral182.leftoverSquare
#print axioms Neutral182.quarterEvent
#print axioms Neutral182.scoreDomination
#print axioms Neutral182.negativeHeat
#print axioms Neutral182.signedKernel
#print axioms Neutral182.heatColumns
#print axioms Neutral182.heatDensity
#print axioms Neutral182.pairedSquare
#print axioms Neutral182.boundedAffinity
#print axioms Neutral182.pairedDensity
#print axioms Neutral182.liftPrior
#print axioms Neutral182.affineDistance
