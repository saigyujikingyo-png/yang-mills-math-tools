import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite sum, scalar and representation dimension checks for DK.
   The real powers below interpolate positive densities. -/
noncomputable section
namespace Klein212
open Finset

theorem oddDiagonal {ι : Type} (s : Finset ι) (k r : ι → ℝ)
    (equal : ∑ z ∈ s, r z ^ 2 = ∑ z ∈ s, k z ^ 2) :
    ∑ z ∈ s, k z * r z ≤ ∑ z ∈ s, k z ^ 2 := by
  have h := sum_mul_sq_le_sq_mul_sq s k r
  rw [equal] at h
  have ha : 0 ≤ ∑ z ∈ s, k z ^ 2 :=
    sum_nonneg fun z _ => sq_nonneg _
  nlinarith

theorem interpolate (l a : ℝ) (hl : 0 ≤ l) (ha : 0 ≤ a) (hb : a ≤ 1) :
    l ^ a ≤ (1-a) + a*l := by
  have h := Real.geom_mean_le_arith_mean2_weighted
    (sub_nonneg.mpr hb) ha (show (0:ℝ) ≤ 1 by norm_num) hl (by ring)
  simpa only [Real.one_rpow, one_mul, mul_one] using h

theorem armAverage {ι : Type} (s : Finset ι) (w l : ι → ℝ)
    (hw : ∀ z ∈ s, 0 ≤ w z) (hl : ∀ z ∈ s, 0 ≤ l z)
    (a : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1) :
    ∑ z ∈ s, w z * l z ^ a ≤
      (1-a)*(∑ z ∈ s, w z) + a*(∑ z ∈ s, w z*l z) := by
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro z hz
  have h := mul_le_mul_of_nonneg_left (interpolate _ _ (hl z hz) ha hb) (hw z hz)
  linarith

theorem convexSquare (u v a : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1) :
    ((1-a)*u+a*v)^2 ≤ (1-a)*u^2+a*v^2 := by
  have h := mul_nonneg (mul_nonneg ha (sub_nonneg.mpr hb)) (sq_nonneg (u-v))
  linarith

theorem halfNorm {ι : Type} (s : Finset ι) (b r f : ι → ℝ)
    (a : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1)
    (equal : ∑ z ∈ s, r z ^ 2 = ∑ z ∈ s, b z ^ 2)
    (hp : ∀ z ∈ s, 0 ≤ f z)
    (hm : ∀ z ∈ s, f z ≤ (1-a)*b z+a*r z) :
    ∑ z ∈ s, f z ^ 2 ≤ ∑ z ∈ s, b z ^ 2 := by
  calc
    _ ≤ ∑ z ∈ s, ((1-a)*b z^2+a*r z^2) := by
      apply sum_le_sum
      intro z hz
      exact (pow_le_pow_left₀ (hp z hz) (hm z hz) 2).trans
        (convexSquare _ _ _ ha hb)
    _ = _ := by rw [sum_add_distrib, ← mul_sum, ← mul_sum, equal]; ring

theorem wallCut {ι : Type} (s : Finset ι) (k b r f : ι → ℝ)
    (a : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1)
    (equal : ∑ z ∈ s, r z ^ 2 = ∑ z ∈ s, b z ^ 2)
    (hp : ∀ z ∈ s, 0 ≤ f z)
    (hm : ∀ z ∈ s, f z ≤ (1-a)*b z+a*r z) :
    (∑ z ∈ s, k z*f z)^2 ≤ (∑ z ∈ s, k z^2) * ∑ z ∈ s, b z^2 := by
  exact (sum_mul_sq_le_sq_mul_sq s k f).trans (mul_le_mul_of_nonneg_left
    (halfNorm s b r f a ha hb equal hp hm) (sum_nonneg fun _ _ => sq_nonneg _))

theorem selectedWalls {ι : Type} (s : Finset ι) (p q x : ι → ℝ)
    (hp : ∀ z ∈ s, 0 ≤ p z) (hq : ∀ z ∈ s, 0 ≤ q z)
    (h : ∀ z ∈ s, x z ^ 2 ≤ p z * q z) :
    (∑ z ∈ s, x z)^2 ≤ (∑ z ∈ s, p z) * ∑ z ∈ s, q z :=
  sum_sq_le_sum_mul_sum_of_sq_le_mul s hp hq h

theorem wallReturn (k q x : ℝ) (hk : 0 < k) (h : x^2 ≤ k*q) :
    (x/k)^2 ≤ q/k := by
  field_simp
  linarith

theorem highLow (x u v a b c : ℝ) (e : x=u+v+c) (hu : u ≤ a)
    (hv : v ≤ b) : x ≤ c+a+b := by linarith

theorem markedArc (m p q u z e : ℝ) (hp : 0 ≤ p)
    (hm : m^2 ≤ p*q) (hq : q ≤ u+4*z+12*e) :
    m^2 ≤ p*(u+4*z+12*e) := hm.trans (mul_le_mul_of_nonneg_left hq hp)

theorem invisible (p t a : ℝ) (hp : 0 ≤ p) (ht : 0 ≤ t) (h : t ≤ p)
    (ha : 0 ≤ a) (hb : a ≤ 1) :
    p^(1-a)*t^a ≤ p := by
  have e := Real.geom_mean_le_arith_mean2_weighted (sub_nonneg.mpr hb)
    ha hp ht (by ring)
  nlinarith

theorem positiveRoot (u v : ℝ) (h : u^2 ≤ 4*v) : u ≤ 2*Real.sqrt v := by
  have hv : 0 ≤ v := by nlinarith
  nlinarith [Real.sq_sqrt hv, Real.sqrt_nonneg v]

theorem visibleCost (x y z p q : ℝ)
    (h : x^2 ≤ p*(4*z)) (hy : y ≤ q) :
    x+y ≤ q+2*Real.sqrt (p*z) := by
  have e := positiveRoot x (p*z) (by linarith)
  linarith

theorem fixedTight (x p u : ℝ) (h : x ≤ 1-p+2*Real.sqrt u)
    (hu : u=0) : x ≤ 1-p := by simpa [hu] using h

theorem nonfixed (s u v : ℝ) (h : s ≤ u*v) (e : v=0) :
    s ≤ 0 := by simpa [e] using h

theorem uniformRate (p t : ℝ) (hp : 0 ≤ p) (ht : 0 ≤ t)
    (h : p ≤ t+2*Real.sqrt (p*t)) : (3-2*Real.sqrt 2)*p ≤ t := by
  have hr := Real.sqrt_nonneg 2
  have hr2 := Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num)
  by_cases e : p ≤ t
  · nlinarith
  have k : (3*p-t)^2 ≤ 8*p^2 := by
    have z := Real.sq_sqrt (mul_nonneg hp ht)
    have h1 : (p-t)^2 ≤ (2*Real.sqrt (p*t))^2 :=
      pow_le_pow_left₀ (by linarith) (by linarith) 2
    nlinarith
  have u : (2*Real.sqrt 2*p)^2 = 8*p^2 := by
    rw [mul_pow, mul_pow, hr2]
    ring
  nlinarith [mul_nonneg hr hp]

theorem swapPair (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (h : x*y=z^2) :
    2*z ≤ x+y := by nlinarith [sq_nonneg (x-y)]

theorem logCycle (a b c d e f g h : ℝ) :
    (a+b-c-d)+(e+f-g-h)=(a+e)+(b+f)-(c+g)-(d+h) := by ring

theorem cycleFour {ι : Type} (s : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (one : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i*f i)^2 ≤ ∑ i ∈ s, w i*(f i)^2 := by
  have h : (∑ i ∈ s, w i*f i)^2 ≤
      (∑ i ∈ s, w i)*(∑ i ∈ s, w i*(f i)^2) :=
    selectedWalls s w (fun i => w i*(f i)^2) (fun i => w i*f i)
      hw (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)) (fun _ _ => le_of_eq (by ring))
  simpa only [one, one_mul] using h

theorem cycleTwice (u v z : ℝ) (h : u^2 ≤ v) (k : v^2 ≤ z) :
    u^4 ≤ z := by nlinarith [pow_le_pow_left₀ (sq_nonneg _) h 2]

theorem normFactor (m b : ℝ) (hm : 0 ≤ m) (hb : 0 < b)
    (e : m ≤ b) : m/Real.sqrt b ≤ Real.sqrt m := by
  rw [div_le_iff₀ (Real.sqrt_pos.mpr hb)]
  nlinarith [Real.sq_sqrt hm, Real.sqrt_le_sqrt e, Real.sqrt_nonneg m,
    mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt e) (Real.sqrt_nonneg m)]

theorem normFour (a b : ℝ) (hb : 0 < b) (h : 1/Real.sqrt b ≤ a) :
    1/b^2 ≤ a^4 := by
  have t := pow_le_pow_left₀ (by positivity) h 4
  have e : (Real.sqrt b)^4 = b^2 := by
    rw [show (4:ℕ) = 2*2 by decide, pow_mul, Real.sq_sqrt hb.le]
  simpa only [div_pow, one_pow, e] using t

theorem fusionOne (d a z : ℝ) (hd : 0 < d) (h : (d*a)^2 ≤ 2*d*z) :
    d*a^2 ≤ 2*z := by
  apply le_of_mul_le_mul_left _ hd
  nlinarith

theorem fusionFive (d a z : ℝ) (hd : 0 < d) (ha : 0 ≤ a)
    (h : (d*a)^2 ≤ 2*d*z) : d^2*a^5 ≤ 4*z^2*a := by
  have k := pow_le_pow_left₀ (by positivity) (fusionOne d a z hd h) 2
  have t := mul_le_mul_of_nonneg_right k ha
  nlinarith

theorem twoDim : ((2*2-1:ℝ)^5 ≤ (2:ℝ)^8) := by norm_num
theorem threeDim : ((2*3-1:ℝ)^5 ≤ (3:ℝ)^8) := by norm_num

theorem largeDim (d : ℝ) (hd : 4 ≤ d) : (2*d-1)^5 ≤ d^8 := by
  calc
    _ ≤ (2*d)^5 := pow_le_pow_left₀ (by linarith) (by linarith) 5
    _ ≤ d^8 := by
      have h : 32 ≤ d^3 := by nlinarith [pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 4) hd 3]
      nlinarith [mul_le_mul_of_nonneg_right h (show 0 ≤ d^5 by positivity)]

theorem tensorDim (a b c d : ℝ)
    (h : a^5 ≤ b^8) (e : c^5 ≤ d^8) (hc : 0 ≤ c) :
    (a*c)^5 ≤ (b*d)^8 := by
  rw [mul_pow, mul_pow]
  exact mul_le_mul h e (by positivity) (by positivity)

theorem elevenSteps (d u a z : ℝ) (hd : 0 < d) (ha : 0 ≤ a) (hz : 0 ≤ z)
    (hu : u^5 ≤ d^8) (h : (d*a)^2 ≤ u*z) : d^2*a^11 ≤ z^5*a := by
  have t := pow_le_pow_left₀ (sq_nonneg _) h 5
  have v := mul_le_mul_of_nonneg_right hu (show 0 ≤ z^5 by positivity)
  have k : d^2*a^10 ≤ z^5 := by
    apply le_of_mul_le_mul_left _ (show 0 < d^8 by positivity)
    nlinarith
  nlinarith [mul_le_mul_of_nonneg_right k ha]

theorem sumRegular {ι : Type} (s : Finset ι) (u v : ι → ℝ) (c : ℝ)
    (h : ∀ i ∈ s, u i ≤ c*v i) : ∑ i ∈ s, u i ≤ c*∑ i ∈ s, v i := by
  rw [mul_sum]
  exact sum_le_sum h

theorem contentRow (u m : ℝ) (hu : 0 ≤ u) (h : u ≤ m) :
    u*(u-1) ≤ u*(m-1) := by nlinarith

theorem rowSum {ι : Type} (s : Finset ι) (u : ι → ℝ) (m n : ℝ)
    (hm : ∀ i ∈ s, u i ≤ m) (hu : ∀ i ∈ s, 0 ≤ u i)
    (hn : ∑ i ∈ s, u i = n) :
    ∑ i ∈ s, u i*(u i-1) ≤ n*(m-1) := by
  calc
    _ ≤ ∑ i ∈ s, u i*(m-1) :=
      sum_le_sum fun i hi => contentRow _ _ (hu i hi) (hm i hi)
    _ = _ := by rw [← sum_mul, hn]

theorem transpositionGap (n m k u v : ℝ) (e : k=n-m)
    (h : u ≤ n*(m-1)) (hv : 0 ≤ v) :
    n*k/2 ≤ (n*(n-1)-u+v)/2 := by rw [e]; linarith

theorem untouchedPair (n b p : ℝ) :
    n*p+n*(n-1)*p^2*b-(n*p)^2=n*p*(1-p)+n*(n-1)*p^2*(b-1) := by ring

theorem pairVariance (n b p : ℝ) (hn : 0 ≤ n) (hb : 1 ≤ b) :
    n*p*(1-p)+n*(n-1)*p^2*(b-1) ≤ n*p+(n*p)^2*(b-1) := by
  nlinarith [mul_nonneg (mul_nonneg hn (sq_nonneg p)) (sub_nonneg.mpr hb),
    mul_nonneg hn (sq_nonneg p)]

theorem chebyHalf (m v p : ℝ) (hm : 0 < m) (he : p*(m/2)^2 ≤ v) :
    p ≤ 4*v/m^2 := by
  rw [le_div_iff₀ (sq_pos_of_pos hm)]
  linarith

theorem haarFew (m p : ℝ) (hm : 0 < m) (h : p*(m/2) ≤ 1) :
    p ≤ 2/m := by rw [le_div_iff₀ hm]; linarith


theorem reflectedFiniteWall {ι : Type} [Fintype ι] (flip : Equiv.Perm ι)
    (k b f : ι → ℝ) (a : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1)
    (hp : ∀ z, 0 ≤ f z)
    (hm : ∀ z, f z ≤ (1-a)*b z + a*b (flip z)) :
    (∑ z, k z*f z)^2 ≤ (∑ z, k z^2) * ∑ z, b z^2 := by
  apply wallCut univ k b (fun z => b (flip z)) f a ha hb
  · exact Equiv.sum_comp flip (fun z => b z ^ 2)
  · exact fun z _ => hp z
  · exact fun z _ => hm z

theorem finiteMarkedMoment {ι κ : Type} [Fintype ι] [Fintype κ] (flip : Equiv.Perm κ)
    (k b f : ι → κ → ℝ) (a : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1)
    (hp : ∀ y z, 0 ≤ f y z)
    (hm : ∀ y z, f y z ≤ (1-a)*b y z + a*b y (flip z)) (ys : Finset ι) :
    (∑ y ∈ ys, ∑ z, k y z*f y z)^2 ≤
      (∑ y ∈ ys, ∑ z, k y z^2) * ∑ y ∈ ys, ∑ z, b y z^2 := by
  apply selectedWalls
  · exact fun _ _ => sum_nonneg fun _ _ => sq_nonneg _
  · exact fun _ _ => sum_nonneg fun _ _ => sq_nonneg _
  · exact fun y _ => reflectedFiniteWall flip (k y) (b y) (f y) a ha hb (hp y) (hm y)

theorem swappedAffinity {ι : Type} [Fintype ι] (flip : Equiv.Perm ι)
    (p l : ι → ℝ) (hp : ∀ i, 0 ≤ p i) (hl : ∀ i, 0 < l i)
    (h : ∀ i, l i*l (flip i) = 1) :
    ∑ i, Real.sqrt (p i*p (flip i)) ≤ ∑ i, p i*l i := by
  have step : ∀ i, 2*Real.sqrt (p i*p (flip i)) ≤ p i*l i + p (flip i)*l (flip i) := by
    intro i
    apply swapPair _ _ _ (mul_nonneg (hp _) (hl _).le) (mul_nonneg (hp _) (hl _).le)
    rw [Real.sq_sqrt (mul_nonneg (hp _) (hp _))]
    calc
      _ = (p i*p (flip i))*(l i*l (flip i)) := by ring
      _ = _ := by rw [h i, mul_one]
  have t := sum_le_sum (s := univ) (fun i _ => step i)
  have e : ∑ i, p (flip i)*l (flip i) = ∑ i, p i*l i :=
    Equiv.sum_comp flip (fun i => p i*l i)
  rw [← mul_sum, sum_add_distrib, e] at t
  linarith

theorem closedRegularBound {ι : Type} (s : Finset ι) (w x f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (one : ∑ i ∈ s, w i = 1)
    (c : ℝ) (hc : 0 < c) (Z : ℝ) (hz : 0 < Z)
    (he : ∑ i ∈ s, w i*(x i)^2 = Z)
    (h : ∀ i ∈ s, (x i)^2 ≤ c*f i) :
    Z/c ≤ (∑ i ∈ s, w i*(x i)^2*f i)/Z := by
  have t := cycleFour s w (fun i => (x i)^2) hw one
  rw [he] at t
  have u : (∑ i ∈ s, w i*((x i)^2)^2) ≤ (∑ i ∈ s, w i*(x i)^2*f i)*c := by
    rw [sum_mul]
    apply sum_le_sum
    intro i hi
    have v := mul_le_mul_of_nonneg_left (h i hi)
      (mul_nonneg (hw i hi) (sq_nonneg (x i)))
    linarith
  rw [div_le_div_iff₀ hc hz]
  nlinarith

theorem sharperGap (n m k u v : ℝ) (e : m=n-k)
    (hu : u ≤ m^2+k^2) (hv : 0 ≤ v) : k*(n-k) ≤ (n^2-u+v)/2 := by
  rw [e] at hu
  nlinarith

theorem intermediateGap (n m k u v : ℝ) (e : m=n-k) (hk : 0 ≤ k)
    (hm : n/20 ≤ m) (hu : u ≤ m^2+k*(n/40)) (hv : 0 ≤ v) :
    41*n*k/40 ≤ n^2-u+v := by
  rw [e] at hm hu
  nlinarith [mul_le_mul_of_nonneg_left hm hk]

theorem smallTailExponent (k n : ℝ) (hk : 0 ≤ k) (hn : k ≤ n/8) :
    2*k^2 ≤ n*k/4 := by nlinarith

theorem finalTailExponent (n k x : ℝ) (hn : 0 ≤ n) (h : 19*n/20 ≤ k)
    (hx : x ≤ 4) : n*x/10-k/2 ≤ -(3*n/40) := by nlinarith

theorem spectrumError (u v w e r d : ℝ) (h : r=u+v-2*w)
    (hu : u ≤ e+d) (hv : v ≤ e+d) (hw : e-d ≤ w) :
    r ≤ 4*d := by linarith

theorem nonconstantPower (n d a b : ℝ) (hd : n ≤ d^2)
    (h : (d*a)^2 ≤ b) : n*a^2 ≤ b := by
  nlinarith [mul_le_mul_of_nonneg_right hd (sq_nonneg a)]

theorem smallCharacterSum {ι : Type} (s : Finset ι) (p q : ι → ℝ) (n c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, n*q i ≤ c) :
    n*(∑ i ∈ s, p i*q i) ≤ c*∑ i ∈ s, p i := by
  rw [mul_sum, mul_sum]
  apply sum_le_sum
  intro i hi
  linarith [mul_le_mul_of_nonneg_left (h i hi) (hp i hi)]


theorem twoMarks (x y k : ℝ) (hx : x^2=x) (hy : y^2=y) :
    ((x-y)*k)^2 = x*(1-y)*k^2 + y*(1-x)*k^2 := by
  have h₁ := congrArg (fun a : ℝ => a*k^2) hx
  have h₂ := congrArg (fun a : ℝ => a*k^2) hy
  linarith

theorem markCommutator {ι : Type} (s : Finset ι) (k : ι → ι → ℝ) (h : ι → ℝ)
    (sym : ∀ i ∈ s, ∀ j ∈ s, k i j = k j i)
    (mark : ∀ i ∈ s, (h i)^2=h i) :
    (∑ i ∈ s, ∑ j ∈ s, ((h i-h j)*k i j)^2) =
      2*(∑ i ∈ s, ∑ j ∈ s, h i*(1-h j)*(k i j)^2) := by
  have eq : ∀ i ∈ s, (∑ j ∈ s, ((h i-h j)*k i j)^2) =
      (∑ j ∈ s, h i*(1-h j)*(k i j)^2) + (∑ j ∈ s, h j*(1-h i)*(k j i)^2) := by
    intro i hi
    rw [← sum_add_distrib]
    apply sum_congr rfl
    intro j hj
    rw [← sym i hi j hj]
    exact twoMarks _ _ _ (mark i hi) (mark j hj)
  rw [sum_congr rfl eq, sum_add_distrib]
  rw [sum_comm (f := fun i j => h j*(1-h i)*(k j i)^2)]
  ring

theorem spectrumHölder {ι : Type} (s : Finset ι) (u v : ι → ℝ)
    (r p q : ℝ) (hpq : Real.HolderConjugate p q) (hr : r*p=2)
    (hu : ∀ i ∈ s, 0 ≤ u i) (hv : ∀ i ∈ s, 0 ≤ v i) :
    ∑ i ∈ s, (u i)^r * v i ≤ (∑ i ∈ s, (u i)^2)^(1/p) *
      (∑ i ∈ s, (v i)^q)^(1/q) := by
  have he : ∑ i ∈ s, ((u i)^r)^p = ∑ i ∈ s, (u i)^2 := by
    apply sum_congr rfl
    intro i hi
    rw [← Real.rpow_mul (hu i hi), hr, Real.rpow_two]
  rw [← he]
  exact Real.inner_le_Lp_mul_Lq_of_nonneg s hpq (fun i hi => Real.rpow_nonneg (hu i hi) r) hv

theorem isolatedMode (x q z : ℝ) (hz : 0 < z) (he : x^2 ≤ 4*z*q) :
    x^2/(4*z) ≤ q := by
  rw [div_le_iff₀ (by positivity)]
  linarith

theorem squareLikelihood (p x : ℝ) : p*(x-1)^2 = p*x^2+p-2*(p*x) := by ring


theorem densitySecond {ι : Type} (s : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hf : ∀ i ∈ s, 0 ≤ f i)
    (one : ∑ i ∈ s, w i*(f i)^2 = 1) :
    1 ≤ (∑ i ∈ s, w i*f i)^2 * ∑ i ∈ s, w i*(f i)^4 := by
  have a := selectedWalls s (fun i => w i*f i) (fun i => w i*(f i)^3)
    (fun i => w i*(f i)^2)
    (fun i hi => mul_nonneg (hw i hi) (hf i hi))
    (fun i hi => mul_nonneg (hw i hi) (pow_nonneg (hf i hi) 3))
    (fun _ _ => le_of_eq (by ring))
  have b := selectedWalls s (fun i => w i*(f i)^2) (fun i => w i*(f i)^4)
    (fun i => w i*(f i)^3)
    (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))
    (fun i hi => mul_nonneg (hw i hi) (pow_nonneg (hf i hi) 4))
    (fun _ _ => le_of_eq (by ring))
  rw [one, one_pow] at a
  rw [one, one_mul] at b
  have e := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1) a 2
  rw [one_pow, mul_pow] at e
  exact e.trans (mul_le_mul_of_nonneg_left b (sq_nonneg _))

theorem inverseSquareMean {ι : Type} (s : Finset ι) (w q : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hq : ∀ i ∈ s, 0 < q i)
    (one : ∑ i ∈ s, w i = 1) :
    1 ≤ (∑ i ∈ s, w i*q i)^2 * ∑ i ∈ s, w i*(q i)⁻¹^2 := by
  have a := selectedWalls s (fun i => w i*q i) (fun i => w i*(q i)⁻¹) w
    (fun i hi => mul_nonneg (hw i hi) (hq i hi).le)
    (fun i hi => mul_nonneg (hw i hi) (inv_nonneg.mpr (hq i hi).le))
    (fun i hi => le_of_eq (by field_simp [(hq i hi).ne']))
  rw [one, one_pow] at a
  have v := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1) a 2
  rw [one_pow, mul_pow] at v
  exact v.trans (mul_le_mul_of_nonneg_left (cycleFour s w (fun i => (q i)⁻¹) hw one)
    (sq_nonneg _))

#print axioms oddDiagonal
#print axioms interpolate
#print axioms armAverage
#print axioms convexSquare
#print axioms halfNorm
#print axioms wallCut
#print axioms selectedWalls
#print axioms wallReturn
#print axioms highLow
#print axioms markedArc
#print axioms invisible
#print axioms positiveRoot
#print axioms visibleCost
#print axioms fixedTight
#print axioms nonfixed
#print axioms uniformRate
#print axioms swapPair
#print axioms logCycle
#print axioms cycleFour
#print axioms cycleTwice
#print axioms normFactor
#print axioms normFour
#print axioms fusionOne
#print axioms fusionFive
#print axioms twoDim
#print axioms threeDim
#print axioms largeDim
#print axioms tensorDim
#print axioms elevenSteps
#print axioms sumRegular
#print axioms contentRow
#print axioms rowSum
#print axioms transpositionGap
#print axioms untouchedPair
#print axioms pairVariance
#print axioms chebyHalf
#print axioms haarFew
#print axioms reflectedFiniteWall
#print axioms finiteMarkedMoment
#print axioms swappedAffinity
#print axioms closedRegularBound
#print axioms sharperGap
#print axioms intermediateGap
#print axioms smallTailExponent
#print axioms finalTailExponent
#print axioms spectrumError
#print axioms nonconstantPower
#print axioms smallCharacterSum
#print axioms twoMarks
#print axioms markCommutator
#print axioms spectrumHölder
#print axioms isolatedMode
#print axioms squareLikelihood
#print axioms densitySecond
#print axioms inverseSquareMean

end Klein212
