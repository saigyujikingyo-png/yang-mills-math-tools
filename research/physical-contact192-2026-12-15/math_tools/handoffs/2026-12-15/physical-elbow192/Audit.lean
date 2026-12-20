import Mathlib.Data.Real.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite identities and scalar inequalities in NE. No transfer or limit axioms. -/
noncomputable section
namespace Elbow192
open Finset

-- Separation in the lifted square and in the parity-compatible mirror.
theorem slopeSmall (g w : ℝ) (hw : 0 < w) (h : g ≤ w) :
    g / (16*w) ≤ 1/16 := by
  rw [div_le_iff₀ (by positivity : 0 < 16*w)]
  linarith

theorem normalSlide (t x s k : ℝ) (hk : k^2 = 1) :
    (t-s)+k*(x-k*s)=t+k*x-2*s := by
  linear_combination -s * hk

theorem tangentSlide (t x s k : ℝ) (hk : k^2 = 1) :
    k*(x-k*s)-(t-s)=k*x-t := by
  linear_combination -s * hk

theorem fixedShadow (t x s k : ℝ) (hk : k^2 = 1) :
    1/2-(t-s)+k*(x-k*s)=1/2-t+k*x := by
  linear_combination -s * hk

theorem signedGap (g w : ℝ) (hw : 0 < w) :
    g-2*(7*w/4)*(g/(16*w)) = 25*g/32 := by field_simp; ring

theorem returnGap (w : ℝ) (hw : w ≤ 1/16) :
    1/32 ≤ 1/2-4*w-2*(7*w/4) := by linarith

-- The first slot moves by -2s. The second slot keeps the original B and both shadows.
theorem twoGaps (lo hi B g w s : ℝ) (hlo : -2*w ≤ lo)
    (hgap : g ≤ B-hi) (hw : w ≤ 1/16) (hg : g ≤ w)
    (hl : -7*g/64 ≤ s) (hr : s ≤ 7*w/4) :
    21*g/32 ≤ (B-g/16) - (hi+g/16-2*s) ∧
    3*g/8 ≤ (1+lo-g/16-2*s) - (1/2+2*w+g/16) := by
  constructor <;> linarith

theorem roundedGap (gap g left right : ℝ) (hg : 0 < g)
    (h : 3*g/8 ≤ gap) (hl : left ≤ g/128) (hr : right ≤ g/128) :
    g/4 < gap-left-right := by linarith

theorem fixedSlot (B v w g d : ℝ) (hw : w ≤ 1/16) (hB : B ≤ 2*w)
    (hv : |v| ≤ 2*w) (hd : |d| ≤ g/128) :
    B-g/16 ≤ 1/2+v+d ∧ 1/2+v+d ≤ 1/2+2*w+g/16 := by
  obtain ⟨h1,h2⟩ := abs_le.mp hv
  obtain ⟨h3,h4⟩ := abs_le.mp hd
  constructor <;> linarith

theorem fullPeriod (lo hi B w g s : ℝ) :
    ((hi+g/16-2*s) - (lo-g/16-2*s)) +
    ((B-g/16) - (hi+g/16-2*s)) +
    ((1/2+2*w+g/16) - (B-g/16)) +
    ((1+lo-g/16-2*s) - (1/2+2*w+g/16)) = 1 := by ring

theorem firstHalf (t s w : ℝ) (hw : w ≤ 1/16)
    (ht : -w/2 ≤ t) (h' : t ≤ w/2)
    (hs : -7*w/4 ≤ s) (hs' : s ≤ 7*w/4) :
    -1/4 < t-s ∧ t-s < 1/4 := by constructor <;> linarith

theorem timeSeed (w : ℝ) :
    5*(7*w/4)/8-w=3*w/32 := by ring

theorem seedTimeSleeves (s w : ℝ) (hs : 5*(7*w/4)/8 ≤ s) :
    w/16 ≤ (-w/2-w/64) - (w/2-s+w/64) := by linarith

theorem roundedAnchors (b l r : ℝ)
    (hl : l ≤ 5*b/8+b/64) (hr : 7*b/8-b/64 ≤ r) :
    7*b/32 ≤ r-l := by linarith

theorem lowerArm (x t R : ℝ) (ht : t = -R) (hx : x ≤ -3*R/2) :
    x-t ≤ -R/2 := by linarith

theorem upperArm (x t R : ℝ) (ht : t = R) (hx : x ≤ R/2) :
    x-t ≤ -R/2 := by linarith

theorem leftFace (x t R : ℝ) (hr : 0 ≤ R) (ht : -R ≤ t) (hx : x = -3*R) :
    x-t ≤ -R/2 := by linarith

theorem disjointCuts (q g R : ℝ) (h : 3*q+2*g < R) :
    q+g < R-(2*q+g) := by linarith

theorem bandBox (t d x w : ℝ) (ht : |t| ≤ w/2)
    (hd : |d| ≤ w) (hx : x = d-t) : |x| ≤ 3*w/2 := by
  rw [hx]
  linarith [abs_sub d t]

-- The scalar mask dominates the squared Hilbert norm of the complement.
theorem positiveComplement {ι : Type*} (s : Finset ι) (H W : ι → ℝ)
    (hn : ∀ i ∈ s, 0 ≤ H i) (hu : ∀ i ∈ s, H i ≤ W i) :
    ∑ i ∈ s, (H i)^2 ≤ ∑ i ∈ s, W i * H i := by
  apply sum_le_sum
  intro i hi
  rw [sq]
  exact mul_le_mul_of_nonneg_right (hu i hi) (hn i hi)

theorem normalizedComplement (x y c : ℝ) (hc : 0 < c) (hy : c ≤ y)
    (hx : x^2 ≤ y) : (x/y)^2 ≤ 1/c := by
  have hy' : 0 < y := by linarith
  rw [div_pow, div_le_div_iff₀ (by positivity) hc]
  nlinarith

theorem removeConstant (u a b : ℝ) (h : a+b=1) :
    u - (a*u+b*u)=0 := by linear_combination -u * h

theorem removeAffine (u v a b s t x : ℝ)
    (h : a+b=1) (h' : a*s+b*t=x) :
    (u+v*x)-(a*(u+v*s)+b*(u+v*t))=0 := by
  linear_combination -u * h - v * h'

theorem twoAnchors (b s : ℝ) (hb : 0 < b) :
    let a := (7*b/8-s)/(b/4)
    let c := (s-5*b/8)/(b/4)
    a+c=1 ∧ a*(5*b/8)+c*(7*b/8)=s := by
  dsimp
  constructor <;> field_simp <;> ring

theorem rowComparison (a b d w : ℝ) (hd : d ≤ a+b) (ha : a ≤ w)
    (hb : b ≤ 2*w) : d ≤ 3*w := by linarith

theorem weightedPrior {ι : Type*} (s : Finset ι) (p e : ι → ℝ) (X : ℝ)
    (hp : ∀ j ∈ s, 1 ≤ X*p j) (he : ∀ j ∈ s, 0 ≤ e j) :
    (∑ j ∈ s, e j) ≤ X*∑ j ∈ s, p j*e j := by
  rw [mul_sum]
  apply sum_le_sum
  intro j hj
  rw [← mul_assoc]
  exact le_mul_of_one_le_left (he j hj) (hp j hj)

theorem seedMean {ι : Type*} (s : Finset ι) (e : ι → ℝ) :
    (∑ j ∈ s, e j)^2 ≤ (s.card : ℝ)*(∑ j ∈ s, (e j)^2) := by
  simpa using sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) e

theorem conditionalPlate (x d a b c : ℝ)
    (h : x ≤ a+b+c) (ha : a ≤ d) (hb : b ≤ d) (hc : c ≤ d) : x ≤ 3*d := by
  linarith

-- Logistic map and Fourier bookkeeping.
theorem zeroNode (b t : ℝ) : b*(t-t)/(1+t)=0 := by simp

theorem diskIdentity (x y : ℝ) :
    ((x+1)^2+y^2)-((x-1)^2+y^2)=4*x := by ring

theorem rightHalfDisk (x y : ℝ) (hx : 0 ≤ x) :
    (x-1)^2+y^2 ≤ (x+1)^2+y^2 := by linarith [diskIdentity x y]

theorem midpointTransform (b t z : ℝ) (hz : 0 ≤ z) :
    b*(z-t)/(1+z)-(b-b*t)/2 = (b+b*t)/2*((z-1)/(1+z)) := by
  have : 0 < 1+z := by linarith
  field_simp
  ring

theorem seedInterval (t z : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1/16)
    (hl : 3 ≤ z) (hr : z ≤ 4) :
    5/8 < (z-t)/(1+z) ∧ (z-t)/(1+z) < 7/8 := by
  have hh : 0 < 1+z := by linarith
  rw [lt_div_iff₀ hh, div_lt_iff₀ hh]
  constructor <;> linarith

theorem seedReserve (t z : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1/16)
    (hl : 3 ≤ z) (hr : z ≤ 4) :
    5/8 + 1/16 ≤ (z-t)/(1+z) ∧ (z-t)/(1+z) ≤ 7/8-1/16 := by
  have hh : 0 < 1+z := by linarith
  rw [le_div_iff₀ hh, div_le_iff₀ hh]
  constructor <;> linarith

theorem oddGrid (M : ℝ) (hm : 0 < M) :
    2*M/(2*M^2+1) < 1/M := by
  rw [div_lt_div_iff₀ (by positivity) hm]
  linarith

theorem truncatedTail (M : ℝ) (hm : 0 < M) :
    M < (M^2+1)*(2*M)/(2*M^2+1) := by
  rw [lt_div_iff₀ (by positivity : 0 < 2*M^2+1)]
  linarith

theorem oddPeriod (M : ℝ) :
    (2*M^2+1)*(2*M/(2*M^2+1))=2*M := by
  have : 0 < 2*M^2+1 := by positivity
  field_simp

theorem sideAlias (v h : ℝ) (h1 : -h ≤ v) (h2 : v ≤ h) :
    |v| ≤ |v+2*h| ∧ |v| ≤ |v-2*h| := by
  constructor
  · rw [abs_of_nonneg (by linarith : 0 ≤ v+2*h)]
    exact abs_le.mpr ⟨by linarith, by linarith⟩
  · rw [abs_of_nonpos (by linarith : v-2*h ≤ 0)]
    exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem gapGrid (A B C E : ℝ) (hAB : A ≤ B+C)
    (hb : B ≤ E) (hc : C ≤ E) : A ≤ 2*E := by linarith

theorem positiveGram {ι : Type*} (s : Finset ι) (a : ι → ℝ) (G : ι → ι → ℝ) :
    (∑ j ∈ s, a j*∑ k ∈ s, G j k * a k) =
      ∑ j ∈ s, ∑ k ∈ s, a j*G j k*a k := by
  apply sum_congr rfl
  intro j _
  rw [mul_sum]
  apply sum_congr rfl
  intro k _
  ring

theorem oneFourierBound {ι : Type*} (s : Finset ι) (a q : ι → ℝ) (E T : ℝ)
    (hq : ∀ j ∈ s, |q j| ≤ E) (he : 0 ≤ E)
    (ha : ∑ j ∈ s, |a j| ≤ T) :
    |∑ j ∈ s, a j*q j| ≤ T*E := by
  calc
    _ ≤ ∑ j ∈ s, |a j*q j| := abs_sum_le_sum_abs _ _
    _ ≤ ∑ j ∈ s, |a j| * E := by
      apply sum_le_sum
      intro j hj
      rw [abs_mul]
      exact mul_le_mul_of_nonneg_left (hq j hj) (abs_nonneg _)
    _ ≤ T*E := by rw [← sum_mul]; exact mul_le_mul_of_nonneg_right ha he

theorem halfExponent (A B c : ℝ) (ha : 0 ≤ A) (hb : 0 ≤ B)
    (hc : c^2 ≤ (A^2)*(B^2)) : |c| ≤ A*B := by
  have hh : 0 ≤ A*B := by positivity
  have : (|c|)^2 ≤ (A*B)^2 := by rw [sq_abs, mul_pow]; exact hc
  nlinarith

theorem stripMargin (p l : ℝ) (hl : 0 ≤ l) :
    p/4-p/(2*(2+1/(1+l)))=p/(12+8*l) := by
  have : 0 < 1+l := by linarith
  have : 0 < 12+8*l := by linarith
  have : 0 < 2+1/(1+l) := by positivity
  field_simp
  ring

theorem aliasRounding (M p : ℝ) (hm : 5 ≤ M) (hp : p^2 ≤ 10) :
    p^2*M/2 ≤ M^2 := by
  have hn : 0 ≤ M := by linarith
  nlinarith [mul_le_mul_of_nonneg_right hp hn]

theorem exponentInterval (l : ℝ) (h : 2 ≤ l) :
    2 < 2+1/(1+l) ∧ 2+1/(1+l) ≤ 7/3 := by
  have hh : 0 < 1+l := by linarith
  have hx : 1/(1+l) ≤ 1/3 := by rw [div_le_iff₀ hh]; linarith
  have hy : 0 < 1/(1+l) := by positivity
  constructor <;> linarith

theorem slitBounds : (3:ℝ)^7 < 14^3 ∧ (15:ℝ)<4^2 := by norm_num

theorem logDiscount (l : ℝ) (h : 0 ≤ l) :
    (2+1/(1+l))*l ≤ 2*l+1 := by
  have hh : 0 < 1+l := by linarith
  have : l/(1+l) ≤ 1 := by rw [div_le_iff₀ hh]; linarith
  rw [add_mul, div_mul_eq_mul_div, one_mul]
  linarith

theorem slitDiscount (x t : ℝ) (hx : 0 ≤ x) (ht : 0 < t) (hb : t ≤ 15) :
    x/60 ≤ (2*(x/t))/8 := by
  have h : x/15 ≤ x/t := by
    rw [div_le_div_iff₀ (by norm_num : (0:ℝ)<15) ht]
    nlinarith
  linarith

theorem endPower (t e : ℝ) (he : 0 < e) (hu : e < 3) :
    t^2/360 ≤ t^2/(120*e) := by
  rw [div_le_div_iff₀ (by norm_num) (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_left hu.le (sq_nonneg t)]

-- Extraction at the true jump weights and the four damaged frames.
theorem weightedPrefix {ι : Type*} (s : Finset ι) (a e : ι → ℝ) :
    (∑ j ∈ s, a j*e j)^2 ≤ (∑ j ∈ s, a j^2)*(∑ j ∈ s, e j^2) :=
  sum_mul_sq_le_sq_mul_sq s a e

theorem weightedTail {ι : Type*} (s : Finset ι) (a e : ι → ℝ) (E : ℝ)
    (ha : ∀ j ∈ s, 0 ≤ a j) (he : ∀ j ∈ s, e j ≤ E) :
    (∑ j ∈ s, a j*e j) ≤ (∑ j ∈ s, a j)*E := by
  rw [sum_mul]
  exact sum_le_sum fun j hj => mul_le_mul_of_nonneg_left (he j hj) (ha j hj)

theorem factorAndRestore (a b c d : ℝ)
    (hab : a ≤ b+c) (hd : d ≤ b+c) : a+d ≤ 2*(b+c) := by linarith

theorem processPrediction {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (t : ℝ)
    (h : ∀ i ∈ s, p i ≤ t*q i) (ht : 0 ≤ t)
    (hq : ∑ i ∈ s, q i ≤ 1) : (∑ i ∈ s, p i) ≤ t := by
  calc
    _ ≤ ∑ i ∈ s, t*q i := sum_le_sum h
    _ = t*∑ i ∈ s, q i := (mul_sum ..).symm
    _ ≤ t := by simpa using mul_le_mul_of_nonneg_left hq ht

theorem simultaneousFour (d u q a b c f x : ℝ) (hu : d-x ≤ u)
    (ha : a ≤ q) (hb : b ≤ q) (hc : c ≤ q) (hf : f ≤ q) :
    d-x-4*q ≤ u-a-b-c-f := by linarith

theorem highRatio (k r q t : ℝ)
    (hk : t*r < k) (hq : q ≤ t*r) : q < k := by linarith

theorem highDensity (k w r t q : ℝ) (hw : 0 ≤ w) (ht : 0 < t)
    (hk : w*t*r < k) (hq : t*q ≤ r) : w*t^2*q < k := by
  have hh := mul_le_mul_of_nonneg_left hq (by positivity : 0 ≤ w*t)
  nlinarith

theorem posteriorBill (c a u s : ℝ) (h : u-2*s ≤ c+a) :
    u-2*s ≤ c+max a 0 := by linarith [le_max_left a 0]

theorem symbolLoss (c L u s e : ℝ)
    (hc : c ≤ (1-e)*u) (h : u-2*s ≤ c+L) : e*u-2*s ≤ L := by linarith

theorem slantedStep (a b r : ℤ) (ha : a < r) (hb : b ≤ a+1) :
    b ≤ r := by linarith

theorem sharedVariable (a b r s : ℤ) (ha : a ≤ r) (hb : b ≤ s)
    (he : ¬(a < r ∧ b < s)) : a = r ∨ b = s := by
  by_cases h : a < r
  · right
    by_contra h'
    exact he ⟨h, lt_of_le_of_ne hb h'⟩
  · left
    linarith

-- Both endpoints of a layer-entering link must fit in the selected time band.
theorem timeLink (a b r h : ℝ) (hstep : |a-b| ≤ h)
    (hmax : max |a| |b| = r) :
    (|a-r| ≤ h ∧ |b-r| ≤ h) ∨ (|a+r| ≤ h ∧ |b+r| ≤ h) := by
  have hn := le_trans (abs_nonneg (a-b)) hstep
  obtain ⟨h1,h2⟩ := abs_le.mp hstep
  rcases max_choice |a| |b| with ha | hb
  · rw [ha] at hmax
    rcases le_total 0 a with hp | hp
    · rw [abs_of_nonneg hp] at hmax
      left
      constructor <;> rw [abs_le] <;> constructor <;> linarith
    · rw [abs_of_nonpos hp] at hmax
      right
      constructor <;> rw [abs_le] <;> constructor <;> linarith
  · rw [hb] at hmax
    rcases le_total 0 b with hp | hp
    · rw [abs_of_nonneg hp] at hmax
      left
      constructor <;> rw [abs_le] <;> constructor <;> linarith
    · rw [abs_of_nonpos hp] at hmax
      right
      constructor <;> rw [abs_le] <;> constructor <;> linarith

theorem timeBands (l r gap hl hr : ℝ) (h : gap ≤ r-l)
    (h1 : hl ≤ gap/4) (h2 : hr ≤ gap/4) :
    gap/2 ≤ (r-hr)-(l+hl) := by linarith

theorem widenedEdge (x y s gap step : ℝ)
    (hx : |x-s| ≤ gap/8) (hy : |y-x| ≤ step) (hs : step ≤ gap/8) :
    |y-s| ≤ gap/4 := by
  obtain ⟨l,r⟩ := abs_le.mp hx
  obtain ⟨u,v⟩ := abs_le.mp hy
  rw [abs_le]
  constructor <;> linarith

theorem outerWall (a b r s R S : ℤ) (hr : r ≤ R) (hs : s ≤ S)
    (hout : a = R ∨ b = S) : ¬ (a < r ∧ b < s) := by
  rintro ⟨h1,h2⟩
  rcases hout with ha | hb <;> linarith

theorem balancePowers (p U c C : ℝ) (hp : 0 < p)
    (h : 2*C*p^5 ≤ c*U) : C*p^3-c*U/p^2 ≤ -C*p^3 := by
  have hh : 2*C*p^3 ≤ c*U/p^2 := by
    rw [le_div_iff₀ (by positivity : 0 < p^2)]
    nlinarith
  linarith

theorem countPowers :
    (1:ℝ)+1/3+1/5=23/15 ∧ (1:ℝ)+1/3+1/5+2/3=11/5 := by norm_num

theorem oneAnchorPerColumn (j l m p u e : ℝ) (hu : 0 ≤ u)
    (hj : j+l ≥ (m*p-e)*u) (he : e ≤ p) :
    j+l ≥ (m*p-p)*u := by nlinarith

theorem rankFromLoss (j l b d : ℝ) (hl : l ≤ d) (hh : b ≤ j+l) :
    b-d ≤ j := by linarith

theorem shareProbability (n t : ℝ) (hn : 0 < n) :
    (1-t+t/n)+(n-1)*(t/n)=1 := by field_simp; ring

theorem conformal (u v p q : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2=p*q*u*v*(u-v)^2 := by ring

theorem uvMixture (a b u v : ℝ) :
    (a+b)*(a*u^2+b*v^2)-(a*u+b*v)^2=a*b*(u-v)^2 := by ring

theorem controls : (2:ℝ)-40*(1/20)=0 ∧ (4/3:ℝ)^3=64/27 := by norm_num


-- Sliding northeast corners and exact conditional posterior bookkeeping.
theorem cutCornerLength (r q g : ℝ) :
    r-(-2*q-g-r) = 2*r+2*q+g := by ring

theorem keepFarSide (r R g q t : ℝ) (hR : r+2*q+g < R)
    (ht : t ≤ r) : t-R < -2*q-g := by linarith

theorem roomFace (u v c : ℤ) (hu : -c < u) (hv : u ≤ v+1) :
    -c ≤ v := by linarith

theorem triangularWall (t x d r c : ℤ)
    (ht : t ≤ r) (hx : x ≤ r) (hd : -c ≤ d)
    (h : ¬(t < r ∧ x < r ∧ -c < d)) :
    d = -c ∨ (max t x = r ∧ -c < d) := by
  by_cases hh : d = -c
  · exact Or.inl hh
  · have h0 : -c < d := lt_of_le_of_ne hd (Ne.symm hh)
    right
    refine ⟨?_, h0⟩
    refine le_antisymm (max_le ht hx) ?_
    by_contra! h'
    exact h ⟨lt_of_le_of_lt (le_max_left t x) h',
      lt_of_le_of_lt (le_max_right t x) h', h0⟩

theorem positiveScan {ι : Type*} (s : Finset ι) (P Q : ι → ℝ) (e L : ℝ)
    (he : 0 ≤ e) (h : ∀ i ∈ s, P i ≤ e*L*Q i)
    (hb : L*∑ i ∈ s, Q i ≤ 1) : (∑ i ∈ s, P i) ≤ e := by
  calc
    _ ≤ ∑ i ∈ s, e*L*Q i := sum_le_sum h
    _ = e*(L*∑ i ∈ s, Q i) := by rw [← mul_sum, mul_assoc]
    _ ≤ e := by simpa using mul_le_mul_of_nonneg_left hb he

theorem rootDensity (k e w r q : ℝ) (he : 0 ≤ e*w)
    (hq : q ≤ 2*r) (hk : e*w*r ≤ k) : e*w/2*q ≤ k := by
  linarith [mul_le_mul_of_nonneg_left hq he]

theorem trueRatio (a b d : ℝ) (ha : 0 < a) (hb : 0 < b) (hd : 0 < d) :
    a*(d/(d*a/b))=b := by field_simp

theorem martingaleAtom {ι : Type*} (s : Finset ι) (p r k : ι → ℝ)
    (Z q : ℝ) (hq : 0 < q) (hp : ∀ i ∈ s, 0 < p i)
    (hn : ∑ i ∈ s, r i*k i=q) :
    (∑ i ∈ s, p i*(Z*(r i/p i)*(k i/q))) = Z := by
  calc
    _ = ∑ i ∈ s, (Z/q)*(r i*k i) := by
      apply sum_congr rfl
      intro i hi
      have hh := hp i hi
      field_simp
    _ = Z := by rw [← mul_sum, hn]; field_simp

theorem manyCuts (s : Finset ℕ) (k : ℕ → ℝ) (u : ℝ)
    (hu : 0 ≤ u) (h : ∀ i ∈ s, u ≤ k i) :
    u^s.card ≤ ∏ i ∈ s, k i := by
  calc
    _ = ∏ _i ∈ s, u := by rw [prod_const]
    _ ≤ _ := prod_le_prod (fun _ _ => hu) h

theorem prefixDensity (u z e b : ℝ) (he : 0 < e) (hb : 0 < b)
    (hu : u ≤ z) (hz : z/b ≤ 1/e) : e*u ≤ b := by
  rw [div_le_div_iff₀ hb he] at hz
  nlinarith

#print axioms slopeSmall
#print axioms normalSlide
#print axioms tangentSlide
#print axioms fixedShadow
#print axioms signedGap
#print axioms returnGap
#print axioms twoGaps
#print axioms roundedGap
#print axioms fixedSlot
#print axioms fullPeriod
#print axioms firstHalf
#print axioms timeSeed
#print axioms seedTimeSleeves
#print axioms roundedAnchors
#print axioms lowerArm
#print axioms upperArm
#print axioms leftFace
#print axioms disjointCuts
#print axioms bandBox
#print axioms positiveComplement
#print axioms normalizedComplement
#print axioms removeConstant
#print axioms removeAffine
#print axioms twoAnchors
#print axioms rowComparison
#print axioms weightedPrior
#print axioms seedMean
#print axioms conditionalPlate
#print axioms zeroNode
#print axioms diskIdentity
#print axioms rightHalfDisk
#print axioms midpointTransform
#print axioms seedInterval
#print axioms seedReserve
#print axioms oddGrid
#print axioms truncatedTail
#print axioms oddPeriod
#print axioms sideAlias
#print axioms gapGrid
#print axioms positiveGram
#print axioms oneFourierBound
#print axioms halfExponent
#print axioms stripMargin
#print axioms aliasRounding
#print axioms exponentInterval
#print axioms slitBounds
#print axioms logDiscount
#print axioms slitDiscount
#print axioms endPower
#print axioms weightedPrefix
#print axioms weightedTail
#print axioms factorAndRestore
#print axioms processPrediction
#print axioms simultaneousFour
#print axioms highRatio
#print axioms highDensity
#print axioms posteriorBill
#print axioms symbolLoss
#print axioms slantedStep
#print axioms sharedVariable
#print axioms timeLink
#print axioms timeBands
#print axioms widenedEdge
#print axioms outerWall
#print axioms balancePowers
#print axioms countPowers
#print axioms oneAnchorPerColumn
#print axioms rankFromLoss
#print axioms shareProbability
#print axioms conformal
#print axioms uvMixture
#print axioms controls
#print axioms cutCornerLength
#print axioms keepFarSide
#print axioms roomFace
#print axioms triangularWall
#print axioms positiveScan
#print axioms rootDensity
#print axioms trueRatio
#print axioms martingaleAtom
#print axioms manyCuts
#print axioms prefixDensity

end Elbow192
