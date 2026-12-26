import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-! EB. Finite scores, incidence signs, positive kernels and conditional integration. -/
noncomputable section
namespace IsoBox214
open Finset
variable {α β γ : Type*}

def info (ab z a b : ℝ) : ℝ := ab+z-a-b

theorem commonCorners (p z a b c d e l : ℝ) :
    info p z a b = info p c d e + info e z l b + info d l a c := by
  unfold info
  ring

theorem commonSplit (s : Finset α) (g h j : α → ℝ) (u v w : ℝ) :
    (∑ i ∈ s, (g i+h i-j i))-u =
      ((∑ i ∈ s, g i)-v)+((∑ i ∈ s,h i)-w)+(v+w-u)-(∑ i ∈ s,j i) := by
  rw [sum_sub_distrib, sum_add_distrib]
  ring

theorem rowCharge (a u t c v w : ℝ)
    (h : 2*u-t-c-18*v ≤ a) (hr : a ≤ 4*w + 10*v) :
    2*u-t-c-28*v ≤ 4*w := by linarith

theorem cutFailure (e : ℝ) : 14*e+2*e+8*e=24*e := by ring

theorem firstWinner (x y d : ℝ) (h : d < max x y) :
    d < max (2*x-y) (2*y-x) := by
  rcases le_total x y with hxy | hyx
  · rw [max_eq_right hxy] at h
    exact lt_of_lt_of_le (by linarith : d < 2*y-x) (le_max_right _ _)
  · rw [max_eq_left hyx] at h
    exact lt_of_lt_of_le (by linarith : d < 2*x-y) (le_max_left _ _)

theorem secondWinner (x y : ℝ) :
    min (2*x-y) (2*y-x) = 2*min x y-max x y := by
  rcases le_total x y with h | h
  · rw [min_eq_left h, max_eq_right h, min_eq_left (by linarith)]
  · rw [min_eq_right h, max_eq_left h, min_eq_right (by linarith)]

def high (x d : ℝ) : ℝ := if d < x then 1 else 0

theorem highOrdered (x y d : ℝ) (h : x ≤ y) : high x d ≤ high y d := by
  unfold high
  split_ifs <;> linarith

theorem directionCount (x y d : ℝ) :
    high (max x y) d + high (2*min x y-max x y) d ≤
    high (2*x-y) d + high (2*y-x) d := by
  rw [← secondWinner]
  rcases le_total x y with h | h
  · rw [max_eq_right h, min_eq_left (by linarith), add_comm]
    exact add_le_add le_rfl (highOrdered _ _ _ (by linarith))
  · rw [max_eq_left h, min_eq_right (by linarith)]
    exact add_le_add (highOrdered _ _ _ (by linarith)) le_rfl

theorem pricedWinners (x y a b d e f : ℝ)
    (hx : high (2*x-y) d ≤ a+e) (hy : high (2*y-x) d ≤ b+f) :
    high (max x y) d + high (2*min x y-max x y) d ≤ a+b+e+f := by
  linarith [directionCount x y d]

theorem bitCharge (p r q t l : ℝ)
    (h : (p+r)/8*l ≤ t) (h' : 3/4*t ≤ q) :
    3*l/32*(p+r) ≤ q := by
  linarith

theorem periodCovolume (x v : ℝ) (hv : 0 < v) : (x/v)*v^2=v*x := by
  field_simp

theorem electricPoisson (h y b : ℝ) (hh : 0<h) (hy : 0<y) (hb : 0<b) :
    (h*y)*(h^3/b^3/y)/(h^2)^2 = 1/b^3 := by
  field_simp

theorem harmonicCost (u s v : ℝ) (hs : 0<s) (hu : 0<u) :
    (u^4*v)/(u^2*s)^2=v/s^2 := by field_simp

theorem latticePeriod (a b c d : ℝ) :
    (a-b)-(c-d)=(a-c)-(b-d) := by ring

theorem fourCorners (a b c d : ℝ) :
    (b-a-d+c) = -(a-b-c+d) ∧ (c-d-a+b) = -(a-b-c+d) := by
  constructor <;> ring

theorem normalPhase (a a' b b' u u' e f : ℝ) :
    (a'-a)-((f+b-b')-(e+u-u')) =
    (a'+b'-u')-(a+b-u)-(f-e) := by ring

theorem exteriorDifference (a b c d e f : ℝ) :
    (a-b)-(c-d)+(e-f)=(a-c+e)-(b-d+f) := by ring

theorem sumSquareLower (s : Finset α) (f : α → ℝ) (hf : ∀ i ∈ s,0 ≤ f i) :
    (∑ i ∈ s, (f i)^2) ≤ (∑ i ∈ s, f i)^2 := by
  rw [pow_two, sum_mul]
  refine sum_le_sum fun i hi => ?_
  rw [pow_two]
  exact mul_le_mul_of_nonneg_left (single_le_sum hf hi) (hf i hi)

theorem windingLower (s : Finset α) (f : α → ℝ) (hf : ∀ i ∈ s,0 ≤ f i) :
    (∑ i ∈ s, (f i)^4) ≤ (∑ i ∈ s, f i)^4 := by
  calc
    _ = ∑ i ∈ s, ((f i)^2)^2 := sum_congr rfl fun _ _ => by ring
    _ ≤ (∑ i ∈ s, (f i)^2)^2 := sumSquareLower s (fun i => (f i)^2)
      (fun _ _ => sq_nonneg _)
    _ ≤ ((∑ i ∈ s, f i)^2)^2 := pow_le_pow_left₀
      (sum_nonneg fun _ _ => sq_nonneg _) (sumSquareLower s f hf) _
    _ = _ := by ring

def PSD (s : Finset α) (k : α → α → ℝ) : Prop :=
  ∀ c : α → ℝ, 0 ≤ ∑ i ∈ s, ∑ j ∈ s, c i*c j*k i j

theorem gramRankOne (s : Finset α) (x : α → ℝ) :
    PSD s (fun i j => x i*x j) := by
  intro c
  have e : (∑ i ∈ s, ∑ j ∈ s, c i*c j*(x i*x j)) =
      (∑ i ∈ s,c i*x i)^2 := by
    rw [pow_two, sum_mul]
    refine sum_congr rfl fun i _ => ?_
    rw [mul_sum]
    exact sum_congr rfl fun j _ => by ring
  rw [e]
  exact sq_nonneg _

theorem constantKernel (s : Finset α) : PSD s (fun _ _ => 1) := by
  simpa only [mul_one] using gramRankOne s (fun _ => (1:ℝ))

theorem kernelSum (s : Finset α) (k m : α → α → ℝ)
    (h : PSD s k) (g : PSD s m) : PSD s (fun i j => k i j + m i j) := by
  intro c
  simp only [mul_add, sum_add_distrib]
  exact add_nonneg (h c) (g c)

theorem kernelScale (s : Finset α) (k : α → α → ℝ)
    (h : PSD s k) (v : ℝ) (hv : 0 ≤ v) :
    PSD s (fun i j => v*k i j) := by
  intro c
  have e : (∑ i ∈ s, ∑ j ∈ s, c i*c j*(v*k i j)) =
      v * (∑ i ∈ s, ∑ j ∈ s, c i*c j*k i j) := by
    simp only [mul_sum]
    exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by ring
  rw [e]
  exact mul_nonneg hv (h c)

theorem kernelDiagonal (s : Finset α) (k : α → α → ℝ)
    (h : PSD s k) (x : α → ℝ) :
    PSD s (fun i j => x i*x j*k i j) := by
  intro c
  have e : (∑ i ∈ s, ∑ j ∈ s, c i*c j*(x i*x j*k i j)) =
      (∑ i ∈ s, ∑ j ∈ s, (x i*c i)*(x j*c j)*k i j) :=
    sum_congr rfl fun i _ => sum_congr rfl fun j _ => by ring
  rw [e]
  exact h (fun i => x i*c i)

theorem kernelMixture (s : Finset α) (t : Finset β) (k : β → α → α → ℝ)
    (h : ∀ a ∈ t, PSD s (k a)) :
    PSD s (fun i j => ∑ a ∈ t, k a i j) := by
  intro c
  simp only [mul_sum]
  conv_rhs =>
    arg 2
    ext i
    rw [sum_comm]
  rw [sum_comm]
  exact sum_nonneg fun a ha => h a ha c

theorem kernelGram (s : Finset α) (t : Finset β) (x : β → α → ℝ) (w : β → ℝ)
    (hw : ∀ a ∈ t, 0 ≤ w a) :
    PSD s (fun i j => ∑ a ∈ t, w a * (x a i*x a j)) :=
  kernelMixture s t (fun a i j => w a * (x a i*x a j))
    (fun a ha => kernelScale s _ (gramRankOne s (x a)) _ (hw a ha))

theorem kernelTimesGram (s : Finset α) (t : Finset β) (x : β → α → ℝ)
    (k : α → α → ℝ) (h : PSD s k) :
    PSD s (fun i j => (∑ a ∈ t, x a i*x a j)*k i j) := by
  simp only [sum_mul]
  exact kernelMixture s t (fun a i j => x a i*x a j*k i j)
     (fun a _ => kernelDiagonal s k h (x a))

theorem cornerSector (s : Finset α) (l b : α → ℝ) (row col t : α → α → ℝ)
    (hr : PSD s (fun i j => row i j-1))
    (hc : PSD s (fun i j => col i j-1))
    (ht : PSD s (fun i j => t i j-row i j-col i j+1)) :
    PSD s (fun i j => 1+l i*l j*(row i j-1)+b i*b j*
      (col i j-1+l i*l j*(t i j-row i j-col i j+1))) :=
  kernelSum s _ _ (kernelSum s _ _ (constantKernel s) (kernelDiagonal s _ hr l))
    (kernelDiagonal s _ (kernelSum s _ _ hc (kernelDiagonal s _ ht l)) b)

theorem twoByTwo (a b c x y : ℝ) (ha : 0 < a) (hd : b^2 ≤ a*c) :
    0 ≤ a*x^2+2*b*x*y+c*y^2 := by
  apply nonneg_of_mul_nonneg_right _ ha
  nlinarith only [sq_nonneg (a*x+b*y),mul_le_mul_of_nonneg_right hd (sq_nonneg y)]

theorem liftPartition (s : Finset α) (t : Finset β)
    (coeff : β → β → ℝ) (basis : β → α → ℝ) (h : PSD t coeff) :
    PSD s (fun i j => ∑ a ∈ t, ∑ b ∈ t, basis a i*basis b j*coeff a b) := by
  intro c
  have e : (∑ i ∈ s, ∑ j ∈ s, c i*c j*
        (∑ a ∈ t, ∑ b ∈ t, basis a i*basis b j*coeff a b)) =
      (∑ a ∈ t, ∑ b ∈ t, (∑ i ∈ s,c i*basis a i)*(∑ j ∈ s,c j*basis b j)*coeff a b) := by
    simp only [mul_sum, sum_mul]
    conv_lhs =>
      arg 2
      ext i
      rw [sum_comm]
    rw [sum_comm]
    refine sum_congr rfl fun a _ => ?_
    conv_lhs =>
      arg 2
      ext i
      rw [sum_comm]
    rw [sum_comm]
    conv_rhs =>
      arg 2
      ext b
      rw [sum_comm]
    exact sum_congr rfl fun b _ => sum_congr rfl fun i _ => sum_congr rfl fun j _ => by ring
  rw [e]
  exact h (fun a => ∑ i ∈ s,c i*basis a i)


theorem matchingSquare (n r : ℝ) (v : ℝ) (h : v = 0 ∨ v = n*r) :
    v^2=n*r*v := by rcases h with rfl | rfl <;> ring

theorem equalEigen (n r : ℝ) (hn : 0<n) (hr : 0<r) :
    (n*r)^2*(n/r)/n^2/n=r := by field_simp

theorem unequalEigen (n r : ℝ) (hn : 1<n) (hr : 0<r) :
    (n*r)^2*((n/r)*(n/r-1))/(n*(n-1))^2 *((n-1)/n)=(n-r)/(n-1) := by
  have : 0<n-1 := by linarith
  have : 0<n := by linarith
  field_simp

theorem momentSplit (n r : ℝ) (hn : r<n) (hr : 1<r) :
    1/(n*r)+(n-1)/(n*((n-r)/(n-1))) =
      1+(r-1)^2/(r*(n-r)) := by
  have h1 : 0<n-1 := by linarith
  have h2 : 0<n-r := by linarith
  have h3 : 0<r := by linarith
  have h4 : 0<n := by linarith
  field_simp
  ring

theorem positiveSlack (n r : ℝ) (hn : 4*r ≤ n) (hr : 1<r) :
    1+(r-1)^2/(r*(n-r)) ≤ 1+4*r/n := by
  have h1 : 0<n-r := by linarith
  have h2 : 0<r := by linarith
  have h3 : 0<n := by linarith
  apply add_le_add le_rfl
  rw [div_le_div_iff₀ (by positivity) h3]
  have h4 : (r-1)^2 ≤ r^2 := by nlinarith
  nlinarith only [mul_le_mul_of_nonneg_right h4 h3.le,
    mul_le_mul_of_nonneg_right hn (sq_nonneg r),mul_nonneg (sq_nonneg r) h3.le]

theorem correctedMoment (a v : ℝ) (ha : 0<a) (hv : 0<v) :
    v/(a^2+v)*(1+a) + a^2/(a^2+v)*(1-v/a)=1 ∧
    v/(a^2+v)*(1+a)^2 + a^2/(a^2+v)*(1-v/a)^2=1+v := by
  constructor <;> field_simp <;> ring

theorem largeFourth (a v : ℝ) (hv : 0<v) (ha : v<a) (h : v ≤ a^2) :
    v*a^2/2 ≤ v/(a^2+v)*(1+a)^4 := by
  have h1 : 0<a := by linarith
  rw [div_mul_eq_mul_div, div_le_div_iff₀ (by norm_num) (by positivity)]
  have he : a^2*(a^2+v) ≤ 2*(1+a)^4 := by
    have hm : a^4 ≤ (1+a)^4 := by gcongr; linarith
    nlinarith only [hm,mul_le_mul_of_nonneg_left h (sq_nonneg a)]
  nlinarith only [mul_le_mul_of_nonneg_left he hv.le]

theorem smoothSecond (t q : ℝ) :
    (1-t)^2+2*t*(1-t)+t^2*q-1=t^2*(q-1) := by ring

theorem addressCollapse (l b r c t : ℝ) (hl : l=0 ∨ l=1) (hb : b=0 ∨ b=1) :
    1+l*(r-1)+b*(c-1+l*(t-r-c+1)) =
      (1-l)*(1-b)+l*(1-b)*r+(1-l)*b*c+l*b*t := by
  rcases hl with h|h <;> rcases hb with g|g <;> rw [h,g] <;> ring

theorem costPerSite (n s r p : ℝ) (hn : 0<n) (hp : 0<p) :
    (s*n*r)^2/(p*n^2)=(s*r)^2/p := by field_simp

theorem mismatchRow (s r q : ℝ) (hs : 0<s) (hr : 0<r) (k : ℕ) :
    (s*r)^k + (s*q)^k=(s*r)^k*(1+(q/r)^k) := by
  rw [mul_add,mul_one,mul_pow,div_pow]
  congr 1
  rw [mul_pow]
  field_simp

theorem volumeShift (x y z n v : ℝ) (hv : 0<v) :
    (x+24*v*n)/v-(y+24*n)-z = x/v-y-z := by
  field_simp
  ring

theorem axisRatioLower (s : Finset α) (w l : α → ℝ)
    (a : ℝ) (h : ∀ i ∈ s, l i ≤ a) (hw : ∀ i ∈ s,0 ≤ w i)
    (hn : 0 < ∑ i ∈ s,w i) :
    (∑ i ∈ s, w i*l i)/(∑ i ∈ s,w i) ≤ a := by
  rw [div_le_iff₀ hn,mul_comm,sum_mul]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hw i hi)

theorem axisRatioUpper (s : Finset α) (w : α → ℝ)
    (hw : ∀ i ∈ s,0 ≤ w i) (i : α) (hi : i∈s) :
    w i ≤ ∑ j ∈ s,w j := single_le_sum hw hi

theorem traceSqueeze (k r t z : ℝ)
    (h1 : k ≤ r) (h2 : r ≤ z) (hk : 1-t ≤ k) (hz : z ≤ 1+t) :
    1-t ≤ r ∧ r ≤ 1+t := ⟨hk.trans h1,h2.trans hz⟩

theorem meanCorrection (x : ℝ) : (x^2-1)^2=(x-1)^2*(x+1)^2 := by ring

theorem centeredMoment (s : Finset α) (p f : α → ℝ)
    (hp : ∑ i ∈ s,p i=1) (hf : ∑ i ∈ s,p i*f i=1) :
    (∑ i ∈ s,p i*(f i-1)^2) = (∑ i ∈ s,p i*(f i)^2)-1 := by
  have e : (∑ i ∈ s,p i*(f i-1)^2) =
      ∑ i ∈ s,(p i*(f i)^2 - 2*(p i*f i)+p i) :=
    sum_congr rfl fun i _ => by ring
  rw [e,sum_add_distrib,sum_sub_distrib,← mul_sum,hf,hp]
  ring

theorem wordVariance (n r q : ℝ) (hn : 1 ≤ n) (hq : 0 ≤ q) (h : q ≤ 1) (k : ℕ) :
    r^k/n+(1-1/n)*q^k-1 ≤ r^k/n := by
  have h1 : 0<n := by linarith
  have h2 : q^k ≤ 1 := pow_le_one₀ hq h
  have h3 : 0 ≤ 1/n*q^k := by positivity
  linarith

theorem overlapSurcharge (a b c : ℝ) (ha : 0 ≤ a) (hb : b ≤ c) :
    1-a+a*b ≤ 1+a*c := by nlinarith

theorem collisionAverage (s : Finset α) (p h t : α → ℝ) (b q : ℝ)
    (hp : ∀ i ∈ s,0 ≤ p i) (hn : ∑ i ∈ s,p i = 1)
    (hpoint : ∀ i ∈ s, h i ≤ 1+b^2*t i)
    (hprob : ∑ i ∈ s,p i*t i ≤ q) :
    (∑ i ∈ s,p i*h i)-1 ≤ b^2*q := by
  have he := sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (hpoint i hi) (hp i hi))
  have e : (∑ i ∈ s, p i*(1+b^2*t i)) =
      (∑ i ∈ s,p i)+b^2*∑ i ∈ s,p i*t i := by
    rw [mul_sum,← sum_add_distrib]
    exact sum_congr rfl fun _ _ => by ring
  rw [e,hn] at he
  linarith [mul_le_mul_of_nonneg_left hprob (sq_nonneg b)]

theorem independentSquare (s : Finset α) (t : Finset β) (p : α → ℝ)
    (f : α → β → ℝ) (z : β → ℝ)
    (ho : ∀ i ∈ t,∀ j ∈ t, i ≠ j → (∑ a ∈ s,p a*f a i*f a j)=0)
    (hd : ∀ i ∈ t, (∑ a ∈ s,p a*f a i*f a i) ≤ z i) :
    (∑ a ∈ s,p a*(∑ i ∈ t,f a i)^2) ≤ ∑ i ∈ t,z i := by
  classical
  have h : (∑ a ∈ s,p a*(∑ i ∈ t,f a i)^2) =
      ∑ i ∈ t,∑ j ∈ t,∑ a ∈ s,p a*f a i*f a j := by
    simp only [pow_two, ← mul_assoc, mul_sum, sum_mul]
    rw [sum_comm]
    refine sum_congr rfl fun i _ => ?_
    rw [sum_comm]
    exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring
  rw [h]
  refine sum_le_sum fun i hi => ?_
  rw [sum_eq_single_of_mem i hi (fun j hj hj' => ho i hi j hj hj'.symm)]
  exact hd i hi

theorem properCut (a b x y z r t : ℝ)
    (h : x=a+b+z) (hy : y=a+r) (hg : t=b+z) :
    x+r-y-t=0 := by linarith

theorem bitBlind (a t c : ℝ) (h : t ≤ c*a) (ha : a=0) :
    t ≤ 0 := by simpa [ha] using h


/-- Retaining the excess over a cap avoids a second threshold and improves EB29. -/
theorem capProduct (a b c : ℝ) (hb₀ : 0 ≤ b) (hc : 0 ≤ c) :
    a*b ≤ max (a-c) 0*b + a*max (b-c) 0 + c^2 := by
  rcases le_total a c with ha | ha <;> rcases le_total b c with hb | hb
  · rw [max_eq_right (sub_nonpos.mpr ha),max_eq_right (sub_nonpos.mpr hb)]
    nlinarith [mul_le_mul ha hb hb₀ hc]
  · rw [max_eq_right (sub_nonpos.mpr ha),max_eq_left (sub_nonneg.mpr hb)]
    nlinarith
  · rw [max_eq_left (sub_nonneg.mpr ha),max_eq_right (sub_nonpos.mpr hb)]
    nlinarith
  · rw [max_eq_left (sub_nonneg.mpr ha), max_eq_left (sub_nonneg.mpr hb)]
    nlinarith [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb)]

theorem capPoint (a b c f e d : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : 0 ≤ c) (hd : 0<d) (hf : d≤f) (he : 0≤e) (he' : e≤1) :
    a*b/f*e ≤ max (a-c) 0*b/f + a*max (b-c) 0/f + c^2/d*e := by
  have h0 : 0<f := hd.trans_le hf
  have h1 : 0 ≤ max (a-c) 0 := le_max_right _ _
  have h2 : 0 ≤ max (b-c) 0 := le_max_right _ _
  calc
    _ ≤ (max (a-c) 0*b + a*max (b-c) 0 + c^2)/f*e :=
      mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_right (capProduct a b c hb hc) h0.le) he
    _ = (max (a-c) 0*b/f + a*max (b-c) 0/f)*e+c^2/f*e := by ring
    _ ≤ _ := add_le_add (mul_le_of_le_one_right (by positivity) he')
      (mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_left (sq_nonneg c) hd hf) he)

theorem weightedJoint (s : Finset α) (t : Finset β) (p a : α → ℝ) (q b : β → ℝ)
    (f : ℝ) :
    (∑ i ∈ s,∑ j ∈ t, p i*q j*(a i*b j/f)) =
      (∑ i ∈ s, p i*a i)*(∑ j ∈ t,q j*b j)/f := by
  calc
    _ = ∑ i ∈ s,∑ j ∈ t,(p i*a i)*(q j*b j)/f :=
      sum_congr rfl fun i _ => sum_congr rfl fun j _ => by ring
    _ = _ := by simp only [← sum_div,← mul_sum,← sum_mul]

theorem squareRatio (x : ℝ) : x*x/x=x := by
  by_cases h : x=0
  · simp [h]
  · field_simp

theorem conditionalEnvelope (s : Finset α) (t : Finset β)
    (p a : α → ℝ) (q b : β → ℝ) (e : α → β → ℝ) (f c d : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ j ∈ t, 0 ≤ q j)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ j ∈ t, 0 ≤ b j)
    (he : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ e i j ∧ e i j ≤ 1)
    (hl : ∑ i ∈ s,p i*a i=f) (hr : ∑ j ∈ t,q j*b j=f)
    (hc : 0 ≤ c) (hd : 0<d) :
    (∑ i ∈ s,∑ j ∈ t,p i*q j*(a i*b j/f*e i j)) ≤
      (∑ i ∈ s,p i*max (a i-c) 0)+(∑ j ∈ t,q j*max (b j-c) 0)+
      d+c^2/d*(∑ i ∈ s,∑ j ∈ t,p i*q j*e i j) := by
  have h0 : 0 ≤ f := hl ▸ sum_nonneg fun i hi => mul_nonneg (hp i hi) (ha i hi)
  rcases le_total f d with hfd | hdf
  · have hg : 0 ≤ ∑ i ∈ s,p i*max (a i-c) 0 :=
      sum_nonneg fun i hi => mul_nonneg (hp i hi) (le_max_right _ _)
    have hk : 0 ≤ ∑ j ∈ t,q j*max (b j-c) 0 :=
      sum_nonneg fun j hj => mul_nonneg (hq j hj) (le_max_right _ _)
    have hx : 0 ≤ ∑ i ∈ s,∑ j ∈ t,p i*q j*e i j :=
      sum_nonneg fun i hi => sum_nonneg fun j hj =>
        mul_nonneg (mul_nonneg (hp i hi) (hq j hj)) (he i hi j hj).1
    calc
      _ ≤ ∑ i ∈ s,∑ j ∈ t, p i*q j*(a i*b j/f) :=
        sum_le_sum fun i hi => sum_le_sum fun j hj =>
          mul_le_mul_of_nonneg_left (mul_le_of_le_one_right
            (div_nonneg (mul_nonneg (ha i hi) (hb j hj)) h0) (he i hi j hj).2)
            (mul_nonneg (hp i hi) (hq j hj))
      _ = f := by rw [weightedJoint,hl,hr,squareRatio]
      _ ≤ _ := by linarith [mul_nonneg (div_nonneg (sq_nonneg c) hd.le) hx]
  · have hf : 0 < f := hd.trans_le hdf
    calc
      _ ≤ ∑ i ∈ s,∑ j ∈ t,p i*q j*(max (a i-c) 0*b j/f +
          a i*max (b j-c) 0/f + c^2/d*e i j) :=
        sum_le_sum fun i hi => sum_le_sum fun j hj =>
          mul_le_mul_of_nonneg_left (capPoint _ _ _ _ _ _ (ha i hi) (hb j hj) hc hd
            hdf (he i hi j hj).1 (he i hi j hj).2) (mul_nonneg (hp i hi) (hq j hj))
      _ = (∑ i ∈ s,p i*max (a i-c) 0)+(∑ j ∈ t,q j*max (b j-c) 0)+
          c^2/d*(∑ i ∈ s,∑ j ∈ t,p i*q j*e i j) := by
        simp only [mul_add,sum_add_distrib]
        rw [weightedJoint s t p (fun i => max (a i-c) 0) q b,
            weightedJoint s t p a q (fun j => max (b j-c) 0),hl,hr,
            mul_div_cancel_right₀ _ hf.ne',mul_div_cancel_left₀ _ hf.ne']
        simp only [mul_sum]
        congr 1
        exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by ring
      _ ≤ _ := by linarith

theorem envelopeAverage (s : Finset γ) (p x l r e : γ → ℝ) (z d c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s,p i=1)
    (hl : ∑ i ∈ s,p i*l i ≤ z) (hr : ∑ i ∈ s,p i*r i ≤ z)
    (hx : ∀ i ∈ s,x i ≤ l i+r i+d+c^2/d*e i) :
    (∑ i ∈ s,p i*x i) ≤ 2*z+d+c^2/d*(∑ i ∈ s,p i*e i) := by
  have h := sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hx i hi) (hp i hi)
  have he : (∑ i ∈ s, p i*(l i+r i+d+c^2/d*e i)) =
      (∑ i ∈ s,p i*l i)+(∑ i ∈ s,p i*r i)+(∑ i ∈ s,p i)*d+
      c^2/d*(∑ i ∈ s,p i*e i) := by
    rw [sum_mul,mul_sum,←sum_add_distrib,←sum_add_distrib,←sum_add_distrib]
    exact sum_congr rfl fun _ _ => by ring
  rw [he,hn] at h
  linarith

theorem excessEstimate (x a c : ℝ) (h : a≤c) : max (x-c) 0 ≤ |x-a| := by
  exact max_le ((sub_le_sub_left h x).trans (le_abs_self _)) (abs_nonneg _)

theorem truePair (x fail m q : ℝ) (h : x ≤ fail+m*q) (h0 : fail=0) :
    x ≤ m*q := by linarith

theorem singleStepProduct (n r : ℝ) (hn : 0<n) (hr : 0<r) :
    (n*r)*(1/(n*r))=1 := by field_simp

theorem candidateEvent (s : Finset α) (p : α → ℝ) (n : ℝ)
    (h : ∀ i ∈ s, p i ≤ 1/n) :
    (∑ i ∈ s,p i) ≤ (s.card:ℝ)/n := by
  calc
    _ ≤ ∑ _i ∈ s, 1/n := sum_le_sum h
    _ = _ := by simp [div_eq_mul_inv]

theorem twoIncidentMean (s : Finset α) (p : α → ℝ) (m b : ℝ)
    (hm : 0<m) (h : (∑ i ∈ s,p i)^2 ≤ m*b^2) :
    ((∑ i ∈ s,p i)/m)^2 ≤ b^2/m := by
  rw [div_pow,div_le_div_iff₀ (by positivity) hm]
  nlinarith only [mul_le_mul_of_nonneg_right h hm.le]

theorem fullFrame (p q a b v n z d c e : ℝ)
    (hm : 0 ≤ v) (hn : 0 ≤ d) (hq : q ≤ 2*z+d+c^2/d*e)
    (he : e ≤ n) (h : p ≤ a+b+v*q) :
    p ≤ a+b+v*(2*z+d+c^2/d*n) := by
  have ht : q ≤ 2*z+d+c^2/d*n :=
    hq.trans (add_le_add le_rfl (mul_le_mul_of_nonneg_left he
      (div_nonneg (sq_nonneg c) hn)))
  exact h.trans (add_le_add le_rfl (mul_le_mul_of_nonneg_left ht hm))

theorem expandReports (x y a b v : ℝ) (h : x=y+a+b)
    (h1 : -v ≤ a) (h2 : -v ≤ b) : y ≤ x+2*v := by linarith


theorem suffixFalse (k p r i δ : ℝ) (hr : 0 ≤ r) (hi : i ≤ k)
    (h : (k+1)*p+δ ≤ r) :
    (k+1)*p-(k-i+1)*r ≤ -δ := by
  nlinarith only [h,mul_le_mul_of_nonneg_right hi hr]

theorem prefixVariation (a b c u v : ℝ) (h : |a-c| ≤ u) (g : |b-c| ≤ v) :
    |a-b| ≤ u+v := by
  rcases abs_le.mp h with ⟨h₁,h₂⟩
  rcases abs_le.mp g with ⟨g₁,g₂⟩
  exact abs_le.mpr ⟨by linarith,by linarith⟩

theorem oneWallError (a b c v d : ℝ)
    (h : a ≤ v+d) (g : b ≤ d+d) (hv : 0 ≤ v) (hd : 0 ≤ d)
    (hc : c ≤ max a b) : c ≤ v+2*d := by
  exact hc.trans (max_le (by linarith) (by linarith))

theorem anchoredMargins (a b c e g : ℝ)
    (ha : |a-c| ≤ e+g) (hb : |b-c| ≤ e+g) : |a-b| ≤ 2*e+2*g := by
  have h := prefixVariation a b c (e+g) (e+g) ha hb
  linarith

theorem reflectedTwist (s : Finset α) (x y : α → ℝ)
    (h : (∑ i ∈ s,(y i)^2)=∑ i ∈ s,(x i)^2) :
    |∑ i ∈ s,x i*y i| ≤ ∑ i ∈ s,(x i)^2 := by
  have h₁ : ∑ i ∈ s,2*(x i*y i) ≤ ∑ i ∈ s, ((x i)^2+(y i)^2) :=
    sum_le_sum fun i _ => by nlinarith only [sq_nonneg (x i-y i)]
  have h₂ : ∑ i ∈ s,2*(-(x i*y i)) ≤ ∑ i ∈ s, ((x i)^2+(y i)^2) :=
    sum_le_sum fun i _ => by nlinarith only [sq_nonneg (x i+y i)]
  rw [← mul_sum,sum_add_distrib,h] at h₁
  rw [← mul_sum,sum_neg_distrib,sum_add_distrib,h] at h₂
  exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem integrateTwist (s : Finset α) (t : Finset β)
    (p : α → ℝ) (w : β → ℝ) (f : α → β → ℝ) (c b : ℝ)
    (hp : ∀ i ∈ s,0 ≤ p i) (hw : ∀ j ∈ t,0 ≤ w j)
    (hu : ∀ j ∈ t,∑ i ∈ s,p i*f i j ≤ b)
    (hl : ∀ i ∈ s,c ≤ ∑ j ∈ t,w j*f i j) :
    (∑ i ∈ s,p i)*c ≤ (∑ j ∈ t,w j)*b := by
  calc
    _ = ∑ i ∈ s,p i*c := sum_mul _ _ _
    _ ≤ ∑ i ∈ s,p i*(∑ j ∈ t,w j*f i j) :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hl i hi) (hp i hi)
    _ = ∑ j ∈ t,w j*(∑ i ∈ s,p i*f i j) := by
      simp only [mul_sum]
      rw [sum_comm]
      exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring
    _ ≤ ∑ j ∈ t,w j*b :=
      sum_le_sum fun j hj => mul_le_mul_of_nonneg_left (hu j hj) (hw j hj)
    _ = _ := (sum_mul _ _ _).symm

theorem conditionalLoop (a b ab z q p r s t : ℝ) :
    info (p+ab) (r+z) (s+a) (t+b) - info p r s t =
      info (ab-q) (z-q) (a-q) (b-q) := by
  unfold info
  ring

theorem boundedLoop (a b ab z v w : ℝ)
    (ha : -v ≤ a ∧ a ≤ w) (hb : -v ≤ b ∧ b ≤ w)
    (hc : -v ≤ ab ∧ ab ≤ w) (hd : -v ≤ z ∧ z ≤ w) :
    |info ab z a b| ≤ 2*(v+w) := by
  unfold info
  exact abs_le.mpr ⟨by linarith,by linarith⟩

theorem projectedLikelihood (s : Finset α) (p q : α → ℝ) (z : ℝ)
    (hz : 0 < z) (hq : z^2*(∑ i ∈ s,q i) ≤ 1) :
    (∑ i ∈ s,p i) ≤ (∑ i ∈ s,max (p i-z*q i) 0)+1/z := by
  have h : z*(∑ i ∈ s,q i) ≤ 1/z := by
    rw [le_div_iff₀ hz]
    nlinarith only [hq]
  refine le_trans ?_ (add_le_add le_rfl h)
  rw [mul_sum,← sum_add_distrib]
  exact sum_le_sum fun _ _ => sub_le_iff_le_add.mp (le_max_left _ _)

theorem eraseAny (p q r s t u v w : ℝ) :
    info p q r s - info t u v w = info p v r t - info s u q w := by
  unfold info
  ring

theorem eraseLoss (x y a b v : ℝ) (h : x-y=a-b) (ha : a ≤ v) (hb : -v ≤ b) :
    x-y ≤ 2*v := by linarith

theorem finiteVectorDomination (s : Finset α) (x y : α → ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hy : ∀ i ∈ s,x i ≤ y i) :
    (∑ i ∈ s,(x i)^2) ≤ ∑ i ∈ s,x i*y i := by
  refine sum_le_sum fun i hi => ?_
  rw [pow_two]
  exact mul_le_mul_of_nonneg_left (hy i hi) (hx i hi)

theorem finiteCompression (s : Finset α) (t : Finset β) (w : α → ℝ)
    (d u : α → β → ℝ) (hw : ∀ i ∈ s,0 ≤ w i)
    (hd : ∀ i ∈ s, ∀ j ∈ t,0 ≤ d i j) (hu : ∀ i ∈ s,∀ j ∈ t,d i j ≤ u i j) :
    (∑ j ∈ t,(∑ i ∈ s,w i*d i j)^2) ≤
      ∑ j ∈ t,(∑ i ∈ s,w i*d i j)*(∑ i ∈ s,w i*u i j) := by
  refine finiteVectorDomination t (fun j => ∑ i ∈ s,w i*d i j)
    (fun j => ∑ i ∈ s,w i*u i j) ?_ ?_
  · exact fun j hj => sum_nonneg fun i hi => mul_nonneg (hw i hi) (hd i hi j hj)
  · exact fun j hj => sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_left (hu i hi j hj) (hw i hi)

theorem topColumnBound (x a b : ℝ) (ha : 0 ≤ a)
    (h : x^2 ≤ a+x*b) (hb : 0 ≤ b) :
    x ≤ b + Real.sqrt a := by
  by_contra! g
  nlinarith only [Real.sq_sqrt ha, h, mul_pos (sub_pos.mpr g)
       (show 0 < x+Real.sqrt a by linarith [Real.sqrt_nonneg a]),
       mul_nonneg hb (Real.sqrt_nonneg a)]

theorem retainedPair (x y p q r : ℝ) (h : x^2 ≤ y) (g : y ≤ p+q)
    (hp : p ≤ x*r) : x^2 ≤ x*r+q := by linarith

theorem visibleColumn (s : Finset α) (d v w : α → ℝ) (c : ℝ)
    (hd : ∀ i ∈ s, 0 ≤ d i) (hw : ∀ i ∈ s, |w i| ≤ c*v i) :
    |∑ i ∈ s,d i*w i| ≤ c*∑ i ∈ s,d i*v i := by
  calc
    _ ≤ ∑ i ∈ s, |d i*w i| := abs_sum_le_sum_abs _ _
    _ ≤ _ := by
      rw [mul_sum]
      refine sum_le_sum fun i hi => ?_
      rw [abs_mul,abs_of_nonneg (hd i hi),mul_left_comm]
      exact mul_le_mul_of_nonneg_left (hw i hi) (hd i hi)

theorem retainPowers (a b c d : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d) :
    a*c+b*d ≤ (a+b)*(c+d) := by
  nlinarith only [mul_nonneg ha hd,mul_nonneg hb hc]

theorem retainedPath (s : Finset α) (a b : α → ℝ)
    (ha : ∀ i,0 ≤ a i) (hb : ∀ i,0 ≤ b i) (hs : s.Nonempty) :
    (∏ i ∈ s,a i)+(∏ i ∈ s,b i) ≤ ∏ i ∈ s,(a i+b i) := by
  classical
  induction s using Finset.induction_on with
  | empty => exact False.elim (not_nonempty_empty hs)
  | @insert i s hi ih =>
    rw [prod_insert hi,prod_insert hi,prod_insert hi]
    by_cases h : s.Nonempty
    · have hh := retainPowers (a i) (b i) (∏ j ∈ s,a j) (∏ j ∈ s,b j)
        (ha i) (hb i) (prod_nonneg fun j _ => ha j) (prod_nonneg fun j _ => hb j)
      exact hh.trans (mul_le_mul_of_nonneg_left (ih h) (add_nonneg (ha i) (hb i)))
    · simp [not_nonempty_iff_eq_empty.mp h]

theorem retainedTrace (s : Finset α) (t : Finset β) (a b : β → α → ℝ)
    (ha : ∀ j i,0 ≤ a j i) (hb : ∀ j i,0 ≤ b j i) (hs : s.Nonempty) :
    (∑ j ∈ t,∏ i ∈ s,a j i)+(∑ j ∈ t,∏ i ∈ s,b j i) ≤
      ∑ j ∈ t,∏ i ∈ s,(a j i+b j i) := by
  rw [← sum_add_distrib]
  exact sum_le_sum fun j _ => retainedPath s _ _ (ha j) (hb j) hs

theorem invisibleBudget (x y a b e : ℝ) (h : x+y ≤ a+b) (ha : a-e ≤ x) :
    y ≤ b+e := by linarith

theorem endpointCutEntry (d s x y : ℝ) (hd : 0 ≤ d) (hs : d ≤ s)
    (hx : x=0 ∨ x=1) (hy : y=0 ∨ y=1) :
    (d-(1-x)*d*(1-y))^2 ≤ (x+y)*d*s := by
  have ht := mul_le_mul_of_nonneg_left hs hd
  have hp := mul_nonneg hd (hd.trans hs)
  rcases hx with rfl|rfl <;> rcases hy with rfl|rfl <;> nlinarith

theorem endpointCut (a : Finset α) (d s x y : α → ℝ)
    (hd : ∀ i ∈ a,0 ≤ d i) (hs : ∀ i ∈ a,d i ≤ s i)
    (hx : ∀ i ∈ a,x i=0 ∨ x i=1) (hy : ∀ i ∈ a,y i=0 ∨ y i=1) :
    (∑ i ∈ a,(d i-(1-x i)*d i*(1-y i))^2) ≤
      ∑ i ∈ a,(x i+y i)*d i*s i := by
  exact sum_le_sum fun i hi =>
    endpointCutEntry _ _ _ _ (hd i hi) (hs i hi) (hx i hi) (hy i hi)

theorem trialLoss (a : Finset α) (g s : α → ℝ) :
    (∑ i ∈ a,s i^2*(2*g i-g i^2)) +
    (∑ i ∈ a,(s i-s i*g i)^2) = ∑ i ∈ a,s i^2 := by
  rw [← sum_add_distrib]
  exact sum_congr rfl fun _ _ => by ring

theorem outerCancellation (whole mid left right a b : ℝ) :
    whole+(a+mid+b)-(left+b)-(a+right)=whole+mid-left-right := by ring

theorem runMoment (n q z : ℝ) (hn : 0<n) (hz : 0<z) :
    n/z*(z/n+(1-1/n)*q)=1+(n-1)*q/z := by
  field_simp

theorem hingeMin (a b u v f c : ℝ)
    (h : f < c) (g : c < a+u+f+v+b) :
    max (a+u+f+v+b-c) 0 + max (f-c) 0 -
       max (a+u+f-c) 0 - max (f+v+b-c) 0 =
       min (min (c-f) (a+u+f+v+b-c)) (min (a+u) (v+b)) := by
  rw [max_eq_left (by linarith : 0 ≤ a+u+f+v+b-c),
      max_eq_right (by linarith : f-c ≤ 0)]
  rcases le_total 0 (a+u+f-c) with hl|hl <;>
      rcases le_total 0 (f+v+b-c) with hr|hr
  · rw [max_eq_left hl,max_eq_left hr,min_eq_left (by linarith : c-f ≤ a+u+f+v+b-c),
        min_eq_left (le_min (by linarith) (by linarith))]
    ring
  · rw [max_eq_left hl,max_eq_right hr,min_eq_right (by linarith : v+b ≤ a+u),
        min_eq_right (le_min (by linarith) (by linarith))]
    ring
  · rw [max_eq_right hl,max_eq_left hr,min_eq_left (by linarith : a+u ≤ v+b),
        min_eq_right (le_min (by linarith) (by linarith))]
    ring
  · rw [max_eq_right hl,max_eq_right hr,
        min_eq_right (by linarith : a+u+f+v+b-c ≤ c-f),
        min_eq_left (le_min (by linarith) (by linarith))]
    ring

theorem straightHigh (a b u v f c : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hu : 0 < u) (hv : 0 < v)
    (h : f < c) (g : c < a+u+f+v+b) :
    0 < max (a+u+f+v+b-c) 0 + max (f-c) 0 -
       max (a+u+f-c) 0 - max (f+v+b-c) 0 := by
  rw [hingeMin a b u v f c h g]
  exact lt_min (lt_min (by linarith) (by linarith)) (lt_min (by linarith) (by linarith))

theorem straightShort (a b u v f c : ℝ) (h : c ≤ f)
    (ha : 0 ≤ a+u) (hb : 0 ≤ b+v) :
    max (a+u+f+v+b-c) 0 + max (f-c) 0 -
       max (a+u+f-c) 0 - max (f+v+b-c) 0 = 0 := by
  repeat rw [max_eq_left (by linarith)]
  ring

theorem straightLong (a b u v f c : ℝ) (h : a+u+f+v+b ≤ c)
    (ha : 0 ≤ a+u) (hb : 0 ≤ b+v) :
    max (a+u+f+v+b-c) 0 + max (f-c) 0 -
       max (a+u+f-c) 0 - max (f+v+b-c) 0 = 0 := by
  repeat rw [max_eq_right (by linarith)]
  ring

#print axioms commonCorners
#print axioms commonSplit
#print axioms rowCharge
#print axioms cutFailure
#print axioms firstWinner
#print axioms secondWinner
#print axioms highOrdered
#print axioms directionCount
#print axioms pricedWinners
#print axioms bitCharge
#print axioms periodCovolume
#print axioms electricPoisson
#print axioms harmonicCost
#print axioms latticePeriod
#print axioms fourCorners
#print axioms normalPhase
#print axioms exteriorDifference
#print axioms sumSquareLower
#print axioms windingLower
#print axioms gramRankOne
#print axioms constantKernel
#print axioms kernelSum
#print axioms kernelScale
#print axioms kernelDiagonal
#print axioms kernelMixture
#print axioms kernelGram
#print axioms kernelTimesGram
#print axioms cornerSector
#print axioms twoByTwo
#print axioms liftPartition
#print axioms matchingSquare
#print axioms equalEigen
#print axioms unequalEigen
#print axioms momentSplit
#print axioms positiveSlack
#print axioms correctedMoment
#print axioms largeFourth
#print axioms smoothSecond
#print axioms addressCollapse
#print axioms costPerSite
#print axioms mismatchRow
#print axioms volumeShift
#print axioms axisRatioLower
#print axioms axisRatioUpper
#print axioms traceSqueeze
#print axioms meanCorrection
#print axioms centeredMoment
#print axioms wordVariance
#print axioms overlapSurcharge
#print axioms collisionAverage
#print axioms independentSquare
#print axioms properCut
#print axioms bitBlind
#print axioms capProduct
#print axioms capPoint
#print axioms weightedJoint
#print axioms squareRatio
#print axioms conditionalEnvelope
#print axioms envelopeAverage
#print axioms excessEstimate
#print axioms truePair
#print axioms singleStepProduct
#print axioms candidateEvent
#print axioms twoIncidentMean
#print axioms fullFrame
#print axioms expandReports
#print axioms suffixFalse
#print axioms prefixVariation
#print axioms oneWallError
#print axioms anchoredMargins
#print axioms reflectedTwist
#print axioms integrateTwist
#print axioms conditionalLoop
#print axioms boundedLoop
#print axioms projectedLikelihood
#print axioms eraseAny
#print axioms eraseLoss
#print axioms finiteVectorDomination
#print axioms finiteCompression
#print axioms topColumnBound
#print axioms retainedPair
#print axioms visibleColumn
#print axioms retainPowers
#print axioms retainedPath
#print axioms retainedTrace
#print axioms invisibleBudget
#print axioms endpointCutEntry
#print axioms endpointCut
#print axioms trialLoss
#print axioms outerCancellation
#print axioms runMoment
#print axioms hingeMin
#print axioms straightHigh
#print axioms straightShort
#print axioms straightLong

end IsoBox214
