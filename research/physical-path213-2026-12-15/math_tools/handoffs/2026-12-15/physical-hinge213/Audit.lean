import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset

/-! ER. Scalar identities and finite weighted inequalities only. -/
noncomputable section
namespace Hinge213
open Finset
variable {α γ : Type*}

theorem sumDefect (s : Finset α) (p z : α → ℝ)
    (hn : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*(1-z i)) = 1 - ∑ i ∈ s, p i*z i := by
  simp_rw [mul_sub, mul_one, sum_sub_distrib, hn]

theorem defectLower (s : Finset α) (p z b r : α → ℝ) (u e : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (he : 0 ≤ e)
    (h : ∀ i ∈ s, u*b i - e*r i ≤ 1-z i)
    (hr : ∑ i ∈ s, p i*r i ≤ 1)
    (hn : ∑ i ∈ s, p i = 1) :
    u*(∑ i ∈ s, p i*b i)-e ≤ 1-∑ i ∈ s, p i*z i := by
  rw [← sumDefect s p z hn]
  calc
    _ ≤ u*(∑ i ∈ s, p i*b i)-e*(∑ i ∈ s, p i*r i) := by
      nlinarith [mul_le_mul_of_nonneg_left hr he]
    _ = ∑ i ∈ s, p i*(u*b i-e*r i) := by
      rw [mul_sum, mul_sum, ← sum_sub_distrib]
      refine sum_congr rfl fun i _ => ?_
      ring
    _ ≤ _ := sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi)

theorem defectUpper (s : Finset α) (p z b : α → ℝ) (u : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, 1-z i ≤ b i+u)
    (hn : ∑ i ∈ s, p i = 1) :
    1-(∑ i ∈ s, p i*z i) ≤ (∑ i ∈ s, p i*b i)+u := by
  rw [← sumDefect s p z hn]
  calc
    _ ≤ ∑ i ∈ s, p i*(b i+u) :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi)
    _ = _ := by simp only [mul_add, sum_add_distrib, ← sum_mul, hn, one_mul]

theorem tailBound (w p d r e : ℝ) (hw : 0 < w)
    (h : w*p-e ≤ d) (hr : d ≤ r) : p ≤ (r+e)/w := by
  apply (le_div_iff₀ hw).mpr
  nlinarith

theorem markedDefect (p d r c : ℝ) (h : p-d ≤ r) (h' : 3/4*r ≤ c) :
    3/4*(p-d) ≤ c := by linarith

theorem commonRefresh (x y z : ℝ) (h : y ≤ 3/4*z+1/4*x)
    (hs : z ≤ y) : 3/4*(x-z) ≤ x-y ∧ x-y ≤ x-z := by
  constructor <;> linarith

theorem weightedRefresh (s : Finset α) (a b : α → ℝ) (d : ℝ)
    (h : ∀ i ∈ s, 3/4*b i ≤ a i ∧ a i ≤ b i) (hd : ∑ i ∈ s, b i = d) :
    3/4*d ≤ ∑ i ∈ s, a i ∧ ∑ i ∈ s, a i ≤ d := by
  rw [← hd, mul_sum]
  exact ⟨sum_le_sum fun i hi => (h i hi).1, sum_le_sum fun i hi => (h i hi).2⟩

theorem heatPower (e a b : ℝ) :
    (1-e)*a^2+e*b^2-((1-e)*a+e*b)^2 = e*(1-e)*(a-b)^2 := by
  ring

theorem heatDrift (e a b c d : ℝ) :
    4*a*c*d-4*a*c*((1-e)*d+e*(d-b)) = 4*e*a*b*c := by ring

theorem mixedSquare (e a b c : ℝ) :
    -(1-e)*e*((1-e)*e*a^2*b^2 + 4*e*a*b*c - 2*c^2)
       + e^2*(2*c+(1-e)*a*b)^2 = 2*e*(1+e)*c^2 := by ring

theorem positiveRemainder (e a b c : ℝ) :
    -(1-e)*e*((1-e)*e*a^2*b^2 + 4*e*a*b*c - 2*c^2)
    ≤ 2*e*(1+e)*c^2 := by
  nlinarith only [mixedSquare e a b c, mul_nonneg (sq_nonneg e)
    (sq_nonneg (2*c+(1-e)*a*b))]

theorem normOuter (s : Finset α) (t : Finset γ) (a : α → ℝ) (b : γ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, (a i*b j)^2) =
      (∑ i ∈ s, (a i)^2)*(∑ j ∈ t, (b j)^2) := by
  simp_rw [mul_pow, ← mul_sum, ← sum_mul]

theorem totalMixed (s : Finset α) (a b c w : α → ℝ) (e : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, w i * (-(1-e)*e*((1-e)*e*(a i)^2*(b i)^2
      +4*e*a i*b i*c i-2*(c i)^2))) ≤ 2*e*(1+e)*∑ i ∈ s, w i*(c i)^2 := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  calc
    _ ≤ w i*(2*e*(1+e)*(c i)^2) := mul_le_mul_of_nonneg_left
      (positiveRemainder e (a i) (b i) (c i)) (hw i hi)
    _ = _ := by ring

theorem sumRectangle (p : ℕ → ℕ → ℝ) (n m : ℕ)
    (h : ∀ k : ℕ, p 0 k = 0) (k : ∀ j : ℕ, p j 0 = 0) :
    (∑ i ∈ range n, ∑ j ∈ range m,
      ((p (i+1) (j+1)-p i (j+1))-(p (i+1) j-p i j))) = p n m := by
  have hh (i : ℕ) :
      (∑ j ∈ range m, ((p (i+1) (j+1)-p i (j+1))-(p (i+1) j-p i j)))
      = p (i+1) m - p i m := by
    have := sum_range_sub (fun j => p (i+1) j - p i j) m
    simpa only [k, sub_zero] using this
  simp_rw [hh]
  simpa only [h, sub_zero] using sum_range_sub (fun i => p i m) n

theorem sphericalProduct (a b d e x y : ℝ) :
    ((1+(a+d)*x)*(1+(b+e)*y)+(1+(a-d)*x)*(1+(b-e)*y))/2 =
      (1+a*x)*(1+b*y)+d*e*x*y := by ring

theorem sphericalMixed (a b c x y : ℝ) :
    (a*b+c)*((1+a*x)*(1+b*y)+c*x*y)
      -(a+(a*b+c)*y)*(b+(a*b+c)*x) = c := by ring

theorem chainWings (x y z a b c : ℝ)
    (h : x = a+y) (h' : y = b+c+z) : x-z = a+b+c := by linarith

theorem transferLow (u w n d b t : ℝ) (h : u=w+n) (hw : w ≤ d)
    (hn : n ≤ b+t) : u ≤ d+b+t := by linarith

theorem oppositePair (all abc abd acd bcd ab ac ad bc bd cd a b c d : ℝ) :
    (all+bd-abd-bcd)-(all+ac-abc-acd)
    = (abc+b-ab-bc)+(acd+d-ad-cd)-(ac-a-c)
       -(abd+a-ab-ad)-(bcd+c-bc-cd)+(bd-b-d) := by ring

theorem twoCaps (u d z q e : ℝ)
    (h : u-3*e ≤ d+2*z) (k : 3/4*z ≤ q) :
    3/8*(u-3*e-d) ≤ q := by linarith

theorem capRatio (m a b l r c x y : ℝ)
    (hm : 0 < m) (ha : 0 < a) (hb : 0 < b) (hl : 0 < l)
    (hr : 0 < r) (hx : 0 < x) (hy : 0 < y) :
    (m*a*b*c/((a*l)*(b*r)))/(m/(x*y))=c*(x*y)/(l*r) := by
  field_simp

theorem conditionalCS (s : Finset α) (p f g : α → ℝ) (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*f i*g i)^2 ≤
    (∑ i ∈ s, p i*(f i)^2)*(∑ i ∈ s, p i*(g i)^2) := by
  apply sum_sq_le_sum_mul_sum_of_sq_le_mul
  · exact fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  · exact fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  · intro i _
    exact le_of_eq (by ring)

theorem capAccounting (z w m c t : ℝ) (h : z+w/2-m ≤ c+8*t)
    (hw : -t ≤ w) (hz : -t ≤ z) (ht : 0 ≤ t) :
    z ≤ m+c+17/2*t ∧ max z (w/2) ≤ m+c+9*t := by
  constructor
  · linarith
  · exact max_le (by linarith) (by linarith)

theorem localLeg (m a b j x y v : ℝ)
    (h : m=a+b) (k : j-b=x+y) (hx : -v ≤ x) (hy : -v ≤ y) :
    m ≤ a+j+2*v := by linarith

theorem reflectedPrice (q z t f r : ℝ)
    (hq : q ≤ t+2*z) (hz : z^2 ≤ f*r) (hp : t ≤ q) :
    (q-t)^2 ≤ 4*f*r := by nlinarith

theorem pairEigen (n : ℝ) (hn : 4 ≤ n) :
    0 ≤ (n-2)/(n-1) ∧ (n-2)/(n-1) < 1 := by
  have h : 0 < n-1 := by linarith
  constructor
  · exact div_nonneg (by linarith) h.le
  · exact (div_lt_iff₀ h).mpr (by linarith)

theorem pairSampling (n : ℝ) (hn : 4 ≤ n) :
    (2*n)^2*((n/2)*(n/2-1))/(n*(n-1))^2 =
      (n-2)/(n-1)*n/(n-1) := by
  have h : 0 < n := by linarith
  have h' : 0 < n-1 := by linarith
  field_simp

theorem sectors (a b c d p r : ℝ) (h : a*c=0) :
    (p*a*b+r*c*d)^2 = (p*a*b)^2+(r*c*d)^2 := by
  have hh : a*b*c*d=0 := by
    calc
      _ = a*c*(b*d) := by ring
      _ = 0 := by rw [h, zero_mul]
  calc
    _ = (p*a*b)^2+(r*c*d)^2+2*p*r*(a*b*c*d) := by ring
    _ = _ := by rw [hh, mul_zero, add_zero]

theorem rowPair (s : Finset α) (d o : α → ℝ) (a b c e p q : ℝ)
    (hd : ∑ i ∈ s, (d i)^2=1) (ho : ∑ i ∈ s, (o i)^2=1)
    (h : ∑ i ∈ s, d i*o i=0) :
    (∑ i ∈ s, (p*a*d i+q*b*o i)*(p*c*d i+q*e*o i)) = p^2*a*c+q^2*b*e := by
  calc
    _ = ∑ i ∈ s, (p^2*a*c*(d i)^2 + q^2*b*e*(o i)^2
        + p*q*(a*e+b*c)*(d i*o i)) := by
      refine sum_congr rfl fun i _ => ?_
      ring
    _ = _ := by simp only [sum_add_distrib, ← mul_sum, hd, ho, h, mul_zero, mul_one, add_zero]

theorem sectorMass (q : ℝ) (hq : 0 ≤ q) :
    1-q ≤ 1/(1+q) := by
  apply (le_div_iff₀ (by linarith)).mpr
  nlinarith [sq_nonneg q]

theorem plantedMoment (n b r : ℝ) (hn : 0 < n) (hb : 0 < b) :
    (b/n+(1-1/n)*r)*(n/b)-1 = (n-1)*r/b := by
  field_simp
  ring

theorem plantedVariance (s : Finset α) (p d : α → ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hd : ∑ i ∈ s, p i*d i=1) :
    (∑ i ∈ s, p i*(d i-1)^2)=(∑ i ∈ s, p i*(d i)^2)-1 := by
  calc
    _ = ∑ i ∈ s, (p i*(d i)^2-2*(p i*d i)+p i) := by
      refine sum_congr rfl fun i _ => ?_
      ring
    _ = _ := by rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, hp, hd]; ring

theorem rareAlternative (s : Finset α) (p h : α → ℝ) (b : α → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hh : ∀ i ∈ s, b i ≤ h i-1)
    (hn : ∑ i ∈ s, p i=1) :
    (∑ i ∈ s, p i*b i) ≤ (∑ i ∈ s, p i*h i)-1 := by
  calc
    _ ≤ ∑ i ∈ s, p i*(h i-1) :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hh i hi) (hp i hi)
    _ = _ := by simp_rw [mul_sub, mul_one, sum_sub_distrib, hn]

theorem closedNormalization (k h r : ℝ) (hk : 0 < k) (he : h=k+r) :
    h/k-1=r/k := by
  rw [he]
  field_simp
  ring

theorem lineDensity (u f v c x y z w : ℝ) :
    (u+f+v-c+x)+(f-c+y)-(u+f-c+z)-(f+v-c+w)=x+y-z-w := by ring

theorem slopeStrict (u f v c : ℝ) (hu : 0 < u) (hv : 0 < v)
    (h : f < c) (h' : c < f+u+v) :
    0 < max (c-f) 0-max (c-f-u) 0-max (c-f-v) 0+max (c-f-u-v) 0 := by
  rw [max_eq_left (by linarith : 0 ≤ c-f), max_eq_right (by linarith : c-f-u-v ≤ 0)]
  rcases le_total 0 (c-f-u) with a|a <;>
    rcases le_total 0 (c-f-v) with b|b
  · rw [max_eq_left a, max_eq_left b]; linarith
  · rw [max_eq_left a, max_eq_right b]; linarith
  · rw [max_eq_right a, max_eq_left b]; linarith
  · rw [max_eq_right a, max_eq_right b]; linarith

theorem slopeShort (u f v c : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) (h : c ≤ f) :
    max (c-f) 0-max (c-f-u) 0-max (c-f-v) 0+max (c-f-u-v) 0=0 := by
  rw [max_eq_right (by linarith : c-f ≤ 0),
      max_eq_right (by linarith : c-f-u ≤ 0),
      max_eq_right (by linarith : c-f-v ≤ 0),
      max_eq_right (by linarith : c-f-u-v ≤ 0)]
  ring

theorem slopeLong (u f v c : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) (h : f+u+v ≤ c) :
    max (c-f) 0-max (c-f-u) 0-max (c-f-v) 0+max (c-f-u-v) 0=0 := by
  rw [max_eq_left (by linarith : 0 ≤ c-f),
      max_eq_left (by linarith : 0 ≤ c-f-u),
      max_eq_left (by linarith : 0 ≤ c-f-v),
      max_eq_left (by linarith : 0 ≤ c-f-u-v)]
  ring

theorem singleWall (u f c x y : ℝ) :
    u+(f-c+x)-(u+f-c+y)=x-y := by ring

theorem frameIdentity (b w g u v l c x y z r : ℝ) (h : u+v+g=l) :
    (r-b)+(w+b+(u-c+x)+(v-c+y)-(l-c+z)-(w-g-c+r))=x+y-z := by
  linarith

theorem frameRatio (u v z r b : ℝ) (hz : 0 < z) (hr : 0 < r) (hb : 0 < b) :
    (r/b)*(b*u*v/(z*r)) = u*v/z := by field_simp

theorem signSecond : ((1+(1:ℝ)/2)^2+(1-1/2)^2)/2=5/4 := by norm_num

theorem gateLower (p q x : ℝ) (hp : 0 ≤ p) (hq : p ≤ 1-q)
    (hx : 0 ≤ x) : q ≤ 1+p*(x-1) := by nlinarith

theorem firstMomentCancel (p x y : ℝ) :
    (1+p*(x-1))*(1+p*(y-1)) =
      1+p*(x+y-2)+p^2*(x*y-x-y+1) := by ring

theorem gateDet (n : ℝ) (hn : 4 ≤ n) :
    (5/4-1)*(5/4*((2*n-3)/(n-1)))-(5/4)^2/(n-1) =
       5*(n-4)/(8*(n-1)) := by
  have h : 0 < n-1 := by linarith
  field_simp
  ring

theorem gatePSD (a b c x y : ℝ) (ha : 0 < a) (h : 0 ≤ a*c-b^2) :
    0 ≤ a*x^2+2*b*x*y+c*y^2 := by
  apply nonneg_of_mul_nonneg_right _ ha
  nlinarith [sq_nonneg (a*x+b*y), mul_nonneg h (sq_nonneg y)]

theorem timePSD (s : Finset α) (p x : α → ℝ) (hp : ∀ i ∈ s, 0 ≤ p i) :
    0 ≤ ∑ i ∈ s, p i*(x i)^2 := by
  exact sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)

theorem logTransfer (p q t e : ℝ) (h : p-q ≤ e) (k : q ≤ t*p) (ht : t < 1) :
    p ≤ e/(1-t) := by
  apply (le_div_iff₀ (by linarith)).mpr
  nlinarith

theorem overlapDifference (a b c d u v : ℝ)
    (h : |a-c| ≤ u) (k : |b-d| ≤ v) :
    |min a b-min c d| ≤ max u v := by
  rw [abs_le] at h k ⊢
  constructor
  · rw [le_sub_iff_add_le, le_min_iff]
    constructor
    · linarith [min_le_left c d, le_max_left u v]
    · linarith [min_le_right c d, le_max_right u v]
  · rw [sub_le_iff_le_add]
    rcases le_total c d with e|e
    · rw [min_eq_left e]; linarith [min_le_left a b, le_max_left u v]
    · rw [min_eq_right e]; linarith [min_le_right a b, le_max_right u v]

theorem overlapPrice (a b x y z : ℝ) (h : a ≤ x) (k : |x-y| ≤ z)
    (r : a ≤ b) : a-z ≤ min y b := by
  rw [abs_le] at k
  exact le_min (by linarith) (by linarith)

theorem groupCurvature (x y u v : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (u^2/x+v^2/y-(u+v)^2/(x+y))/2=(y*u-x*v)^2/(2*x*y*(x+y)) := by
  have h : 0 < x+y := by linarith
  field_simp
  ring

theorem binaryGain (u v : ℝ) :
    max u v = (u+v+|u-v|)/2 := by
  rcases le_total u v with h|h
  · rw [max_eq_right h, abs_of_nonpos (by linarith)]; ring
  · rw [max_eq_left h, abs_of_nonneg (by linarith)]; ring

theorem truncatedVariance (s : Finset α) (t : Finset γ) (p : α → ℝ)
    (x : γ → α → ℝ) (m : ℝ) [DecidableEq γ]
    (h : ∀ i ∈ t, ∀ j ∈ t,
      (∑ k ∈ s, p k*(x i k*x j k)) ≤ if i=j then m else 0) :
    (∑ k ∈ s, p k*(∑ i ∈ t, x i k)^2) ≤ (t.card:ℝ)*m := by
  calc
    _ = ∑ i ∈ t, ∑ j ∈ t, ∑ k ∈ s, p k*(x i k*x j k) := by
      simp only [sq, sum_mul, mul_sum]
      rw [sum_comm]
      refine sum_congr rfl fun i _ => ?_
      rw [sum_comm]
      exact sum_congr rfl fun j _ => sum_congr rfl fun k _ => by rw [mul_comm (x j k)]
    _ ≤ ∑ i ∈ t, ∑ j ∈ t, if i=j then m else 0 :=
      sum_le_sum fun i hi => sum_le_sum (h i hi)
    _ = _ := by simp

theorem truncationCharge (a b x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    |(a+x)-(b+y)|/2 ≤ |a-b|/2+(x+y)/2 := by
  have h : |(a+x)-(b+y)| ≤ |a-b|+(x+y) := by
    rw [abs_le]; constructor <;> linarith [le_abs_self (a-b), neg_le_abs (a-b)]
  linarith

theorem trueGroup (a b z t : ℝ) (hz : 0 < z) (ha : z^2 ≤ a)
    (hb : 0 ≤ b) (ht : b ≤ z) (h : t=a/(a+b)) :
    1-1/z ≤ t := by
  rw [h]
  have hp : 0 < a+b := by nlinarith
  apply (le_div_iff₀ hp).mpr
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left ht hz.le]

theorem binaryHidden (a b p : ℝ) :
    p*(a-(p*a+(1-p)*b))^2 + (1-p)*(b-(p*a+(1-p)*b))^2 =
      p*(1-p)*(a-b)^2 := by ring

theorem meanDifference (s : Finset α) (p x : α → ℝ) (m : ℝ)
    (hp : ∑ i ∈ s, p i=1) (hx : ∑ i ∈ s, p i*x i=m) :
    (∑ i ∈ s, p i*(x i-m)^2)=(∑ i ∈ s, p i*(x i)^2)-m^2 := by
  calc
    _ = ∑ i ∈ s, (p i*(x i)^2-2*m*(p i*x i)+m^2*p i) := by
      refine sum_congr rfl fun i _ => ?_
      ring
    _ = _ := by rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hp, hx]; ring

theorem signedCovariance (n k m a b c d x y : ℝ)
    (h : a-c=2*(2*k)*m*x) (g : b-d=2*(2*k)*m*y) (e : c=d) :
    n*(a-b)=4*k*n*m*(x-y) := by
  have h' : a-b=4*k*m*(x-y) := by linarith
  rw [h']; ring

theorem bitThreshold (p j a h d : ℝ) (ha : 3/4*j ≤ a)
    (h' : h*p ≤ 2*j+d) : 3/8*(h*p-d) ≤ a := by linarith

/-! ER30–46. Determinants, two-axis kernels, and the exchange cost. -/
theorem thermalFactor (x c : ℝ) (hx : 0 < x) :
    2*((x+1/x)/2-c) = x*(1-2*c/x+1/x^2) := by
  field_simp
  ring

theorem gaussianVisit (a b c : ℝ) :
    (1-c)-(1-c)*(1-a)-(1-c)*(1-b)+(1-c)*(1-a)*(1-b) =
      (1-c)*a*b := by ring

theorem gaussianConditioning (s : Finset α) (a b c w : α → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (hc : ∀ i ∈ s, 0 ≤ c i) (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, w i*((1-c i)*a i*b i)) ≤ ∑ i ∈ s, w i*(a i*b i) := by
  refine sum_le_sum fun i hi => mul_le_mul_of_nonneg_left ?_ (hw i hi)
  have h := mul_nonneg (ha i hi) (hb i hi)
  nlinarith [mul_nonneg (hc i hi) h]

theorem signedScale (x : ℝ) : ((1+x)^2+(1-x)^2)/2=1+x^2 := by ring

theorem fourthScale (x : ℝ) :
    ((1+x)^4+(1-x)^4)/(2*(1+x^2)^2)=1+4*x^2/(1+x^2)^2 := by
  have h : 0 < 1+x^2 := by positivity
  field_simp
  ring

theorem rowInverse (n r : ℝ) (hr : 0 < r) (hn : r < n) :
    1/(n*r)+(n-1)^2/(n*(n-r)) = 1+(r-1)^2/(r*(n-r)) := by
  have hd := sub_pos.mpr hn
  have h := hr.trans hn
  field_simp
  ring

theorem rowInverseBound (n r : ℝ) (hr : 1 ≤ r) (hn : 2*r ≤ n) :
    1+(r-1)^2/(r*(n-r)) ≤ 1+4*r/n := by
  have h1 : 0 < r := by linarith
  have h2 : 0 < n := by linarith
  have h3 : 0 < n-r := by linarith
  apply add_le_add_right
  apply (div_le_div_iff₀ (mul_pos h1 h3) h2).mpr
  have ha := mul_le_mul_of_nonneg_right (show (r-1)^2 ≤ r^2 by nlinarith) h2.le
  have hb := mul_le_mul_of_nonneg_right (show n ≤ 4*(n-r) by linarith) (sq_nonneg r)
  nlinarith

theorem rowCauchy (x y a b r q : ℝ) (hr : 0 < r) (hq : 0 < q) :
    (a^2/r+b^2/q)*(r*x^2+q*y^2)-(a*x+b*y)^2 =
      (a*q*y-b*r*x)^2/(r*q) := by
  field_simp
  ring

theorem rowPositive (x y a b r q s : ℝ) (hr : 0 < r) (hq : 0 < q)
    (hs : a^2/r+b^2/q ≤ s) :
    0 ≤ s*(r*x^2+q*y^2)-(a*x+b*y)^2 := by
  have h := div_nonneg (sq_nonneg (a*q*y-b*r*x)) (mul_pos hr hq).le
  rw [← rowCauchy x y a b r q hr hq] at h
  nlinarith [mul_le_mul_of_nonneg_right hs (show 0 ≤ r*x^2+q*y^2 by positivity)]

theorem pairedMass (s n r p : ℝ) (hn : 0 < n) (hp : 0 < p) :
    (s*n*r)/(p*n) = s*r/p := by
  field_simp

theorem pairDifference (r x y s t : ℝ) (hs : 0 ≤ s)
    (ht : 0 ≤ t) (hxy : x ≤ y) :
    (1+x)*((1+s)*(1+t))-r ≤ (1+y)*((1+s)*(1+t))-r := by
  nlinarith [mul_le_mul_of_nonneg_right hxy (show 0 ≤ (1+s)*(1+t) by positivity)]

theorem candidateBound (p h x n r : ℝ) (hp : 0 ≤ p) (hh : 0 < h)
    (hn : 0 < n) (hr : 0 < r) (h' : n/(2*r) ≤ h) (hx : x ≤ p/h) :
    x ≤ 2*p*r/n := by
  have hn' := (div_le_iff₀ (by positivity : 0 < 2*r)).mp h'
  apply hx.trans
  apply (div_le_div_iff₀ hh hn).mpr
  nlinarith [mul_le_mul_of_nonneg_left hn' hp]

theorem eventThreshold (p u v e : ℝ)
    (h₁ : p ≤ u+e) (h₂ : u ≤ v) : p ≤ v+e := by linarith

theorem armExchange (a a' c c' t : ℝ) :
    t*a*c+t*a'*c'-t*a*c'-t*a'*c = t*(a-a')*(c-c') := by ring

theorem chainGreen (z : ℝ) (hz : 0 < z) (h : 1 < z) :
    (z+1/z-2/z)/(z-1/z)=1 := by
  have h' : 0 < z-1/z := by
    apply sub_pos.mpr
    exact (div_lt_iff₀ hz).mpr (by nlinarith)
  rw [div_eq_iff h'.ne']
  ring

theorem periodicGreen (q s : ℝ) (hq : q < 1) (hs : 0 < s) :
    2*(1+2*q/(1-q))/(2*s) = (1+q)/((1-q)*s) := by
  have h := sub_pos.mpr hq
  field_simp
  ring

/-! ER47–57. Rotation, pressure sign, truncation and a common subtraction. -/
theorem rotatedNorm (a b c d : ℝ) (h : c^2+d^2=1) :
    (c*a-d*b)^2+(d*a+c*b)^2 = a^2+b^2 := by
  calc
    _ = (c^2+d^2)*(a^2+b^2) := by ring
    _ = _ := by rw [h, one_mul]

theorem cubicRotation (x y r : ℝ) (h : r^2=3) :
    ((-1/2 : ℝ)*(-x/2-r*y/2)-r/2*(r*x/2-y/2)) = -x/2+r*y/2 := by
  nlinarith [congrArg (fun a : ℝ => a*x) h]

theorem thetaLower (a h r z : ℝ) (ha : 0 ≤ a) (hr : 0 ≤ r)
    (hh : 1+4*r ≤ h^2) (hz : 1-z ≤ a) :
    4*r-z-4*r*z ≤ h^2*a-1 := by
  nlinarith [mul_le_mul_of_nonneg_right hh ha,
             mul_le_mul_of_nonneg_left hz (show 0 ≤ 1+4*r by positivity)]

theorem pressureSign (x y : ℝ) (hx : x ≤ 4/3) (hy : y ≤ 1/4+1/16+1/24) :
    20 ≤ 16*(4-x-4*y) := by linarith

theorem gaussianTail (e b d x : ℝ) (hd : 0 < d) (hb : 0 < b)
    (h : d^2*x ≤ 2) (he : b^2*e ≤ x) : e ≤ 2/(d^2*b^2) := by
  apply (le_div_iff₀ (by positivity : 0 < d^2*b^2)).mpr
  nlinarith [mul_le_mul_of_nonneg_left he (sq_nonneg d)]

theorem rowDeletion (s r u : ℝ) (h : 1 ≤ r) (hu : 0 ≤ u) (hs : 0 ≤ s) :
    s*u ≤ s*r*u := by
  have hh := mul_nonneg hs hu
  nlinarith [mul_le_mul_of_nonneg_right h hh]

theorem smoothingPair (x y a t : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (ha : x ≤ a) (hb : y ≤ a) (ht : 0 ≤ t) (ht' : t ≤ 1) :
    ((1-t)*x+t)*((1-t)*y+t) ≤ x*y+(2*a+1)*t := by
  have h : 0 ≤ (1-t)*x+t := by nlinarith [mul_nonneg (sub_nonneg.mpr ht') hx]
  have hu : (1-t)*x+t ≤ x+t := by nlinarith
  have hv : (1-t)*y+t ≤ y+t := by nlinarith
  have hy' : 0 ≤ y+t := by linarith
  have hi := mul_le_mul hv hu h hy'
  nlinarith [mul_le_mul_of_nonneg_left ha ht, mul_le_mul_of_nonneg_left hb ht,
             mul_le_mul_of_nonneg_left ht' ht]

theorem commonSubtraction (a b c d h e : ℝ)
    (hx : |a-b-h| ≤ 2*e) (hy : |c-d-h| ≤ 2*e) :
    |(a-c)-(b-d)| ≤ 4*e := by
  rw [abs_le] at hx hy ⊢
  constructor <;> linarith

theorem volumeSubtraction (x l e : ℝ) (h : |x| ≤ 4*e) :
    |l^4*x/8| ≤ l^4*e/2 := by
  rw [abs_div, abs_mul, abs_of_nonneg (show 0 ≤ l^4 by positivity),
      abs_of_nonneg (show 0 ≤ (8:ℝ) by positivity)]
  nlinarith [mul_le_mul_of_nonneg_left h (show 0 ≤ l^4 by positivity)]

/-! ER58–67. Local projections, a sparse pin and common density mass. -/
theorem pairProjection (r : ℝ) :
    (r/(1+r^2))*(1+r^2) = r := by
  have h : 0 < 1+r^2 := by positivity
  field_simp

theorem pairContraction (r : ℝ) (h : r < 1) :
    2*(r/(1+r^2)) < 1 := by
  rw [← mul_div_assoc, div_lt_iff₀ (by positivity : 0 < 1+r^2)]
  nlinarith [sq_pos_of_pos (sub_pos.mpr h)]

theorem pairingExpectation (c : ℝ) :
    (3:ℝ)/4 + (1:ℝ)/4 * (2*c) = 1-(1-2*c)/4 := by ring

theorem pinContraction (q r : ℝ) (hq : 0 < q) (hr : r < 1) :
    (1-q)+q*r < 1 := by nlinarith [mul_pos hq (sub_pos.mpr hr)]

theorem pinOccupancy (q : ℝ) : 2*q*(1-q)+q^2=1-(1-q)^2 := by ring

theorem sparseCharge (r a x y z : ℝ) (hr : 0 ≤ r) (h : r^2=1/2)
    (hx : x ≤ r) (hy : y ≤ a) (hz : z ≤ r*x+y) :
    z ≤ 1/2+a := by nlinarith [mul_le_mul_of_nonneg_left hx hr]

theorem wordLoss (m rank k : ℝ) (h : rank ≤ k) : m-k ≤ m-rank := by linarith

theorem gateMix (v x y : ℝ) :
    (1-v)^2*x+v^2*y+2*v*(1-v)=1+(1-v)^2*(x-1)+v^2*(y-1) := by ring

theorem gateMixPositive (v x y z : ℝ) (hv : 0 ≤ v) (hv' : v ≤ 1)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) :
    0 ≤ (1-v)^2*x+v^2*y+2*v*(1-v)*z := by
  have h := sub_nonneg.mpr hv'
  positivity

theorem wallInjection (w i j : ℤ) (h : w ≤ i+2*j) : w-2*j ≤ i := by linarith

theorem leadingMoment (s : Finset α) (x : α → ℝ) (m : ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hm : ∀ i ∈ s, x i ≤ m) :
    (∑ i ∈ s, (x i)^2) ≤ m*(∑ i ∈ s, x i) := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  rw [sq]
  exact mul_le_mul_of_nonneg_right (hm i hi) (hx i hi)

theorem densityCommon (x y z : ℝ) (hx : z ≤ x) (hy : z ≤ y) :
    |x-y| ≤ (x-z)+(y-z) := by
  rw [abs_le]
  constructor <;> linarith

theorem shortReflection (s : Finset α) (x p : α → ℝ) (m : ℝ)
    (hp : ∑ i ∈ s, p i=1) (hx : ∑ i ∈ s, p i*x i=m)
    (hn : ∀ i ∈ s, 0 ≤ p i) :
    m^2 ≤ ∑ i ∈ s, p i*x i^2 := by
  apply sub_nonneg.mp
  rw [← meanDifference s p x m hp hx]
  exact sum_nonneg fun i hi => mul_nonneg (hn i hi) (sq_nonneg _)

theorem shortenLoss (e l g u : ℝ) (h : l ≤ g+2*u) :
    e-g ≤ e-l+2*u := by linarith

theorem twoShortWalls (p x y a b c e v : ℝ)
    (h : y^2 ≤ p) (ht : p ≤ 2*e+a+b+c+3*v)
    (he : e ≤ y-x+2*v) : y^2 ≤ 2*(y-x)+7*v+a+b+c := by linarith

theorem wallAverage (s : Finset α) (x y : α → ℝ) (p e : ℝ)
    (h : ∀ i ∈ s, p ≤ 2*x i+e+y i) (ht : ∑ i ∈ s, x i ≤ 1) :
    (s.card:ℝ)*p ≤ 2+(s.card:ℝ)*e+∑ i ∈ s, y i := by
  have he := sum_le_sum h
  simp only [sum_add_distrib, ← mul_sum, sum_const, nsmul_eq_mul] at he
  linarith

#print axioms sumDefect
#print axioms defectLower
#print axioms defectUpper
#print axioms tailBound
#print axioms markedDefect
#print axioms commonRefresh
#print axioms weightedRefresh
#print axioms heatPower
#print axioms heatDrift
#print axioms mixedSquare
#print axioms positiveRemainder
#print axioms normOuter
#print axioms totalMixed
#print axioms sumRectangle
#print axioms sphericalProduct
#print axioms sphericalMixed
#print axioms chainWings
#print axioms transferLow
#print axioms oppositePair
#print axioms twoCaps
#print axioms capRatio
#print axioms conditionalCS
#print axioms capAccounting
#print axioms localLeg
#print axioms reflectedPrice
#print axioms pairEigen
#print axioms pairSampling
#print axioms sectors
#print axioms rowPair
#print axioms sectorMass
#print axioms plantedMoment
#print axioms plantedVariance
#print axioms rareAlternative
#print axioms closedNormalization
#print axioms lineDensity
#print axioms slopeStrict
#print axioms slopeShort
#print axioms slopeLong
#print axioms singleWall
#print axioms frameIdentity
#print axioms frameRatio
#print axioms signSecond
#print axioms gateLower
#print axioms firstMomentCancel
#print axioms gateDet
#print axioms gatePSD
#print axioms timePSD
#print axioms logTransfer
#print axioms overlapDifference
#print axioms overlapPrice
#print axioms groupCurvature
#print axioms binaryGain
#print axioms truncatedVariance
#print axioms truncationCharge
#print axioms trueGroup
#print axioms binaryHidden
#print axioms meanDifference
#print axioms signedCovariance
#print axioms bitThreshold
#print axioms thermalFactor
#print axioms gaussianVisit
#print axioms gaussianConditioning
#print axioms signedScale
#print axioms fourthScale
#print axioms rowInverse
#print axioms rowInverseBound
#print axioms rowCauchy
#print axioms rowPositive
#print axioms pairedMass
#print axioms pairDifference
#print axioms candidateBound
#print axioms eventThreshold
#print axioms armExchange
#print axioms chainGreen
#print axioms periodicGreen
#print axioms rotatedNorm
#print axioms cubicRotation
#print axioms thetaLower
#print axioms pressureSign
#print axioms gaussianTail
#print axioms rowDeletion
#print axioms smoothingPair
#print axioms commonSubtraction
#print axioms volumeSubtraction
#print axioms pairProjection
#print axioms pairContraction
#print axioms pairingExpectation
#print axioms pinContraction
#print axioms pinOccupancy
#print axioms sparseCharge
#print axioms wordLoss
#print axioms gateMix
#print axioms gateMixPositive
#print axioms wallInjection
#print axioms leadingMoment
#print axioms densityCommon
#print axioms shortReflection
#print axioms shortenLoss
#print axioms twoShortWalls
#print axioms wallAverage

end Hinge213
