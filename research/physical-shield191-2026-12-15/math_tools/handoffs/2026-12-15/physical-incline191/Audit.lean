import Mathlib.Data.Real.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Scalar and finite parts of FXI. Positive kernels and the limiting argument are in README. -/
noncomputable section
namespace Incline191
open Finset

theorem bothGaps : (1:ℝ)/8 + 1/4 + 1/8 + 1/2 = 1 ∧
    (1:ℝ)/8 + 3/8 + 1/8 + 3/8 = 1 := by norm_num

theorem twoFrames (u v : ℝ) (hu : u < 1/16) (hv : v < 1/16) :
    2*u < 1/8 ∧ 1-v > 1/2 := by constructor <;> linarith

theorem timeClock (w j e : ℝ) :
    ((j+1)*w + j*e) + w + 2 + (1+j*e) = 2*w+3+j*(w+2*e) := by ring

theorem staticCancel (m x y z : ℝ) :
    (m+x)-2*(m+y)+(m+z)=x-2*y+z := by ring

theorem swapGaps (M a b n d : ℝ) :
    M*(a+d)*n*b-M*a*n*(b+d)=M*d*n*b-M*a*n*d := by ring

theorem rateSlope (a b r : ℝ) (hr : 0 ≤ r) (hb : b ≤ a) :
    r*b ≤ r*a ∧ b ≤ a := ⟨mul_le_mul_of_nonneg_left hb hr, hb⟩

theorem maskCost (w h p : ℝ) (hh : h ≤ w) :
    |w-p| ≤ w-h+|h-p| := by
  have a := abs_add_le (w-h) (h-p)
  rw [sub_add_sub_cancel, abs_of_nonneg (sub_nonneg.mpr hh)] at a
  exact a

theorem gapPenalty (h : ℝ) (hh : 1 ≤ h) :
    (1+h)^2 ≤ 2*h*(1+h) := by nlinarith

theorem varSquare (a b c d : ℝ) :
    (a-b)*(c-d)=a*c-a*d-b*c+b*d := by ring

theorem thresholdIntervals (p q : ℝ) :
    min p q + max p q = p+q := by
  rcases le_total p q with h | h
  · rw [min_eq_left h, max_eq_right h]
  · rw [min_eq_right h, max_eq_left h, add_comm]

theorem squareSum {ι : Type*} (s : Finset ι) (a b : ι → ℝ) :
    (∑ i ∈ s, a i*b i)^2 ≤ (∑ i ∈ s, a i^2)*(∑ i ∈ s, b i^2) :=
  sum_mul_sq_le_sq_mul_sq s a b

theorem thresholdMass {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hq : ∑ i ∈ s, q i = 1) (L : ℝ) :
    ∑ i ∈ s, 2*L*(p i+q i) = 4*L := by
  rw [← mul_sum, sum_add_distrib, hp, hq]
  ring

theorem positiveTail (k a b : ℝ) (hb : 0 ≤ b) (h : k ≤ a) :
    max (k-(a+b)) 0=0 := by rw [max_eq_right (by linarith : k-(a+b) ≤ 0)]

theorem doubling (p q : ℝ) (h : 2*q < p) : p ≤ 2*(p-q) := by linarith

theorem replaceLaw (k L p q : ℝ) (hl : 0 ≤ L) (hr : p ≤ 2*q)
    (hk : 2*L*q < k) : L*p < k := by nlinarith

theorem prefixBudget {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (e L : ℝ)
    (he : 0 ≤ e)
    (h : ∀ i ∈ s, p i ≤ e*L*q i) (hq : L*(∑ i ∈ s, q i) ≤ 1) :
    (∑ i ∈ s, p i) ≤ e := by
  calc
    _ ≤ ∑ i ∈ s, e*L*q i := sum_le_sum h
    _ = e*(L*(∑ i ∈ s, q i)) := by rw [← mul_sum, mul_assoc]
    _ ≤ e := by simpa using mul_le_mul_of_nonneg_left hq he

theorem twoScans (d e c g f h : ℝ)
    (hg : d-e-c ≤ g) (hf : f ≤ e) (hh : h ≤ e) :
    d-3*e-c ≤ g-f-h := by linarith

theorem blindReplace (k w e b p q : ℝ) (h0 : 0 ≤ e*b*w)
    (hk : e*b*w*p ≤ k) (hr : q ≤ 2*p) :
    (e*b/2)*w*q ≤ k := by
  linarith [mul_le_mul_of_nonneg_left hr h0]

theorem ratioCancellation (r a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    r*a/(r*b) = a/b ∨ r=0 := by
  by_cases hr : r=0
  · exact Or.inr hr
  · left
    field_simp

theorem newWall {ι : Type*} (s : Finset ι) (p v : ι → ℝ) (r : ℝ)
    (hr : 0 < r) (hm : (∑ i ∈ s, p i * v i)=r) :
    ∑ i ∈ s, p i * (v i/r) = 1 := by
  simp_rw [← mul_div_assoc]
  rw [← sum_div, hm, div_self hr.ne']

theorem productChange (d p f : ℝ) (hd : 0 < d) :
    d*p*(f/d)=p*f := by field_simp

theorem likelihoodStep (p q r t : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hr : 0 < r) (ht : 0 < t) :
    (p*q)/(r*t)=(p/r)*(q/t) := by field_simp

theorem martingaleStep {ι : Type*} (s : Finset ι) (p q f : ι → ℝ) (m : ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hn : (∑ i ∈ s, q i*f i)=1) :
    ∑ i ∈ s, p i*(m*q i*f i/p i) = m := by
  calc
    _ = ∑ i ∈ s, m*(q i*f i) := by
      apply sum_congr rfl
      intro i hi
      have h := hp i hi
      field_simp
    _ = m := by rw [← mul_sum, hn, mul_one]

theorem firstAlarm {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (e : ℝ)
    (he : 0 ≤ e) (h : ∀ i ∈ s, p i ≤ e*q i) (hbudget : (∑ i ∈ s, q i) ≤ 1) :
    (∑ i ∈ s, p i) ≤ e := by
  calc
    _ ≤ ∑ i ∈ s, e*q i := sum_le_sum h
    _ = e*(∑ i ∈ s, q i) := (mul_sum ..).symm
    _ ≤ e := by simpa using mul_le_mul_of_nonneg_left hbudget he

theorem propagateProduct (n : ℕ) (u : ℕ → ℝ) (a : ℝ)
    (ha : 0 ≤ a) (hu : ∀ i < n, a ≤ u i) :
    a^n ≤ ∏ i ∈ range n, u i := by
  calc
    _ = ∏ _i ∈ range n, a := by simp
    _ ≤ _ := prod_le_prod (fun _ _ => ha) (fun i hi => hu i (mem_range.mp hi))

theorem densityLower (z d e b : ℝ) (hd : 0 < d) (hl : b ≤ z)
    (he : 0 ≤ e) (hz : e*(z/d) ≤ 1) : e*b ≤ d := by
  rw [← mul_div_assoc, div_le_iff₀ hd] at hz
  linarith [mul_le_mul_of_nonneg_left hl he]

theorem timeCap (c k z : ℝ) (hk : 0 ≤ k) (h : k^3 ≤ z)
    (hc : 0 ≤ c) : c*k^3 ≤ c*z ∧ 0 ≤ k^3 :=
  ⟨mul_le_mul_of_nonneg_left h hc, by positivity⟩

theorem conditionalNormalize {ι : Type*} (s : Finset ι) (p u : ι → ℝ) (v : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hv : ∑ i ∈ s, p i*u i = v)
    (h : 0 ≤ v) :
    (∑ i ∈ s, p i*((1+u i)/(1+v))) = 1 := by
  have hpos : 0 < 1+v := by linarith
  calc
    _ = (∑ i ∈ s, (p i+p i*u i))/(1+v) := by
      rw [sum_div]
      apply sum_congr rfl
      intro i _
      rw [← mul_div_assoc, mul_add, mul_one]
    _ = 1 := by rw [sum_add_distrib, hp, hv, div_self hpos.ne']

theorem conditionalJoint (z x y h r : ℝ)
    (hz : 0 < z) (hx : 0 < x) (hy : 0 < y) (hh : 0 < h) (hr : 0 < r) :
    z/(x*y) * ((h/z)/r) / ((h/x)/(r)) = 1/y := by field_simp

theorem interactionSplit (z x y h u v r : ℝ)
    (hz : 0 < z) (hx : 0 < x) (hy : 0 < y) (hh : 0 < h)
    (hu : 0 < u) (hv : 0 < v) (hr : 0 < r) :
    z/(x*y) * ((h/z)/r) / ((u/x)/r) / ((v/y)/r) = (h/r)/((u/r)*(v/r)) := by
  field_simp

theorem codeCompare (p q r : ℝ) (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) :
    q/r/(p/r)=q/p := by field_simp

theorem logPenalty (u : ℝ) (hu : 0 ≤ u) :
    Real.log (1+u) ≤ u := by
  have h := Real.log_le_sub_one_of_pos (by linarith : 0 < 1+u)
  linarith

theorem logRatio (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    Real.log (a/b)=Real.log a-Real.log b :=
  Real.log_div ha.ne' hb.ne'

theorem clipLoss (a u v l : ℝ) (ha : a ≤ l) (hu : 0 ≤ u) (hv : a ≤ u+v) :
    a-u ≤ min l (max v 0) := by
  apply le_min <;> linarith [le_max_left v (0:ℝ)]

theorem aggregateLoss {ι : Type*} (s : Finset ι) (u l : ι → ℝ) (a d g : ℝ)
    (h : ∀ i ∈ s, a-u i ≤ l i)
    (he : ∑ i ∈ s, u i ≤ g+d) :
    (s.card : ℝ)*a-d ≤ g+∑ i ∈ s, l i := by
  have hh := sum_le_sum h
  rw [sum_sub_distrib, sum_const, nsmul_eq_mul] at hh
  linarith

theorem informationBudget (g z j iy ib iz k h : ℝ)
    (he : g=z+iz-iy-ib) (hi : iz-j ≤ h)
    (hb : -(iy+ib) ≤ (k+1)*h) :
    g ≤ j+z+(k+2)*h := by linarith

theorem combining (g j l k w a b : ℝ)
    (hg : k*(w-a) ≤ g+l) (hj : g ≤ j+k*b) :
    k*(w-(a+b)) ≤ j+l := by linarith

theorem countWins (j w d m k c g : ℝ)
    (hj : k*(w-c) ≤ j+d) (hd : d ≤ m*(g*w)+(k-m)*w) :
    m*((1-g)*w) ≤ k*c+j := by linarith

theorem symbolBound {ι : Type*} (s : Finset ι) (p : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, p i ≤ a) :
    ∑ i ∈ s, p i ≤ (s.card:ℝ)*a := by
  simpa using sum_le_sum h

theorem capFourth (k w : ℝ) (hk : 0 ≤ k) (h : k^3 ≤ w/64) :
    k^4 ≤ k*w/64 := by nlinarith [mul_le_mul_of_nonneg_left h hk]

theorem successFraction (q n b : ℝ) (hn : 0 < n) (hb : b ≤ n/64)
    (h : q*(n/2) ≤ n/8+b) : q ≤ 1/2 := by
  by_contra! hi
  nlinarith

theorem commonRoot (d e : ℝ) (he : 0 ≤ e) :
    d-11*e-2*e = d-13*e ∧ d-13*e ≤ d-7*e := by constructor <;> linarith

theorem constantFraction (d : ℝ) (hd : 0 ≤ d) :
    (d-13*(d/80))/2 ≥ d/4 := by linarith

theorem boundedCost (p q : ℝ) (h : 2*q < p) :
    p ≤ 2*(p-q) := by linarith

theorem normalRow (r p x : ℝ) (hr : 0 ≤ r) (hr' : r ≤ 1) (hp : 1 ≤ p*x) :
    r^2 ≤ r*(p*x) := by nlinarith

theorem holdWeight (w d a : ℝ) (h : d/4 ≤ a) (hw : 0 ≤ w) :
    d*w/4 ≤ a*w := by linarith [mul_le_mul_of_nonneg_right h hw]

theorem positiveThrough (r s t : ℝ) (hr : 0 ≤ r) :
    max (r*s-r*t) 0=r*max (s-t) 0 := by
  rw [← mul_sub, mul_max_of_nonneg _ _ hr, mul_zero]

theorem parityWeight (n : ℝ) (hn : 0 < n) :
    n^2*(1/n)^2=1 ∧ n^2*(1/n)=n := by constructor <;> field_simp

theorem noRefresh (k : ℕ) (p : ℝ) (hp' : p ≤ 1) :
    1-(k:ℝ)*p ≤ (1-p)^k := by
  induction k with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    have t := mul_le_mul_of_nonneg_right ih (sub_nonneg.mpr hp')
    have u := mul_nonneg (Nat.cast_nonneg (α := ℝ) n) (sq_nonneg p)
    nlinarith

theorem oneStepMixture (a b p q : ℝ) :
    a*(b*p+(1-b)*q)+(1-a)*q = (a*b)*p+(1-a*b)*q := by ring

theorem thermalStrict (p q u v : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2=p*q*u*v*(u-v)^2 := by ring

theorem compactRatio (a b : ℝ) : (a+b)^2-4*a*b=(a-b)^2 := by ring

theorem fluxLimit : ((4:ℝ)/3)^3=64/27 := by norm_num

theorem formalZero : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem shortMode (x : ℝ) (h : x^2=1/2) : 8*x^2=4 := by linarith

theorem fullRoomCount : 2*16+14*16 = 256 ∧
    (2:ℝ)/16 = 1/8 ∧ (14:ℝ)/16 = 1-1/8 := by norm_num

theorem enoughMargin (u v : ℝ) (hu : u < 1/16) (hv : v < 1/16) :
    2*u < 1/8 ∧ 14*u < 1-1/8 ∧ 16*v < 1 := by
  constructor
  · linarith
  · constructor <;> linarith

theorem clippedLeak (k q h g u d w : ℝ)
    (hk : k ≥ h-g) (hu : q ≤ u+g)
    (hd : g ≤ d) (hd0 : 0 ≤ d) (hu0 : 0 ≤ u) (hw : h ≤ w) :
    h-d-u ≤ min w (max (h-q) 0) ∧ h-d ≤ k := by
  constructor
  · apply le_min <;> linarith [le_max_left (h-q) (0:ℝ)]
  · linarith

theorem roomClip (l h a w : ℝ) (hh : 0 ≤ h) (ha : a ≤ w) (hb : a ≤ h+l) :
    a ≤ h+min l w := by
  rcases le_total l w with hw | hw
  · rw [min_eq_left hw]
    linarith
  · rw [min_eq_right hw]
    linarith

theorem arbitraryCode (g w e k z x a b t : ℝ)
    (h1 : k*(w-e) ≤ g+x+k*a)
    (h2 : g ≤ z) (h3 : x ≤ k*b+k*t*w) :
    k*(w-e-b) ≤ z+k*(t*w+a) := by linarith

theorem leakSum {ι : Type*} (s : Finset ι) (l : ι → ℝ) (z j g : ℝ)
    (h : ∑ i ∈ s, l i = z+j-g) :
    ∑ i ∈ s, max (l i) 0 = z+j-g + ∑ i ∈ s, max (-l i) 0 := by
  rw [← h, ← sum_add_distrib]
  apply sum_congr rfl
  intro i _
  rcases le_total (l i) 0 with hi | hi
  · rw [max_eq_right hi, max_eq_left (neg_nonneg.mpr hi)]
    ring
  · rw [max_eq_left hi, max_eq_right (neg_nonpos.mpr hi)]
    ring

theorem roomAverage {ι : Type*} (s : Finset ι) (a b : ι → ℝ) (d e l : ℝ)
    (h : ∀ i ∈ s, d-e ≤ a i+b i) (hl : ∑ i ∈ s, b i ≤ l) :
    (s.card:ℝ)*(d-e)-l ≤ ∑ i ∈ s, a i := by
  have hsum := sum_le_sum h
  rw [sum_const, nsmul_eq_mul, sum_add_distrib] at hsum
  linarith

theorem gain256 (p d : ℝ) (hp : 0 < p) (hd : 1 < 256*d*p) :
    0 < d - 1/(256*p) := by
  rw [sub_pos, div_lt_iff₀ (by positivity : 0 < 256*p)]
  linarith

#print axioms bothGaps
#print axioms twoFrames
#print axioms timeClock
#print axioms staticCancel
#print axioms swapGaps
#print axioms rateSlope
#print axioms maskCost
#print axioms gapPenalty
#print axioms varSquare
#print axioms thresholdIntervals
#print axioms squareSum
#print axioms thresholdMass
#print axioms positiveTail
#print axioms doubling
#print axioms replaceLaw
#print axioms prefixBudget
#print axioms twoScans
#print axioms blindReplace
#print axioms ratioCancellation
#print axioms newWall
#print axioms productChange
#print axioms likelihoodStep
#print axioms martingaleStep
#print axioms firstAlarm
#print axioms propagateProduct
#print axioms densityLower
#print axioms timeCap
#print axioms conditionalNormalize
#print axioms conditionalJoint
#print axioms interactionSplit
#print axioms codeCompare
#print axioms logPenalty
#print axioms logRatio
#print axioms clipLoss
#print axioms aggregateLoss
#print axioms informationBudget
#print axioms combining
#print axioms countWins
#print axioms symbolBound
#print axioms capFourth
#print axioms successFraction
#print axioms commonRoot
#print axioms constantFraction
#print axioms boundedCost
#print axioms normalRow
#print axioms holdWeight
#print axioms positiveThrough
#print axioms parityWeight
#print axioms noRefresh
#print axioms oneStepMixture
#print axioms thermalStrict
#print axioms compactRatio
#print axioms fluxLimit
#print axioms formalZero
#print axioms shortMode
#print axioms fullRoomCount
#print axioms enoughMargin
#print axioms clippedLeak
#print axioms roomClip
#print axioms arbitraryCode
#print axioms leakSum
#print axioms roomAverage
#print axioms gain256

end Incline191
