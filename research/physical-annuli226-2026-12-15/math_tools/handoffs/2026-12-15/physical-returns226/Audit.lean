import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- DRP 的有限分布、凸性、转回门槛与频率费用。 -/
noncomputable section
namespace Returns226
open Finset

variable {ι : Type*}

theorem endpointChain (ab aB Ab AB a b A B c : ℝ) :
    ab+c-a-b = (AB+c-A-B)+(ab+A-a-Ab)+(ab+B-b-aB)-(ab+AB-aB-Ab) := by ring

theorem separator (gWD gWK gWDB gW : ℝ) :
    gWDB-gWD = (gWK-gW)-(gWD-gW)-(gWK-gWDB) := by ring

theorem fourCorners (I J YL YR W a b c d v : ℝ)
    (h : I = J+YL+YR-W) (hL : YL ≤ a+b+4*v)
    (hR : YR ≤ c+d+4*v) (hw : -W ≤ v) : I ≤ J+(a+b+c+d)+9*v := by
  linarith

theorem cornerBound (I J a b c d t s z : ℝ) (h : I ≤ J+(a+b+c+d)+9*t)
    (hJ : J ≤ s) (h1 : a ≤ z) (h2 : b ≤ z) (h3 : c ≤ z) (h4 : d ≤ z) :
    I ≤ s+4*z+9*t := by linarith

theorem squareMean (s : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hu : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i * f i)^2 ≤ ∑ i ∈ s, w i * (f i)^2 := by
  let a := ∑ i ∈ s, w i * f i
  have hv : 0 ≤ ∑ i ∈ s, w i * (f i - a)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)
  have he (i : ι) : w i * (f i-a)^2 = w i*(f i)^2-2*a*(w i*f i)+a^2*w i := by ring
  simp_rw [he] at hv
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hu] at hv
  change 0 ≤ _ - 2*a*a + a^2*1 at hv
  change a^2 ≤ _
  linarith

theorem reflection (p r q : ℝ) (h : p^2 ≤ r) (h' : r^2 ≤ q) :
    p^4 ≤ q := by
  rw [show p^4=(p^2)^2 by ring]
  exact (pow_le_pow_left₀ (sq_nonneg _) h 2).trans h'

theorem lowerTransfer (p a c q d t : ℝ) (hc : 0 < c) (hh : p ≤ a+c*q)
    (ht : q ≤ t+d) (hz : 0 ≤ t) : max ((p-a)/c-d) 0 ≤ t := by
  refine max_le ?_ hz
  rw [sub_le_iff_le_add, div_le_iff₀ hc]
  nlinarith

theorem upperTransfer (p b d q x t : ℝ) (hd : 0 < d) (hp : 0 ≤ p)
    (hq : q ≤ d*p+b) (hx : x ≤ q+t) : max (x-t-b) 0 / d ≤ p := by
  rw [div_le_iff₀ hd]
  refine max_le ?_ (mul_nonneg hp hd.le)
  nlinarith

theorem reflectedTransfer (x t y : ℝ) (hx : 0 ≤ x) (ht : x ≤ t)
    (hy : t^4 ≤ y) : x^4 ≤ y :=
  (pow_le_pow_left₀ hx ht 4).trans hy

theorem margin (L p J t e : ℝ) (h : L ≤ p+J+9*t+4*e)
    (hp : 0 ≤ p) : max (L-J-9*t-4*e) 0 ≤ p :=
  max_le (by linarith) hp

theorem returnUnmasked (a p c f e : ℝ) (ha : 0 ≤ a) (hc : 0 ≤ c)
    (hh : a ≤ p) (hf : c*p^4 ≤ f+e) : c*a^4-e ≤ f := by
  have he := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ ha hh 4) hc
  linarith

theorem weightedGate (p q t : ℝ) (hp : 0 ≤ p)
    (h : q ≤ p+t) : max (q-t) 0 ≤ p := max_le (by linarith) hp

theorem rowCount (A h : ℕ) : 2*(2*A*(h-1)) = 4*A*(h-1) := by ring

theorem ratioChain (p q b : ℝ) : p-q=(p-b)+(b-q) := by ring

theorem inverseIncrement (s : Finset ι) (p b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hb : ∑ i ∈ s, b i = 1) :
    ∑ i ∈ s, p i * (b i / p i) = 1 := by
  rw [← hb]
  refine sum_congr rfl fun i hi => ?_
  exact mul_div_cancel₀ _ (hp i hi).ne'

theorem stoppedRing (v z w S : ℝ) (hh : z ≤ S+w) (h : v+w < z) :
    v < S := by linarith

theorem stoppedPlus (s v n : ℝ) (h : s ≤ v) (hn : n ≤ 1) :
    s+n ≤ v+1 := by linarith

theorem markovStop (p u v : ℝ) (hu : 0 < u) (h : u*p ≤ v+1) :
    p ≤ (v+1)/u := (le_div_iff₀ hu).mpr (by nlinarith)

theorem reciprocalCell (p b w z : ℝ) (hw : 0 < w) (hz : 0 < z) :
    (p*w/z)*(b/w) = p*b/z := by field_simp

theorem reciprocalMix (s : Finset ι) (p w : ι → ℝ) (b z : ℝ)
    (hw : ∀ i ∈ s, 0 < w i) (hp : ∑ i ∈ s, p i = 1) (hz : 0 < z) :
    ∑ i ∈ s, (p i*w i/z)*(b/w i) = b/z := by
  calc
    _ = ∑ i ∈ s, p i*b/z := sum_congr rfl fun i hi =>
      reciprocalCell (p i) b (w i) z (hw i hi) hz
    _ = _ := by rw [← sum_div, ← sum_mul, hp, one_mul]

def price (t x : ℝ) := if t ≤ x then x-1-Real.log x else (1-1/t)*x-Real.log t

theorem tangentJoin (t : ℝ) (ht : 0 < t) :
    t-1-Real.log t=(1-1/t)*t-Real.log t := by field_simp

theorem logTangent (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x-1-Real.log x + (1-1/x)*(y-x) ≤ y-1-Real.log y := by
  have h := Real.log_le_sub_one_of_pos (div_pos hy hx)
  rw [Real.log_div hy.ne' hx.ne'] at h
  rw [show (1-1/x)*(y-x)=y-x-y/x+1 by field_simp; ring]
  linarith

theorem tangentBelow (t x y : ℝ) (ht : 0 < t) (hx : t ≤ x) :
    price t x + (1-1/x)*(y-x) ≤ price t y := by
  have hxp := ht.trans_le hx
  unfold price
  rw [if_pos hx]
  by_cases hy : t ≤ y
  · rw [if_pos hy]
    exact logTangent x y hxp (ht.trans_le hy)
  rw [if_neg hy]
  have ht1 := logTangent x t hxp ht
  rw [tangentJoin t ht] at ht1
  have hsl : 1-1/t ≤ 1-1/x := by linarith [one_div_le_one_div_of_le ht hx]
  nlinarith [mul_nonneg (sub_nonneg.mpr hsl) (sub_nonneg.mpr (le_of_not_ge hy))]

theorem priceNonneg (t y : ℝ) (ht : 0 < t) (hu : t ≤ 1) :
    0 ≤ price t y := by
  have h := tangentBelow t 1 y ht hu
  have hv : price t 1 = 0 := by simp [price,hu]
  simpa [hv] using h

theorem priceJensen (s : Finset ι) (w f : ι → ℝ) (t x : ℝ)
    (ht : 0 < t) (hx : t ≤ x) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hu : ∑ i ∈ s, w i = 1) (hm : ∑ i ∈ s, w i*f i = x) :
    price t x ≤ ∑ i ∈ s, w i*price t (f i) := by
  let a := 1-1/x
  have h : ∑ i ∈ s, ((price t x-a*x)*w i + a*(w i*f i)) ≤
      ∑ i ∈ s, w i*price t (f i) := by
    refine sum_le_sum fun i hi => ?_
    calc
      _ = w i*(price t x+(1-1/x)*(f i-x)) := by unfold a; ring
      _ ≤ _ := mul_le_mul_of_nonneg_left (tangentBelow t x _ ht hx) (hw i hi)
  rw [sum_add_distrib, ← mul_sum, ← mul_sum, hu, hm] at h
  linarith

theorem entropyCell (t b p : ℝ) (hb : 0 < b) (hp : 0 < p) (ht : t ≤ b/p) :
    p*price t (b/p) = b-p+p*Real.log (p/b) := by
  unfold price
  rw [if_pos ht, Real.log_div hp.ne' hb.ne', Real.log_div hb.ne' hp.ne']
  field_simp
  ring

theorem entropyAverage (s : Finset ι) (p b : ι → ℝ) (t : ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hb : ∀ i ∈ s, 0 < b i)
    (ht : ∀ i ∈ s, t ≤ b i/p i)
    (pu : ∑ i ∈ s, p i = 1) (bu : ∑ i ∈ s, b i = 1) :
    ∑ i ∈ s, p i * price t (b i/p i) =
      ∑ i ∈ s, p i*Real.log (p i/b i) := by
  calc
    _ = ∑ i ∈ s, (b i-p i+p i*Real.log (p i/b i)) :=
      sum_congr rfl fun i hi => entropyCell t _ _ (hb i hi) (hp i hi) (ht i hi)
    _ = _ := by rw [sum_add_distrib, sum_sub_distrib, pu, bu]; ring

theorem trialLoss (a b c : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    a*Real.log (a/b)-a*Real.log (a/c)=a*Real.log (c/b) := by
  rw [Real.log_div ha.ne' hb.ne', Real.log_div ha.ne' hc.ne',
      Real.log_div hc.ne' hb.ne']
  ring

theorem exactCorrect (r t : ℝ) : r-(r-t)=t := by ring

theorem chordBudget (a b c : ℝ) : (a-b)^2 ≤ 2*(a-c)^2+2*(c-b)^2 := by
  nlinarith [sq_nonneg (a+b-2*c)]

theorem firstHat (s : ℝ) (h : s ≤ 3) : 3 ≤ 6-s := by linarith

theorem capPower (x : ℝ) (h : x ≤ 1/48) : 1-11*x ≥ 37/48 ∧ 42*x ≤ 7/8 := by
  constructor <;> linarith

theorem capEntry (a b c x : ℝ) (hx : 0 ≤ x) (h : c ≤ 12*a+2*b) :
    -(1+x)*a + x*c + x*b ≤ -(1-11*x)*a+3*x*b := by nlinarith

theorem binarySecond (p : ℝ) (hp : 0 < p) (hu : p < 1) :
    p*(1/(2*p)-1)^2+(1-p)*(1/(2*(1-p))-1)^2 = 1/(4*p*(1-p))-1 := by
  have ht : 0 < 1-p := by linarith
  field_simp
  ring

theorem momentPoint (w b : ℝ) (hb : 0 < b) :
    (w-b)^2/b=w^2/b-2*w+b := by field_simp; ring

theorem secondCap (w L : ℝ) (h : w ≤ L) (hw : 0 ≤ w) :
    w^2 ≤ L*w := by nlinarith

theorem normalizedSecond (b m L : ℝ) (hb : 0 < b) (h : m ≤ L*b) :
    m/b ≤ L := (div_le_iff₀ hb).mpr h

theorem chisqBound (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    a*Real.log (a/b) ≤ (a-b)^2/b+a-b := by
  have h := mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos (div_pos ha hb)) ha.le
  rw [show (a-b)^2/b+a-b=a*(a/b-1) by field_simp; ring]
  exact h

theorem chisqAverage (s : Finset ι) (p b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hb : ∀ i ∈ s, 0 < b i)
    (pu : ∑ i ∈ s, p i = 1) (bu : ∑ i ∈ s, b i = 1) :
    ∑ i ∈ s, p i*Real.log (p i/b i) ≤ ∑ i ∈ s, (p i-b i)^2/b i := by
  have h := sum_le_sum (s := s) fun i hi => chisqBound (p i) (b i) (hp i hi) (hb i hi)
  rw [sum_sub_distrib, sum_add_distrib, pu, bu] at h
  linarith

theorem cutoffCost (a b e x : ℝ) (h : a ≤ b+e*x) (hh : e*x ≤ 4) :
    a ≤ b+4 := by linarith

theorem productSwap (q p a b : ℝ) : q*a*b-p*a*b=(q-p)*a*b := by ring

theorem weightedTail (A v c : ℝ) (hv : 0 < v) (h : A ≤ c*v) :
    A/v ≤ c := (div_le_iff₀ hv).mpr h

theorem lastTail (k a b x y : ℝ) (hk : 0 < k) (hb : 0 ≤ b)
    (hx : x ≤ k*a) (hy : y ≤ b/k) (hz : 0 ≤ x) :
    x*y ≤ a*b := by
  have hh := mul_le_mul_of_nonneg_left hy hz
  have h1 := mul_le_mul_of_nonneg_right hx (div_nonneg hb hk.le)
  calc
    _ ≤ k*a*(b/k) := hh.trans h1
    _ = _ := by field_simp

def fee (x : ℝ) := x^2/(1+|x|)

theorem feeMono (x y : ℝ) (h : |x| ≤ |y|) : fee x ≤ fee y := by
  unfold fee
  rw [← sq_abs x, ← sq_abs y, div_le_div_iff₀ (by positivity) (by positivity)]
  have h1 := mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ |y|+|x|+|x| * |y| by positivity)
  nlinarith

theorem feeScale (x m : ℝ) (hm : 1 ≤ m) : fee x ≤ fee (m*x) := by
  apply feeMono
  rw [abs_mul, abs_of_nonneg (show 0 ≤ m by linarith)]
  exact le_mul_of_one_le_left (abs_nonneg _) hm

theorem feeLarge (m : ℝ) (hm : 1 ≤ m) : m ≤ 6*fee (m/2) := by
  have hp : 0 < m := by linarith
  unfold fee
  rw [abs_of_pos (show 0 < m/2 by positivity), ← mul_div_assoc, le_div_iff₀ (by positivity)]
  nlinarith

theorem feeAtLow (m r : ℝ) (hm : 1 ≤ m) (hr : r ≤ 1/2) (hl : -Real.log r ≤ m-1) :
    r-1-Real.log r ≤ 6*fee (m*(r-1)) := by
  have hp : 0 ≤ m := by linarith
  have hu : |m/2| ≤ |m*(r-1)| := by
    rw [abs_of_nonneg (show 0 ≤ m/2 by positivity), abs_of_nonpos (by nlinarith : m*(r-1) ≤ 0)]
    nlinarith
  linarith [feeMono _ _ hu, feeLarge _ hm]

theorem reciprocalEntropy (r : ℝ) (hr : 0 < r) :
    r-1-Real.log r ≤ (r-1)^2/r := by
  have hl := Real.log_le_sub_one_of_pos (one_div_pos.mpr hr)
  rw [one_div, Real.log_inv] at hl
  rw [show (r-1)^2/r=r-1+(r⁻¹-1) by field_simp; ring]
  linarith

theorem feeAtHigh (r : ℝ) (hr : 1/2 ≤ r) : r-1-Real.log r ≤ 3*fee (r-1) := by
  have hp : 0 < r := by linarith
  have hh : 1+|r-1| ≤ 3*r := by
    have hx : |r-1| ≤ 3*r-1 := by rw [abs_le]; constructor <;> linarith
    linarith
  refine (reciprocalEntropy r hp).trans ?_
  unfold fee
  rw [← mul_div_assoc, div_le_div_iff₀ hp (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_left hh (sq_nonneg (r-1))]

theorem stableFee (m r : ℝ) (hm : 1 ≤ m) (hl : -Real.log r ≤ m-1) :
    r-1-Real.log r ≤ 6*fee (m*(r-1)) := by
  rcases le_total r (1/2) with h|h
  · exact feeAtLow m r hm h hl
  have hn : 0 ≤ fee (m*(r-1)) := by unfold fee; positivity
  linarith [feeAtHigh _ h, feeScale (r-1) _ hm]

theorem momentBudget : 84*(1/96 : ℝ) = 7/8 ∧ 24*(1/96 : ℝ) = 1/4 ∧
    (1+1/192 : ℝ)*(194/193) = 1+1/96 ∧ (193/194 : ℝ)+1/194 = 1 := by
  norm_num

end Returns226
#print axioms Returns226.feeMono
#print axioms Returns226.feeScale
#print axioms Returns226.feeLarge
#print axioms Returns226.feeAtLow
#print axioms Returns226.reciprocalEntropy
#print axioms Returns226.feeAtHigh
#print axioms Returns226.stableFee
#print axioms Returns226.momentBudget

#print axioms Returns226.endpointChain
#print axioms Returns226.separator
#print axioms Returns226.fourCorners
#print axioms Returns226.cornerBound
#print axioms Returns226.squareMean
#print axioms Returns226.reflection
#print axioms Returns226.lowerTransfer
#print axioms Returns226.upperTransfer
#print axioms Returns226.reflectedTransfer
#print axioms Returns226.margin
#print axioms Returns226.returnUnmasked
#print axioms Returns226.weightedGate
#print axioms Returns226.rowCount
#print axioms Returns226.ratioChain
#print axioms Returns226.inverseIncrement
#print axioms Returns226.stoppedRing
#print axioms Returns226.stoppedPlus
#print axioms Returns226.markovStop
#print axioms Returns226.reciprocalCell
#print axioms Returns226.reciprocalMix
#print axioms Returns226.tangentJoin
#print axioms Returns226.logTangent
#print axioms Returns226.tangentBelow
#print axioms Returns226.priceNonneg
#print axioms Returns226.priceJensen
#print axioms Returns226.entropyCell
#print axioms Returns226.entropyAverage
#print axioms Returns226.trialLoss
#print axioms Returns226.exactCorrect
#print axioms Returns226.chordBudget
#print axioms Returns226.firstHat
#print axioms Returns226.capPower
#print axioms Returns226.capEntry
#print axioms Returns226.binarySecond
#print axioms Returns226.momentPoint
#print axioms Returns226.secondCap
#print axioms Returns226.normalizedSecond
#print axioms Returns226.chisqBound
#print axioms Returns226.chisqAverage
#print axioms Returns226.cutoffCost
#print axioms Returns226.productSwap
#print axioms Returns226.weightedTail
#print axioms Returns226.lastTail
