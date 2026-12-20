import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- NFC. 有限和、标量等式和比较。 -/
noncomputable section
namespace Facet197
open Finset
variable {ι κ : Type*}

-- NFC1–8
theorem sectionMass (S : Finset ι) (p q : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ S, a * p i ≤ q i) (hq : ∑ i ∈ S, q i ≤ 1) :
    a * (∑ i ∈ S, p i) ≤ 1 := by
  rw [mul_sum]
  exact (sum_le_sum h).trans hq

theorem totalLeverage (S : Finset ι) (f : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ S, f i ≤ a) : ∑ i ∈ S, f i ≤ S.card*a := by
  simpa using (sum_le_sum h : ∑ i ∈ S, f i ≤ ∑ _i ∈ S, a)

theorem finiteContraction (S : Finset ι) (f g : ι → ℝ) :
    (∑ i ∈ S, f i * g i)^2 ≤ (∑ i ∈ S, f i ^ 2) * (∑ i ∈ S, g i ^ 2) :=
  sum_mul_sq_le_sq_mul_sq S f g

theorem projectedMass (a b c x y : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : 0 ≤ c) (hab : a ≤ b+c) (hx : b^2 ≤ x) (hy : c^2 ≤ y) :
    a^2 ≤ (Real.sqrt x + Real.sqrt y)^2 := by
  have h₁ : b ≤ Real.sqrt x := by
    simpa [Real.sqrt_sq hb] using Real.sqrt_le_sqrt hx
  have h₂ : c ≤ Real.sqrt y := by
    simpa [Real.sqrt_sq hc] using Real.sqrt_le_sqrt hy
  exact pow_le_pow_left₀ ha (hab.trans (add_le_add h₁ h₂)) _

theorem projectedSquare (a b : ℝ) : (a+b)^2 ≤ 2*a^2 + 2*b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem integratedCapture (x a m u : ℝ) (ha : a ≤ 1)
    (h : x ≤ u + a^2*m + 4*a + 1) : x ≤ u + 5 + a^2*m := by
  linarith

theorem signedMin (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    min x y ^ 2 ≤ x*y := by
  rw [sq]
  exact mul_le_mul (min_le_left x y) (min_le_right x y) (le_min hx hy) hx

theorem signedOverlap (S : Finset ι) (x y f : ι → ℝ)
    (h : ∀ i ∈ S, f i ≤ Real.sqrt (x i) * Real.sqrt (y i))
    (hf : 0 ≤ ∑ i ∈ S, f i) (hx : ∀ i, 0 ≤ x i) (hy : ∀ i, 0 ≤ y i) :
    (∑ i ∈ S, f i)^2 ≤ (∑ i ∈ S, x i)*(∑ i ∈ S, y i) := by
  refine (pow_le_pow_left₀ hf (sum_le_sum h) 2).trans ?_
  simpa [Real.sq_sqrt, hx, hy] using
    finiteContraction S (fun i => Real.sqrt (x i)) (fun i => Real.sqrt (y i))

theorem rowNormalize (p q d : ℝ) (hd : 0 < d) :
    p/d*(q*d)=p*q := by field_simp

-- NFC9–19
theorem longKernel (b c : ℝ) (h : b^2 ≤ c + c*b) :
    b^2 ≤ 2*c+c^2 := by nlinarith [sq_nonneg (b-c)]

theorem weightSquare (w r : ℝ) (hr : 0 ≤ r) (h : r ≤ 1) :
    (w*r)^2 ≤ w^2*r := by
  rw [mul_pow]
  exact mul_le_mul_of_nonneg_left (by nlinarith) (sq_nonneg w)

theorem twoErrors (m n f g : ℝ) :
    m*n-f*g=(m-f)*n+m*(n-g)-(m-f)*(n-g) := by ring

theorem clipBoth (a b : ℝ) (ha : a ≤ 1) (hb : b ≤ 1) :
    1-a*b ≤ (1-a)+(1-b) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb)]

theorem clipProduct (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    min 1 a * min 1 b ≤ min 1 (a*b) := by
  apply le_min
  · simpa using mul_le_mul (min_le_left 1 a) (min_le_left 1 b) (le_min zero_le_one hb) zero_le_one
  · exact mul_le_mul (min_le_right 1 a) (min_le_right 1 b) (le_min zero_le_one hb) ha

theorem twoSidedMass (x y a b : ℝ) (hx : 0 ≤ x)
    (ha : a ≤ 1+x) (hb : b ≤ 1+y) (hb' : 0 ≤ b) :
    a*b ≤ 1+x+y+x*y := by
  have h := mul_le_mul ha hb hb' (by linarith : 0 ≤ 1+x)
  linarith

theorem sameRow (a b c d : ℝ) : (a*b)*(c*d)=a*c*(b*d) := by ring

theorem gramPair (S : Finset ι) (f g : ι → ℝ) :
    (∑ i ∈ S, f i*g i)^2 =
    ∑ i ∈ S, ∑ j ∈ S, (f i*f j)*(g i*g j) := by
  rw [sq, sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  exact sum_congr rfl fun j _ => sameRow _ _ _ _

theorem clippedInfo (p err cap w : ℝ) (h : p ≤ err+cap)
    (he : err ≤ w) : p ≤ w+cap := by linarith

theorem smallTailCost (a w : ℝ) (ha : 0 ≤ a) (hw : 1 ≤ w) (h : a ≤ w) :
    (a+a^2)/w ≤ 1+w := by
  rw [div_le_iff₀ (by linarith : 0 < w)]
  nlinarith

theorem rankDecay (v r : ℝ) (hv : 0 < v) (hr : r ≤ v^2) :
    r / v^4 * v ≤ 1/v := by
  field_simp
  exact hr

theorem orderedTail (S : Finset ι) (x : ι → ℝ) (a : ℝ)
    (hx : ∀ i ∈ S, 0 ≤ x i) (h : ∀ i ∈ S, x i ≤ a) :
    ∑ i ∈ S, x i ^ 2 ≤ a*(∑ i ∈ S, x i) := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    rw [sq]
    exact mul_le_mul_of_nonneg_right (h i hi) (hx i hi)

theorem splitTail (e j t a s : ℝ) (he : 0 ≤ e) (hj : 0 < j)
    (hs : 0 ≤ s) (hs' : s ≤ e) (ha : j*a ≤ e) (ht : t ≤ a*s) :
    t ≤ e^2/j := by
  rw [le_div_iff₀ hj, mul_comm]
  calc
    j*t ≤ j*(a*s) := by gcongr
    _ = j*a*s := by ring
    _ ≤ e*e := mul_le_mul ha hs' hs he
    _ = e^2 := by ring

theorem growingRank (m v : ℝ) (hm : 1 ≤ m) (hv : 1 ≤ v) :
    (m+v)/(m*v^2) ≤ 2/v := by
  have hm' : 0 < m := by linarith
  have hv' : 0 < v := by linarith
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr hm) (sub_nonneg.mpr hv)]

theorem failureBudget (i t k e c s : ℝ) (hl : t*k*e ≤ i+c)
    (hu : i ≤ s) : t*k*e ≤ s+c := by linarith

-- NFC20–28
theorem hellingerRoot (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a-b)^2 ≤ |a^2-b^2| := by
  rcases le_total a b with h|h
  · nlinarith [neg_le_abs (a^2-b^2)]
  · nlinarith [le_abs_self (a^2-b^2)]

theorem projectionLoss (a b : ℝ) (ha : 0 ≤ a)
    (h : a^2+b^2=1) : (1-a)^2+b^2 ≤ 2*b^2 := by
  have h₁ : a ≤ 1 := by nlinarith
  nlinarith

theorem squareDifference (a b : ℝ) : a^2-b^2=(a+b)*(a-b) := by ring

theorem squareNormDiff (S : Finset ι) (x y : ι → ℝ)
    (hx : ∑ i ∈ S, x i ^2 = 1) (hy : ∑ i ∈ S, y i ^2 = 1) :
    ∑ i ∈ S, (x i+y i)^2 ≤ 4 := by
  calc
    _ ≤ ∑ i ∈ S, (2*x i ^2+2*y i ^2) := sum_le_sum fun _ _ => projectedSquare _ _
    _ = 4 := by rw [sum_add_distrib, ← mul_sum, ← mul_sum, hx, hy]; norm_num

theorem labelLoss (S : Finset ι) (a x : ι → ℝ)
    (h : ∀ i ∈ S, x i ≤ 1) (h' : ∀ i ∈ S, 0 ≤ x i) :
    (∑ i ∈ S, a i*x i)^2 ≤ (∑ i ∈ S, a i ^2)*(∑ i ∈ S, x i) := by
  refine (finiteContraction S a x).trans ?_
  apply mul_le_mul_of_nonneg_left _ (sum_nonneg fun _ _ => sq_nonneg _)
  exact sum_le_sum fun i hi => by nlinarith [h i hi, h' i hi]

theorem residualDiagonal (x y z u : ℝ) (hx : 0 ≤ x) (hu : 0 ≤ u)
    (h : x^2 ≤ y*z) (hy : y ≤ u) (hz : z ≤ u) (hz' : 0 ≤ z) :
    x^2 ≤ u*x := by
  have h₁ := h.trans (mul_le_mul hy hz hz' hu)
  have h₂ : x ≤ u := by nlinarith
  rw [sq]
  exact mul_le_mul_of_nonneg_right h₂ hx

theorem residualTrace (S : Finset ι) (f : ι → ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ S, ∀ j ∈ S, (f i j)^2 ≤ a * f i j) :
    (∑ i ∈ S, ∑ j ∈ S, (f i j)^2) ≤ a * (∑ i ∈ S, ∑ j ∈ S, f i j) := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by rw [mul_sum]; exact sum_le_sum (h i hi)

theorem retainedTrace (S : Finset ι) (b : ι → ℝ) :
    (∑ i ∈ S, b i)^2 ≤ S.card * (∑ i ∈ S, b i ^ 2) := by
  simpa using finiteContraction S (fun _ => 1) b

theorem omission (miss captured lost d : ℝ)
    (h : miss=captured+lost) (hl : lost ≤ d) : miss ≤ d+captured := by linarith

theorem posteriorDensity (p g y z : ℝ) (hp : 0 < p) (hg : 0 < g)
    (hy : 0 < y) : (z/p)/((g/p)*(y/p))=z*p/(g*y) := by field_simp

theorem predictiveDiagonal (S : Finset ι) (b : ℝ) (q : ι → ℝ)
    (hb : 0 ≤ b) (hq : ∀ i, 0 ≤ q i) (hn : ∑ i ∈ S, q i = 1) :
    ∑ i ∈ S, (Real.sqrt b * Real.sqrt (q i))^2 = b := by
  simp_rw [mul_pow, Real.sq_sqrt hb, Real.sq_sqrt (hq _), ← mul_sum, hn, mul_one]

-- NFC29–46。对数坐标中的四边缘和三变量分解。
theorem endpointPeel (x y z : ℝ) : x-z=(x-y)+(y-z) := by ring

theorem publicRatio (a b x : ℝ) :
    (a-x)-(a-b)=b-x := by ring

theorem twoGapSplit (v p q vp vq pq vpq c : ℝ) :
    vpq+c-v-pq =
    (vpq+q-vq-pq)+(vpq+p-vp-pq)+(pq+c-p-q)-(vpq+v-vp-vq) := by ring

theorem fourMarginals (a b c d : ℝ) (ha : |a| ≤ 1) (hb : |b| ≤ 1)
    (hc : |c| ≤ 1) (hd : |d| ≤ 1) :
    |a+b-c-d| ≤ 4 := by
  rw [abs_le] at *
  constructor <;> linarith

theorem sevenLoss (z f l r p q u t : ℝ) (hz : 24*t-2*u-1 ≤ z)
    (h : z ≤ f+l+r+3*u+1) (hl : l ≤ p+4*u) (hr : r ≤ q+8) :
    24*t-9*u-10 ≤ f+p+q := by linarith

theorem sevenCharge (f a b c d p q t u : ℝ) (h : 9*u+10 ≤ 10*t)
    (hz : 24*t-9*u-10 ≤ f+a+b+c+d+p+q)
    (hf : f < 2*t) (ha : a < 2*t) (hb : b < 2*t) (hc : c < 2*t)
    (hd : d < 2*t) (hp : p < 2*t) : 2*t ≤ q := by linarith

theorem contiguousCharge (f a b t : ℝ) (h : 6*t ≤ f+a+b)
    (hf : f < 2*t) (ha : a < 2*t) : 2*t ≤ b := by linarith

theorem twoBridge (z m n : ℝ) (hz : 0 < z) : z^2*(m/z)*(n/z)=m*n := by field_simp

theorem foldedRoot (w m : ℝ) (hw : 0 < w) (hm : 0 ≤ m) :
    (w * Real.sqrt (m/w))^2=w*m := by
  rw [mul_pow, Real.sq_sqrt (by positivity)]
  field_simp

theorem fixedOrientation (a b t : ℝ) (h : a-b ≤ t) :
    a ≤ t+b := by linarith

theorem shiftedTail (p err x y : ℝ) (hp : p ≤ err+x) (hx : x ≤ y) :
    p ≤ err+y := by linarith

theorem jointPressure (S : Finset ι) (x : ι → ℝ) (a : ℝ)
    (ha : 0 ≤ a) (h : a ≤ ∑ i ∈ S, x i) :
    a^2 ≤ S.card*(∑ i ∈ S, x i^2) :=
  (pow_le_pow_left₀ ha h 2).trans (retainedTrace S x)

theorem projectedPrefactor (w z f : ℝ) :
    (w*f-z*f)^2=(w-z)^2*f^2 := by ring

theorem twoDistances (d e v : ℝ) (h : d ≤ e+v) (h' : e ≤ d+v) :
    |d-e| ≤ v := by rw [abs_le]; constructor <;> linarith

-- NFC47–51
theorem clipRoot (y u : ℝ) (p : ℕ) (hy : 0 ≤ y) (h : 1 ≤ u*(1-y)) :
    y ≤ u^p * (y*(1-y)^p) := by
  have hv := one_le_pow₀ h (n := p)
  rw [mul_pow] at hv
  nlinarith [mul_le_mul_of_nonneg_left hv hy]

theorem momentDefect (x : ℝ) : x*(1-x)=x-x^2 := by ring

theorem clipUpper (x : ℝ) (h : x ≤ 1) (p : ℕ) :
    (p+1:ℝ)*x*(1-x)^p ≤ 1 := by
  have hn : 0 ≤ 1-x := by linarith
  have hs : (p+1:ℝ)*x*(1-x)^p ≤ 1-(1-x)^(p+1) := by
    induction p with
    | zero => simp
    | succ p ih =>
      push_cast
      rw [pow_succ _ p] at ih
      rw [pow_succ _ (p+1), pow_succ _ p]
      nlinarith [mul_nonneg (sq_nonneg x) (pow_nonneg hn p),
        mul_nonneg (mul_nonneg (Nat.cast_nonneg (α := ℝ) p) (sq_nonneg x)) (pow_nonneg hn p)]
  exact hs.trans (sub_le_self _ (pow_nonneg hn _))

theorem schattenBound (x a l d : ℝ) (hx : x ≤ a*(l-d*a))
    (hd : 0 < d) : x ≤ l^2/(4*d) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg (l-2*d*a), mul_le_mul_of_nonneg_right hx hd.le]

theorem orderedSlice (m a t s l : ℝ) (ha : 0 ≤ a)
    (ht : t ≤ a*s) (hs : m*a+s ≤ l) : t ≤ a*(l-m*a) :=
  ht.trans (mul_le_mul_of_nonneg_left (by linarith) ha)

theorem cutCap (x t : ℝ) : min x t=x-max (x-t) 0 := by
  rcases le_total x t with h|h
  · rw [min_eq_left h, max_eq_right (by linarith)]; ring
  · rw [min_eq_right h, max_eq_left (by linarith)]; ring

theorem capDeficit (H T : Finset ι) (x : ι → ℝ) (t : ℝ) :
    (∑ i ∈ H, min (x i) t) + (∑ i ∈ T, min (x i) t) - H.card*t ≤ ∑ i ∈ T, x i := by
  have h₁ := totalLeverage H (fun i => min (x i) t) t (fun i _ => min_le_right _ _)
  have h₂ : ∑ i ∈ T, min (x i) t ≤ ∑ i ∈ T, x i :=
    sum_le_sum fun _ _ => min_le_left _ _
  linarith

theorem capSharp (H T : Finset ι) (x : ι → ℝ) (t : ℝ)
    (hh : ∀ i ∈ H, t ≤ x i) (ht : ∀ i ∈ T, x i ≤ t) :
    (∑ i ∈ H, min (x i) t) + (∑ i ∈ T, min (x i) t) - H.card*t = ∑ i ∈ T, x i := by
  rw [sum_congr rfl (fun i hi => min_eq_right (hh i hi)),
    sum_congr rfl (fun i hi => min_eq_left (ht i hi))]
  simp

theorem capStrict : (1:ℝ)/20 < 1/6 := by norm_num

-- NFC52–61
theorem iterationCost (S : Finset ι) (a : ι → ℝ) (c e : ℝ)
    (h : ∀ i ∈ S, a i ≤ e) (hc : S.card*e ≤ c) : ∑ i ∈ S, a i ≤ c :=
  (totalLeverage S a e h).trans hc

theorem faceConvolution (a b : ℝ) :
    a*(1-b)+(1-a)*b+(1-a)*(1-b)=1-a*b := by ring

theorem constantMixture (q a : ℝ) (hq : 0 < q) :
    (q*a+1-a+(q-1)*(1-a))/q=1 := by field_simp; ring

theorem classTrace (n a : ℝ) :
    (1-a)+n*a=1+(n-1)*a := by ring

theorem classSemigroup (x y : ℝ) :
    (1-x)*(1-y)+x*(1-y)+(1-x)*y=1-x*y := by ring

theorem matchingEntry (q a : ℝ) (hq : 1 ≤ q) (ha : a ≤ 1) :
    q*a+1-a ≤ q := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hq) (sub_nonneg.mpr ha)]

theorem matchingCost (n q m l a b : ℝ)
    (hn : 0 ≤ n) (hq : 0 < q) (hm : 0 < m)
    (h : m ≤ q) (h' : a*b*n ≤ l) (hab : 1/2 ≤ a*b) :
    n/(2*q) ≤ l/m := by
  have hl : n/2 ≤ l := by nlinarith [mul_le_mul_of_nonneg_right hab hn]
  rw [div_le_div_iff₀ (by positivity) hm]
  nlinarith [mul_le_mul_of_nonneg_left h hn, mul_le_mul_of_nonneg_right hl hq.le]

theorem mismatchCost (n q m l : ℝ) (hq : 0 < q) (hm : 0 < m)
    (h : n ≤ q) (h' : m ≤ l) : n/(2*q) ≤ l/m := by
  apply le_trans (b := 1)
  · rw [div_le_iff₀ (by positivity)]
    linarith
  · exact (one_le_div hm).mpr h'

theorem reweightError (a b x y : ℝ) :
    (a*x*b-a*y*b)^2=a^2*b^2*(x-y)^2 := by ring

theorem envelopeTotal (S : Finset ι) (w f : ι → ℝ) (c : ℝ)
    (h : ∀ i ∈ S, c ≤ w i) :
    c*(∑ i ∈ S, (f i)^2) ≤ ∑ i ∈ S, w i*(f i)^2 := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (h i hi) (sq_nonneg _)

theorem armLower (n q r a b : ℝ) (hn : 0 ≤ n) (hq : 0 < q)
    (ha : 0 ≤ a) (hb : b ≤ 1) (h : 1/2 ≤ a*b) (hr : r ≤ q/2) :
    n/16 ≤ n/(2*q)*(q-r)*a^2 := by
  have h₁ : 1/2 ≤ a := h.trans (by nlinarith)
  have h₂ : q/8 ≤ (q-r)*a^2 := by
    have ht : 1/4 ≤ a^2 := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_left ht (by linarith : 0 ≤ q-r)]
  have h₃ := mul_le_mul_of_nonneg_left h₂ hn
  field_simp
  nlinarith

theorem contactSplit (l c : ℝ) : c+(l-c)=l := by ring

theorem strictCross (u t : ℝ) (h : u > 0) (h' : u/16 ≤ t) : 0 < t := by linarith

-- 对照项
theorem fluxRatio : (1:ℝ)*(1/3)^3 / (1/2)^6 = 64/27 := by norm_num

theorem twoLoop : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem strictAffinity (x y : ℝ) (h : x ≠ y) :
    4*x*y < (x+y)^2 := by nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr h)]

theorem threeTraces (a b p q : ℝ) :
    (p*a+q*b)*(p*a^3+q*b^3)-(p*a^2+q*b^2)^2=p*q*a*b*(a-b)^2 := by ring

theorem twoModes (a b v w : ℝ) :
    (a+b)*(a*v^2+b*w^2)-(a*v+b*w)^2=(v-w)^2*a*b := by ring

-- NFC62–75
theorem heatProduct (a b s t : ℝ) :
    (1+a*s)*(1+b*t)=1+a*s+b*t+a*b*s*t := by ring

theorem squareThermal (n a b : ℝ) :
    (n+1)*(1+n*a^2)*(1+b^2)-(1+n*a)^2*(1+b)^2/2 =
      (n+1)*(1+n*a^2)*(1-b)^2/2 + n*(1-a)^2*(1+b)^2/2 := by ring

theorem threeWeighted (S : Finset ι) (x : ι → ℝ) :
    2*((∑ i ∈ S, x i)*(∑ i ∈ S, (x i)^3) - (∑ i ∈ S, (x i)^2)^2) =
      ∑ i ∈ S, ∑ j ∈ S, x i*x j*(x i-x j)^2 := by
  have he (a b : ℝ) : a*b*(a-b)^2=a^3*b+a*b^3-2*a^2*b^2 := by ring
  simp_rw [he, sum_sub_distrib, sum_add_distrib, ← mul_sum, ← sum_mul, ← mul_sum]
  ring

theorem markBound (a b e n : ℝ) (h : a ≤ e) (h' : b ≤ n) :
    2*(a+b) ≤ 2*(e+n) := by linarith

theorem sumOfMarks (S : Finset ι) (d : ι → ℝ) (a : ℝ) :
    (∑ i ∈ S, (a+d i))=S.card*a+∑ i ∈ S, d i := by simp [sum_add_distrib]

theorem squareRemainder (S : Finset ι) (d : ι → ℝ)
    (hd : ∀ i ∈ S, 0 ≤ d i) :
    (∑ i ∈ S, (d i)^2) ≤ (∑ i ∈ S, d i)^2 := by
  rw [sq]
  exact orderedTail S d _ hd fun i hi => single_le_sum hd hi

theorem squareOfMarks (S : Finset ι) (d : ι → ℝ) (a : ℝ)
    (hd : ∀ i ∈ S, 0 ≤ d i) :
    (∑ i ∈ S, (a+d i)^2) ≤ S.card*(2*a^2) + 2*(∑ i ∈ S, d i)^2 := by
  calc
    _ ≤ ∑ i ∈ S, (2*a^2 + 2*(d i)^2) := sum_le_sum fun _ _ => projectedSquare _ _
    _ = S.card*(2*a^2) + 2*(∑ i ∈ S, (d i)^2) := by
      simp [sum_add_distrib, mul_sum]
    _ ≤ _ := by linarith [squareRemainder S d hd]

theorem jointEnvelope (q n r : ℝ) (hn : 0 ≤ n) (hq : 0 < q)
    (hr : r ≤ q) : n/64 ≤ n/(4*q)*((2*q-r)/16) := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left hr hn]

theorem commonDiagonal (q s : ℝ) (hq : 0 < q) (hs : 0 < s) :
    (q/s)*(s/q)=1 := by field_simp

theorem equalSpectrum (m r : ℝ) (hm : 0 < m) :
    (m-r)/m = 1-r/m := by field_simp

theorem normalizedClass (s : ℝ) (hs : 0 < s) :
    1/s * (Real.sqrt s)^2 = 1 := by
  rw [Real.sq_sqrt hs.le]
  field_simp

theorem representationBlock (d x s : ℝ) (hd : 0 < d) (hs : 0 < s) :
    d^2*(x/(d*Real.sqrt s))^2=x^2/s := by
  rw [div_pow, mul_pow, Real.sq_sqrt hs.le]
  field_simp

theorem blockCapture (a b r x : ℝ) (ha : a ≤ b)
    (hr : a ≤ r) (hx : 0 ≤ x) (hb : 0 < b) :
    a*x ≤ min 1 (r/b)*(b*x) := by
  rw [← mul_assoc]
  refine mul_le_mul_of_nonneg_right ?_ hx
  rcases le_total b r with h|h
  · rw [min_eq_left ((one_le_div hb).mpr h), one_mul]
    exact ha
  · rw [min_eq_right ((div_le_one hb).mpr h), div_mul_cancel₀ _ hb.ne']
    exact hr

theorem flatMixture (x y z a : ℝ) (ha : a ≤ 1) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (h : x=a*y+z) : |x-y| ≤ (1-a)*y+z := by
  rw [abs_le]
  constructor <;> nlinarith

theorem totalFlatMass (m n a : ℝ) (h : m ≤ 2*n) :
    (1-a)*(2*n)+(m-a*(2*n)) ≤ 4*n*(1-a) := by linarith

theorem simultaneousConjugation (s p q x y : ℝ) (h : s*p=q*s) :
    s*(p+x*(y-p))=(q+x*(y-q))*s := by
  have h₁ := congrArg (fun z : ℝ => z*x) h
  linarith

theorem dihedralOrder (n : ℕ) (h : 3 ≤ n) :
    4*(2*n-3)=8*n-12 := by omega

theorem rotationClasses (n : ℕ) (h : 3 ≤ n) :
    1+(2*n-3-1)/2+1=n := by omega

-- NFC76–84。有限切片的阈值、对偶等号及真分母。
theorem excessDual (x a b g : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a+b)*min x g-a*g ≤ b*x := by
  nlinarith [mul_le_mul_of_nonneg_left (min_le_left x g) hb,
    mul_le_mul_of_nonneg_left (min_le_right x g) ha]

theorem dualFull (x a g : ℝ) (h : g ≤ x) :
    (a+0)*min x g-a*g=0*x := by
  rw [min_eq_right h]
  ring

theorem dualEmpty (x b g : ℝ) (h : x ≤ g) :
    (0+b)*min x g-0*g=b*x := by
  rw [min_eq_left h]
  ring

theorem dualTied (x a b : ℝ) :
    (a+b)*min x x-a*x=b*x := by rw [min_self]; ring

theorem thresholdBudget (S : Finset ι) (a b x : ι → ℝ) (g r : ℝ)
    (ha : ∀ i ∈ S, 0 ≤ a i) (hb : ∀ i ∈ S, 0 ≤ b i) (hr : ∑ i ∈ S, a i=r) :
    (∑ i ∈ S, (a i+b i)*min (x i) g)-r*g ≤ ∑ i ∈ S, b i*x i := by
  rw [← hr, sum_mul, ← sum_sub_distrib]
  exact sum_le_sum fun i hi => excessDual _ _ _ _ (ha i hi) (hb i hi)

theorem compressByProjection (x p a : ℝ) (hp : p^2 ≤ a) :
    max (x^2-4*a) 0 ≤ 4*(x-p)^2 := by
  apply max_le
  · nlinarith [sq_nonneg (x-2*p), sq_nonneg (x-p)]
  · positivity

theorem mixturePositive (x z y w a : ℝ)
    (ha : 0 ≤ a) (hz : 0 ≤ z) (hw : 0 ≤ w) :
    max ((a*x+z)-(a*y+w)) 0 ≤ a*max (x-y) 0+z := by
  apply max_le
  · linarith [mul_le_mul_of_nonneg_left (le_max_left (x-y) 0) ha]
  · exact add_nonneg (mul_nonneg ha (le_max_right _ _)) hz

theorem revealSlices (S : Finset ι) (x y : ι → ℝ) :
    max ((∑ i ∈ S, x i)-(∑ i ∈ S, y i)) 0 ≤ ∑ i ∈ S, max (x i-y i) 0 := by
  apply max_le
  · rw [← sum_sub_distrib]
    exact sum_le_sum fun _ _ => le_max_left _ _
  · exact sum_nonneg fun _ _ => le_max_right _ _

theorem largeLikelihood (p q r k : ℝ) (hk : 0 < k) (h : k*r*q ≤ p) :
    (1-1/k)*p ≤ max (p-r*q) 0 := by
  refine le_trans ?_ (le_max_left _ _)
  have h₁ : r*q ≤ p/k := by rw [le_div_iff₀ hk]; linarith
  field_simp
  linarith

theorem posteriorBad (a b p q : ℝ) (hb : 0 ≤ b)
    (h : a*q ≤ p) : a*b*q ≤ b*p := by
  linarith [mul_le_mul_of_nonneg_left h hb]

theorem roundedCost (p e z : ℝ) (hp : p ≤ 1) (h : p ≤ e+z) (he : 0 ≤ e) :
    p ≤ e + min 1 z := by
  rw [← min_add_add_left]
  exact le_min (by linarith) h

theorem costPressure (x y z m : ℝ) (h : m ≤ x+y+z) (hm : 0 ≤ m) :
    m^2 ≤ 3*(x^2+y^2+z^2) := by
  have hv := pow_le_pow_left₀ hm h 2
  nlinarith [sq_nonneg (x-y), sq_nonneg (x-z), sq_nonneg (y-z)]

theorem classCutoff (s t : ℝ) (hs : 0 < s) :
    (s-t)/s=1-t/s := by field_simp

-- NFC85–87。平方费的对偶与严格例。
theorem squaredCharge (x m : ℝ) (hx : 0 ≤ x) (hx' : x ≤ 1) (hm : 0 ≤ m) :
    m*x^2 ≤ m*x := mul_le_mul_of_nonneg_left (by nlinarith) hm

theorem positiveMix (p q a : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 1) :
    max (a*p+(1-a)*q) 0 ≤ a*max p 0+(1-a)*max q 0 := by
  apply max_le
  · exact add_le_add (mul_le_mul_of_nonneg_left (le_max_left _ _) ha)
        (mul_le_mul_of_nonneg_left (le_max_left _ _) (sub_nonneg.mpr ha'))
  · exact add_nonneg (mul_nonneg ha (le_max_right _ _))
        (mul_nonneg (sub_nonneg.mpr ha') (le_max_right _ _))

theorem midpointDifference (x y : ℝ) :
    (x-y)^2=2*x^2+2*y^2-4*((x+y)/2)^2 := by ring

theorem segmentDerivative (x y t : ℝ) :
    ((1-t)*x+t*y)^2-x^2=2*t*(x*y-x^2)+t^2*(y-x)^2 := by ring

theorem variationalUpper (S : Finset ι) (x f m : ι → ℝ)
    (hm : ∀ i ∈ S, 0 ≤ m i) :
    2*(∑ i ∈ S, m i*(f i*x i))-(∑ i ∈ S, m i*(f i)^2) ≤
      ∑ i ∈ S, m i*(x i)^2 := by
  rw [mul_sum, ← sum_sub_distrib]
  apply sum_le_sum
  intro i hi
  nlinarith [mul_nonneg (hm i hi) (sq_nonneg (x i-f i))]

theorem variationalLower (s u : ℝ) (h : s ≤ u) : s ≤ 2*u-s := by linarith

theorem twoMass (a v : ℝ) :
    a*(1-v)^2+(1-a)*v^2=a*(1-a)+(v-a)^2 := by ring

theorem strictTwoMass (a b : ℝ) (hb : 0 < b) (h : a+b=1) :
    a*b < b := by nlinarith

theorem erasureBudget (b e m : ℝ) (hm : 0 < m) :
    1-e+m*((b-1+e)/m)=b := by field_simp; ring

theorem erasureTail (m e r : ℝ) (hm : 0 < m) :
    (m-r)*(e/m)=e*(1-r/m) := by field_simp

#print axioms sectionMass
#print axioms totalLeverage
#print axioms finiteContraction
#print axioms projectedMass
#print axioms projectedSquare
#print axioms integratedCapture
#print axioms signedMin
#print axioms signedOverlap
#print axioms rowNormalize
#print axioms longKernel
#print axioms weightSquare
#print axioms twoErrors
#print axioms clipBoth
#print axioms clipProduct
#print axioms twoSidedMass
#print axioms sameRow
#print axioms gramPair
#print axioms clippedInfo
#print axioms smallTailCost
#print axioms rankDecay
#print axioms orderedTail
#print axioms splitTail
#print axioms growingRank
#print axioms failureBudget
#print axioms hellingerRoot
#print axioms projectionLoss
#print axioms squareDifference
#print axioms squareNormDiff
#print axioms labelLoss
#print axioms residualDiagonal
#print axioms residualTrace
#print axioms retainedTrace
#print axioms omission
#print axioms posteriorDensity
#print axioms predictiveDiagonal
#print axioms endpointPeel
#print axioms publicRatio
#print axioms twoGapSplit
#print axioms fourMarginals
#print axioms sevenLoss
#print axioms sevenCharge
#print axioms contiguousCharge
#print axioms twoBridge
#print axioms foldedRoot
#print axioms fixedOrientation
#print axioms shiftedTail
#print axioms jointPressure
#print axioms projectedPrefactor
#print axioms twoDistances
#print axioms clipRoot
#print axioms momentDefect
#print axioms clipUpper
#print axioms schattenBound
#print axioms orderedSlice
#print axioms cutCap
#print axioms capDeficit
#print axioms capSharp
#print axioms capStrict
#print axioms iterationCost
#print axioms faceConvolution
#print axioms constantMixture
#print axioms classTrace
#print axioms classSemigroup
#print axioms matchingEntry
#print axioms matchingCost
#print axioms mismatchCost
#print axioms reweightError
#print axioms envelopeTotal
#print axioms armLower
#print axioms contactSplit
#print axioms strictCross
#print axioms fluxRatio
#print axioms twoLoop
#print axioms strictAffinity
#print axioms threeTraces
#print axioms twoModes
#print axioms heatProduct
#print axioms squareThermal
#print axioms threeWeighted
#print axioms markBound
#print axioms sumOfMarks
#print axioms squareRemainder
#print axioms squareOfMarks
#print axioms jointEnvelope
#print axioms commonDiagonal
#print axioms equalSpectrum
#print axioms normalizedClass
#print axioms representationBlock
#print axioms blockCapture
#print axioms flatMixture
#print axioms totalFlatMass
#print axioms simultaneousConjugation
#print axioms dihedralOrder
#print axioms rotationClasses
#print axioms excessDual
#print axioms dualFull
#print axioms dualEmpty
#print axioms dualTied
#print axioms thresholdBudget
#print axioms compressByProjection
#print axioms mixturePositive
#print axioms revealSlices
#print axioms largeLikelihood
#print axioms posteriorBad
#print axioms roundedCost
#print axioms costPressure
#print axioms classCutoff
#print axioms squaredCharge
#print axioms positiveMix
#print axioms midpointDifference
#print axioms segmentDerivative
#print axioms variationalUpper
#print axioms variationalLower
#print axioms twoMass
#print axioms strictTwoMass
#print axioms erasureBudget
#print axioms erasureTail
end Facet197
